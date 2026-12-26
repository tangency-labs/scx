// Written for solidcorex. Apache-2.0.
//! Closed shells filled ([`Brep::fill_closed_shells`]; SolidCraft's `fill_closed_shells`,
//! solidcore #37086).
//!
//! Whether a region is material is read from how many boundaries lie between it and the outside.
//! The pin reads that from the order it lists a region's shells in, the outer one first. No such
//! order is kept here, so the boundaries are told from how the faces join. Of the faces that have
//! a region on one side and another on the other (a sheet with one region on both parts nothing):
//!
//! - **A patch** is the faces joined through edges that two uses meet at. The same two regions lie
//!   on either side of all of it.
//! - **Patches make one boundary** where they need each other to close: at an edge that each of
//!   them meets with an odd number of uses, as the two parts of a skin and the wall that parts the
//!   space inside it do. A patch that closes by itself is a boundary of its own, though it touch
//!   another along an edge; and a common vertex joins nothing. So a cavity that touches the skin in
//!   a point or along an edge stays a cavity.
//!
//! Crossing a face of a boundary leads from empty into material or back, for each region on the far
//! side of it. A region that lies inside a boundary with no face to the region the boundary is
//! crossed from (the middle one of 27 cells) may be a cell or a cavity held by walls: it is refused
//! by name ([`FillShellsError::Unplaced`]).

use core::fmt;
use std::collections::{BTreeMap, BTreeSet};

use scx_num::error::ErrorKind;

use crate::brep::Brep;
use crate::document::Document;
use crate::finish::Unfinished;
use crate::id::{FaceId, RegionId};
use crate::record::FaceSide;

/// Why a body's closed shells are not filled ([`Brep::fill_closed_shells`]).
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum FillShellsError {
    /// Whether the region is material does not follow from the faces round it.
    Unplaced {
        /// The region.
        region: RegionId,
    },
    /// The body does not finish under the document.
    Unfinished(Box<Unfinished>),
}

impl FillShellsError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Unplaced { .. } => ErrorKind::Refused,
            Self::Unfinished(u) => u.kind(),
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Unplaced { .. } => "fill_region_unplaced",
            Self::Unfinished(u) => u.name(),
        }
    }
}

impl fmt::Display for FillShellsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unplaced { region } => write!(
                f,
                "whether {region} is material or a cavity does not follow from the faces round it"
            ),
            Self::Unfinished(u) => u.fmt(f),
        }
    }
}

impl core::error::Error for FillShellsError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Unplaced { .. } => None,
            Self::Unfinished(u) => Some(u),
        }
    }
}

impl crate::Located for FillShellsError {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::Unplaced { region } => region.loci(),
            Self::Unfinished(u) => u.cause.loci(),
        }
    }
}

/// Faces in groups, each named by one of its faces.
struct Groups(BTreeMap<FaceId, FaceId>);

impl Groups {
    fn of(&self, mut f: FaceId) -> FaceId {
        while let Some(&up) = self.0.get(&f).filter(|&&up| up != f) {
            f = up;
        }
        f
    }

    fn join(&mut self, a: FaceId, b: FaceId) {
        let (a, b) = (self.of(a), self.of(b));
        self.0.insert(a.max(b), a.min(b));
    }
}

impl Brep {
    /// The body with the space inside each closed shell material, or empty where it lies in a
    /// shell round material (a cavity), and material again inside that: a surface body's
    /// solid. Faces, edges, vertices, shells and regions keep their ids; only the regions'
    /// kinds are written. An open sheet bounds the outside alone and stays a sheet, and a wall
    /// inside a closed shell parts two regions of one kind. How deep a region lies is read from
    /// the topology (see the module's source).
    ///
    /// # Errors
    ///
    /// - [`FillShellsError::Unplaced`] for a region the faces do not place;
    /// - [`FillShellsError::Unfinished`] where the body does not finish under `doc`.
    pub fn fill_closed_shells(&self, doc: &Document) -> Result<Self, FillShellsError> {
        let mut draft = self.edit();
        for (region, solid) in self.filled_regions()? {
            if let Some(rec) = draft.region_mut(region)
                && region != RegionId::OUTSIDE
            {
                rec.solid = solid;
            }
        }
        draft
            .finish(doc)
            .map(|(b, _)| b)
            .map_err(FillShellsError::Unfinished)
    }

    /// Whether each region is material once the closed shells are filled.
    fn filled_regions(&self) -> Result<BTreeMap<RegionId, bool>, FillShellsError> {
        // Each boundary's pairs of regions with a face between them, and each region's boundaries.
        let mut pairs: BTreeMap<FaceId, BTreeSet<[RegionId; 2]>> = BTreeMap::new();
        let mut around: BTreeMap<RegionId, BTreeSet<FaceId>> = BTreeMap::new();
        let (between, boundary) = self.boundaries();
        for (&f, &[a, b]) in &between {
            let of = boundary.of(f);
            pairs.entry(of).or_default().extend([[a, b], [b, a]]);
            around.entry(a).or_default().insert(of);
            around.entry(b).or_default().insert(of);
        }
        // The outside is no material.
        let mut solid: BTreeMap<RegionId, bool> = BTreeMap::from([(RegionId::OUTSIDE, false)]);
        let mut front = vec![RegionId::OUTSIDE];
        while let Some(from) = front.pop() {
            let inside = !solid.get(&from).copied().unwrap_or(false);
            for of in around.remove(&from).unwrap_or_default() {
                let Some(met) = pairs.remove(&of) else {
                    continue;
                };
                for &[region, _] in met.iter().filter(|[a, _]| *a != from) {
                    if !met.contains(&[from, region])
                        || solid.get(&region).is_some_and(|&was| was != inside)
                    {
                        return Err(FillShellsError::Unplaced { region });
                    }
                    if solid.insert(region, inside).is_none() {
                        front.push(region);
                    }
                }
            }
        }
        match self.regions().find(|r| !solid.contains_key(&r.id())) {
            Some(r) => Err(FillShellsError::Unplaced { region: r.id() }),
            None => Ok(solid),
        }
    }

    /// The faces that part two regions, with the two, and which of them make one boundary (the
    /// module's docs).
    fn boundaries(&self) -> (BTreeMap<FaceId, [RegionId; 2]>, Groups) {
        let between: BTreeMap<FaceId, [RegionId; 2]> = self
            .faces()
            .map(|f| {
                let region = |side| f.shell(side).region().id();
                (f.id(), [region(FaceSide::Front), region(FaceSide::Back)])
            })
            .filter(|(_, [a, b])| a != b)
            .collect();
        let mut groups = Groups(between.keys().map(|&f| (f, f)).collect());
        let mut crowded: Vec<Vec<FaceId>> = Vec::new();
        for e in self.edges() {
            let faces: Vec<FaceId> = e
                .fins()
                .map(|fin| fin.face)
                .filter(|f| between.contains_key(f))
                .collect();
            match faces.as_slice() {
                [a, b] => groups.join(*a, *b),
                [] | [_] => {}
                _ => crowded.push(faces),
            }
        }
        // Which patches meet an edge an odd number of times is settled before any are joined.
        let odd: Vec<Vec<FaceId>> = crowded
            .into_iter()
            .map(|faces| {
                let mut uses: BTreeMap<FaceId, u32> = BTreeMap::new();
                for f in faces {
                    *uses.entry(groups.of(f)).or_default() += 1;
                }
                uses.retain(|_, n| *n % 2 == 1);
                uses.into_keys().collect()
            })
            .collect();
        for patches in odd {
            for w in patches.windows(2) {
                if let [a, b] = w {
                    groups.join(*a, *b);
                }
            }
        }
        (between, groups)
    }
}
