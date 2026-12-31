// Written for solidcorex. Apache-2.0.
//! A sheet turned over (research 75 MK17; the pin's `reverse_sheet`, `SmFace::SwapUV` on each
//! face): [`Draft::reverse_sheet`]; some of its faces turned over alone (the pin's
//! `Body::turn_over_listed`, which its record reader uses for a face an open shell uses
//! backward): [`Draft::turn_over`].
//!
//! Each face's normal is the other way at every point, and nothing else moves.
//!
//! - **The surface** is its own [`Surface::reversed`] along `v`: `S'(u, -v) = S(u, v)`
//!   (a sphere's latitude runs `1 - v`), exact for every kind. The same points, the other
//!   normal.
//! - **The pcurves** follow by the [`UvMap`](scx_surface::UvMap) the reversal returns, as a
//!   [`Draft::transform`] maps them (a line exactly, a kind that keeps its parameter by its
//!   own image, any other made again on the new surface). A use keeps its bound; one whose
//!   pcurve was made again keeps a certificate only as `Unproven` (row PF1662), as the
//!   transform does: the certificate read the old pcurve.
//! - **The loops** run the other way round: the outer loop is counter-clockwise about the
//!   front, and the front is now the other side, so each loop's uses are taken in reverse
//!   order with each sense flipped. Each use's pcurve and interval are kept, since a use in
//!   [`Sense::Reversed`] runs its pcurve from the end of the interval.
//! - **The edges, vertices and shells are the same**, and the edges keep their ids and curves.
//!   Both sides of an open sheet's face are in one shell of the outside region, so its sides do
//!   not change. A closed sheet may part the space inside it from the outside (a solid's faces
//!   with the material taken out): its faces' sides are in two shells, neither of a solid. The
//!   space stays as it is, so the two sides change places with the front (`PF12274`): the inside
//!   recorded is still the inside, behind a face or before it.
//!
//! Reversing twice gives the sheet back: the negation of `v` is exact, and the loops return
//! in their order with their senses.
//!
//! A face of a solid (a side of it in a solid region) is refused: a solid's faces look out of it.
//! The one exception is a solid region laid out
//! inside out already ([`Draft::turn_inside_out`]): every face on its shells turns, its sides
//! kept, and the region comes the right way out.
//!
//! **An edge of more than two fins** keeps its radial order: a face leaves the edge along
//! `sense * N x T`, and turning it over flips both the sense and the normal, so each fin stays
//! where it was among the others with its sense flipped, and so does each shell between two of
//! them. That is so for sheet faces only ([`Draft::turn_over`]); [`Draft::turn_inside_out`] refuses such an edge, whose sectors lie
//! in different regions.

use core::fmt;
use std::sync::Arc;

use scx_num::cert::{Basis, Recorded};
use scx_num::error::ErrorKind;
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_nurbs_surface::ParamAxis;

use super::Draft;
use super::transform::{Carried, EdgeImage, TransformError, use_image};
use crate::document::Document;
use crate::id::{EdgeId, Entity, FaceId, RegionId, ShellId};
use crate::op::{Warning, WarningKind};
use crate::record::{EdgeUse, LoopRecord};

/// Why [`Draft::reverse_sheet`] refused. The draft is unchanged.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ReverseError {
    /// The face is a side of a solid: one of its two sides is in a solid region.
    NotSheet {
        /// The face.
        face: FaceId,
    },
    /// The edge has more than two fins, and a face at it is a solid's.
    NonManifold {
        /// The edge.
        edge: EdgeId,
    },
    /// A use's pcurve could not follow the reversed surface (the transform's causes).
    Pcurve(TransformError),
}

impl ReverseError {
    /// The kind: [`ErrorKind::Refused`] for a face of a solid, [`ErrorKind::Unsupported`]
    /// for an edge of more than two fins, and the pcurve cause's own.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotSheet { .. } => ErrorKind::Refused,
            Self::NonManifold { .. } => ErrorKind::Unsupported,
            Self::Pcurve(e) => e.kind(),
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotSheet { .. } => "reverse_not_sheet",
            Self::NonManifold { .. } => "reverse_non_manifold",
            Self::Pcurve(e) => e.name(),
        }
    }
}

impl fmt::Display for ReverseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotSheet { face } => {
                write!(f, "reverse: face {face} is a side of a solid, not a sheet")
            }
            Self::NonManifold { edge } => {
                write!(f, "reverse: edge {edge} has more than two fins")
            }
            Self::Pcurve(e) => write!(f, "reverse: {e}"),
        }
    }
}

impl core::error::Error for ReverseError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Pcurve(e) => Some(e),
            _ => None,
        }
    }
}

/// The two shells of a face turned over.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Sides {
    /// Each stays where it is in space: the front's becomes the back's.
    StayPut,
    /// The front's stays the front's, for faces laid out inside out.
    GoWithTheFace,
}

impl Draft {
    /// Turns every face over (module docs): the surfaces reversed, the loops run the other
    /// way, the same edges. The draft's faces must all be sheet faces.
    ///
    /// A [`Draft::finish`] after it reports each face as replaced and no edge, vertex or
    /// shell as changed beyond the fins' senses.
    ///
    /// Returns what [`Draft::turn_over`] does.
    ///
    /// # Errors
    ///
    /// [`ReverseError`], leaving the draft unchanged: a face that is a side of a solid, an
    /// edge with no curve yet, or a pcurve that cannot follow the reversed surface.
    pub fn reverse_sheet(&mut self, doc: &Document) -> Result<Option<Warning>, ReverseError> {
        let all: Vec<FaceId> = self.t.faces.iter().map(|(id, _)| id).collect();
        self.turn_over(doc, &all)
    }

    /// Turns each of `faces` over, as [`Draft::reverse_sheet`] turns every face (module docs),
    /// leaving the draft's other faces as they are: the pin's `Body::turn_over_listed`, which
    /// the record's reader uses for a face an open shell uses backward. Each listed face must be
    /// a sheet face, with no solid on either side; one between two shells, as a closed sheet that
    /// records its inside has them, keeps each shell where it is (module docs). An edge of more
    /// than two fins keeps their radial order (module docs). A face listed twice is turned once.
    ///
    /// Returns [`WarningKind::InsideKept`] where a face was turned of a closed sheet that records its
    /// inside, for the caller to show: `scx_offset`'s `Out` still adds outside such a sheet. That is a
    /// draft whose every face lies between the same shell of the outside and the same shell of an empty
    /// region, which is the only other region and has no other shell. `None` says only that no face of
    /// such a sheet was turned: none was listed, or the draft is another, and what `Out` does with it, if
    /// anything, is not told here.
    ///
    /// # Errors
    ///
    /// As [`Draft::reverse_sheet`], for the listed faces and their edges; a face the draft does
    /// not have is [`ReverseError::NotSheet`].
    pub fn turn_over(
        &mut self,
        doc: &Document,
        faces: &[FaceId],
    ) -> Result<Option<Warning>, ReverseError> {
        if let Some(&edge) = self.pending.first() {
            return Err(ReverseError::Pcurve(TransformError::Pending { edge }));
        }
        let mut seen = std::collections::BTreeSet::new();
        let picked: Vec<FaceId> = faces.iter().copied().filter(|&f| seen.insert(f)).collect();
        let mut parted = false;
        for &id in &picked {
            let f = self
                .t
                .faces
                .get(id)
                .ok_or(ReverseError::NotSheet { face: id })?;
            let [a, b] = f.sides;
            parted |= a != b;
            let solid = |s| {
                self.t
                    .shells
                    .get(s)
                    .and_then(|s| self.t.regions.get(s.region))
                    .is_none_or(|r| r.solid)
            };
            if solid(a) || solid(b) {
                return Err(ReverseError::NotSheet { face: id });
            }
        }
        self.turn_faces(*doc, &picked, Sides::StayPut)?;
        let inside = if parted { self.recorded_inside() } else { None };
        Ok(inside.map(|r| Warning {
            entity: Entity::Region(r),
            kind: WarningKind::InsideKept,
        }))
    }

    /// The region a closed sheet in one piece records as its inside: every face between one shell of
    /// the outside and one shell of an empty region, the only region besides the outside and with no
    /// other shell. More shells of the outside, a point beside the sheet say, change nothing.
    /// `scx_offset`'s `thicken` asks the same of a sheet before it takes `Out` from the regions.
    fn recorded_inside(&self) -> Option<RegionId> {
        let region = |s: ShellId| self.t.shells.get(s).map(|s| s.region);
        let [a, b] = self.t.faces.iter().next()?.1.sides;
        let within = match (region(a)?, region(b)?) {
            (RegionId::OUTSIDE, r) | (r, RegionId::OUTSIDE) if r != RegionId::OUTSIDE => r,
            _ => return None,
        };
        let empty = self.t.regions.get(within).is_some_and(|r| !r.solid);
        let between = |s: [ShellId; 2]| s == [a, b] || s == [b, a];
        let inner = self.t.shells.iter().filter(|(_, s)| s.region == within);
        (empty
            && self.t.regions.iter().count() == 2
            && inner.count() == 1
            && self.t.faces.iter().all(|(_, f)| between(f.sides)))
        .then_some(within)
    }

    /// Turns each bounded solid region laid out inside out the right way out, and returns the
    /// regions turned: the orientation step of the pin's `stitch_and_orient`, which orients
    /// a closed shell by the sign of its volume. A region is inside out when it has shells and
    /// each of them encloses a negative volume on its side, as [`Draft::shells_enclose`] (and
    /// so `finish`'s orientation check) decides it; every face with a side on one of its
    /// shells is then turned over as [`Draft::turn_over`] turns a face, its sides kept, so
    /// the region is on its back. A region with a shell that is open, two-sided, positive or
    /// undecided is left as it is, for `finish` to judge.
    ///
    /// For a builder whose faces close a gap on the side they look away from: the pin's
    /// feature B-rep of a feature cut in, its own faces run on round its hollow.
    ///
    /// # Errors
    ///
    /// As [`Draft::turn_over`] for the faces turned, and [`ReverseError::NonManifold`] for an
    /// edge of theirs with more than two fins, leaving the draft unchanged.
    pub fn turn_inside_out(&mut self, doc: &Document) -> Result<Vec<RegionId>, ReverseError> {
        use std::collections::{BTreeMap, BTreeSet};
        let mut by_region: BTreeMap<RegionId, Vec<ShellId>> = BTreeMap::new();
        for (id, shell) in self.t.shells.iter() {
            by_region.entry(shell.region).or_default().push(id);
        }
        let mut turned = Vec::new();
        let mut shells = BTreeSet::new();
        for (region, ids) in by_region {
            let solid = self.t.regions.get(region).is_some_and(|r| r.solid);
            if region == RegionId::OUTSIDE || !solid {
                continue;
            }
            if self.shells_enclose(&ids).iter().all(|e| *e == Some(false)) {
                turned.push(region);
                shells.extend(ids);
            }
        }
        if turned.is_empty() {
            return Ok(turned);
        }
        let faces: Vec<FaceId> = self
            .t
            .faces
            .iter()
            .filter(|(_, f)| f.sides.iter().any(|s| shells.contains(s)))
            .map(|(id, _)| id)
            .collect();
        for f in faces.iter().filter_map(|&id| self.t.faces.get(id)) {
            for u in f.loops.iter().flat_map(|l| &l.uses) {
                if self.fins_at(u.edge) > 2 {
                    return Err(ReverseError::NonManifold { edge: u.edge });
                }
            }
        }
        self.turn_faces(*doc, &faces, Sides::GoWithTheFace)?;
        Ok(turned)
    }

    /// How many fins `edge` has.
    fn fins_at(&self, edge: EdgeId) -> usize {
        self.t.adjacency.get(edge).map_or(0, |a| a.fins.len())
    }

    /// Turns each of `faces` (each once, each in the draft) over, its shells as `sides` says
    /// (module docs).
    fn turn_faces(
        &mut self,
        doc: Document,
        picked: &[FaceId],
        sides: Sides,
    ) -> Result<(), ReverseError> {
        if let Some(&edge) = self.pending.first() {
            return Err(ReverseError::Pcurve(TransformError::Pending { edge }));
        }
        let zone = doc.resolution().zone();
        let mut done = Vec::new();
        // The radial orders of the edges of more than two fins, as they are to be.
        let mut orders = std::collections::BTreeMap::new();
        for &id in picked {
            let f = self
                .t
                .faces
                .get(id)
                .ok_or(ReverseError::NotSheet { face: id })?;
            let (surface, uv) = f.surface.reversed(ParamAxis::V);
            let mut loops = Vec::with_capacity(f.loops.len());
            for l in &f.loops {
                let mut uses = Vec::with_capacity(l.uses.len());
                for u in l.uses.iter().rev() {
                    if self.fins_at(u.edge) > 2
                        && let Some(adj) = self.t.adjacency.get(u.edge)
                    {
                        orders
                            .entry(u.edge)
                            .or_insert_with(|| adj.fins.clone())
                            .iter_mut()
                            .zip(&adj.fins)
                            .filter(|(_, was)| was.face == id)
                            .for_each(|(fin, was)| fin.sense = flip(was.sense));
                    }
                    let g = self.t.edges.get(u.edge).ok_or(ReverseError::Pcurve(
                        TransformError::MissingEdge {
                            face: id,
                            edge: u.edge,
                        },
                    ))?;
                    let image = EdgeImage::still(u.edge, g, zone);
                    let reach =
                        |r: Option<&Arc<Recorded>>| r.map_or(zone, |r| r.acc.length().max(zone));
                    let reach: Length = reach(u.bound.as_ref()).max(reach(g.accuracy.as_ref()));
                    let res = Resolution::new(reach * 2.0).unwrap_or_else(|| doc.resolution());
                    let (geom, carried) = use_image(id, u, &image, &surface, &uv, None, res)
                        .map_err(ReverseError::Pcurve)?;
                    let mut out = EdgeUse::new(u.edge, flip(u.sense), geom);
                    out.bound = match carried {
                        Carried::Exact => u.bound.clone(),
                        Carried::Remade | Carried::Rounded => remade_bound(u.bound.as_ref()),
                    };
                    uses.push(out);
                }
                loops.push(LoopRecord::new(uses));
            }
            done.push((id, surface, loops));
        }
        for (id, surface, loops) in done {
            self.edit_face(id, |f: &mut crate::record::FaceRecord| {
                f.surface = surface;
                f.loops = loops;
                if sides == Sides::StayPut {
                    f.sides.reverse();
                }
            });
        }
        for (edge, fins) in orders {
            if let Some(adj) = self.adjacency_mut(edge) {
                adj.fins = fins;
            }
        }
        Ok(())
    }
}

/// A use's bound where its pcurve was made again on the reversed surface (row PF1662): a
/// certificate read the old pcurve, so it is kept as `Unproven` with its bound, as
/// [`Draft::transform`] keeps one for a pcurve it makes again; any other record as it was.
fn remade_bound(rec: Option<&Arc<Recorded>>) -> Option<Arc<Recorded>> {
    let rec = rec?;
    match rec.basis {
        Basis::Certified(c) => Some(Arc::new(Recorded {
            acc: rec.acc,
            basis: Basis::Unproven(c),
        })),
        Basis::Unproven(_)
        | Basis::Measured
        | Basis::Stated
        | Basis::Sampled { .. }
        | Basis::Deferred { .. }
        | Basis::Decided { .. }
        | Basis::Several(_) => Some(Arc::clone(rec)),
    }
}

const fn flip(s: Sense) -> Sense {
    match s {
        Sense::Forward => Sense::Reversed,
        Sense::Reversed => Sense::Forward,
    }
}

impl crate::Located for ReverseError {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::NotSheet { face } => face.loci(),
            Self::NonManifold { edge } => edge.loci(),
            Self::Pcurve(c0) => c0.loci(),
        }
    }
}
