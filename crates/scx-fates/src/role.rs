// Written for solidcorex. Apache-2.0.
//! What part a face plays in the body a maker built: which wall of which profile segment, which
//! side of a skin, which cap. Built from plain face ids, so this crate needs nothing from the
//! makers.

use core::fmt;
use std::collections::BTreeMap;

use scx_brep::FaceId;
use scx_num::error::ErrorKind;

/// A cap's end of the profile's travel: the start (extrude, revolve, sweep) or the first
/// section (loft), or the opposite end.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum End {
    /// The start.
    Start,
    /// The end.
    Finish,
}

/// Which face of a wall that one profile segment made. Most segments make one face; a revolved
/// segment that touches the axis inside itself is cut there into two.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Part {
    /// The segment's only face.
    Whole,
    /// The face of the part from the segment's start to the cut.
    Before,
    /// The face of the part from the cut to the segment's end.
    After,
}

/// The part a face plays. Names are by role, never by position in a body.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Role {
    /// A profile segment's wall: of an extrusion, a revolution or a sweep.
    Wall {
        /// The path piece (a sweep's); `0` for an extrusion or a revolution.
        piece: u32,
        /// The loop: `0` the outer loop, `1 + k` hole `k`.
        lp: u32,
        /// The segment, at its index as given to the profile.
        segment: u32,
        /// Which face of that segment's wall.
        part: Part,
    },
    /// Wall `j` of a loft, between segment `j` of every section.
    Side(u32),
    /// A planar cap.
    Cap(End),
}

/// The faces a revolved profile segment made.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SegmentFaces {
    /// None: the segment lies on the axis.
    OnAxis,
    /// One face.
    Whole(FaceId),
    /// Two, cut where the segment touches the axis.
    Split {
        /// The part from the segment's start to the touch.
        before: FaceId,
        /// The part from the touch to the segment's end.
        after: FaceId,
    },
}

/// Why a role could not be added.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RoleError {
    /// The face already has a role.
    FaceTwice {
        /// The face.
        face: FaceId,
        /// The role it has.
        had: Role,
    },
    /// The role is already held by a face. A cap role ([`Role::Cap`]) is exempt: it holds every
    /// face of the cap.
    RoleTwice {
        /// The role.
        role: Role,
        /// The face that holds it.
        had: FaceId,
    },
    /// A count past what a role number holds.
    TooMany,
}

impl RoleError {
    /// [`ErrorKind::Refused`]: the caller gave one face two roles or one role two faces.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::FaceTwice { .. } => "face_twice",
            Self::RoleTwice { .. } => "role_twice",
            Self::TooMany => "too_many",
        }
    }
}

impl fmt::Display for RoleError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::FaceTwice { .. } => write!(f, "the face already has a role"),
            Self::RoleTwice { .. } => write!(f, "the role is already held by another face"),
            Self::TooMany => write!(f, "more walls than a role number holds"),
        }
    }
}

impl core::error::Error for RoleError {}

/// The roles of a maker's faces: each face at most one role, each role at most one face except a
/// cap's, which holds every face of the cap (a lone bend's cap has one face per side, a union
/// can split a cap: PF3238). A pick on any piece of a cap is a pick of the cap.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Roles {
    by_face: BTreeMap<FaceId, Role>,
}

fn num(i: usize) -> Result<u32, RoleError> {
    u32::try_from(i).map_err(|_| RoleError::TooMany)
}

impl Roles {
    /// No roles.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            by_face: BTreeMap::new(),
        }
    }

    /// `face` given `role`.
    ///
    /// # Errors
    ///
    /// [`RoleError::FaceTwice`] or [`RoleError::RoleTwice`]; nothing is added.
    pub fn insert(&mut self, face: FaceId, role: Role) -> Result<(), RoleError> {
        if let Some(&had) = self.by_face.get(&face) {
            return Err(RoleError::FaceTwice { face, had });
        }
        if !matches!(role, Role::Cap(_)) {
            if let Some(&had) = self.holders(role).first() {
                return Err(RoleError::RoleTwice { role, had });
            }
        }
        self.by_face.insert(face, role);
        Ok(())
    }

    /// An extrusion's roles, or a revolution whose walls are whole: the wall of each segment,
    /// `walls[loop][segment]`, and every face of each cap (a full turn has none).
    ///
    /// # Errors
    ///
    /// [`RoleError`] if an id repeats.
    pub fn walls(
        walls: &[Vec<FaceId>],
        start: &[FaceId],
        end: &[FaceId],
    ) -> Result<Self, RoleError> {
        let whole: Vec<Vec<SegmentFaces>> = walls
            .iter()
            .map(|segs| segs.iter().map(|&f| SegmentFaces::Whole(f)).collect())
            .collect();
        Self::swept(core::slice::from_ref(&whole), start, end)
    }

    /// A sweep's roles: `walls[piece][loop][segment]`, where a segment on an arc piece's axis
    /// has no face there, and every face of each cap (a closed path has none).
    ///
    /// # Errors
    ///
    /// [`RoleError`] if an id repeats.
    pub fn swept(
        walls: &[Vec<Vec<SegmentFaces>>],
        start: &[FaceId],
        end: &[FaceId],
    ) -> Result<Self, RoleError> {
        let mut r = Self::new();
        for (piece, lps) in walls.iter().enumerate() {
            r.piece_walls(piece, lps)?;
        }
        r.caps(start, end)?;
        Ok(r)
    }

    /// The walls of one piece, `walls[loop][segment]`.
    fn piece_walls(&mut self, piece: usize, walls: &[Vec<SegmentFaces>]) -> Result<(), RoleError> {
        for (lp, segs) in walls.iter().enumerate() {
            for (segment, s) in segs.iter().enumerate() {
                match *s {
                    SegmentFaces::OnAxis => {}
                    SegmentFaces::Whole(f) => {
                        self.insert(f, wall(piece, lp, segment, Part::Whole)?)?;
                    }
                    SegmentFaces::Split { before, after } => {
                        self.insert(before, wall(piece, lp, segment, Part::Before)?)?;
                        self.insert(after, wall(piece, lp, segment, Part::After)?)?;
                    }
                }
            }
        }
        Ok(())
    }

    /// A revolution's roles: `walls[loop][segment]`, where a segment on the axis has no face
    /// and one touching it inside itself has two, and the caps (a full turn has none).
    ///
    /// # Errors
    ///
    /// [`RoleError`] if an id repeats.
    pub fn revolved(
        walls: &[Vec<SegmentFaces>],
        start: &[FaceId],
        end: &[FaceId],
    ) -> Result<Self, RoleError> {
        let mut r = Self::new();
        r.piece_walls(0, walls)?;
        r.caps(start, end)?;
        Ok(r)
    }

    /// A loft's roles: `sides[j]` between segment `j` of every section, and the caps on the
    /// first and last section.
    ///
    /// # Errors
    ///
    /// [`RoleError`] if an id repeats.
    pub fn skinned(
        sides: &[FaceId],
        start: &[FaceId],
        end: &[FaceId],
    ) -> Result<Self, RoleError> {
        let mut r = Self::new();
        for (j, &f) in sides.iter().enumerate() {
            r.insert(f, Role::Side(num(j)?))?;
        }
        r.caps(start, end)?;
        Ok(r)
    }

    fn caps(&mut self, start: &[FaceId], end: &[FaceId]) -> Result<(), RoleError> {
        for &f in start {
            self.insert(f, Role::Cap(End::Start))?;
        }
        for &f in end {
            self.insert(f, Role::Cap(End::Finish))?;
        }
        Ok(())
    }

    /// The role of `face`.
    #[must_use]
    pub fn role(&self, face: FaceId) -> Option<Role> {
        self.by_face.get(&face).copied()
    }

    /// The face that has `role`: `None` if none has it, or if a cap's several faces do (read
    /// those with [`Roles::faces`]).
    #[must_use]
    pub fn face(&self, role: Role) -> Option<FaceId> {
        match self.holders(role)[..] {
            [f] => Some(f),
            _ => None,
        }
    }

    /// Every face that has `role`, by face id: one for a wall or a side, every face of a cap
    /// (none for a closed path's or a full turn's).
    #[must_use]
    pub fn faces(&self, role: Role) -> Vec<FaceId> {
        self.holders(role)
    }

    fn holders(&self, role: Role) -> Vec<FaceId> {
        self.by_face
            .iter()
            .filter_map(|(&f, &r)| (r == role).then_some(f))
            .collect()
    }

    /// How many faces have a role.
    #[must_use]
    pub fn len(&self) -> usize {
        self.by_face.len()
    }

    /// Whether no face has one.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.by_face.is_empty()
    }

    /// The faces and their roles, by face id.
    pub fn iter(&self) -> impl Iterator<Item = (FaceId, Role)> + '_ {
        self.by_face.iter().map(|(&f, &r)| (f, r))
    }
}

fn wall(piece: usize, lp: usize, segment: usize, part: Part) -> Result<Role, RoleError> {
    Ok(Role::Wall {
        piece: num(piece)?,
        lp: num(lp)?,
        segment: num(segment)?,
        part,
    })
}
