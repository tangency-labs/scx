// Written for solidcorex. Apache-2.0.
//! Stage 6 over cells: which faces a selection keeps, and the shells of a result that is
//! not one manifold solid (BO25; 04 row 16, 75 §2.6).
//!
//! - **Cells.** The imprinted operands cut space into cells, each labelled by the operands
//!   it lies in (its [`Membership`]). A piece of an operand face lies between two cells:
//!   the one on its operand's material side, which holds that operand, and the one on the
//!   other side, which does not; the other operand is in both (the piece is inside it), in
//!   neither (outside), or in the one its own material faces (a coincident face, `On`).
//!   Where both operands have a piece on one place, `a`'s stands for the pair.
//! - **Selection.** A [`Rule`] says which cells are solid in the result; every face between
//!   a solid and a void cell stays (the regularised result's boundary). Its [`Faces`] may
//!   keep more: walls between two solid cells (each stays its own region), laminas and
//!   sheets between two void cells (a face with the void on both sides).
//! - **Shells.** A shell is a connected piece of the space round the kept faces: the face
//!   sides that meet across a sector of an edge are on one shell, turning about the edge
//!   in radial order; an edge one face bounds (a sheet's or a lamina's free edge) joins
//!   that face's two sides. The sides of one shell must agree on solid or void, else the
//!   selection and the radial order disagree, a defect. Each solid shell first bounds a
//!   region of its own and each void shell the outside; nesting ([`pinch::nest`]) then
//!   moves a cavity's wall to the region round it and a lump in a cavity to that void, as
//!   for a manifold result. A shell of laminas only bounds no volume: it lies in the void
//!   that holds it.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find::Sets;
use scx_brep::{
    Brep, Document, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, Fin, LoopRecord, Origin,
    RegionId, ShellId, ShellRecord, UseGeom, UvSide, VertexId, VertexRecord,
};
use scx_mass::Sign;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;

use crate::boolean::BooleanOp;
use crate::build::unused;
use crate::classify::Class;
use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported, NurbsSite};
use crate::faceface::Touch;
use crate::geom::{Operands, Side, branches_within, recorded};
use crate::imprint::{Imprint, draft_defect};
use crate::pinch;

/// The operands a cell lies in: bit `i` is operand `i` (`a` is 0, `b` is 1).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub struct Membership(u64);

impl Membership {
    /// In no operand: the void round them all.
    pub const NONE: Self = Self(0);
    /// In `a` only.
    pub const A: Self = Self(1);
    /// In `b` only.
    pub const B: Self = Self(2);
    /// In both.
    pub const BOTH: Self = Self(3);

    /// The cell of operand `i` alone, or `None` past the 64 operands a membership holds.
    #[must_use]
    pub const fn of(i: usize) -> Option<Self> {
        if i < 64 { Some(Self(1 << i)) } else { None }
    }

    /// Whether the cell lies in operand `i`.
    #[must_use]
    pub const fn contains(self, i: usize) -> bool {
        i < 64 && self.0 & (1 << i) != 0
    }

    /// The cell in every operand either is in.
    #[must_use]
    pub const fn union(self, other: Self) -> Self {
        Self(self.0 | other.0)
    }

    /// The operands both are in.
    #[must_use]
    pub const fn intersection(self, other: Self) -> Self {
        Self(self.0 & other.0)
    }

    /// The operands, as bits.
    #[must_use]
    pub const fn bits(self) -> u64 {
        self.0
    }

    /// The membership of these bits.
    #[must_use]
    pub const fn from_bits(bits: u64) -> Self {
        Self(bits)
    }
}

/// The faces a selection keeps beyond its boundary (the faces between a solid and a void
/// cell, which every selection keeps).
#[derive(Clone, Copy)]
pub enum Faces<'r> {
    /// The boundary only: the regularised result, one manifold solid where the cells allow.
    Boundary,
    /// Also each face between two solid cells of different membership: every cell its
    /// own region, the faces between them two-sided walls (the cellular merge's body).
    Walls,
    /// Also each face between two void cells whose union is solid: the closure of the
    /// selection, its laminas and sheets kept (the non-regularised result).
    Closure,
    /// Also each face between two cells, both solid or both void, for which this holds
    /// (given the cells on the two sides, the material side of the piece's operand first).
    Where(&'r dyn Fn(Membership, Membership) -> bool),
}

impl core::fmt::Debug for Faces<'_> {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Boundary => "Boundary",
            Self::Walls => "Walls",
            Self::Closure => "Closure",
            Self::Where(_) => "Where(..)",
        })
    }
}

/// A selection over the cells of two operands.
#[derive(Clone, Copy)]
pub struct Rule<'r> {
    /// Whether a cell is solid in the result.
    pub solid: &'r dyn Fn(Membership) -> bool,
    /// The faces kept beyond the boundary.
    pub faces: Faces<'r>,
}

impl core::fmt::Debug for Rule<'_> {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("Rule")
            .field("faces", &self.faces)
            .finish_non_exhaustive()
    }
}

fn union(m: Membership) -> bool {
    m != Membership::NONE
}

fn intersect(m: Membership) -> bool {
    m == Membership::BOTH
}

fn subtract(m: Membership) -> bool {
    m == Membership::A
}

impl Rule<'static> {
    /// The regularised Boolean: union keeps a cell in either operand, intersection one in
    /// both, subtraction one in `a` only.
    #[must_use]
    pub const fn of(op: BooleanOp) -> Self {
        Self::with(op, Faces::Boundary)
    }

    /// The Boolean's cells with `faces` kept.
    #[must_use]
    pub const fn with(op: BooleanOp, faces: Faces<'static>) -> Self {
        let solid: &'static dyn Fn(Membership) -> bool = match op {
            BooleanOp::Union => &union,
            BooleanOp::Intersect => &intersect,
            BooleanOp::Subtract => &subtract,
        };
        Self { solid, faces }
    }
}

impl Rule<'_> {
    /// Whether a face between cells `m` and `o`, both solid or both void (`solid`), stays.
    fn more(&self, m: Membership, o: Membership, solid: bool) -> bool {
        match self.faces {
            Faces::Boundary => false,
            Faces::Walls => solid && m != o,
            Faces::Closure => !solid && (self.solid)(m.union(o)),
            Faces::Where(f) => f(m, o),
        }
    }
}

/// What the left operand's regions are: each a cell of the operands a merge folded into it
/// (bit `i` operand `i`), or, for a plain operand, its solid regions operand 0's cell and
/// its voids no operand's; and the cell of the tool alone.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Labels<'l> {
    pub(crate) cells: Option<&'l BTreeMap<RegionId, Membership>>,
    pub(crate) tool: Membership,
}

impl Labels<'static> {
    /// Two plain operands, `a` operand 0 and `b` operand 1.
    pub(crate) const PLAIN: Self = Self {
        cells: None,
        tool: Membership::B,
    };
}

impl Labels<'_> {
    /// The cell `a`'s region `r` is.
    fn region(&self, a: &Brep, r: RegionId) -> Result<Membership, BooleanError> {
        match self.cells {
            Some(cells) => cells.get(&r).copied().ok_or_else(defect),
            None => match a.region(r) {
                Some(region) if region.is_solid() => Ok(Membership::A),
                Some(_) => Ok(Membership::NONE),
                None => Err(defect()),
            },
        }
    }

    /// The cells either side of `a`'s face `of` (front, back), before the tool is added.
    pub(crate) fn face_cells(&self, a: &Brep, of: FaceId) -> Result<[Membership; 2], BooleanError> {
        let face = a.face(of).ok_or_else(defect)?;
        let cell = |fs| self.region(a, face.shell(fs).region().id());
        Ok([
            cell(scx_brep::FaceSide::Front)?,
            cell(scx_brep::FaceSide::Back)?,
        ])
    }

    /// The cells either side of a piece of `side`'s face `of`, of class `c` (front, back,
    /// as its operand face faces), given that face's material is behind it where `back`;
    /// `None` for `b`'s piece of a coincident pair, which `a`'s stands for.
    ///
    /// A piece of `a` lies between the cells of `a`'s two regions at its face, with the
    /// tool added on both sides (in it), neither (out of it), or the side its material
    /// faces (on one of its faces). A piece of `b` lies in one region of `a`, the tool
    /// added on its material side.
    pub(crate) fn sides(
        &self,
        ops: Operands<'_>,
        side: Side,
        of: FaceId,
        c: Class,
        back: bool,
    ) -> Result<Option<[Membership; 2]>, BooleanError> {
        let t = self.tool;
        match (side, c) {
            (Side::B, Class::On { .. }) => Ok(None),
            (Side::B, Class::In(r) | Class::Out(r)) => {
                let m = self.region(ops.a, r)?;
                Ok(Some(with_tool([m, m], back, t)))
            }
            (Side::A, c) => {
                let face = ops.a.face(of).ok_or_else(defect)?;
                let cell = |fs| self.region(ops.a, face.shell(fs).region().id());
                let s = [
                    cell(scx_brep::FaceSide::Front)?,
                    cell(scx_brep::FaceSide::Back)?,
                ];
                Ok(Some(match c {
                    Class::In(_) => s.map(|m| m.union(t)),
                    Class::Out(_) => s,
                    // The tool's material lies on `a`'s material side or the other.
                    Class::On { same } => with_tool(s, same == back, t),
                }))
            }
        }
    }
}

/// The partner of a lone piece of `b` on `a`'s face `g` ([`Labels::kept_patch`]): `g`'s
/// cells (front, back), whether `g`'s material is behind it, and whether the selection keeps
/// the partner, the piece of `g` across an edge the two share.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Partner {
    pub(crate) cells: [Membership; 2],
    pub(crate) back: bool,
    pub(crate) kept: bool,
}

impl Labels<'_> {
    /// The cells either side of a lone piece of `b` (front, back, as its operand face
    /// faces, its material behind it where `back`) found [`Class::On`] `a`'s face `g`
    /// (`same` as for a coincident piece) with no copy drawn in `g`
    /// ([`Classes::lying`](crate::classify::Classes)), beside its `partner` in `g`. `None`
    /// for a piece that goes.
    ///
    /// The pin's `resolve_tangent_patch` and `kept_patch_region` (#17118, #21931). Within
    /// coincidence the piece is a copy of that part of `g`, and `rule` keeps one copy of a
    /// coincident pair or none (as for `a`'s piece of one, [`Self::sides`]). With one, the
    /// copy is the partner's when the partner is kept, so the piece goes, and the piece's
    /// when the partner goes. With none, a partner that goes takes the piece with it, while
    /// a kept partner still covers the piece (no edge round it was drawn in `g`), so the
    /// film between them, thinner than the coincidence, lies against a face of the result
    /// and the piece is kept to close it. Which side of `g` the piece lies on is below the
    /// coincidence, so it is not read: a kept piece lies in the one of `g`'s two cells
    /// where `rule` keeps a face of `b` (the tool added on its material side), and goes
    /// where both or neither are (no face between a solid and its outside), as before.
    pub(crate) fn kept_patch(
        &self,
        rule: &Rule<'_>,
        partner: Partner,
        same: bool,
        back: bool,
    ) -> Option<[Membership; 2]> {
        let t = self.tool;
        let g = partner.cells;
        let copy = pick(rule, with_tool(g, same == partner.back, t), partner.back).is_some();
        if copy == partner.kept {
            return None;
        }
        let mut kept = g
            .into_iter()
            .map(|m| with_tool([m, m], back, t))
            .filter(|&c| pick(rule, c, back).is_some());
        match (kept.next(), kept.next()) {
            (Some(c), None) => Some(c),
            _ => None,
        }
    }
}

impl Labels<'_> {
    /// The cells either side of a lone piece of `a` (front, back, as its operand face faces,
    /// its material behind it where `back`) between `a`'s cells `cells` at its face, found
    /// [`Class::On`] `b`'s face `g` (`same` as for a coincident piece) with no copy drawn in
    /// `g`, beside its partner in `g`, which the selection keeps where `partner_kept`. `None`
    /// for a piece that goes.
    ///
    /// The pin's `resolve_tangent_patch` for `a`'s patch (#17118, #21931), the twin of
    /// [`Self::kept_patch`]: the piece is kept iff whether `rule` keeps a copy of the pair
    /// (the coincident rule of [`Self::sides`]) differs from whether the partner is kept.
    /// Whether the piece lies in the tool or out of it is below the coincidence, so it is not
    /// read: a kept piece lies on the one of the two where `rule` keeps it, and goes where
    /// both or neither are, as for `b`'s piece.
    pub(crate) fn kept_patch_of_a(
        &self,
        rule: &Rule<'_>,
        cells: [Membership; 2],
        partner_kept: bool,
        same: bool,
        back: bool,
    ) -> Option<[Membership; 2]> {
        let t = self.tool;
        let copy = pick(rule, with_tool(cells, same == back, t), back).is_some();
        if copy == partner_kept {
            return None;
        }
        let mut kept = [cells, cells.map(|m| m.union(t))]
            .into_iter()
            .filter(|&c| pick(rule, c, back).is_some());
        match (kept.next(), kept.next()) {
            (Some(c), None) => Some(c),
            _ => None,
        }
    }
}

impl Labels<'_> {
    /// For a piece of `side`'s face `of` of class `c` in or out of the other operand, where
    /// that face is a sheet's (void on both sides in its own operand: no material to add the
    /// tool on, as [`Self::sides`] would): the one cell the piece lies in and its operand's
    /// own cell. `None` for a face with material on a side, for a coincident piece, and for
    /// `a`'s face when `a` is a merge's fold (its sheet's operand is not recorded there).
    ///
    /// # Errors
    ///
    /// A defect for a face or region the operands do not hold.
    pub(crate) fn sheet_cell(
        &self,
        ops: Operands<'_>,
        side: Side,
        of: FaceId,
        c: Class,
    ) -> Result<Option<(Membership, Membership)>, BooleanError> {
        let face = ops.of(side).face(of).ok_or_else(defect)?;
        let sheet = [scx_brep::FaceSide::Front, scx_brep::FaceSide::Back]
            .into_iter()
            .all(|fs| !face.shell(fs).region().is_solid());
        if !sheet {
            return Ok(None);
        }
        match (side, c) {
            (_, Class::On { .. }) => Ok(None),
            (Side::B, Class::In(r) | Class::Out(r)) => {
                Ok(Some((self.region(ops.a, r)?, self.tool)))
            }
            (Side::A, _) if self.cells.is_some() => Ok(None),
            (Side::A, c) => {
                // Both sides of `a`'s sheet face lie in `a`'s voids: no operand's cell.
                let m = if matches!(c, Class::In(_)) {
                    self.tool
                } else {
                    Membership::NONE
                };
                Ok(Some((m, Membership::A)))
            }
        }
    }
}

/// Whether `rule` keeps a sheet's piece lying in cell `m`, the sheet of the operand whose
/// cell is `own`, and how: where `rule` makes `m` with that operand added a cell of another
/// kind than `m` alone, so the sheet, read as a film of its operand's material, adds to or
/// takes from the result. A union keeps it out of the other operand, an intersection in
/// it, a subtraction `a`'s out of `b` and `b`'s in `a`: the pin's `region_keep` for a face
/// by the region of the other body it lies in (`merge/p4.rs`), with no material side of its
/// own. Kept, both its sides are `m`'s kind; one `rule`'s [`Faces`] keep between two `m`
/// cells stays too. `None` for a piece that goes.
pub(crate) fn keeps_sheet(rule: &Rule<'_>, m: Membership, own: Membership) -> Option<Pick> {
    let solid = (rule.solid)(m);
    ((rule.solid)(m.union(own)) != solid || rule.more(m, m, solid)).then_some(Pick {
        back: false,
        both: Some(solid),
    })
}

/// The cells either side of a face, `t` added on the back (`back`) or the front.
fn with_tool([front, behind]: [Membership; 2], back: bool, t: Membership) -> [Membership; 2] {
    if back {
        [front, behind.union(t)]
    } else {
        [front.union(t), behind]
    }
}

/// What a kept piece is: whether its material is behind it once kept (`back`), and, for a
/// wall (`Some(true)`) or a lamina (`Some(false)`), the one kind both its sides are.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Pick {
    pub(crate) back: bool,
    pub(crate) both: Option<bool>,
}

/// Whether `rule` keeps a piece between cells `sides` (front, back), whose operand face's
/// material is behind it where `back`, and how. A face between a solid and a void cell
/// stays, its material on the solid side; one between two of a kind stays where the
/// rule's faces keep it, facing as its operand face did.
pub(crate) fn pick(rule: &Rule<'_>, sides: [Membership; 2], back: bool) -> Option<Pick> {
    let solid = sides.map(|m| (rule.solid)(m));
    if solid[0] != solid[1] {
        return Some(Pick {
            back: solid[1],
            both: None,
        });
    }
    let (m, o) = if back {
        (sides[1], sides[0])
    } else {
        (sides[0], sides[1])
    };
    rule.more(m, o, solid[0]).then_some(Pick {
        back,
        both: Some(solid[0]),
    })
}

const fn defect() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// A face side: the face, and 0 for its front, 1 for its back.
type FaceSide = (FaceId, usize);

/// The face side a fin's sector comes after, turning about the edge (as in [`pinch`]).
const fn after(sense: Sense) -> usize {
    match sense {
        Sense::Forward => 0,
        Sense::Reversed => 1,
    }
}

/// Gives the kept faces their shells and regions where some face is a wall or a lamina:
/// `solid` holds each live face's (front, back) kinds. The fins of every edge are already
/// in radial order.
pub(crate) fn shells(
    m: &mut Imprint,
    solid: &BTreeMap<FaceId, [bool; 2]>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let mut sides = Sets::default();
    for e in m.draft.edges() {
        if matches!(e.shape(), Some(EdgeShape::Collapsed)) {
            continue;
        }
        let fins: Vec<Fin> = e.fins().collect();
        let n = fins.len();
        for (i, &fin) in fins.iter().enumerate() {
            let next = fins.get((i + 1) % n).copied().ok_or_else(defect)?;
            let a = (fin.face, after(fin.sense));
            let b = (next.face, 1 - after(next.sense));
            let kind = |(f, k): FaceSide| solid.get(&f).and_then(|s| s.get(k).copied());
            if kind(a).is_none() || kind(a) != kind(b) {
                return Err(defect());
            }
            sides.join(a, b);
        }
    }
    // Each set of sides, by its root, with its kind.
    let mut sets: BTreeMap<FaceSide, (bool, Vec<FaceSide>)> = BTreeMap::new();
    for (&f, kinds) in solid {
        for (k, &s) in kinds.iter().enumerate() {
            let r = sides.root((f, k));
            sets.entry(r).or_insert((s, Vec::new())).1.push((f, k));
        }
    }
    // A shell per set: the shell its root side has now where no set took it first and it
    // is of the set's kind, else a new one; a solid shell in a region of its own.
    let mut claimed: BTreeSet<ShellId> = BTreeSet::new();
    let mut regions: BTreeSet<RegionId> = BTreeSet::new();
    let mut all: Vec<ShellId> = Vec::with_capacity(sets.len());
    for (&(f, k), (is_solid, members)) in &sets {
        let now = m
            .draft
            .face(f)
            .and_then(|v| v.record().sides.get(k).copied())
            .ok_or_else(defect)?;
        let region = m.draft.shell(now).map(|s| s.record().region);
        let reuse = !claimed.contains(&now)
            && region.is_some_and(|r| {
                m.draft.region(r).is_some_and(|g| g.is_solid() == *is_solid)
                    && (!*is_solid || !regions.contains(&r))
            });
        let shell = if reuse {
            if let Some(r) = region.filter(|_| *is_solid) {
                regions.insert(r);
            }
            now
        } else {
            let r = if *is_solid {
                let r = m.draft.add_region(true).map_err(|_| defect())?;
                regions.insert(r);
                r
            } else {
                RegionId::OUTSIDE
            };
            m.draft
                .add_shell(ShellRecord::new(r))
                .map_err(|_| defect())?
        };
        claimed.insert(shell);
        all.push(shell);
        for &(g, j) in members {
            let face = m.draft.face_mut(g).ok_or_else(defect)?;
            if let Some(s) = face.sides.get_mut(j) {
                *s = shell;
            }
        }
    }
    // A void shell starts in the outside; a reused one may be a cavity's.
    for &s in &all {
        let record = m.draft.shell(s).ok_or_else(defect)?.record();
        let void = m.draft.region(record.region).is_some_and(|r| !r.is_solid());
        if void && record.region != RegionId::OUTSIDE {
            m.draft.shell_mut(s).ok_or_else(defect)?.region = RegionId::OUTSIDE;
        }
    }
    unused(m, &claimed);
    if all.len() > 1 {
        // Two sets on the two sides of one list of faces (no lamina among them) bound
        // one volume from either side: the second's sign is the first's turned over.
        let mut by_faces: BTreeMap<Vec<FaceId>, ShellId> = BTreeMap::new();
        let mut mirrored: Vec<(ShellId, ShellId)> = Vec::new();
        for ((_, members), &shell) in sets.values().zip(&all) {
            let mut faces: Vec<FaceId> = members.iter().map(|&(f, _)| f).collect();
            faces.sort_unstable();
            if faces.windows(2).any(|w| matches!(w, [a, b] if a == b)) {
                continue;
            }
            match by_faces.entry(faces) {
                Entry::Vacant(v) => {
                    v.insert(shell);
                }
                Entry::Occupied(o) => mirrored.push((*o.get(), shell)),
            }
        }
        let known = signs(&sides, &sets, &all);
        let under = (doc, m.proofs);
        pinch::nest(&mut m.draft, &all, &mirrored, &known, under, budget, stop)?;
        unused(m, &claimed);
    }
    Ok(())
}

/// The signs of `shells`, the shells of `sets` in their order, that the sets settle with nothing
/// measured. The outside always has a boundary, so the one void set there is bounds it: its
/// sign is negative, the material lying beyond it. A material set with a face the outside lies
/// behind is positive: were it a cavity's, all behind it would lie within it, the outside too.
/// With more void sets than one, which of them bounds the outside is not known here, and none
/// is settled.
fn signs(
    sides: &Sets<FaceSide>,
    sets: &BTreeMap<FaceSide, (bool, Vec<FaceSide>)>,
    shells: &[ShellId],
) -> BTreeMap<ShellId, Sign> {
    let mut voids = sets.iter().filter(|(_, (solid, _))| !solid);
    let (Some((&outside, _)), None) = (voids.next(), voids.next()) else {
        return BTreeMap::new();
    };
    sets.iter()
        .zip(shells)
        .filter_map(|((&root, (_, members)), &shell)| {
            if root == outside {
                Some((shell, Sign::Negative))
            } else {
                let before_it = |&(f, k): &FaceSide| sides.root((f, 1 - k)) == outside;
                members
                    .iter()
                    .any(before_it)
                    .then_some((shell, Sign::Positive))
            }
        })
        .collect()
}

/// The faces of the result as [`touches`] reads them: each with its side and the operand face it
/// is a piece of.
pub(crate) struct Pieces {
    /// The live kept faces under the operand face they are named after.
    pub(crate) live: Vec<(FaceId, Side, FaceId)>,
    /// Those of them that pieces of other faces were merged into, under each of those faces.
    pub(crate) merged: Vec<(FaceId, Side, FaceId)>,
}

/// The faces of the result that hold the touch `t` inside them and need a lone point there, where
/// a face at it is kept only as a part of one it was merged into: a tip set on its foot, whose
/// walls are the foot's, under a slab its point reaches (`PF7500`; without this the slab held the
/// point or not by which operand came first). Only a touch proved one point and proved, in each of
/// its two faces, on the boundary or inside a piece; `None` for any other, and the result is what it
/// was without this reading. A piece may lie on the surface of the face it was merged into, a little
/// off its own: it holds the touch only where that surface passes the shared point itself within the
/// coincidence reach of the two.
///
/// # Errors
///
/// Those of [`foot_of`]: a foot not found for want of work is no answer.
// perf: only for a touch one of whose faces has no piece of its own at it: a foot on each piece of
// the two faces until one holds it.
fn on_merged(
    ops: Operands<'_>,
    m: &Imprint,
    t: &Touch,
    faces: &Pieces,
    merged: Option<VertexId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(FaceId, Point2)>>, BooleanError> {
    if !t.alone || faces.merged.is_empty() {
        return Ok(None);
    }
    // The point the use would share: the merged vertex as it stands, or the touch's own.
    let (shared, held) = match merged {
        Some(v) => {
            let v = m.draft.vertex(v).ok_or_else(defect)?;
            (v.point(), recorded(v.accuracy()))
        }
        None => (t.at, None),
    };
    let mut lone = Vec::new();
    for (side, of) in [Side::A, Side::B].into_iter().zip(t.faces) {
        let pieces = || {
            let all = faces.live.iter().chain(&faces.merged);
            all.filter(move |k| (k.1, k.2) == (side, of)).map(|k| k.0)
        };
        if merged.is_some_and(|v| pieces().any(|f| uses_vertex(m, f, v))) {
            continue;
        }
        let mut inside = None;
        for f in pieces() {
            stop.check()?;
            let uv = foot_of(m, f, t.at, (side, of), budget, stop)?;
            let view = m.draft.face(f).ok_or_else(defect)?;
            let off = view.surface().point(uv).distance(shared);
            if off <= ops.coincidence(held, None) && view.contains_uv(uv) == Some(UvSide::Inside) {
                inside = Some((f, uv));
                break;
            }
        }
        let Some(at) = inside else {
            return Ok(None);
        };
        // The two faces are one there: nothing touches.
        if lone.iter().any(|&(f, _)| f == at.0) {
            return Ok(None);
        }
        lone.push(at);
    }
    Ok(Some(lone))
}

/// The foot of `p` on the surface of the draft face `f`, a piece of the operand face `of`.
///
/// # Errors
///
/// The search's own: out of work, stopped, or its defect, by the operand face's name.
fn foot_of(
    m: &Imprint,
    f: FaceId,
    p: Point3,
    (side, of): (Side, FaceId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Point2, BooleanError> {
    let view = m.draft.face(f).ok_or_else(defect)?;
    let found = view
        .surface()
        .invert(p, None, view.uv_box().as_ref(), budget, stop);
    let site = NurbsSite::SurfaceFoot;
    let foot = found.map_err(|e| BooleanError::of_surface(e, side.operand(), of, site))?;
    Ok(foot.foot().at)
}

/// Writes each touch inside a face where both faces keep a piece (the result meeting
/// itself at a point, D5): a vertex there (the merged point's, where the touch has one)
/// and, in each kept piece whose inside holds the touch, a loop of one point use on a
/// collapsed edge at it, scx-brep's lone vertex in a face (01, the entity table). A face
/// whose boundary already passes through the vertex needs no loop. A face kept only as a part of
/// one it was merged into is read too, where the touch is proved on it ([`on_merged`]).
///
/// # Errors
///
/// [`BooleanUnsupported::TouchUnshared`] where a face holding the touch has it proved inside
/// none of its pieces (on a piece's boundary, so no lone point), or where the touch is not
/// proved one point ([`Touch::alone`]): the result would meet itself there unjoined. A touch
/// that no kept piece of one of its faces reaches is not in the result and is skipped, and so is
/// one not placed in a piece but on an edge the two faces share ([`meet_along`]).
pub(crate) fn touches(
    ops: Operands<'_>,
    m: &mut Imprint,
    touches: &[Touch],
    faces: &Pieces,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    for t in touches {
        let pieces = |side: Side, of: FaceId| {
            let live = faces.live.iter();
            live.filter(move |k| (k.1, k.2) == (side, of)).map(|k| k.0)
        };
        let sides = [Side::A, Side::B];
        let both = sides
            .into_iter()
            .zip(t.faces)
            .all(|(side, of)| pieces(side, of).next().is_some());
        if !both && faces.merged.is_empty() {
            continue;
        }
        stop.check()?;
        let merged = match t.point {
            Some(i) => Some(m.points.get(i).copied().ok_or_else(defect)?),
            None => None,
        };
        let mut lone: Vec<(FaceId, Point2)> = Vec::new();
        let mut unplaced = false;
        let mut absent = !both;
        for (side, of) in sides.into_iter().zip(t.faces).filter(|_| both) {
            let on_boundary =
                merged.is_some_and(|v| pieces(side, of).any(|f| uses_vertex(m, f, v)));
            if on_boundary {
                continue;
            }
            let (mut inside, mut near) = (None, false);
            for f in pieces(side, of) {
                let uv = foot_of(m, f, t.at, (side, of), budget, stop)?;
                let view = m.draft.face(f).ok_or_else(defect)?;
                match view.contains_uv(uv) {
                    Some(UvSide::Inside) => {
                        inside = Some((f, uv));
                        break;
                    }
                    Some(UvSide::Outside) => {}
                    Some(UvSide::Near) | None => near = true,
                }
            }
            match (inside, near) {
                (Some(at), _) => lone.push(at),
                (None, true) => unplaced = true,
                // No kept piece of this face reaches the touch: the result is the other
                // face alone there, smooth, and holds no touch.
                (None, false) => absent = true,
            }
        }
        if absent {
            let Some(at) = on_merged(ops, m, t, faces, merged, budget, stop)? else {
                continue;
            };
            (lone, unplaced) = (at, false);
        }
        if unplaced {
            let [a, b] = [0, 1].map(|i| {
                let side = if i == 0 { Side::A } else { Side::B };
                t.faces
                    .get(i)
                    .map(|&of| pieces(side, of).collect::<Vec<_>>())
            });
            if let (Some(a), Some(b)) = (a, b)
                && meet_along(m, [&a, &b], t.at, ops.coincidence(None, None), budget, stop)?
            {
                continue;
            }
        }
        // Both faces' boundaries pass through the one vertex: shared already.
        if lone.is_empty() && !unplaced {
            continue;
        }
        if unplaced || !t.alone {
            return Err(BooleanError::Unsupported(
                BooleanUnsupported::TouchUnshared { on: t.on, at: t.at },
            ));
        }
        let v = if let Some(v) = merged {
            v
        } else {
            let v = m
                .draft
                .add_vertex(VertexRecord::new(t.at))
                .map_err(draft_defect)?;
            m.draft
                .derive(v, Origin::Face(t.faces[0]))
                .map_err(draft_defect)?;
            m.draft
                .derive(
                    v,
                    Origin::Operand(Side::B.operand(), Entity::Face(t.faces[1])),
                )
                .map_err(draft_defect)?;
            v
        };
        for (f, uv) in lone {
            let e = m
                .draft
                .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
                .map_err(draft_defect)?;
            m.draft.derive(e, Origin::Face(f)).map_err(draft_defect)?;
            let point = EdgeUse::new(e, Sense::Forward, UseGeom::Point(uv));
            m.draft
                .edit_face(f, |r| r.loops.push(LoopRecord::new(vec![point])))
                .ok_or_else(defect)?;
        }
    }
    Ok(())
}

/// Whether the edges that a piece of each list uses make one passage within `reach` of `p`: the
/// two faces meet along it there, so a touch at `p` is already in the result (PF7804: a block's
/// side cutting a cap thinner than the resolution off a ball at the block's own edge; the closed
/// form reads the pair as a touch, and the edge, which bounds both the side and the ball, runs
/// through it). A cylinder's wall a hair past a cone's end touches it on their own traced section,
/// so a net curve is read as any other.
///
/// Every shared edge there is counted, by its branches ([`branches_within`]): one where it ends at
/// `p`, two for each time it runs through. More than two are passages that cross at the
/// touch, as in the figure eight of a ball and a cylinder touching it from inside. The faces are
/// pinched there and no edge joins them across it, so the touch stays refused. So does one where
/// an edge is not told to pass or to stand clear: it may be a passage more.
///
/// A unit is charged, and `stop` read, for every use gathered.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`] from a walk left unfinished.
// perf: one walk per shared edge, only for a touch no piece's inside or outside holds for sure.
fn meet_along(
    m: &Imprint,
    [a, b]: [&[FaceId]; 2],
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let mut edges = |fs: &[FaceId]| -> Result<BTreeSet<EdgeId>, BooleanError> {
        let mut found = BTreeSet::new();
        for f in fs.iter().filter_map(|&f| m.draft.face(f)) {
            for u in f.uses() {
                budget.charge(1)?;
                stop.check().map_err(|_| BooleanError::Cancelled)?;
                found.insert(u.record().edge);
            }
        }
        Ok(found)
    };
    let (a, b) = (edges(a)?, edges(b)?);
    let mut branches = 0;
    for &e in a.intersection(&b) {
        let view = m.draft.edge(e);
        let (curve, interval) = match view.as_ref().and_then(|e| e.shape()) {
            Some(EdgeShape::Curve { curve, interval }) => (curve, *interval),
            Some(EdgeShape::Collapsed) => continue,
            None => return Ok(false),
        };
        match branches_within(curve, interval, p, reach, budget, stop)? {
            Some(more) => branches += more,
            None => return Ok(false),
        }
    }
    Ok((1..=2).contains(&branches))
}

/// Whether a loop of draft face `f` passes through vertex `v`.
fn uses_vertex(m: &Imprint, f: FaceId, v: VertexId) -> bool {
    m.draft.face(f).is_some_and(|face| {
        face.record()
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .any(|u| m.draft.edge(u.edge).is_some_and(|e| e.ends().contains(&v)))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The signs of the sets `walls` make of `faces` faces: each pair of sides joined, each side
    /// of the kind `solid` says; shells numbered as the sets come.
    fn signs_of(solid: &[[bool; 2]], joined: &[(FaceSide, FaceSide)]) -> Vec<Option<Sign>> {
        let mut sides = Sets::default();
        for &(a, b) in joined {
            sides.join(a, b);
        }
        let mut sets: BTreeMap<FaceSide, (bool, Vec<FaceSide>)> = BTreeMap::new();
        for (f, kinds) in solid.iter().enumerate() {
            for (k, &kind) in kinds.iter().enumerate() {
                let side = (face(f), k);
                let set = sets.entry(sides.root(side)).or_insert((kind, Vec::new()));
                set.1.push(side);
            }
        }
        let shells: Vec<ShellId> = (0..sets.len())
            .map(|i| ShellId::from_raw(i as u32))
            .collect();
        let known = signs(&sides, &sets, &shells);
        shells.iter().map(|s| known.get(s).copied()).collect()
    }

    fn face(i: usize) -> FaceId {
        FaceId::from_raw(i as u32)
    }

    #[test]
    fn both_halves_of_a_body_split_by_a_wall_are_told_with_nothing_measured() {
        // faces 0 and 1 bound the body, material behind each; face 2 is the wall between
        let joined = [
            ((face(0), 0), (face(1), 0)),
            ((face(0), 1), (face(2), 0)),
            ((face(1), 1), (face(2), 1)),
        ];
        let got = signs_of(&[[false, true], [false, true], [true, true]], &joined);
        let want = [Sign::Negative, Sign::Positive, Sign::Positive];
        assert_eq!(got, want.map(Some));
    }

    #[test]
    fn a_wall_closed_inside_the_body_is_left_to_be_measured() {
        // face 0 is the body, face 1 a closed wall in it: its two sides bound the core and the
        // hollow round it, and nothing of the outside lies behind either
        let got = signs_of(&[[false, true], [true, true]], &[]);
        assert_eq!(
            got,
            [Some(Sign::Negative), Some(Sign::Positive), None, None]
        );
    }

    #[test]
    fn a_body_with_a_cavity_settles_no_sign() {
        let got = signs_of(&[[false, true], [true, false]], &[]);
        assert_eq!(got, [None; 4]);
    }
}
