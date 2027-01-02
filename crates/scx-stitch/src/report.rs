// Written for solidcorex. Apache-2.0.
//! What a stitch is asked for and what it says besides the body.

use scx_brep::op::{Done, Outcome};
use scx_brep::{Brep, Changes};
use scx_brep::{EdgeId, Entity, FaceId, Operand, VertexId};
use scx_num::budget::Exhausted;
use scx_num::cert::Mark;
use scx_num::units::Length;
use std::borrow::Cow;

use crate::error::StitchError;

/// What the caller wants of the stitch.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Want {
    /// The sheets joined where they meet, open edges left open and reported.
    Sheets,
    /// A closed, oriented body: refused when an edge is left open. A sheet joined to a
    /// solid's edges makes the space it closes off with the solid's faces material, and the
    /// faces that leaves inside go ([`StitchReport::inside`]). Sheets that close on their own
    /// beside a solid are a solid of their own. Refused too where two sets of sheets that close
    /// run through each other ([`SolidFault::Crossing`](crate::SolidFault::Crossing)); two that
    /// only stand against each other are two solids.
    Solid,
    /// As [`Want::Solid`] when the joins close every sheet (no edge left open, no wire or
    /// lone vertex), otherwise as [`Want::Sheets`]: a repair that cannot know beforehand
    /// whether its sew closes the body. With a solid among the sheets, each space a sheet
    /// closes off with it is made material as for [`Want::Solid`], and each set of sheets that
    /// closes on its own, whatever else is left open.
    Closed,
    /// As [`Want::Solid`], for a body that a file has as a solid and whose regions have to be made
    /// from its faces: a saved one's again (`scx-import-sc`'s heal), and one whose faces an import
    /// sews (`scx-step`'s, and `scx-cadir`'s through it; issue 3746). A hollow that touches the wall
    /// it lies in, within the contact tolerance, is refused otherwise; here it is kept as the file has it, with a
    /// [`HollowOnWall`](scx_brep::op::WarningKind::HollowOnWall) warning: a file that opened
    /// goes on opening. No operation asks for this.
    AsSaved,
    /// As [`Want::Closed`], and each set of sheets that closes on its own is made a solid also where
    /// another sheet is left open and no solid is among them: several pieces read as one body, some
    /// of which close. A set that closes within one that stays open is a solid all the same, and the open
    /// one stays a sheet round it: an open sheet bounds nothing, so the solid is no hollow of it. The
    /// other way round, a sheet that stays open within a set that closes would lie in its material, and
    /// the stitch is refused ([`StitchUnsupported::Nesting`](crate::StitchUnsupported::Nesting)). So it
    /// is for a hollow on the wall it lies in, as for [`Want::Solid`].
    EachClosed,
}

/// What a stitch does where the joints it is to make would close a one-sided ring, such as a
/// Moebius band: sheets joined round a ring with half a turn in it. Given with what is wanted,
/// [`Want::one_sided`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[non_exhaustive]
pub enum OneSided {
    /// The ring is closed and nothing says so. Where its faces cannot all face one way they are
    /// gathered again across the edges that fold by less than 165 degrees, and where that fails
    /// too the stitch is refused
    /// ([`GatheredBothSides`](crate::StitchRefusal::GatheredBothSides)).
    #[default]
    AsBefore,
    /// The joint that would close the ring stays open, and is named
    /// ([`Left::OneSided`]).
    ///
    /// The joints are taken best first: the smallest distance, then the greatest length, then
    /// the place of the middle by x, y and z, then of the ends. Each is compared in whole steps
    /// of the resolution, so the sheets' order, their ids and which way each faces do not
    /// matter, except between two pieces of equal reach whose middles lie in one place. Where
    /// distance and length are equal the place decides, and that follows the frame: the same
    /// sheets turned in space can leave another joint open. So can a value that lies close to the
    /// edge of a step.
    ///
    /// The open joint's ends stay apart too, unless other joints bring them together. An edge
    /// of three or more sheets has no say, nor has a sheet that came in one-sided: its own edges
    /// stay as they are. Where a third sheet runs along only part of the joint, the three are
    /// joined there and the rest stays open. The ring is then closed through that edge, as where
    /// the third sheet runs along the whole joint, and that is meant.
    /// That is so in one stitch. A sheet that comes in a later one and runs along the open joint is
    /// joined to neither of its two edges, and lies open beside them.
    ///
    /// So the result has two corners in one place at each end of that joint. The full check
    /// says so (`VerticesWithinCoincidence`), and a Boolean refuses the body for it. Stitched
    /// again with this, the joint is found and left again. A later ordinary stitch
    /// ([`Self::AsBefore`]) closes the joint again.
    LeaveOpen,
    /// The ring is closed, its faces keep the sides they have, and it is named
    /// ([`StitchReport::one_sided`]).
    Sew,
}

/// What a stitch is asked for in full: a [`Want`], and what to do about a one-sided ring. A
/// `Want` alone is one with [`OneSided::AsBefore`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Wanted {
    pub(crate) want: Want,
    pub(crate) one_sided: OneSided,
}

impl Want {
    /// This, with `one_sided` for a ring that the joints would close one-sided. [`Want::Solid`]
    /// and [`Want::AsSaved`] are refused for such a ring whatever is asked.
    #[must_use]
    pub const fn one_sided(self, one_sided: OneSided) -> Wanted {
        Wanted {
            want: self,
            one_sided,
        }
    }
}

impl From<Want> for Wanted {
    fn from(want: Want) -> Self {
        want.one_sided(OneSided::AsBefore)
    }
}

/// A stitch has no items to skip: it finishes whole or fails. An edge it leaves open is
/// not a skipped item but a fact about the result, so it is in [`StitchReport::left`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoItems {}

/// A finished stitch: the body with its lineage and report, and what the stitch joined.
#[derive(Debug, Clone)]
pub struct Stitched {
    /// The body, its [`Changes`](scx_brep::Changes) (sheet `i` is operand `i`; sheet 0 is
    /// the body edited, so its entities keep their ids) and its report: a
    /// [`Coincident`](scx_brep::op::WarningKind::Coincident) warning on each identified
    /// vertex and joined edge, and a [`Raise`](scx_brep::op::Raise) where an
    /// identification or a split grew a vertex's accuracy.
    pub done: Done<NoItems>,
    /// What the stitch joined.
    pub report: StitchReport,
}

impl Outcome for Stitched {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn warnings(&self) -> Cow<'_, [scx_brep::op::Warning]> {
        Cow::Borrowed(&self.done.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// What a stitch joined.
#[derive(Debug, Clone, Default, PartialEq)]
#[non_exhaustive]
pub struct StitchReport {
    /// Each vertex of the result that stands for vertices of two or more sheets, or of one
    /// sheet's own pass, in the result's id order.
    pub identified: Vec<Identified>,
    /// Each edge of one sheet cut at another sheet's vertex that lies within coincidence of
    /// its inside, in the order of the result's (cut) edge, then the vertex.
    pub split: Vec<Split>,
    /// Each edge of the result that stands for an edge of two or more sheets, in the result's id
    /// order.
    pub joined: Vec<Joined>,
    /// What the stitch left open because it could not prove the answer, in the order of
    /// the result's ids.
    pub left: Vec<Left>,
    /// Each lamina sliver taken out of its sheet before the stitch, by sheet then id: a
    /// face whose every curve edge is open and proved within coincidence of its other edges
    /// all along it (the pin's `remove_laminar_slivers`). It is in no result.
    pub removed: Vec<(Operand, FaceId)>,
    /// Each face taken out since a sheet joined to a solid's edges put it inside the material
    /// (the pin's `remove_faces`), by sheet then id: the caps under a blend, the face under a
    /// cover. It is in no result.
    pub inside: Vec<(Operand, FaceId)>,
    /// Each connected set of the result's sheet faces that is one-sided, its faces and the sets
    /// in id order. Only [`OneSided::Sew`] looks for them.
    pub one_sided: Vec<Vec<FaceId>>,
    /// For [`Want::Closed`], where the sheets were told apart as those of closed bodies that stand
    /// flush against each other: what the stitch of each by itself was refused for, two that run
    /// through each other for instance ([`SolidFault::Crossing`](crate::SolidFault::Crossing)). The
    /// body is then the sheets with the lines between them left open ([`Left::Ambiguous`]).
    pub flush: Option<Box<StitchError>>,
}

impl StitchReport {
    /// The pairs and touches left [`Undecided`](Left::Undecided) at their edge's budget
    /// share or by precision: neither proved within coincidence nor beyond it.
    #[must_use]
    pub fn undecided(&self) -> usize {
        self.left
            .iter()
            .filter(|l| matches!(l, Left::Undecided { .. }))
            .count()
    }

    /// The budget share that ran out on a pair or touch left undecided, where one did. A caller
    /// that needs the sheets joined tells such a stitch as out of budget, not as a gap: with
    /// more it may join them.
    #[must_use]
    pub fn spent(&self) -> Option<Exhausted> {
        spent(&self.left)
    }
}

/// The first budget share that ran out on one of `left`.
pub(crate) fn spent(left: &[Left]) -> Option<Exhausted> {
    left.iter().find_map(|l| match l {
        Left::Undecided { spent, .. } => *spent,
        Left::Ambiguous { .. } | Left::OneSided { .. } => None,
    })
}

/// An edge cut at another sheet's vertex.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Split {
    /// The result's edge from the edge's start to the vertex (the cut edge keeps its id
    /// for this piece; the rest are new edges, each derived from it).
    pub edge: EdgeId,
    /// The result's vertex the edge was cut at.
    pub vertex: VertexId,
    /// The sheet edge that was cut.
    pub from: (Operand, EdgeId),
    /// The certified upper bound on the vertex's distance from the edge's curve.
    pub gap: Length,
}

/// An edge of the result that stands for an edge of each of two sheets, or of three or more
/// that meet along it (row PF6623), its faces then in radial order.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Joined {
    /// The result's edge: the kept edge (or a piece of it, after a split).
    pub edge: EdgeId,
    /// The symmetric Hausdorff distance of the two curves (the widest from the kept curve,
    /// where more than two are joined): under `Proofs::Prove` its
    /// certified upper bound; under `Defer` and `Sample` for a curved pair the pin's sampled
    /// estimate (never above the bound the join was proved by), and the edge then owes
    /// `Owed::JoinedGap` (row PF3498).
    pub gap: Length,
    /// The marks of the sampled join test and gap, placed on the edge when the stitch
    /// finishes.
    pub(crate) marks: Vec<Mark>,
}

/// What a stitch left open, typed: never guessed.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Left {
    /// An edge with two or more partners that may be within coincidence of it, which are not
    /// one edge of all their faces: a pair of them is undecided or apart, two of the faces
    /// leave the edge alike (sheets lying on each other), or one is a solid's. None of them
    /// is joined to it, since a choice would be a guess. Sheets that meet along one line at
    /// different angles are joined there, however many ([`Joined`]). Within a caller's gap also
    /// an edge that pieces of two or more others could join once it or they are cut, their
    /// corners as near as each other: none is cut for it.
    Ambiguous {
        /// The result's edge.
        edge: EdgeId,
        /// Its partners, in id order.
        partners: Vec<EdgeId>,
    },
    /// A pair of edges, or a vertex and an edge, whose gap's bracket straddles the
    /// coincidence where the edge's budget share ran out or floating point could cut the
    /// search no finer. Neither joined nor split.
    Undecided {
        /// The result's edge (for a touch, the cut edge's first piece).
        edge: EdgeId,
        /// The partner: another edge or a vertex.
        with: Entity,
        /// The gap is at least this.
        lower: Length,
        /// The gap is at most this.
        upper: Length,
        /// The coincidence it was tested against.
        allowance: Length,
        /// The edge's budget share, where that running out ended the search: on more budget the
        /// pair may be decided. `None` where floating point ended it.
        spent: Option<Exhausted>,
    },
    /// Two edges proved within coincidence of each other whose joint would close a one-sided
    /// ring, left open as [`OneSided::LeaveOpen`] asks. One entry for each pair of a joint's
    /// edges.
    OneSided {
        /// The result's edge.
        edge: EdgeId,
        /// The edge it would have been joined to.
        with: EdgeId,
    },
}

impl Left {
    /// The result's edge it names first.
    #[must_use]
    pub const fn edge(&self) -> EdgeId {
        match self {
            Self::Ambiguous { edge, .. }
            | Self::Undecided { edge, .. }
            | Self::OneSided { edge, .. } => *edge,
        }
    }
}

/// A vertex of the result that stands for vertices of two or more sheets.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Identified {
    /// The result's vertex.
    pub vertex: VertexId,
    /// The sheets' vertices it stands for, by sheet then id: one per sheet, or two or more
    /// of one sheet where its own pass made them one (an entry of its own).
    pub members: Vec<(Operand, VertexId)>,
    /// The sheet vertex whose record it keeps: its point is the merged point.
    pub kept: (Operand, VertexId),
    /// The farthest member's distance from the merged point.
    pub spread: Length,
}
