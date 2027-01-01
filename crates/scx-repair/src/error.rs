// Written for solidcorex. Apache-2.0.
//! [`RepairError`]: why a repair did not finish, in 01 §5.1's shape; [`HealCause`]: why
//! one heal item cannot be done; [`SewCause`]: why a pair of open edges is not sewn;
//! [`RebuildCause`]: why a proved face is not rebuilt; [`PatchCause`]: why a hole is not
//! patched.
//!
//! A cause's kind is computed from its variant, never stored. Distances are millimetres; a
//! [`Bracket`] holds the true value.

use core::fmt;

use scx_brep::{EdgeId, Entity, FaceId, FinishCause, GeometryCause, PcurveWriteError, VertexId};
use scx_check::Finding;
use scx_make::PatchError;
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::error::ErrorKind;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Point3;
use scx_surface::{Bracket, GapError, SurfaceError};

/// Why a repair did not finish.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum RepairError {
    /// One failure: the lowest-index failing item's, or one about the whole call.
    Cause(RepairCause),
    /// Every failing item with its cause, in item order ([`OnItemFailure::Collect`] only);
    /// never empty.
    ///
    /// [`OnItemFailure::Collect`]: crate::OnItemFailure::Collect
    Items(Vec<scx_brep::op::Skipped<RepairCause>>),
    /// The budget ran out at `item`, after `work` units spent on the items below it.
    Exhausted {
        /// The item the budget ran out in.
        item: usize,
        /// The work spent before it.
        work: u64,
    },
    /// The stop flag was set.
    Cancelled,
    /// The method failed on a body it accepted: a bug.
    Defect(RepairDefect),
    /// A step of [`repair`](crate::repair) failed, with `error` as the entry would have given
    /// it. `Exhausted`'s `work` counts the whole list: the steps before it and this one.
    Step {
        /// The step's place in the list.
        step: usize,
        /// What it failed with; never a `Step`.
        error: Box<RepairError>,
    },
}

/// One failure of a repair.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum RepairCause {
    /// The body was finished under another resolution than the operation's document.
    OtherDocument,
    /// A heal item cannot be done.
    Heal(HealCause),
    /// A sew's or a hold's gap is not finite, not above zero, or not below `limit` (the ratio limit:
    /// an accuracy that large is a finding of the check's). The resolution belongs to the
    /// document, so an operation never coarsens it; for a finite gap at or past the limit,
    /// `zone` is a resolution under which it is below the limit: the caller moves the body
    /// there ([`scx_stitch::rebase`]) and runs again in a document of that resolution (the
    /// pin raises the body's tolerance itself, `cover_widest_tolerance`, #24219).
    Gap {
        /// The gap given.
        gap: Length,
        /// The ratio limit.
        limit: Length,
        /// A resolution whose ratio limit is past `gap` ([`RepairCause::gap`]); `None` for a
        /// gap not finite, not above zero or below the limit.
        zone: Option<Resolution>,
    },
    /// A sew item: a pair of open edges not sewn.
    Sew(SewCause),
    /// The stitch under a sew or a patch refused the body or cannot sew it yet (its cause
    /// says which).
    Stitch(scx_stitch::StitchError),
    /// A proved face cannot be put on its analytic surface.
    Rebuild(RebuildCause),
    /// No step changed anything and none left an item: the steps list decides what an empty
    /// repair is, and it is this refusal, not a body returned as it was.
    NothingToRepair,
    /// A patch item: a hole not patched.
    Patch(PatchCause),
    /// A centre item: a wide vertex not moved (PT30).
    Centre(CentreCause),
    /// A hold item: an edge off its face or a use off its edge whose gap is not held.
    Hold(HoldCause),
    /// A cusp item: an edge whose curve fails the radius test, not mended (PF2083).
    Cusps(CuspCause),
    /// A loops item: a face whose loops are not put right (solidcore #34376).
    Loops(LoopCause),
}

/// Why a hole is not patched. Edges are the input body's, in the hole's loop order.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PatchCause {
    /// The open edges at `vertex` do not run on as one loop: more than one leaves it, or
    /// none does (or the faces round them use them in the same sense). Which loop is meant
    /// is not guessed; `edges` are every open edge joined to it, in id order.
    NotALoop {
        /// The open edges joined to the vertex, in id order.
        edges: Vec<EdgeId>,
        /// The vertex.
        vertex: VertexId,
    },
    /// The loop is not certified on one plane and the patch constructor refused its edges or
    /// cannot make the patch (its cause says which: too few sides, an ellipse).
    Patch {
        /// The hole's edges.
        edges: Vec<EdgeId>,
        /// The constructor's cause.
        cause: PatchError,
    },
    /// Flat loops lie one in another's plane, and which of them is a hole of which is not
    /// settled there: two come nearer each other than twice the resolution (they cross, touch
    /// or overlap as the plane shows them), no point tried places one, or they nest one way in
    /// one loop's plane and another way in another's. None of them is filled.
    Nesting {
        /// The loops' edges, loop by loop.
        edges: Vec<EdgeId>,
    },
    /// The patch's pcurves of the hole's edges could not be written.
    Pcurve {
        /// The hole's edges.
        edges: Vec<EdgeId>,
        /// The writer's cause.
        cause: PcurveWriteError,
    },
    /// No edge was selected for [`crate::patch_loop`].
    NoEdges,
    /// A selected edge is not the body's, or is not open (it has two fins): only a hole's
    /// edges are patched.
    NotOpen {
        /// The edge.
        edge: EdgeId,
    },
    /// The selected edges are more than one loop.
    NotOneLoop {
        /// The selected edges, in id order.
        edges: Vec<EdgeId>,
    },
    /// A tangent patch (G1 or G2) needs each side's neighbour as a plane or a cylinder,
    /// whose tangent planes the patch is made to; `face` across `edge` is neither.
    Neighbour {
        /// The hole's edges.
        edges: Vec<EdgeId>,
        /// The face across the side.
        face: FaceId,
    },
    /// A cap's support ([`crate::patch_on_face`]) is not a face of the support body, or has
    /// no outer loop whose run the rim can follow (a whole sphere's face).
    SupportFace {
        /// The face asked for.
        face: FaceId,
    },
    /// A cap's rim is not on its support within the allowance: the first rim edge's middle
    /// is past it from the support face's outer loop, or runs square to the loop there, so
    /// the cap's side is not decided (the pin's "the cap rim does not follow the support
    /// boundary"); or a rim edge's certified gap from the support surface is past it.
    OffSupport {
        /// The hole's edges.
        edges: Vec<EdgeId>,
        /// The edge found off.
        edge: EdgeId,
        /// Its distance from the support (millimetres): the boundary's for the first edge's
        /// middle, the surface's certified upper bound otherwise.
        gap: f64,
        /// The allowance asked.
        within: Length,
    },
    /// A fill (any but a plane or a support) leaves a hole edge farther from its
    /// surface than the fill's own tolerance (the pin's `face_tolerance`), by the pcurve
    /// writer's certified bound.
    OffFill {
        /// The hole's edges.
        edges: Vec<EdgeId>,
        /// The edge found off.
        edge: EdgeId,
        /// Its certified distance from the fill (millimetres).
        gap: f64,
        /// The fill's tolerance (millimetres).
        within: f64,
    },
    /// The patch's two directions run parallel at a corner, so it has no normal there (the pin's
    /// `refuse_flat_corners`, #27709): two edges of the loop meet tangent there and the loop
    /// turns back (a cusp).
    FlatCorner {
        /// The hole's edges.
        edges: Vec<EdgeId>,
        /// The corner.
        at: Point3,
    },
    /// A cap's allowance is not a finite length above zero.
    Within {
        /// The allowance asked.
        within: Length,
    },
    /// A crown outside [`scx_make::MIN_CROWN`] ..= [`scx_make::MAX_CROWN`], or not a number
    /// (the pin's "a patch's crown must be between -0.9 and 3").
    Crown {
        /// The crown asked.
        crown: f64,
    },
    /// A crown asked of a patch through points with no G1 or higher side (the pin's "not
    /// supported yet: a crown on a patch through points with no g1 or higher edge").
    CrownAtG0 {
        /// The crown asked.
        crown: f64,
        /// The points the patch was to pass through.
        points: usize,
    },
    /// The patch over the outline of a flat sheet would run through `face`, which the body keeps, or
    /// touch what it covers anew: another sheet or a solid stands in a hole of the sheet, on the rim of
    /// one, or through the sheet, or has a vertex in common with it off its outline.
    Obstructed {
        /// The outline's edges.
        edges: Vec<EdgeId>,
        /// The face in the way.
        face: FaceId,
        /// A place where the two meet; `None` where it is not decided whether they do.
        at: Option<Point3>,
    },
    /// The patched body encloses no volume: the closing stitch's enclosure is proved within
    /// ±zone × its area / 6 (a patch that is the face across its hole, the two closing on
    /// nothing). No solid at least the zone thick is made (the
    /// `ThinnerThanResolution` family, PF2313).
    EnclosesNoVolume {
        /// The hole's edges.
        edges: Vec<EdgeId>,
    },
}

impl PatchCause {
    /// The kind: unsupported but for the constructor's or the writer's cause.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Patch { cause, .. } => cause.kind(),
            Self::Pcurve { cause, .. } => cause.kind(),
            Self::NotALoop { .. }
            | Self::Nesting { .. }
            | Self::Neighbour { .. }
            | Self::CrownAtG0 { .. }
            | Self::Obstructed { at: None, .. } => ErrorKind::Unsupported,
            // picks that make more than one loop ask one patch of several holes: the caller
            // picks one loop (row `PF3739`)
            Self::NotOneLoop { .. }
            | Self::NoEdges
            | Self::NotOpen { .. }
            | Self::SupportFace { .. }
            | Self::OffSupport { .. }
            | Self::OffFill { .. }
            | Self::FlatCorner { .. }
            | Self::Within { .. }
            | Self::Crown { .. }
            | Self::Obstructed { .. }
            | Self::EnclosesNoVolume { .. } => ErrorKind::Refused,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotALoop { .. } => "not_a_loop",
            Self::Nesting { .. } => "nesting",
            Self::Patch { .. } => "patch",
            Self::Pcurve { .. } => "pcurve",
            Self::NoEdges => "no_edges",
            Self::NotOpen { .. } => "not_open",
            Self::NotOneLoop { .. } => "not_one_loop",
            Self::Neighbour { .. } => "neighbour",
            Self::SupportFace { .. } => "support_face",
            Self::OffSupport { .. } => "off_support",
            Self::OffFill { .. } => "off_fill",
            Self::FlatCorner { .. } => "flat_corner",
            Self::Within { .. } => "within",
            Self::Crown { .. } => "crown",
            Self::CrownAtG0 { .. } => "crown_at_g0",
            Self::Obstructed { .. } => "obstructed",
            Self::EnclosesNoVolume { .. } => "encloses_no_volume",
        }
    }

    /// The edges it names.
    #[must_use]
    pub fn edges(&self) -> &[EdgeId] {
        match self {
            Self::NotALoop { edges, .. }
            | Self::Patch { edges, .. }
            | Self::Pcurve { edges, .. }
            | Self::NotOneLoop { edges }
            | Self::Nesting { edges }
            | Self::Neighbour { edges, .. }
            | Self::OffSupport { edges, .. }
            | Self::OffFill { edges, .. }
            | Self::FlatCorner { edges, .. }
            | Self::Obstructed { edges, .. }
            | Self::EnclosesNoVolume { edges } => edges,
            Self::NotOpen { edge } => core::slice::from_ref(edge),
            Self::NoEdges
            | Self::SupportFace { .. }
            | Self::Within { .. }
            | Self::Crown { .. }
            | Self::CrownAtG0 { .. } => &[],
        }
    }
}

/// Why a pair of open edges is not sewn. Edges are the input body's.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SewCause {
    /// Two open edges, each the other's nearest, whose certified symmetric gap is past the
    /// sew's: sewing them needs the larger gap [`SewCause::resize`] gives (a `Resize`
    /// remedy, 01 §5.1).
    TooFar {
        /// The pair, lower id first.
        edges: [EdgeId; 2],
        /// Their symmetric gap.
        gap: Bracket,
        /// The sew's gap.
        allowed: Length,
    },
    /// An open edge with more than one partner within the gap: which one is not guessed.
    Ambiguous {
        /// The edge.
        edge: EdgeId,
        /// Its partners, in id order.
        partners: Vec<EdgeId>,
    },
    /// A pair whose gap the budget share left straddling the sew's.
    Undecided {
        /// The edge.
        edge: EdgeId,
        /// What it was measured against.
        with: Entity,
        /// The bracket reached.
        gap: Bracket,
        /// The sew's gap.
        allowed: Length,
    },
    /// Closed bodies that stand flush against each other were told apart, and their stitch was
    /// refused, two that run through each other for instance: the lines between them stay open,
    /// each an [`SewCause::Ambiguous`] of its own.
    Flush {
        /// The first by id of all the edges the sew leaves open. It is no place of the refusal: it
        /// can be an edge of bodies that have nothing to do with it. `why` names the place refused.
        edge: EdgeId,
        /// What the stitch of the bodies was refused for, in the input body's ids.
        why: Box<scx_stitch::StitchError>,
    },
}

impl SewCause {
    /// The kind: refused for a pair proved too far, unsupported for what the sew cannot
    /// decide.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::TooFar { .. } => ErrorKind::Refused,
            Self::Ambiguous { .. } | Self::Undecided { .. } => ErrorKind::Unsupported,
            Self::Flush { why, .. } => why.kind(),
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::TooFar { .. } => "too_far",
            Self::Ambiguous { .. } => "ambiguous",
            Self::Undecided { .. } => "undecided",
            Self::Flush { .. } => "flush",
        }
    }

    /// The `Resize` remedy of a [`SewCause::TooFar`]: the gap that sews the pair (its
    /// bracket's upper bound), when that is above the sew's.
    #[must_use]
    pub fn resize(&self) -> Option<Length> {
        match self {
            Self::TooFar { gap, allowed, .. } if gap.upper() > allowed.mm() => {
                Some(Length::from_mm(gap.upper()))
            }
            _ => None,
        }
    }

    /// The lowest input edge it names: the items' order.
    pub(crate) fn lowest(&self) -> EdgeId {
        match self {
            Self::TooFar { edges, .. } => edges[0],
            Self::Ambiguous { edge, partners } => partners.iter().copied().fold(*edge, EdgeId::min),
            Self::Undecided { edge, with, .. } => match with {
                Entity::Edge(w) => (*edge).min(*w),
                _ => *edge,
            },
            Self::Flush { edge, .. } => *edge,
        }
    }
}

/// Why an edge whose curve fails the radius test is not mended ([`heal_cusps`]): the cause
/// of the last edit asked of it (the pin's `CuspRefusal`). The edge is left as it was.
///
/// [`heal_cusps`]: crate::heal_cusps
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CuspCause {
    /// No edit applies, or the gaps of the edited edges are not certified within what the
    /// edge had (the pin's `NotCertifiedWithinTolerance`).
    NotCertified {
        /// The edge.
        edge: EdgeId,
    },
    /// The edited curve still fails, or does not prove, a test of the curve check (the
    /// pin's `StillFailsCheck`).
    StillFails {
        /// The edge.
        edge: EdgeId,
    },
    /// A trim of the edited edges fails a shape test it passed (or, after a split, any).
    TrimFails {
        /// The edge.
        edge: EdgeId,
    },
    /// The body with the edit does not pass its finish.
    Finish {
        /// The edge.
        edge: EdgeId,
        /// The finish's cause.
        cause: Box<FinishCause>,
    },
}

/// Why a face's loops are not put right by [`heal_loops`](crate::heal_loops).
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum LoopCause {
    /// Taking the slits out would leave the face's loops undecided: a cut between two loops
    /// whose turns do not say which bounds the face.
    SlitKept {
        /// The face.
        face: FaceId,
        /// The slits.
        edges: Vec<EdgeId>,
    },
}

impl LoopCause {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::SlitKept { .. } => "loop_slit_kept",
        }
    }
}

impl fmt::Display for LoopCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::SlitKept { face, edges } => {
                write!(f, "{face}: its {} slits cannot be taken out", edges.len())
            }
        }
    }
}

impl CuspCause {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotCertified { .. } => "cusp_not_certified",
            Self::StillFails { .. } => "cusp_still_fails",
            Self::TrimFails { .. } => "cusp_trim_fails",
            Self::Finish { .. } => "cusp_finish",
        }
    }
}

impl fmt::Display for CuspCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotCertified { edge } => {
                write!(f, "{edge}: no edit of its cusp is certified on the gaps")
            }
            Self::StillFails { edge } => {
                write!(f, "{edge}: the edited curve does not pass the curve check")
            }
            Self::TrimFails { edge } => {
                write!(f, "{edge}: a trim of the edited edge fails a shape test")
            }
            Self::Finish { edge, cause } => {
                write!(
                    f,
                    "{edge}: the body with its cusp edited does not check: {cause}"
                )
            }
        }
    }
}

/// Why a wide vertex is not centred on its edges' ends ([`centre_wide_vertices`]). The
/// vertex is left as it was.
///
/// [`centre_wide_vertices`]: crate::centre_wide_vertices
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CentreCause {
    /// The accuracy the move needs (twice the largest gap left, or the ends' spread, or an
    /// edge's accuracy at the vertex) is at or past the ratio limit: the move would leave the
    /// vertex as wide as it was.
    Limit {
        /// The vertex.
        vertex: VertexId,
        /// The accuracy the move needs.
        need: Length,
        /// The ratio limit.
        limit: Length,
    },
    /// An end of an edge at the vertex, or its lift on a face, is not certified within the
    /// moved vertex's reach and the edge's.
    EndOff {
        /// The vertex.
        vertex: VertexId,
        /// The edge.
        edge: EdgeId,
        /// The gap at the end.
        gap: Bracket,
        /// The two reaches, added.
        allowed: Length,
    },
    /// An end, its lift or the gap cannot be enclosed (a value overflows).
    NotFinite {
        /// The vertex.
        vertex: VertexId,
    },
    /// The body with the vertex moved does not pass its check.
    Finish {
        /// The vertex.
        vertex: VertexId,
        /// The check's cause.
        cause: Box<FinishCause>,
    },
}

impl CentreCause {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Limit { .. } => "centre_limit",
            Self::EndOff { .. } => "centre_end_off",
            Self::NotFinite { .. } => "centre_not_finite",
            Self::Finish { .. } => "centre_finish",
        }
    }
}

impl fmt::Display for CentreCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Limit {
                vertex,
                need,
                limit,
            } => write!(
                f,
                "{vertex}: centring needs {:e} mm, at or past the ratio limit {:e} mm",
                need.mm(),
                limit.mm()
            ),
            Self::EndOff {
                vertex,
                edge,
                gap,
                allowed,
            } => {
                write!(f, "{vertex}: {edge}'s end is off the centred vertex: ")?;
                bracket(f, gap, *allowed)
            }
            Self::NotFinite { vertex } => write!(f, "{vertex}: an end cannot be enclosed"),
            Self::Finish { vertex, cause } => {
                write!(f, "{vertex}: the centred body does not check: {cause}")
            }
        }
    }
}

/// Why [`hold_gaps`](crate::hold_gaps) does not hold an edge's gaps (the pin's
/// `heal::bad_gaps::GapRefusal`); the edge and its uses are left as they were.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum HoldCause {
    /// A gap is certified past `max_gap` (the pin's `ExceedsMaxGap`).
    TooFar {
        /// The edge.
        edge: EdgeId,
        /// The gap.
        gap: Bracket,
        /// The caller's limit.
        max_gap: Length,
    },
    /// A gap is not certified within `max_gap`: its bracket straddles it, or the search
    /// ended short (the pin's `NotCertifiedWithinMaxGap`).
    Undecided {
        /// The edge.
        edge: EdgeId,
        /// The bracket reached, where there is one.
        gap: Option<Bracket>,
        /// The caller's limit.
        max_gap: Length,
    },
    /// A gap has no bracket: a range or a value not finite, or a procedural surface with no
    /// exact net (the pin's `UncertifiedSurface`).
    Unmeasured {
        /// The edge.
        edge: EdgeId,
        /// The gap's cause (boxed: the cause stays small).
        cause: Box<GapError>,
    },
    /// The edge's reach would be at or past the ratio limit (the pin's `ExceedsRatioLimit`
    /// and `ExceedsMaxZone`).
    Limit {
        /// The edge.
        edge: EdgeId,
        /// The reach needed.
        need: Length,
        /// The ratio limit.
        limit: Length,
    },
    /// The edge is not proved longer than its new reach (the pin's `ExceedsEdgeLength`,
    /// `SmEdge::Test #7`).
    TooShort {
        /// The edge.
        edge: EdgeId,
        /// The reach needed.
        need: Length,
        /// The curve's length, where it is bracketed.
        length: Option<Bracket>,
    },
    /// The raised edge's tube is not proved clear of an entity it does not bound (the pin's
    /// `TubeReachesOtherTopology`): the check's finding, `None` where it is undecided.
    NotClear {
        /// The edge.
        edge: EdgeId,
        /// The contact found (boxed: the cause stays small).
        finding: Option<Box<Finding>>,
    },
    /// The edge, or a use off it, is collapsed to its vertex: no curve or pcurve to hold
    /// (the pin's `MissingGeometry`).
    Collapsed {
        /// The edge.
        edge: EdgeId,
    },
    /// The body with the raise does not pass finish.
    Finish {
        /// The edge.
        edge: EdgeId,
        /// Finish's cause.
        cause: Box<FinishCause>,
    },
    /// A curve end to snap onto its vertex stands past `max_gap` from it (the pin's
    /// `ExceedsMaxGap` in `try_snap_edge_ends`).
    EndTooFar {
        /// The vertex.
        vertex: VertexId,
        /// The edge whose end it is.
        edge: EdgeId,
        /// The end's distance from the vertex.
        gap: Bracket,
        /// The caller's limit.
        max_gap: Length,
    },
    /// An edge at the vertex cannot be snapped exactly: its curve is not a line or a NURBS
    /// curve clamped at its ends (the pin's `UncertifiedCurve`).
    EndKind {
        /// The vertex.
        vertex: VertexId,
        /// The edge.
        edge: EdgeId,
    },
    /// A face of a snapped edge that is not a plane does not take its pcurves written again
    /// (the pin's `UncertifiedSurface` from its trim rebuild): the writer's refusal, or
    /// `None` where a fit's gap is unproven or past the edge's reach and the zone.
    EndPcurve {
        /// The vertex.
        vertex: VertexId,
        /// The face.
        face: FaceId,
        /// The writer's cause.
        cause: Option<PcurveWriteError>,
    },
    /// No curve end at the vertex stands off it past the zone and no use at it carries a
    /// bound past the zone (a stale trim): its reach is not from its ends, and a snap does
    /// not narrow it.
    NoEndOff {
        /// The vertex.
        vertex: VertexId,
    },
    /// With its ends snapped, the vertex still needs a reach at or past twice the ratio
    /// limit (the check's `WideVertex`; the pin's vertex `ExceedsRatioLimit`).
    VertexLimit {
        /// The vertex.
        vertex: VertexId,
        /// The reach it needs.
        need: Length,
        /// Twice the ratio limit.
        limit: Length,
    },
    /// With its ends snapped, the vertex's ball is not proved clear of an entity it does
    /// not bound (the pin's `BallReachesOtherTopology`): the check's finding, `None` where it
    /// is undecided.
    VertexNotClear {
        /// The vertex.
        vertex: VertexId,
        /// The contact found (boxed: the cause stays small).
        finding: Option<Box<Finding>>,
    },
    /// The body with the vertex's ends snapped does not pass finish.
    VertexFinish {
        /// The vertex.
        vertex: VertexId,
        /// Finish's cause.
        cause: Box<FinishCause>,
    },
}

impl HoldCause {
    /// The kind: [`ErrorKind::Unsupported`] for a gap with no bracket or a collapsed edge,
    /// otherwise [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Unmeasured { .. } | Self::Collapsed { .. } | Self::EndKind { .. } => {
                ErrorKind::Unsupported
            }
            _ => ErrorKind::Refused,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::TooFar { .. } => "hold_too_far",
            Self::Undecided { .. } => "hold_undecided",
            Self::Unmeasured { .. } => "hold_unmeasured",
            Self::Limit { .. } => "hold_limit",
            Self::TooShort { .. } => "hold_too_short",
            Self::NotClear { .. } => "hold_not_clear",
            Self::Collapsed { .. } => "hold_collapsed",
            Self::Finish { .. } => "hold_finish",
            Self::EndTooFar { .. } => "hold_end_too_far",
            Self::EndKind { .. } => "hold_end_kind",
            Self::EndPcurve { .. } => "hold_end_pcurve",
            Self::NoEndOff { .. } => "hold_no_end_off",
            Self::VertexLimit { .. } => "hold_vertex_limit",
            Self::VertexNotClear { .. } => "hold_vertex_not_clear",
            Self::VertexFinish { .. } => "hold_vertex_finish",
        }
    }

    /// The item: the edge held, or the vertex whose ends are snapped.
    #[must_use]
    pub const fn entity(&self) -> Entity {
        match self {
            Self::TooFar { edge, .. }
            | Self::Undecided { edge, .. }
            | Self::Unmeasured { edge, .. }
            | Self::Limit { edge, .. }
            | Self::TooShort { edge, .. }
            | Self::NotClear { edge, .. }
            | Self::Collapsed { edge }
            | Self::Finish { edge, .. } => Entity::Edge(*edge),
            Self::EndTooFar { vertex, .. }
            | Self::EndKind { vertex, .. }
            | Self::EndPcurve { vertex, .. }
            | Self::NoEndOff { vertex }
            | Self::VertexLimit { vertex, .. }
            | Self::VertexNotClear { vertex, .. }
            | Self::VertexFinish { vertex, .. } => Entity::Vertex(*vertex),
        }
    }
}

impl fmt::Display for HoldCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooFar { edge, gap, max_gap } => {
                write!(f, "{edge}: its gap is past the gap to hold: ")?;
                bracket(f, gap, *max_gap)
            }
            Self::Undecided { edge, gap, max_gap } => match gap {
                Some(b) => {
                    write!(
                        f,
                        "{edge}: its gap is not certified within the gap to hold: "
                    )?;
                    bracket(f, b, *max_gap)
                }
                None => write!(
                    f,
                    "{edge}: its gap is not certified within {:e} mm",
                    max_gap.mm()
                ),
            },
            Self::Unmeasured { edge, cause } => {
                write!(f, "{edge}: its gap has no bracket: {cause}")
            }
            Self::Limit { edge, need, limit } => write!(
                f,
                "{edge}: holding its gap needs {:e} mm, at or past the ratio limit {:e} mm",
                need.mm(),
                limit.mm()
            ),
            Self::TooShort { edge, need, .. } => write!(
                f,
                "{edge}: not proved longer than the {:e} mm its gap needs",
                need.mm()
            ),
            Self::NotClear { edge, .. } => {
                write!(f, "{edge}: its raised tube is not proved clear of the body")
            }
            Self::Collapsed { edge } => write!(f, "{edge}: collapsed, no curve to hold"),
            Self::Finish { edge, cause } => {
                write!(
                    f,
                    "{edge}: the body with its gap held does not check: {cause}"
                )
            }
            Self::EndTooFar {
                vertex,
                edge,
                gap,
                max_gap,
            } => {
                write!(f, "{vertex}: {edge}'s end is past the gap to snap: ")?;
                bracket(f, gap, *max_gap)
            }
            Self::EndKind { vertex, edge } => write!(
                f,
                "{vertex}: {edge} is not a line or clamped NURBS curve, no exact snap"
            ),
            Self::EndPcurve {
                vertex,
                face,
                cause: Some(cause),
            } => write!(
                f,
                "{vertex}: {face}'s pcurves cannot be written again after the snap: {cause}"
            ),
            Self::EndPcurve {
                vertex,
                face,
                cause: None,
            } => write!(
                f,
                "{vertex}: {face}'s refitted pcurve is not certified within its edge's reach"
            ),
            Self::NoEndOff { vertex } => write!(
                f,
                "{vertex}: no curve end stands off it, a snap does not narrow it"
            ),
            Self::VertexLimit {
                vertex,
                need,
                limit,
            } => write!(
                f,
                "{vertex}: with its ends snapped it needs {:e} mm, at or past {:e} mm",
                need.mm(),
                limit.mm()
            ),
            Self::VertexNotClear { vertex, .. } => write!(
                f,
                "{vertex}: with its ends snapped its ball is not proved clear of the body"
            ),
            Self::VertexFinish { vertex, cause } => write!(
                f,
                "{vertex}: the body with its ends snapped does not check: {cause}"
            ),
        }
    }
}

/// Why a face the rebuild proved analytic cannot be put on that surface. The face is kept.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum RebuildCause {
    /// The face's pcurves cannot be written on the analytic surface.
    Pcurve {
        /// The face.
        face: FaceId,
        /// The writer's cause.
        cause: PcurveWriteError,
    },
    /// A use's pcurve, projected, leaves a gap past its edge's reach: it would need a
    /// larger accuracy, which the rebuild never grows.
    EdgeOff {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
        /// The certified gap.
        gap: Bracket,
        /// The edge's reach.
        allowed: Length,
    },
    /// The face, its pcurves written, does not pass the body's check on the analytic
    /// surface: for a face that goes all round, a seam whose pcurves are not one iso line
    /// of the kind (its fitted axis a little off the seam) spans more than a period.
    Finish {
        /// The face.
        face: FaceId,
        /// The check's cause.
        cause: GeometryCause,
    },
}

impl RebuildCause {
    /// The kind: the pcurve writer's own for [`Self::Pcurve`] (`Unsupported` where a fitted
    /// pcurve would do, `Refused` where the topology needs a split, seam or pole edge).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Pcurve { cause, .. } => cause.kind(),
            Self::EdgeOff { .. } | Self::Finish { .. } => ErrorKind::Refused,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Pcurve { .. } => "pcurve",
            Self::EdgeOff { .. } => "edge_off",
            Self::Finish { .. } => "finish",
        }
    }
}

impl fmt::Display for RebuildCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Pcurve { face, cause } => {
                write!(
                    f,
                    "{face}: pcurves not written on the analytic surface: {cause}"
                )
            }
            Self::EdgeOff {
                face,
                edge,
                gap,
                allowed,
            } => {
                write!(f, "{face}: {edge}'s projected pcurve is past its reach: ")?;
                bracket(f, gap, *allowed)
            }
            Self::Finish { face, cause } => {
                write!(f, "{face}: does not check on the analytic surface: {cause}")
            }
        }
    }
}

/// Why one heal item cannot be done. Each names the entity it is at; the refused causes say
/// what accuracy the item would need, which the heal never grows.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum HealCause {
    /// A vertex of the cluster is not certified within the survivor's reach of the target.
    Spread {
        /// The vertex.
        vertex: VertexId,
        /// Its distance from the target.
        distance: Bracket,
        /// The survivor's reach.
        allowed: Length,
    },
    /// An edge squeezed to the target is not certified within the survivor's reach of it.
    TooLong {
        /// The edge.
        edge: EdgeId,
        /// The bound on its distance from the target.
        bound: Bracket,
        /// The survivor's reach.
        allowed: Length,
    },
    /// A re-ended edge is not certified within its reach and its use's of the face.
    OffFace {
        /// The edge.
        edge: EdgeId,
        /// The face.
        face: FaceId,
        /// The lift's gap from the curve at the worse end.
        gap: Bracket,
        /// The smaller of the edge's and the use's reach.
        allowed: Length,
    },
    /// A re-ended edge's curve is not certified to end at its vertex.
    EndOffVertex {
        /// The edge.
        edge: EdgeId,
        /// The gap at the worse end.
        gap: Bracket,
        /// The edge's reach and the vertex's, added.
        allowed: Length,
    },
    /// The target is not certified clear of another vertex: the heal would make a new pair
    /// within coincidence.
    NotClear {
        /// The other vertex.
        vertex: VertexId,
        /// Its distance from the target.
        distance: Bracket,
        /// The larger of the two reaches.
        allowed: Length,
    },
    /// A re-ended edge is not certified longer than its reach: it would be degenerate.
    NeighbourShort {
        /// The edge.
        edge: EdgeId,
        /// Its length.
        length: Bracket,
        /// Its reach.
        allowed: Length,
    },
    /// An edge at the cluster is not a line or a NURBS curve clamped at its ends (nor
    /// squeezed whole), or is collapsed.
    NeighbourKind {
        /// The edge.
        edge: EdgeId,
    },
    /// A face at the cluster is not a plane, or a use there is a point.
    FaceKind {
        /// The face.
        face: FaceId,
    },
    /// The two edges of a sliver (a face bounded by two edges between the same two vertices)
    /// are not certified within the kept edge's reach of each other: collapsing it would move
    /// the face across the removed edge farther than the kept edge records. A gap the search
    /// cannot tell from the reach within its cap (one sitting on it) ends here too, with the
    /// bracket reached straddling the reach.
    NotCoincident {
        /// The sliver face.
        face: FaceId,
        /// The edge the collapse would keep.
        keep: EdgeId,
        /// The edge it would remove.
        gone: EdgeId,
        /// The bound on how far the two curves stray from each other.
        bound: Bracket,
        /// The kept edge's reach.
        allowed: Length,
    },
    /// A loop would be left with fewer than three uses and is not a sliver the heal
    /// collapses: two uses of one edge, a face of several loops, neither edge a line, a
    /// sliver sharing an edge or a face with another sliver or an earlier item's edit, or an
    /// edge left with more than two uses.
    Sliver {
        /// The face.
        face: FaceId,
    },
    /// Every use of a loop would be squeezed, and it is not a face's one loop whose every
    /// edge the item squeezes (a face that vanishes with the cluster).
    LoopVanishes {
        /// The face.
        face: FaceId,
    },
    /// A loop would pass through the survivor more than once.
    Pinch {
        /// The face.
        face: FaceId,
    },
    /// An edge's empty pieces, cut, would move it by more than its reach: their control
    /// points' spreads, added (RP2).
    PiecesSpread {
        /// The edge.
        edge: EdgeId,
        /// The spreads added.
        bound: Bracket,
        /// The edge's reach.
        allowed: Length,
    },
    /// An edge's empty pieces cut leave knots that do not make a curve (a later span
    /// rounded to nothing) (RP2).
    Cut {
        /// The edge.
        edge: EdgeId,
    },
    /// A rebuilt curve, or an enclosure of a distance, overflows.
    NotFinite {
        /// The entity it is at.
        at: Entity,
    },
}

/// Where a repair broke an invariant of its own.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum RepairDefect {
    /// The draft refused an edit of an entity the heal read from it.
    Draft,
    /// The healed draft did not finish, though every edit was certified.
    Finish(Box<FinishCause>),
    /// A surface query refused what the repair gave it (an extent within the domain).
    Surface(SurfaceError),
    /// The stitch under a sew or a patch failed on its own.
    Stitch(Box<scx_stitch::StitchError>),
    /// The patch constructor failed on its own.
    Patch(Box<PatchError>),
}

impl HealCause {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Spread { .. }
            | Self::TooLong { .. }
            | Self::OffFace { .. }
            | Self::EndOffVertex { .. }
            | Self::NotClear { .. }
            | Self::NeighbourShort { .. }
            | Self::NotCoincident { .. }
            | Self::PiecesSpread { .. } => ErrorKind::Refused,
            Self::NeighbourKind { .. }
            | Self::FaceKind { .. }
            | Self::Sliver { .. }
            | Self::LoopVanishes { .. }
            | Self::Pinch { .. }
            | Self::Cut { .. }
            | Self::NotFinite { .. } => ErrorKind::Unsupported,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Spread { .. } => "spread",
            Self::TooLong { .. } => "too_long",
            Self::OffFace { .. } => "off_face",
            Self::EndOffVertex { .. } => "end_off_vertex",
            Self::NotClear { .. } => "not_clear",
            Self::NeighbourShort { .. } => "neighbour_short",
            Self::NotCoincident { .. } => "not_coincident",
            Self::NeighbourKind { .. } => "neighbour_kind",
            Self::FaceKind { .. } => "face_kind",
            Self::Sliver { .. } => "sliver",
            Self::LoopVanishes { .. } => "loop_vanishes",
            Self::Pinch { .. } => "pinch",
            Self::PiecesSpread { .. } => "pieces_spread",
            Self::Cut { .. } => "cut",
            Self::NotFinite { .. } => "not_finite",
        }
    }
}

/// The room above a gap's thousandth that [`RepairCause::Gap`]'s `zone` takes: the pin's
/// `cover_widest_tolerance` (`widest * 1.01 / LARGE_SMALL_SIZE_RATIO`, "1 % room").
const ZONE_ROOM: f64 = 1.01;

impl RepairCause {
    /// [`RepairCause::Gap`] for `gap` against the ratio limit `limit`, with the resolution
    /// that takes it: the gap's [`MAX_ACCURACY_RATIO`]th with the pin's 1 % room, where the
    /// gap is finite and at or past the limit; `None` otherwise.
    #[must_use]
    pub fn gap(gap: Length, limit: Length) -> Self {
        let g = gap.mm();
        let zone = (g.is_finite() && g >= limit.mm())
            .then(|| Resolution::new(Length::from_mm(g * ZONE_ROOM / MAX_ACCURACY_RATIO)))
            .flatten();
        Self::Gap { gap, limit, zone }
    }

    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::OtherDocument | Self::Gap { .. } | Self::NothingToRepair => ErrorKind::Refused,
            Self::Heal(c) => c.kind(),
            Self::Rebuild(c) => c.kind(),
            Self::Sew(c) => c.kind(),
            Self::Stitch(e) => e.kind(),
            Self::Patch(c) => c.kind(),
            Self::Centre(c) => c.kind(),
            Self::Hold(c) => c.kind(),
            Self::Cusps(c) => c.kind(),
            Self::Loops(c) => c.kind(),
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::OtherDocument => "other_document",
            Self::Heal(c) => c.name(),
            Self::Rebuild(c) => c.name(),
            Self::Gap { .. } => "gap",
            Self::Sew(c) => c.name(),
            Self::Stitch(e) => e.name(),
            Self::Patch(c) => c.name(),
            Self::Centre(c) => c.name(),
            Self::Hold(c) => c.name(),
            Self::Cusps(c) => c.name(),
            Self::Loops(c) => c.name(),
            Self::NothingToRepair => "nothing_to_repair",
        }
    }
}

impl RepairError {
    /// The kind: of the lowest item's cause for [`RepairError::Items`].
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Cause(c) => c.kind(),
            Self::Items(items) => items.first().map_or(ErrorKind::Defect, |s| s.cause.kind()),
            Self::Exhausted { .. } => ErrorKind::Exhausted,
            Self::Cancelled => ErrorKind::Cancelled,
            Self::Defect(_) => ErrorKind::Defect,
            Self::Step { error, .. } => error.kind(),
        }
    }

    /// A stable name.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Cause(c) => c.name(),
            Self::Items(_) => "items",
            Self::Exhausted { .. } => "exhausted",
            Self::Cancelled => "cancelled",
            Self::Defect(RepairDefect::Draft) => "draft",
            Self::Defect(RepairDefect::Finish(_)) => "finish",
            Self::Defect(RepairDefect::Surface(_)) => "surface",
            Self::Defect(RepairDefect::Stitch(_)) => "stitch",
            Self::Defect(RepairDefect::Patch(_)) => "patch",
            Self::Step { error, .. } => error.name(),
        }
    }
}

fn bracket(f: &mut fmt::Formatter<'_>, b: &Bracket, allowed: Length) -> fmt::Result {
    write!(
        f,
        "[{:e}, {:e}] mm against {:e} mm",
        b.lower(),
        b.upper(),
        allowed.mm()
    )
}

impl fmt::Display for HealCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Spread {
                vertex,
                distance,
                allowed,
            } => {
                write!(
                    f,
                    "{vertex}: not within the survivor's reach of the target: "
                )?;
                bracket(f, distance, *allowed)
            }
            Self::TooLong {
                edge,
                bound,
                allowed,
            } => {
                write!(f, "{edge}: not within the survivor's reach of the target: ")?;
                bracket(f, bound, *allowed)
            }
            Self::OffFace {
                edge,
                face,
                gap,
                allowed,
            } => {
                write!(f, "{edge}: re-ended, not within reach of {face}: ")?;
                bracket(f, gap, *allowed)
            }
            Self::EndOffVertex { edge, gap, allowed } => {
                write!(f, "{edge}: re-ended, its curve off its vertex: ")?;
                bracket(f, gap, *allowed)
            }
            Self::NotClear {
                vertex,
                distance,
                allowed,
            } => {
                write!(f, "{vertex}: the target is not clear of it: ")?;
                bracket(f, distance, *allowed)
            }
            Self::NeighbourShort {
                edge,
                length,
                allowed,
            } => {
                write!(f, "{edge}: re-ended, not longer than its reach: ")?;
                bracket(f, length, *allowed)
            }
            Self::NotCoincident {
                face,
                keep,
                gone,
                bound,
                allowed,
            } => {
                write!(
                    f,
                    "{face}: a sliver whose {keep} and {gone} are not coincident: "
                )?;
                bracket(f, bound, *allowed)
            }
            Self::NeighbourKind { edge } => {
                write!(
                    f,
                    "{edge}: at the cluster and not a line or clamped NURBS to re-end"
                )
            }
            Self::FaceKind { face } => write!(f, "{face}: at the cluster and not a plane"),
            Self::Sliver { face } => write!(
                f,
                "{face}: a loop would keep fewer than three uses, not as a sliver to collapse"
            ),
            Self::LoopVanishes { face } => write!(f, "{face}: a loop would be squeezed whole"),
            Self::Pinch { face } => write!(f, "{face}: a loop would pass the survivor twice"),
            Self::PiecesSpread {
                edge,
                bound,
                allowed,
            } => {
                write!(
                    f,
                    "{edge}: its empty pieces cut would move it past its reach: "
                )?;
                bracket(f, bound, *allowed)
            }
            Self::Cut { edge } => write!(f, "{edge}: its empty pieces cut leave no curve"),
            Self::NotFinite { at } => write!(f, "{at}: a rebuilt curve or an enclosure overflows"),
        }
    }
}

impl fmt::Display for RepairCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OtherDocument => {
                f.write_str("the body was finished under another document's resolution")
            }
            Self::Heal(c) => c.fmt(f),
            Self::Rebuild(c) => c.fmt(f),
            Self::Centre(c) => c.fmt(f),
            Self::Hold(c) => c.fmt(f),
            Self::Cusps(c) => c.fmt(f),
            Self::Loops(c) => c.fmt(f),
            Self::Gap { gap, limit, zone } => {
                write!(
                    f,
                    "a gap of {:e} mm is not above zero and below {:e} mm",
                    gap.mm(),
                    limit.mm()
                )?;
                match zone {
                    Some(z) => write!(f, "; a resolution of {:e} mm takes it", z.zone().mm()),
                    None => Ok(()),
                }
            }
            Self::Sew(c) => c.fmt(f),
            Self::Stitch(e) => e.fmt(f),
            Self::NothingToRepair => f.write_str("no step found anything to repair"),
            Self::Patch(c) => c.fmt(f),
        }
    }
}

impl fmt::Display for PatchCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let n = self.edges().len();
        match self {
            Self::NotALoop { vertex, .. } => write!(
                f,
                "{vertex}: its {n} open edges do not run on as one loop to patch"
            ),
            Self::Nesting { .. } => write!(
                f,
                "flat loops of {n} edges: which is a hole of which is not settled in their plane"
            ),
            Self::Patch { cause, .. } => write!(f, "a hole of {n} edges: {cause}"),
            Self::Pcurve { cause, .. } => {
                write!(f, "a hole of {n} edges: a face's pcurves of them: {cause}")
            }
            Self::NoEdges => f.write_str("pick the edges of a hole to patch"),
            Self::NotOpen { edge } => write!(f, "{edge}: not an open edge of the body"),
            Self::NotOneLoop { .. } => write!(f, "the {n} edges picked are not one loop"),
            Self::Neighbour { face, .. } => write!(
                f,
                "a hole of {n} edges: {face} is not a plane or a cylinder to be tangent to"
            ),
            Self::SupportFace { face } => write!(
                f,
                "{face}: not a face of the support with an outer loop for a cap to follow"
            ),
            Self::OffSupport {
                edge, gap, within, ..
            } => write!(
                f,
                "{edge}: {gap:e} mm off the cap's support, past the allowance {:e} mm",
                within.mm()
            ),
            Self::OffFill {
                edge, gap, within, ..
            } => write!(
                f,
                "{edge}: {gap:e} mm off the fill, past its tolerance {within:e} mm"
            ),
            Self::FlatCorner { at, .. } => write!(
                f,
                "the patch's two directions run parallel at its corner at ({:.3}, {:.3}, {:.3}): \
                 the loop turns back where two of its edges meet tangent",
                at.x, at.y, at.z
            ),
            Self::Within { within } => write!(
                f,
                "a cap's allowance {:e} mm is not a finite length above zero",
                within.mm()
            ),
            Self::Crown { crown } => write!(
                f,
                "a patch's crown must be between {} and {}, not {crown}",
                scx_make::MIN_CROWN,
                scx_make::MAX_CROWN
            ),
            Self::CrownAtG0 { crown, points } => write!(
                f,
                "not supported yet: a patch crowned {crown} through {points} points with no \
                 G1 or higher side"
            ),
            Self::Obstructed { edges, at, .. } => {
                let n = edges.len();
                write!(
                    f,
                    "a face of the body stands in the way of the patch over {n} edges"
                )?;
                match at {
                    Some(p) => write!(f, ": they meet at ({}, {}, {})", p.x, p.y, p.z),
                    None => f.write_str(", or may: whether they meet is not decided"),
                }
            }
            Self::EnclosesNoVolume { edges } => write!(
                f,
                "the patched body over {} edges encloses no volume at the zone's thickness",
                edges.len()
            ),
        }
    }
}

impl fmt::Display for SewCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooFar {
                edges: [a, b],
                gap,
                allowed,
            } => {
                write!(f, "{a} and {b}: too far apart to sew: ")?;
                bracket(f, gap, *allowed)
            }
            Self::Ambiguous { edge, partners } => {
                write!(f, "{edge}: {} partners within the gap", partners.len())
            }
            Self::Undecided {
                edge,
                with,
                gap,
                allowed,
            } => {
                write!(f, "{edge}: its gap from {with} is undecided: ")?;
                bracket(f, gap, *allowed)
            }
            Self::Flush { edge, why } => {
                write!(f, "{edge}: the bodies that stand flush there: {why}")
            }
        }
    }
}

impl fmt::Display for RepairError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Cause(c) => c.fmt(f),
            Self::Items(items) => {
                write!(f, "{} items failed", items.len())?;
                if let Some(s) = items.first() {
                    write!(f, "; item {}: {}", s.item, s.cause)?;
                }
                Ok(())
            }
            Self::Exhausted { item, work } => {
                write!(f, "the budget ran out at item {item}, after {work} units")
            }
            Self::Cancelled => f.write_str("stopped"),
            Self::Defect(RepairDefect::Draft) => f.write_str("the draft refused an edit"),
            Self::Defect(RepairDefect::Finish(cause)) => {
                write!(f, "the healed body did not finish: {cause}")
            }
            Self::Defect(RepairDefect::Surface(cause)) => {
                write!(f, "a surface query refused the repair's input: {cause}")
            }
            Self::Defect(RepairDefect::Stitch(e)) => write!(f, "the stitch failed: {e}"),
            Self::Defect(RepairDefect::Patch(e)) => write!(f, "the patch constructor failed: {e}"),
            Self::Step { step, error } => write!(f, "step {step}: {error}"),
        }
    }
}

impl std::error::Error for RepairError {}

impl scx_brep::Located for CentreCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Limit { vertex, .. } | Self::NotFinite { vertex } => vertex.loci(),
            Self::EndOff { vertex, edge, .. } => [vertex.loci(), edge.loci()].concat(),
            Self::Finish { vertex, cause } => [vertex.loci(), cause.loci()].concat(),
        }
    }
}

impl scx_brep::Located for LoopCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::SlitKept { face, edges } => {
                let mut out = face.loci();
                out.extend(edges.iter().flat_map(scx_brep::Located::loci));
                out
            }
        }
    }
}

impl scx_brep::Located for CuspCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotCertified { edge } | Self::StillFails { edge } | Self::TrimFails { edge } => {
                edge.loci()
            }
            Self::Finish { edge, cause } => [edge.loci(), cause.loci()].concat(),
        }
    }
}

impl scx_brep::Located for HealCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Spread { vertex, .. } | Self::NotClear { vertex, .. } => vertex.loci(),
            Self::TooLong { edge, .. }
            | Self::EndOffVertex { edge, .. }
            | Self::NeighbourShort { edge, .. }
            | Self::NeighbourKind { edge }
            | Self::PiecesSpread { edge, .. }
            | Self::Cut { edge } => edge.loci(),
            Self::OffFace { edge, face, .. } => [edge.loci(), face.loci()].concat(),
            Self::FaceKind { face }
            | Self::Sliver { face }
            | Self::LoopVanishes { face }
            | Self::Pinch { face } => face.loci(),
            Self::NotCoincident {
                face, keep, gone, ..
            } => [face.loci(), keep.loci(), gone.loci()].concat(),
            Self::NotFinite { at } => at.loci(),
        }
    }
}

impl scx_brep::Located for HoldCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::TooFar { edge, .. }
            | Self::Undecided { edge, .. }
            | Self::Unmeasured { edge, .. }
            | Self::Limit { edge, .. }
            | Self::TooShort { edge, .. }
            | Self::Collapsed { edge } => edge.loci(),
            Self::NotClear { edge, finding } => [edge.loci(), finding.loci()].concat(),
            Self::Finish { edge, cause } => [edge.loci(), cause.loci()].concat(),
            Self::EndTooFar { vertex, edge, .. } | Self::EndKind { vertex, edge } => {
                [vertex.loci(), edge.loci()].concat()
            }
            Self::EndPcurve {
                vertex,
                face,
                cause,
            } => [vertex.loci(), face.loci(), cause.loci()].concat(),
            Self::NoEndOff { vertex } | Self::VertexLimit { vertex, .. } => vertex.loci(),
            Self::VertexNotClear { vertex, finding } => [vertex.loci(), finding.loci()].concat(),
            Self::VertexFinish { vertex, cause } => [vertex.loci(), cause.loci()].concat(),
        }
    }
}

impl scx_brep::Located for PatchCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotALoop { edges, vertex } => [edges.loci(), vertex.loci()].concat(),
            Self::Patch { edges, cause } => [edges.loci(), cause.loci()].concat(),
            Self::Pcurve { edges, cause } => [edges.loci(), cause.loci()].concat(),
            Self::NotOpen { edge } => edge.loci(),
            Self::NotOneLoop { edges }
            | Self::Nesting { edges }
            | Self::EnclosesNoVolume { edges }
            | Self::FlatCorner { edges, .. } => edges.loci(),
            Self::Neighbour { edges, face } | Self::Obstructed { edges, face, .. } => {
                [edges.loci(), face.loci()].concat()
            }
            Self::SupportFace { face } => face.loci(),
            Self::OffSupport { edges, edge, .. } | Self::OffFill { edges, edge, .. } => {
                [edges.loci(), edge.loci()].concat()
            }
            Self::NoEdges | Self::Within { .. } | Self::Crown { .. } | Self::CrownAtG0 { .. } => {
                Vec::new()
            }
        }
    }
}

impl scx_brep::Located for RebuildCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Pcurve { face, cause } => [face.loci(), cause.loci()].concat(),
            Self::EdgeOff { face, edge, .. } => [face.loci(), edge.loci()].concat(),
            Self::Finish { face, cause } => [face.loci(), cause.loci()].concat(),
        }
    }
}

impl scx_brep::Located for RepairCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Heal(c0) => c0.loci(),
            Self::Sew(c0) => c0.loci(),
            Self::Rebuild(c0) => c0.loci(),
            Self::Patch(c0) => c0.loci(),
            Self::Centre(c0) => c0.loci(),
            Self::Hold(c0) => c0.loci(),
            Self::Cusps(c0) => c0.loci(),
            Self::Loops(c0) => c0.loci(),
            Self::OtherDocument | Self::Gap { .. } | Self::Stitch(..) | Self::NothingToRepair => {
                Vec::new()
            }
        }
    }
}

impl scx_brep::Located for RepairDefect {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Finish(c0) => c0.loci(),
            Self::Patch(c0) => c0.loci(),
            Self::Draft | Self::Surface(..) | Self::Stitch(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for RepairError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Cause(c0) => c0.loci(),
            Self::Defect(c0) => c0.loci(),
            Self::Step { error, .. } => error.loci(),
            Self::Items(..) | Self::Exhausted { .. } | Self::Cancelled => Vec::new(),
        }
    }
}

impl scx_brep::Located for SewCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::TooFar { edges, .. } => edges.loci(),
            Self::Ambiguous { edge, partners } => [edge.loci(), partners.loci()].concat(),
            Self::Undecided { edge, with, .. } => [edge.loci(), with.loci()].concat(),
            Self::Flush { edge, why } => [edge.loci(), why.loci()].concat(),
        }
    }
}
