// Written for solidcorex. Apache-2.0.
//! The Setback's G1 fill (row `BL14b`; research 80 §5.6, step 6c): the hole a setback
//! corner leaves ([`setback_hole`]) filled by an n-sided patch made tangent to the rounds and
//! faces it meets, with the certificate of that tangency along every side.
//!
//! **Between planes: the graph fill.** At a corner of three or more circular rounds between
//! planes, every spring a parabola, the fill is the pin's (`blend_setback/graph.rs`,
//! [`crate::planar_fill::graph`]): `2n` patches, a graph over the corner's axis, G1 to the
//! rounds, the faces and itself by construction, its heights the least bending energy that
//! the sector rows allow, certified to bend one way. Where it is not certified at the rule's
//! setbacks they grow to the least scale whose fill is (the pin's `make_setback_topology`
//! with `certified_scale`): the pass's fill is grown, [`setback_fill`] itself is not.
//!
//! A sharp edge between two of the rounds, standing out as the rounds' edges do (a turn of two
//! rounds beside an upright left sharp), is a side of that fill too, a round of radius 0 (row
//! `PF8521`): the edge ends in a point and past it is rounded off, wider and wider, into the
//! two rounds. At a turn the fill is held no deeper than the ball that would round all three edges.
//!
//! **The fill elsewhere.** The hole's `2n` curves go to scx-make's [`n_sided_tangent`] in their loop
//! order, each section with its round's cylinder (the ball's centre on its axis, the axis the
//! section plane's normal) as its neighbour and each spring with its face's plane. The spring
//! is passed as the quadratic Bezier `P, X, Q` it is (its rail ends and the rails' crossing),
//! exact: the parabola has no NURBS form in scx-make, and the Bezier's middle, where the
//! fill splits each side, is the base point. Where a section meets a spring both run along
//! the round's rail (the section's tangent lies in the face, the spring's along the rail),
//! so each patch's corner derivatives are tangent to both neighbours there.
//!
//! **A chord (row `BL14g`).** A chamfer's section is its chord, with the chamfer's plane as
//! its neighbour. At the chord's ends the chamfer and the face meet at an angle, so no
//! tangent plane is tangent to both: the patch takes the chamfer's there (its corner
//! derivatives run along the chord and the rail), and each spring beside the chord turns
//! from it to its face. The fill is G0 at those corners, as across a turn's sharp edge
//! (row `BL14f`), and [`SetbackFill::is_g1`] says no.
//!
//! **The certificate.** Each side's tangency is the bound of the angle between the patch's
//! normal and the neighbour's closed-form normal at the patch's own point, from Bernstein
//! coefficients over whole spans, halved where needed ([`OuterJoin`]); the inner sides' as
//! `MK11g`'s. [`SetbackFill::is_g1`] holds only where every side, outer and inner, is proved
//! within [`G1_ANGLE`](scx_make::G1_ANGLE): nothing sampled is passed.
//!
//! **The scale.** [`g1_scale`] is `BL14a`'s [`search_scale`] with the fill's G1 as its
//! predicate, unchanged: G1 is not proved monotone in the scale, so it says
//! [`Monotone::unproven`], and the answer is claimed least only where the grid's first scale
//! holds.
//!
//! **Gⁿ rounds at a turn or a join (row `BL14c`, PF1969).** A corner of rounds of a Gⁿ
//! section between planes where a sharp edge meets the vertex, or two rounds meet there, is
//! refused before any work ([`FillError::TangentOnly`]): the one patch that takes such a hole,
//! the n-sided patch, is made tangent only, and a Gⁿ round asks its order of contact at every
//! seam (a two-edge turn of G2 rounds r 2 on a 40 block was filled with a curvature jump of
//! 3.35/mm at a seam). The pin builds no Setback there either (`classify_setback` takes only
//! corners whose every edge is blended), and its curvature-continuous rounds at such a turn
//! are refused. A corner of three or more rounds and nothing else is the order-2 fill's
//! ([`planar_fill`], PF911), G2 by construction, or refused (PF1005).
//!
//! **Gⁿ rounds the fills do not take (PF1005).** The pin sets back a corner beside a face
//! that is not a plane only where its rounds are circular, filled G1
//! (`blend_corner::setback::classify_setback`, smlib#85); a corner of Gⁿ rounds there is no
//! Setback, and it builds none ([`FillError::BelowG2`]). At a corner of three or more rounds
//! and nothing else, it sets back only rounds of one kind, each of one radius: a circle among
//! Gⁿ rounds ([`FillError::UnlikeSections`]) or a law ([`HoleError::NotCircle`]) is refused,
//! decided from the asks and the faces before any work.

use scx_brep::op::PlainCx;
use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_make::{Neighbour, OuterJoin, PatchError, PatchSide, TangentFaces, n_sided_tangent};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Surface;
use scx_surface::blend::{
    Blend, NetError, NetFit, Section, SectionMemo, Side, Size as BallSize, StationCache, Support,
};
use scx_surface::certificate::SpanBound;

use crate::corner::curved::certify::CurvedFillWhy;
use crate::corner::curved::{
    CurvedCorner, CurvedEnd, curved_setbacks, curved_setbacks_with_smooth, distance, general,
    gradient, hessian_times, hessian_turn,
};
use crate::corner::quadric_ball::Quadric;
use crate::corner::{BlendOptions, Order2Fill, ask_of, room_and_cut, smooth_planar};
use crate::planar_fill::curved::{CurvedInput, FillFace, curved_fill};
use crate::planar_fill::graph::{common_point, graph_fill};
use crate::planar_fill::mvs::mvs_fill_g2;
use crate::planar_fill::star::star_fill_g2;
use crate::planar_fill::{
    FacePlane, FillSheet, FillSide, FillTopology, HomNet, PlanarFillRefusal, Work, certify,
    clear_of_faces, planar_fill, sheet, star_sheet,
};
use crate::runout::outward;
use crate::setback::piece::{Chart, CornerPiece, Holds, OtherEdge, section_trace};
use crate::setback::{
    CurvedFace, HoleError, HoleSection, Monotone, ScaleFound, ScaleGrid, ScaleSearch, SectionForm,
    SetbackHole, Spring, SpringForm, hole, scaled_options, search_scale, setback_hole,
};
use crate::{BlendAsk, Corner, Plan};

/// A setback corner's hole and its G1 fill ([`setback_fill`]).
#[derive(Debug, Clone)]
pub struct SetbackFill {
    /// The hole.
    pub hole: SetbackHole,
    /// The fill, a sheet of its faces.
    pub sheet: Brep,
    /// How it was made, with its faces.
    pub made: FillMade,
    /// [`Owed::ScxRetry`] where another fill was asked for first and not certified (row
    /// `PF8521`: beside a sharp edge, the one that bends one way and is no deeper than the
    /// ball; then the one that bends one way), `None` where the first was built.
    pub retried: Option<Owed>,
}

/// How a [`SetbackFill`] was made.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum FillMade {
    /// The graph fill of circular rounds between planes (`planar_fill/graph.rs`): `2n`
    /// faces, G1 to its rounds, its faces and itself by construction, certified to bend one
    /// way.
    Graph(GraphMade),
    /// The n-sided patch tangent to its neighbours, one face a side of the hole: side `2i`
    /// is section `i`, side `2i + 1` spring `i`, with its certificates.
    Tangent(TangentFaces),
}

/// The graph fill's faces ([`FillMade::Graph`]).
#[derive(Debug, Clone, PartialEq)]
pub struct GraphMade {
    /// The faces: the setback patches in the hole's order, then the interior parts.
    pub faces: Vec<FaceId>,
    /// For each side of the hole (side `2i` section `i`, side `2i + 1` spring `i`) its edges
    /// in the sheet, in the loop's order.
    pub rims: Vec<Vec<EdgeId>>,
    /// The degree of the height over the corner's axis.
    pub degree: usize,
}

impl SetbackFill {
    /// Whether the fill is G1 at every side, to the rounds and faces and between its own
    /// faces: the graph fill by construction, the n-sided patch where every side, outer and
    /// inner, is proved.
    #[must_use]
    pub fn is_g1(&self) -> bool {
        match &self.made {
            FillMade::Graph(_) => true,
            FillMade::Tangent(t) => t.is_g1(),
        }
    }

    /// The fill's faces.
    #[must_use]
    pub fn faces(&self) -> &[FaceId] {
        match &self.made {
            FillMade::Graph(g) => &g.faces,
            FillMade::Tangent(t) => &t.fill.faces,
        }
    }

    /// The n-sided patch's certificate along section `i`'s side, against its round; none for
    /// the graph fill.
    #[must_use]
    pub fn section_join(&self, i: usize) -> Option<&OuterJoin> {
        match &self.made {
            FillMade::Tangent(t) => t.outer.get(patch_sides(&self.hole).get(2 * i)?.start),
            FillMade::Graph(_) => None,
        }
    }

    /// The n-sided patch's certificates along spring `i`'s side, against its face: one, or a
    /// crease's two halves, each against its own face ([`SpringForm::Crease`]); none for the
    /// graph fill.
    #[must_use]
    pub fn spring_join(&self, i: usize) -> Option<&[OuterJoin]> {
        match &self.made {
            FillMade::Tangent(t) => t.outer.get(patch_sides(&self.hole).get(2 * i + 1)?.clone()),
            FillMade::Graph(_) => None,
        }
    }
}

/// The n-sided patch's sides of each side of `hole` (side `2i` section `i`, side `2i + 1`
/// spring `i`): one each, a crease's two halves ([`spring_sides`]).
fn patch_sides(hole: &SetbackHole) -> Vec<core::ops::Range<usize>> {
    let mut out = Vec::with_capacity(2 * hole.springs.len());
    let mut at = 0;
    for spring in &hole.springs {
        out.push(at..at + 1);
        let n = if matches!(spring.form, SpringForm::Crease { .. }) {
            2
        } else {
            1
        };
        out.push(at + 1..at + 1 + n);
        at += 1 + n;
    }
    out
}

/// Why [`setback_fill`] gives no fill.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FillError {
    /// The corner leaves no hole ([`setback_hole`]).
    Hole(HoleError),
    /// Whether one ball touches the corner's faces was not read: the query's own cause (row
    /// `PF9898`).
    BallUnread(scx_bodyq::BodyqError),
    /// A spring's face is not a plane (the hole is built only between plane faces, so the
    /// constructor's own fault).
    NotPlane {
        /// The face.
        face: FaceId,
    },
    /// The patch was not made ([`n_sided_tangent`]).
    Patch(PatchError),
    /// A Gⁿ round's section at the setback was not made, or a Gⁿ section was asked with a
    /// fit other than exact ([`NetError::ContactNeedsExact`], 62 F16).
    Net {
        /// The round's edge.
        edge: EdgeId,
        /// Why.
        cause: NetError,
    },
    /// A round of a Gⁿ section beside a face that is not a plane: the pin sets back only
    /// circular rounds there, filled G1 (`classify_setback`, smlib#85; PF1005).
    BelowG2 {
        /// The face.
        face: FaceId,
    },
    /// A circular round among rounds of a Gⁿ section at a corner of three or more rounds and
    /// nothing else: the pin sets back only rounds of one kind there unless a setback is asked,
    /// and fills an asked one G1 from the Gⁿ round's own derivatives, which is not ported
    /// (`classify_setback`, `fill_hole_with` at order 1; PF1005).
    UnlikeSections {
        /// The circular round's edge.
        edge: EdgeId,
    },
    /// Rounds of a Gⁿ section at a turn or a join, or off lines between planes: no fill of
    /// their order is made there (the n-sided patch is tangent only), and the pin builds no
    /// Setback there (`classify_setback`; PF1969).
    TangentOnly {
        /// The corner's first round's edge.
        edge: EdgeId,
    },
    /// No order-2 fill is made between planes.
    Planar(PlanarFillRefusal),
    /// The fill beside a curved face is not certified (#2343).
    Curved(CurvedFillWhy),
    /// The setbacks asked at the corner are too short for its fill to certify; grown, it
    /// certifies from `builds` times them (the pin's `SetbackTooShort`, `ConvexFill` or
    /// `ConcaveFill`).
    SetbackTooShort {
        /// The least scale of the asked setbacks on the thousandths grid up to 2 at which the
        /// fill certifies, its neighbour below failing; `None` where the setbacks there do
        /// not fit on their edges.
        builds: Option<f64>,
        /// Which certificate refused them.
        why: TooShortWhy,
    },
    /// The setbacks grown beside a curved face were held by a far corner's cut on a round's
    /// rail below twice them, and no fill up to there is certified (the pin's
    /// `SetbackUncertifiedWithinRails`, #13647).
    SetbackUncertifiedWithinRails {
        /// The rail reach that held them: how far along its edge from the vertex the far
        /// corner cuts the round, less the fit margin.
        reach: Length,
    },
    /// The n-sided fill of law rounds whose rails end apart at a corner (row `PF1244`,
    /// `law_hole`) is not proved G1 along every side within [`scx_make::G1_ANGLE`]: the
    /// pin's `create_n_sided_patch` claims tangency it does not prove, so it is refused.
    LawNotG1 {
        /// The corner's vertex.
        vertex: scx_brep::VertexId,
    },
    /// The n-sided patch of the pin's convex N x N corner of more than four rounds (row
    /// `PF5933`, [`crate::mixed::convex_nxn::fill`]) is not proved G1 to its rounds and between
    /// its own faces within [`scx_make::G1_ANGLE`]: a crease the smooth corner may not have.
    ConvexNxNNotG1 {
        /// The corner's vertex.
        vertex: scx_brep::VertexId,
    },
    /// The n-sided patch of the crossing of two convex ridges set back past the crossings
    /// (row `PF5994`, [`crate::mixed::convex_nxn::fill`]) is not proved to meet its sides
    /// within the resolution, or to be one sheet over one axis (regular, unfolded, free of
    /// self-contact), which tangency alone does not show.
    ConvexNxNNotOneToOne {
        /// The corner's vertex.
        vertex: scx_brep::VertexId,
    },
    /// The rolling ball's corner was asked ([`crate::CornerChoice::RollingBall`], rows
    /// `PF5190`, `PF5508`) where no rolling ball builds it ([`RollingBallWhy`]): refused by
    /// name, never set back in its place.
    RollingBall {
        /// The corner's vertex.
        vertex: scx_brep::VertexId,
        /// Why.
        why: crate::rolling_corner::RollingBallWhy,
    },
    /// The setback corner was asked ([`crate::CornerChoice::Setback`], row `PF5890`, Brett
    /// D85 12-19) at a corner of rounds it does not set back ([`crate::SetbackStyleWhy`]):
    /// refused by name (`setback_unsupported`), never built by `Auto`'s route in its place.
    Setback {
        /// The corner's vertex.
        vertex: scx_brep::VertexId,
        /// Why.
        why: crate::SetbackStyleWhy,
    },
}

/// Which fill certificate refused asked setbacks as too short
/// ([`FillError::SetbackTooShort`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TooShortWhy {
    /// Between planes, the graph fill is not certified to bend one way (the pin's
    /// `ConvexFill`).
    ConvexFill,
    /// Beside a curved face, the fill is not certified no more concave than its faces (the
    /// pin's `ConcaveFill`).
    ConcaveFill,
}

impl FillError {
    /// This refusal with each round's edge it names read by `to`.
    pub(crate) fn edges_as(&mut self, to: &dyn Fn(EdgeId) -> EdgeId) {
        if let Self::Net { edge, .. } | Self::UnlikeSections { edge } | Self::TangentOnly { edge } =
            self
        {
            *edge = to(*edge);
        }
    }
}

impl FillError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Hole(e) => e.kind(),
            Self::NotPlane { .. } => ErrorKind::Defect,
            Self::Patch(e) => e.kind(),
            Self::Net { cause, .. } => cause.kind(),
            Self::BallUnread(cause) => cause.kind(),
            Self::Planar(_)
            | Self::Curved(_)
            | Self::SetbackTooShort { .. }
            | Self::SetbackUncertifiedWithinRails { .. }
            | Self::LawNotG1 { .. } => ErrorKind::Refused,
            Self::RollingBall { why, .. } => why.kind(),
            Self::Setback { why, .. } => why.kind(),
            Self::ConvexNxNNotG1 { .. }
            | Self::ConvexNxNNotOneToOne { .. }
            | Self::BelowG2 { .. }
            | Self::UnlikeSections { .. }
            | Self::TangentOnly { .. } => ErrorKind::Unsupported,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Hole(_) => "setback_fill_hole",
            Self::NotPlane { .. } => "setback_fill_not_plane",
            Self::Patch(e) => e.name(),
            Self::Net { cause, .. } => cause.name(),
            Self::BelowG2 { .. } => "setback_fill_below_g2",
            Self::UnlikeSections { .. } => "setback_fill_unlike_sections",
            Self::TangentOnly { .. } => "setback_fill_tangent_only",
            Self::Planar(why) => why.name(),
            Self::BallUnread(cause) => cause.name(),
            Self::Curved(why) => why.name(),
            Self::SetbackTooShort { .. } => "setback_fill_setback_too_short",
            Self::SetbackUncertifiedWithinRails { .. } => {
                "setback_fill_setback_uncertified_within_rails"
            }
            Self::LawNotG1 { .. } => "setback_fill_law_not_g1",
            Self::ConvexNxNNotG1 { .. } => "setback_fill_convex_nxn_not_g1",
            Self::ConvexNxNNotOneToOne { .. } => "setback_fill_convex_nxn_not_one_to_one",
            Self::RollingBall { why, .. } => why.name(),
            Self::Setback { .. } => "setback_unsupported",
        }
    }
}

impl core::fmt::Display for FillError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Hole(e) => write!(f, "setback fill: {e}"),
            Self::NotPlane { .. } => write!(f, "setback fill: the face is not a plane"),
            Self::Patch(e) => write!(f, "setback fill: {e}"),
            Self::Net { cause, .. } => {
                write!(f, "setback fill: the round along the edge: {cause}")
            }
            Self::BelowG2 { .. } => write!(
                f,
                "setback fill: a Gⁿ round beside a face that is not a plane is not set back"
            ),
            Self::UnlikeSections { .. } => write!(
                f,
                "setback fill: a circular round among Gⁿ rounds is not set back"
            ),
            Self::TangentOnly { .. } => write!(
                f,
                "setback fill: Gⁿ rounds at a turn or a join are not set back: no fill there \
                 keeps their order of contact"
            ),
            Self::Planar(why) => write!(f, "setback fill: {why}"),
            Self::BallUnread(cause) => write!(
                f,
                "whether one ball touches the corner's faces could not be read: {cause}"
            ),
            Self::Curved(why) => write!(f, "setback fill beside a curved face: {why}"),
            Self::SetbackTooShort { builds, why } => {
                let stay = match why {
                    TooShortWhy::ConvexFill => "bend one way",
                    TooShortWhy::ConcaveFill => "stay no more concave than its faces",
                };
                match builds {
                    Some(k) => write!(
                        f,
                        "setback fill: the asked setbacks are too short for the fill to {stay}: \
                         {k} times them builds it"
                    ),
                    None => write!(
                        f,
                        "setback fill: the asked setbacks are too short for the fill to {stay}, \
                         and those that would be do not fit on their edges"
                    ),
                }
            }
            Self::SetbackUncertifiedWithinRails { reach } => write!(
                f,
                "setback fill: no setbacks within the rounds' rail reach of {} mm (where a far \
                 corner cuts a round) keep the corner's fill no more concave than its faces",
                reach.mm()
            ),
            Self::LawNotG1 { .. } => write!(
                f,
                "setback fill: the law rounds' corner fill is not proved tangent along every side"
            ),
            Self::ConvexNxNNotG1 { .. } => write!(
                f,
                "convex N x N corner: its n-sided patch is not proved tangent along every side"
            ),
            Self::ConvexNxNNotOneToOne { .. } => write!(
                f,
                "convex N x N corner: its n-sided patch is not proved one sheet over its axis"
            ),
            Self::RollingBall { why, .. } => write!(f, "rolling-ball corner: {why}"),
            Self::Setback { why, .. } => write!(f, "setback corner: {why}"),
        }
    }
}

impl core::error::Error for FillError {}

impl From<HoleError> for FillError {
    fn from(e: HoleError) -> Self {
        Self::Hole(e)
    }
}

impl From<PatchError> for FillError {
    fn from(e: PatchError) -> Self {
        Self::Patch(e)
    }
}

/// The hole at `corner` under `opts` ([`setback_hole`]) filled G1 to its rounds and faces
/// (module docs), in `body`'s resolution: at a corner of three or more circular rounds between
/// planes, each spring a parabola, the graph fill (`planar_fill/graph.rs`, the pin's
/// `graph_g1`); else the n-sided patch. Each solve and each certificate piece is one
/// unit of `budget` and polls `stop`.
///
/// # Errors
///
/// [`FillError::Hole`] as [`setback_hole`]; [`FillError::Planar`] where the graph fill is
/// refused; [`FillError::Patch`] as [`n_sided_tangent`]; [`FillError::NotPlane`] where a
/// spring's face is not a plane.
pub fn setback_fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SetbackFill, FillError> {
    let asks = &*crate::touching::as_balls(asks, budget, stop)
        .map_err(|e| FillError::Hole(HoleError::Setback(e.into())))?;
    match fill_bending(body, plan, asks, corner, opts, Bend::Ball, budget, stop) {
        // Retry, declared (row PF8521; scx's own, [`Owed::ScxRetry`] on the fill): whether the
        // ball's point leaves room for a fill that bends one way, its certificate alone tells
        Err(e) if e == NOT_CERTIFIED && is_turn(corner) => {
            fill_bending(body, plan, asks, corner, opts, Bend::OneWay, budget, stop).map(again)
        }
        made => made,
    }
}

/// `fill`, made after another was not certified, owing it.
fn again(mut fill: SetbackFill) -> SetbackFill {
    fill.retried = Some(Owed::ScxRetry);
    fill
}

const NOT_CERTIFIED: FillError = FillError::Planar(PlanarFillRefusal::NotCertified);

/// Whether two rounds alone meet at `corner`, beside edges that stay sharp: where a fill may
/// hold the ball's point ([`ball_point`]).
fn is_turn(corner: &Corner) -> bool {
    corner.blended().len() == 2
}

/// How a fill beside a sharp edge has to bend (row `PF8521`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Bend {
    /// One way, a turn's no deeper than the ball ([`ball_point`]).
    Ball,
    /// One way.
    OneWay,
    /// Either way: the n-sided patch.
    Either,
}

/// [`setback_fill`], bending as `bend` says.
#[allow(clippy::too_many_arguments)] // setback_fill's, and the bend
fn fill_bending(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    bend: Bend,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SetbackFill, FillError> {
    let hole = setback_hole(body, plan, asks, corner, opts, budget, stop)?;
    let either = bend == Bend::Either && hole.springs.iter().any(is_crease);
    if let Some(sides) = graph_sides(body, &hole).filter(|_| !either) {
        let tolerance = body.resolution().approx().mm();
        let fill = graph_fill(
            &sides,
            tolerance,
            if bend == Bend::Ball {
                ball_point(&hole, &sides)
            } else {
                None
            },
            &mut Work { budget, stop },
        )?;
        let doc = Document::with_resolution(body.resolution());
        let FillSheet {
            body: sheet_body,
            faces,
            rims,
        } = sheet(&fill.surfaces, doc, None)?;
        let rims = hole_rims(&hole, rims)?;
        return Ok(SetbackFill {
            hole,
            retried: None,
            sheet: sheet_body,
            made: FillMade::Graph(GraphMade {
                faces,
                rims,
                degree: fill.degree,
            }),
        });
    }
    if let Some(curved) =
        curved_setbacks(body, plan, asks, corner, opts).map_err(HoleError::from)?
    {
        return curved_graph(body, hole, &curved, false, &mut Work { budget, stop });
    }
    let n = hole.sections.len();
    let mut sides = Vec::with_capacity(2 * n);
    let mut neighbours = Vec::with_capacity(2 * n);
    for (section, spring) in hole.sections.iter().zip(&hole.springs) {
        sides.push(PatchSide::new(section.curve.clone(), section.over));
        neighbours.push(section_neighbour(section)?);
        for (side, neighbour) in spring_sides(body, spring)? {
            sides.push(side);
            neighbours.push(neighbour);
        }
    }
    let doc = Document::with_resolution(body.resolution());
    let made = PlainCx::metered(budget, &doc, stop, |cx| {
        n_sided_tangent(&sides, &neighbours, cx)
    })?;
    Ok(SetbackFill {
        hole,
        retried: None,
        sheet: made.body,
        made: FillMade::Tangent(made.faces),
    })
}

/// How far, over the resolution, the crossing of a net's rails may stand off a round's path
/// for the graph fill, whose springs run along it ([`graph_sides`]).
const RAIL_STRAY: f64 = 1.0e-3;

/// The unit normal out of the solid of `face` along a spring: the one proved on a net
/// ([`Spring::normals`]), else the plane's.
pub(crate) fn spring_outward(body: &Brep, face: FaceId, proved: Option<Vec3>) -> Option<Vec3> {
    let Some(n) = proved else {
        return outward(body, face);
    };
    let front = body.face(face)?.shell(scx_brep::FaceSide::Front);
    Some(if front.region().is_solid() { -n } else { n })
}

/// The graph fill's sides of `hole` ([`setback_fill`]): `None` unless it has three or more,
/// each section a ball's arc between planes and every spring a parabola or across a sharp edge
/// ([`SpringForm::Crease`]). A sharp edge is a side too, a round of radius 0 ending at its
/// point `C*` (row `PF8521`), where it bends the way every round does; at a corner of both
/// convexities (rounds in the hollows between sharp edges that stand out) no fill bends one
/// way, and the n-sided patch takes it.
fn graph_sides(body: &Brep, hole: &SetbackHole) -> Option<Vec<FillSide>> {
    // the graph's rails run along each round's path: on a net whose rail leaves it, its spring
    // would not be the one proved there, and the n-sided patch takes the hole's own
    let tol = body.resolution().approx().mm();
    let rails_straight = |k: usize, s: &Spring| {
        let crossing = match s.form {
            SpringForm::Parabola { crossing } => crossing,
            // each rail's line meets the sharp edge by the spring's construction
            SpringForm::Crease { .. } => return true,
            _ => return false,
        };
        if s.normals == [None; 2] {
            return true;
        }
        let [p, q] = s.ends;
        let next = (k + 1) % hole.sections.len();
        [(p, k), (q, next)].into_iter().all(|(end, i)| {
            hole.sections
                .get(i)
                .is_some_and(|x| (crossing - end).cross(x.along).length() <= RAIL_STRAY * tol)
        })
    };
    let sharps = hole.springs.iter().filter(|s| is_crease(s)).count();
    if hole.sections.len() + sharps < 3
        || !hole
            .springs
            .iter()
            .enumerate()
            .all(|(k, s)| rails_straight(k, s))
    {
        return None;
    }
    // section k's first face is the one of the spring before it
    let before = hole.springs.iter().cycle().skip(hole.springs.len() - 1);
    let mut sides = Vec::with_capacity(hole.sections.len() + sharps);
    for ((section, spring), after) in hole.sections.iter().zip(before).zip(&hole.springs) {
        let SectionForm::Arc { centre, .. } = section.form else {
            return None;
        };
        let [face, _] = section.faces;
        let face = FacePlane {
            point: section.ends[0],
            normal: spring_outward(body, face, spring.normals[1])?,
        };
        // the rounds' balls' side of their faces, and below the sharp edges' faces'
        let rolls_inside = face.distance(centre) < 0.0;
        sides.push(FillSide {
            section: arc_bezier(centre, section.ends)?,
            toward: -section.along,
            face,
        });
        let SpringForm::Crease { inner, at, .. } = after.form else {
            continue;
        };
        let [from, to] = after.faces;
        let face = FacePlane {
            point: at,
            normal: spring_outward(body, from, after.normals[0])?,
        };
        // the edge stands out where the face past it lies inside this one's plane
        if (face.distance(after.ends[1]) < 0.0) != rolls_inside {
            return None;
        }
        // a face that is no plane has no such side
        spring_outward(body, to, after.normals[1])?;
        sides.push(FillSide {
            section: vec![[at.x, at.y, at.z, 1.0]],
            toward: (inner[0] - at).normalized()?.as_vec(),
            face,
        });
    }
    Some(sides)
}

/// At a corner of two rounds and one sharp edge, the point nearest the corner on the ball that
/// would round all three edges, by the larger round's radius (row `PF8521`): the fill leaves
/// it in place, so it takes no more off the corner than rounding the sharp edge too would.
fn ball_point(hole: &SetbackHole, sides: &[FillSide]) -> Option<Point3> {
    let ([_, _], [a, b, c]) = (hole.sections.as_slice(), sides) else {
        return None;
    };
    let r = hole
        .sections
        .iter()
        .fold(0.0_f64, |m, x| m.max(x.size().mm()));
    let o = common_point(&[a.face, b.face, c.face])?;
    let [na, nb, nc] = [a, b, c].map(|s| s.face.normal);
    // the centre is r inside each face where the rounds are, on their balls' side
    let SectionForm::Arc { centre, .. } = hole.sections.first()?.form else {
        return None;
    };
    let r = r.copysign(a.face.distance(centre));
    let (bc, ca, ab) = (nb.cross(nc), nc.cross(na), na.cross(nb));
    let to_centre = (bc + ca + ab) * (r / na.dot(bc));
    let away = to_centre.length();
    let short = away - r.abs();
    (short > 0.0).then(|| o + to_centre * (short / away))
}

/// Whether `s` is across a sharp edge.
fn is_crease(s: &Spring) -> bool {
    matches!(s.form, SpringForm::Crease { .. })
}

/// The graph fill's `rims` (two a side of the fill: its section's, its spring's after it) as
/// two a side of `hole`: a sharp edge's two springs are one of the hole's, its point none.
fn hole_rims(hole: &SetbackHole, rims: Vec<Vec<EdgeId>>) -> Result<Vec<Vec<EdgeId>>, FillError> {
    let mut rims = rims.into_iter();
    let mut out = Vec::with_capacity(2 * hole.springs.len());
    for spring in &hole.springs {
        let mut next = || rims.next().ok_or(defect("a fill's rim"));
        out.push(next()?);
        let mut along = next()?;
        if is_crease(spring) {
            next()?;
            along.extend(next()?);
        }
        out.push(along);
    }
    Ok(out)
}

/// Curved-face fill for G2 and mixed G1+G2 corners under `Order2Fill::MinimumVariation`:
/// keeps each round's exact `Section::Smooth` degree-7 boundary curve and rigid-motion
/// cross-boundary velocity while certifying the fill via `curved_fill`.
fn curved_graph_smooth(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    mut hole: SetbackHole,
    curved: &CurvedCorner,
    work: &mut Work<'_>,
) -> Result<SetbackFill, FillError> {
    let tol = body.resolution().approx().mm();
    let mut faces = Vec::with_capacity(hole.sections.len());
    let mut jets = Vec::with_capacity(hole.sections.len());
    let mut overrides: Vec<Option<[Vec<[f64; 4]>; 2]>> = Vec::with_capacity(hole.sections.len());
    let mut memo = SectionMemo::new();
    for (round, section) in hole.sections.iter_mut().enumerate() {
        let form = |face: FaceId| {
            curved
                .world_form(face)
                .ok_or(defect("a curved corner's face"))
        };
        let (prev, normal) = form(section.faces[0])?;
        let (next, _) = form(section.faces[1])?;
        faces.push(FillFace { form: prev, normal });
        jets.push(round_jets(section, round, [prev, next])?);
        let kind = ask_of(plan, asks, section.edge)
            .map(|a| a.section)
            .ok_or(defect("a round without an ask"))?;
        if matches!(kind, Section::Smooth { .. }) {
            let SectionForm::Arc { centre, radius } = section.form else {
                return Err(FillError::Hole(HoleError::NotCircle { edge: section.edge }));
            };
            let (h0, h1, curve) = smooth_section_curved(
                body,
                section,
                [prev, next],
                (centre, radius),
                -section.along,
                kind,
                &mut memo,
            )?;
            section.curve = Curve::Nurbs(Arc::new(curve));
            section.over = Extent1d::new(0.0, 1.0).ok_or(defect("the unit interval"))?;
            overrides.push(Some([h0, h1]));
        } else {
            overrides.push(None);
        }
    }
    let fill = curved_fill(
        &CurvedInput {
            faces: &faces,
            jets: &jets,
            override_rows: Some(&overrides),
            tol,
            margin: false,
        },
        work,
    )?;
    let doc = Document::with_resolution(body.resolution());
    let FillSheet {
        body: sheet_body,
        faces,
        rims,
    } = sheet(&fill.surfaces, doc, None)?;
    Ok(SetbackFill {
        hole,
        retried: None,
        sheet: sheet_body,
        made: FillMade::Graph(GraphMade {
            faces,
            rims,
            degree: fill.degree,
        }),
    })
}

/// Closest parameter on an analytic surface for building a `Support` seed.
fn surface_closest_uv(surface: &Surface, p: Point3) -> Option<Point2> {
    let closest = match surface {
        Surface::Plane(s) => s.closest(p),
        Surface::Cylinder(s) => s.closest(p),
        Surface::Cone(s) => s.closest(p),
        Surface::Sphere(s) => s.closest(p),
        Surface::Torus(s) => s.closest(p),
        _ => return None,
    };
    match closest {
        scx_surface::Closest::One(foot) => Some(foot.at),
        _ => None,
    }
}

/// Exact `Section::Smooth` end curve and its degree-`q` rigid-motion velocity row along a
/// constant-radius round between two analytic faces (planes, cylinders, cones, spheres).
#[allow(clippy::too_many_arguments)]
fn smooth_section_curved(
    body: &Brep,
    section: &HoleSection,
    forms: [Quadric; 2],
    (centre, radius): (Point3, Length),
    toward: Vec3,
    smooth: Section,
    memo: &mut SectionMemo,
) -> Result<(Vec<[f64; 4]>, Vec<[f64; 4]>, NurbsCurve<3>), FillError> {
    let edge = section.edge;
    let net = |cause| FillError::Net { edge, cause };
    let c = centre - Point3::ORIGIN;
    let (g0, g1) = (
        gradient(&forms[0], c).ok_or(defect("curved smooth gradient 0"))?,
        gradient(&forms[1], c).ok_or(defect("curved smooth gradient 1"))?,
    );
    let path = g0.cross(g1);
    if !(path.length() > PARALLEL) {
        return Err(defect("parallel curved smooth normals"));
    }
    let sigma = if path.dot(toward) < 0.0 { -1.0 } else { 1.0 };
    let c1 = path * sigma;
    let dir = c1
        .normalized()
        .ok_or(defect("curved smooth path direction"))?
        .as_vec();

    let mut supports = Vec::with_capacity(2);
    let mut seeds = [Point2::new(0.0, 0.0); 2];
    for (k, (&end, &face)) in section.ends.iter().zip(&section.faces).enumerate() {
        let surf = body
            .face(face)
            .map(|x| x.surface().clone())
            .ok_or(defect("missing face"))?;
        let uv = surface_closest_uv(&surf, end).ok_or(FillError::BelowG2 { face })?;
        seeds[k] = uv;
        let surf_n = surf
            .normal(uv, [scx_nurbs::Approach::Above, scx_nurbs::Approach::Above])
            .ok_or(defect("curved smooth surface normal"))?
            .as_vec();
        let side = if (centre - end).dot(surf_n) > 0.0 {
            Side::Front
        } else {
            Side::Back
        };
        let rail = Line2::new(uv, Vec2::new(1.0, 0.0)).map_err(|_| defect("placeholder rail"))?;
        supports.push(Support::new(Arc::new(surf), side, Curve2::Line(rail)));
    }
    let [s0, s1] = <[Support; 2]>::try_from(supports).map_err(|_| defect("two supports"))?;
    let spine = Line::new(centre, dir).map_err(|_| defect("curved smooth spine"))?;
    let blend = Blend::new(
        [s0, s1],
        Curve::Line(spine),
        BallSize::Constant(radius),
        smooth,
    )
    .map_err(|_| defect("curved smooth blend"))?;
    let station = blend
        .station_from(0.0, seeds)
        .map_err(|e| net(NetError::Station(e)))?;
    let mut curve = blend
        .section_at(&station, memo)
        .map_err(|e| net(NetError::Section(e)))?
        .curve()
        .clone();
    let p_arr = curve
        .point(curve.domain().min(), scx_nurbs::Approach::Above)
        .map_err(|_| defect("curved smooth section start"))?;
    let p_start = Point3::from_array(p_arr);
    let mut h0 = one_span(&curve)?;
    if (p_start - section.ends[1]).length() < (p_start - section.ends[0]).length() {
        h0.reverse();
        curve = curve.reversed();
    }

    // Exact rigid-motion cross-boundary velocity row (same degree as `h0`, zero elevation!).
    // Pure rotation about a cylinder's axis `z` only preserves a plane when `n` is parallel to
    // `z` (`n.cross(z).length() <= 1e-9`). Pure translation along `dir` only preserves a
    // cylinder + plane when `n` is perpendicular to `z` (`n.dot(z).abs() <= 1e-9`, straight spine).
    // A tilted plane + cylinder has a varying dihedral angle along its elliptical spine, so no
    // rigid motion gives its exact `h1` row; refuse cleanly until non-rigid jets are supported.
    let cyl_and_plane = match forms {
        [
            Quadric::Round { o, z, k: 0.0, .. },
            Quadric::Plane { n, .. },
        ]
        | [
            Quadric::Plane { n, .. },
            Quadric::Round { o, z, k: 0.0, .. },
        ] => Some((o, z, n)),
        _ => None,
    };
    let h1: Vec<[f64; 4]> = if let Some((o, z, n)) = cyl_and_plane {
        if n.cross(z).length() <= 1.0e-9 {
            let r_c = c - o;
            let r_perp = r_c - z * r_c.dot(z);
            let r_perp_sq = r_perp.dot(r_perp);
            if !(r_perp_sq > 1.0e-12) {
                return Err(defect("degenerate curved smooth cylinder radius"));
            }
            let omega = z * (r_perp.cross(c1).dot(z) / r_perp_sq);
            let v0 = omega.cross((section.ends[0] - Point3::ORIGIN) - o).length();
            let v1 = omega.cross((section.ends[1] - Point3::ORIGIN) - o).length();
            let speed = 0.5 * (v0 + v1);
            if !(speed > 1.0e-12) {
                return Err(defect("zero curved smooth rail speed"));
            }
            h0.iter()
                .map(|&[hx, hy, hz, w]| {
                    let rel = Vec3::new(hx - w * o.x, hy - w * o.y, hz - w * o.z);
                    let v = omega.cross(rel) * (1.0 / speed);
                    [v.x, v.y, v.z, 0.0]
                })
                .collect()
        } else if n.dot(z).abs() <= 1.0e-9 {
            h0.iter()
                .map(|&[.., w]| [w * dir.x, w * dir.y, w * dir.z, 0.0])
                .collect()
        } else {
            return Err(FillError::Planar(PlanarFillRefusal::NotCertified));
        }
    } else {
        h0.iter()
            .map(|&[.., w]| [w * dir.x, w * dir.y, w * dir.z, 0.0])
            .collect()
    };

    Ok((h0, h1, curve))
}

/// The curved graph fill of `hole` at `curved` (`planar_fill/curved/fill.rs`, the pin's
/// `graph_g1_curved`), its certificate held by more than its rounding where `margin`.
fn curved_graph(
    body: &Brep,
    hole: SetbackHole,
    curved: &CurvedCorner,
    margin: bool,
    work: &mut Work<'_>,
) -> Result<SetbackFill, FillError> {
    let tol = body.resolution().approx().mm();
    let mut faces = Vec::with_capacity(hole.sections.len());
    let mut jets = Vec::with_capacity(hole.sections.len());
    for (round, section) in hole.sections.iter().enumerate() {
        let form = |face: FaceId| {
            curved
                .world_form(face)
                .ok_or(defect("a curved corner's face"))
        };
        let (prev, normal) = form(section.faces[0])?;
        let (next, _) = form(section.faces[1])?;
        faces.push(FillFace { form: prev, normal });
        jets.push(round_jets(section, round, [prev, next])?);
    }
    let fill = curved_fill(
        &CurvedInput {
            faces: &faces,
            jets: &jets,
            override_rows: None,
            tol,
            margin,
        },
        work,
    )?;
    let doc = Document::with_resolution(body.resolution());
    let FillSheet {
        body: sheet_body,
        faces,
        rims,
    } = sheet(&fill.surfaces, doc, None)?;
    Ok(SetbackFill {
        hole,
        retried: None,
        sheet: sheet_body,
        made: FillMade::Graph(GraphMade {
            faces,
            rims,
            degree: fill.degree,
        }),
    })
}

/// The least sine of the angle between a round's faces' normals at its ball's centre that
/// gives the ball a path.
const PARALLEL: f64 = 1.0e-12;

/// A round's jets at its end section in closed form, to order 2, in the hole's orientation
/// (from the face before to the face after), derivatives along its rails' mean arc length
/// toward the corner (the pin's `round_jets`, which takes them from the round's NURBS): the
/// round is its ball's sweep, the section its ball's arc ([`ball_jets`]).
fn round_jets(
    section: &HoleSection,
    round: usize,
    forms: [Quadric; 2],
) -> Result<[Vec<[f64; 4]>; 3], FillError> {
    let SectionForm::Arc { centre, .. } = section.form else {
        return Err(FillError::Curved(CurvedFillWhy::NoBallPath { round }));
    };
    let j0 = arc_bezier(centre, section.ends)
        .ok_or(FillError::Curved(CurvedFillWhy::SectionTooWide { round }))?;
    let [j1, j2] = ball_jets(forms, centre, -section.along)
        .ok_or(FillError::Curved(CurvedFillWhy::NoBallPath { round }))?;
    Ok([j0, j1, j2])
}

/// The first and second derivatives of the arc of the ball of centre `centre` between the
/// faces `forms` ([`arc_bezier`]'s homogeneous points), along the ball's path toward
/// `toward`, by its rails' mean arc length. Each face's distance `D_k` is constant along the
/// path, its foot `F_k = c - D_k g_k = c + r e_k` (`g_k` the distance's gradient, `e_k` the
/// unit direction to the foot), and the centre runs along `c' = sigma g_0 x g_1` (`sigma` the sign toward `toward`): so
/// `c'' = sigma (H_0 c' x g_1 + g_0 x H_1 c')`, `g_k' = H_k c'`, `g_k'' = T_k(c', c') + H_k c''`
/// ([`hessian_times`], [`hessian_turn`]). The arc's middle point is
/// `M = c + r (e_0 + e_1) / (1 + m)` of weight `w = sqrt((1 + m) / 2)`, `m = e_0 . e_1`, each differentiated through the product and quotient rules; then by the
/// rails' mean speed `V = (|F_0'| + |F_1'|) / 2`, `X_s = X' / V` and
/// `X_ss = (X'' V - X' V') / V^3`. `None` where the faces' normals are parallel at the
/// centre, it lies on an axis or a centre, or a rail stands still.
fn ball_jets([q0, q1]: [Quadric; 2], centre: Point3, toward: Vec3) -> Option<[Vec<[f64; 4]>; 2]> {
    let c = centre - Point3::ORIGIN;
    let (g0, g1) = (gradient(&q0, c)?, gradient(&q1, c)?);
    let path = g0.cross(g1);
    let speed = path.length();
    if speed.is_nan() || speed <= PARALLEL {
        return None;
    }
    // `c' = sigma g_0 x g_1`, toward `toward`
    let sigma = if path.dot(toward) < 0.0 { -1.0 } else { 1.0 };
    let c1 = path * sigma;
    let (h0a, h1a) = (hessian_times(&q0, c, c1)?, hessian_times(&q1, c, c1)?);
    let c2 = (h0a.cross(g1) + g0.cross(h1a)) * sigma;
    let h0b = hessian_turn(&q0, c, c1, c1)? + hessian_times(&q0, c, c2)?;
    let h1b = hessian_turn(&q1, c, c1, c1)? + hessian_times(&q1, c, c2)?;
    // each foot is `c - D_k g_k`, `D_k` constant along the path: `F_k = c + r e_k`, `e_k`
    // the unit direction to it (the gradient, or against it where the ball lies on the
    // face's other side)
    let (d0, d1) = (distance(&q0, c), distance(&q1, c));
    let r = 0.5 * (d0.abs() + d1.abs());
    let (s0, s1) = (-d0.signum(), -d1.signum());
    let (e0, e0a, e0b) = (g0 * s0, h0a * s0, h0b * s0);
    let (e1, e1a, e1b) = (g1 * s1, h1a * s1, h1b * s1);
    let (f0a, f1a) = (c1 + e0a * r, c1 + e1a * r);
    let (f0b, f1b) = (c2 + e0b * r, c2 + e1b * r);
    // the middle point and its weight
    let m = e0.dot(e1);
    let m1 = e0a.dot(e1) + e0.dot(e1a);
    let m2 = e0b.dot(e1) + 2.0 * e0a.dot(e1a) + e0.dot(e1b);
    if m.is_nan() || 1.0 + m <= 0.0 {
        return None;
    }
    let q = 1.0 / (1.0 + m);
    let q1 = -m1 * q * q;
    let q2 = 2.0 * m1 * m1 * q * q * q - m2 * q * q;
    let (sum, sum1, sum2) = (e0 + e1, e0a + e1a, e0b + e1b);
    let mid = c + sum * (r * q);
    let mid1 = c1 + (sum1 * q + sum * q1) * r;
    let mid2 = c2 + (sum2 * q + sum1 * (2.0 * q1) + sum * q2) * r;
    let w = scx_num::vector3d::sqrt(0.5 * (1.0 + m));
    let w1 = m1 / (4.0 * w);
    let w2 = m2 / (4.0 * w) - m1 * m1 / (16.0 * w * w * w);
    let hom = |v: Vec3, w: f64| [v.x, v.y, v.z, w];
    let d1 = [hom(f0a, 0.0), hom(mid * w1 + mid1 * w, w1), hom(f1a, 0.0)];
    let d2 = [
        hom(f0b, 0.0),
        hom(mid * w2 + mid1 * (2.0 * w1) + mid2 * w, w2),
        hom(f1b, 0.0),
    ];
    // by the rails' mean arc length
    let (v0, v1) = (f0a.length(), f1a.length());
    if !(v0 > 0.0 && v1 > 0.0) {
        return None;
    }
    let speed = 0.5 * (v0 + v1);
    let speed1 = 0.5 * (f0a.dot(f0b) / v0 + f1a.dot(f1b) / v1);
    let j1 = d1.iter().map(|h| h.map(|x| x / speed)).collect();
    let j2 = d1
        .iter()
        .zip(&d2)
        .map(|(a, b)| {
            let mut r = [0.0; 4];
            for (r, (&a, &b)) in r.iter_mut().zip(a.iter().zip(b)) {
                *r = (b * speed - a * speed1) / (speed * speed * speed);
            }
            r
        })
        .collect();
    Some([j1, j2])
}

/// The shorter arc about `centre` from `ends[0]` to `ends[1]`, a rational quadratic Bezier's
/// homogeneous points: its middle point where the ends' tangents cross, of weight the cosine
/// of half its angle.
fn arc_bezier(centre: Point3, [p, q]: [Point3; 2]) -> Option<Vec<[f64; 4]>> {
    let (a, b) = (p - centre, q - centre);
    let cos = a.normalized()?.as_vec().dot(b.normalized()?.as_vec());
    let short = cos > -1.0;
    if !short {
        return None;
    }
    let w = scx_num::vector3d::sqrt(0.5 * (1.0 + cos));
    let m = centre + (a + b) * (1.0 / (1.0 + cos));
    Some(vec![
        [p.x, p.y, p.z, 1.0],
        [w * m.x, w * m.y, w * m.z, w],
        [q.x, q.y, q.z, 1.0],
    ])
}

/// The fill a blend pass builds at a setback corner, as the pass takes it in.
#[derive(Debug, Clone)]
pub(crate) struct CornerFill {
    /// The hole.
    pub hole: SetbackHole,
    /// The fill's sheet.
    pub sheet: Brep,
    /// Its faces; one without an edge on the hole has the normal side of the faces before it.
    pub faces: Vec<FaceId>,
    /// For each side of the hole (side `2i` section `i`, side `2i + 1` spring `i`) its edges in
    /// the sheet, in the loop's order (a crease's two halves' together).
    pub rims: Vec<Vec<EdgeId>>,
    /// For each side of the patch (a crease's two halves two), the proved bound of its edges' distance from the hole's curve; none where
    /// the fill has its own springs.
    pub sides: Vec<SpanBound>,
    /// [`SetbackFill::retried`].
    pub retried: Option<Owed>,
}

impl From<SetbackFill> for CornerFill {
    fn from(f: SetbackFill) -> Self {
        match f.made {
            FillMade::Graph(g) => Self {
                hole: f.hole,
                sheet: f.sheet,
                faces: g.faces,
                rims: g.rims,
                sides: Vec::new(),
                retried: f.retried,
            },
            FillMade::Tangent(t) => Self {
                // each side of the hole's edges, a crease's two halves' together
                rims: patch_sides(&f.hole)
                    .into_iter()
                    .map(|k| {
                        t.outer
                            .get(k)
                            .unwrap_or_default()
                            .iter()
                            .flat_map(|j| j.edges)
                            .collect()
                    })
                    .collect(),
                hole: f.hole,
                sheet: f.sheet,
                faces: t.fill.faces,
                sides: t.fill.sides,
                retried: f.retried,
            },
        }
    }
}

/// The fill a blend pass builds at a setback corner (rows `PT12`, PF901 group 16, PF911,
/// PF1005), its route decided from the asks and the faces: the order-2 one between planes
/// ([`planar_fill`]) where rounds of a Gⁿ section meet along lines between planes
/// ([`smooth_planar`]), of either convexity or both; [`setback_fill`]'s where no round is of a
/// Gⁿ section; else, a Gⁿ round under an inexact fit, beside a face that is not a plane, or
/// at a corner of rounds alone with a circle or a law among them, refused ([`gn_refusal`]),
/// and at a turn or a join refused too ([`FillError::TangentOnly`], PF1969). A Gⁿ round's
/// section is the round's own at the setback, so the round's face ends on the fill's side
/// exactly.
pub(crate) fn corner_fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerFill, FillError> {
    // the rolling ball's corner asked here (row PF5508): `classify` sends none of its corners
    // to a fill, so one met here (a later pass's corner the table sets back) is refused as
    // the rolling ball's, never filled as the setback's
    if opts.corner_style(corner.vertex()) == crate::CornerChoice::RollingBall {
        if crate::g2_rolling::takes(body, plan, asks, corner) {
            return crate::g2_rolling::fill(body, plan, asks, corner, opts, budget, stop);
        }
        return Err(FillError::RollingBall {
            vertex: corner.vertex(),
            why: crate::rolling_corner::RollingBallWhy::Shape,
        });
    }
    // law rounds whose rails end apart on two or three faces (row `PF1244`): the pin's
    // n-sided patch on the asked laws
    if let Some(fill) = crate::law_hole::law_fill(body, plan, asks, corner, budget, stop)? {
        return Ok(fill);
    }
    if smooth_planar(body, plan, asks, corner, opts) {
        return order2_fill(body, plan, asks, corner, opts, &mut Work { budget, stop });
    }
    let smooth = corner.blended().iter().any(|&e| {
        ask_of(plan, asks, e).is_some_and(|a| matches!(a.section, Section::Smooth { .. }))
    });
    // beside a curved face (#2343) the curved graph fill, certified as it is built
    // ([`curved_graph`]); under `Order2Fill::MinimumVariation`, G2 and mixed G1+G2 corners
    // beside curved faces build their exact `Section::Smooth` boundary sections too.
    let allow_curved_smooth = smooth && opts.order2_fill == Order2Fill::MinimumVariation;
    if (!smooth || allow_curved_smooth)
        && let Some(curved) =
            curved_setbacks_with_smooth(body, plan, asks, corner, opts, allow_curved_smooth)
                .map_err(HoleError::from)?
    {
        let hole_built = hole(
            body,
            plan,
            asks,
            corner,
            opts,
            allow_curved_smooth,
            budget,
            stop,
        )?;
        if let Some(refusal) = springs_refusal(
            body,
            plan,
            asks,
            corner,
            opts,
            &hole_built,
            &curved,
            budget,
            stop,
        )? {
            return Err(refusal);
        }
        if allow_curved_smooth {
            let fill = curved_graph_smooth(
                body,
                plan,
                asks,
                hole_built,
                &curved,
                &mut Work { budget, stop },
            )?;
            return Ok(fill.into());
        }
        let fill = grown_fill(body, plan, asks, corner, opts, Some(&curved), budget, stop)?;
        return Ok(fill.into());
    }
    if smooth {
        needs_exact(plan, asks, corner, opts)?;
        gn_refusal(body, plan, asks, corner)?;
        // no fill of the rounds' order is made here (module docs, PF1969)
        let edge = corner.blended().first().copied();
        return Err(edge.map_or(defect("a corner without a round"), |edge| {
            FillError::TangentOnly { edge }
        }));
    }
    Ok(grown_fill(body, plan, asks, corner, opts, None, budget, stop)?.into())
}

/// [`setback_fill`], its rule's setbacks grown where the graph fill is not certified at them
/// (the pin's `make_setback_topology` with `certified_scale`, the fork's f1d81f4 and 20b1c01):
/// to the least scale on the grid of thousandths up to 2 whose fill builds, its neighbour
/// below failing ([`search_scale`], not proved least), each setback held at its most, the
/// edge's room less a quarter of its radius, or its own where that is longer. Setbacks asked
/// at the corner grow unheld and the corner is refused, naming the scale of them that builds
/// where those fit on their edges ([`FillError::SetbackTooShort`]). The fills the search builds are kept,
/// so the one taken is not built again. Beside curved faces (`curved`, the pin's
/// `grow_curved` with `Growth::trial`) the fill is the curved graph fill, each trial's
/// certified by more than its rounding (#2243), so that the fill the growth takes is
/// certified as a corner asked those setbacks would build it (its nets are the same; only
/// its certificate is stricter). At a turn, first with the ball's point held, then without;
/// beside a sharp edge, where no scale up to 2 is certified to bend one way, the n-sided patch. A round's
/// setback asked beside a sharp edge is not grown: the n-sided patch where it is not certified.
///
/// # Errors
///
/// As [`setback_fill`]; [`PlanarFillRefusal::NotCertified`] where no scale up to 2 builds.
#[allow(clippy::too_many_arguments)] // setback_fill's, and the curved corner
fn grown_fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    curved: Option<&CurvedCorner>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SetbackFill, FillError> {
    let refused = |e: &FillError| {
        curved.is_none() && (*e == NOT_CERTIFIED || matches!(e, FillError::SetbackTooShort { .. }))
    };
    let sharp = body.vertex(corner.vertex()).is_some_and(|v| {
        v.edges().any(|e| {
            !matches!(e.shape(), EdgeShape::Collapsed) && !corner.blended().contains(&e.id())
        })
    });
    let v = corner.vertex();
    let asked = corner.blended().iter().any(|&e| opts.asked(e, v).is_some());
    // a round's setback asked beside a sharp edge is kept as asked (row PF8521, ruled 12-25):
    // the fill bends one way where that is certified at it, else it is the n-sided patch, which
    // may bend both ways (row PF8821). Which of them it is, the certificate alone tells. One
    // asked of the sharp edge alone is kept too, the rounds' own growing
    if asked && sharp && curved.is_none() {
        return match setback_fill(body, plan, asks, corner, opts, budget, stop) {
            // Retry, declared, as below
            Err(e) if refused(&e) => {
                fill_bending(body, plan, asks, corner, opts, Bend::Either, budget, stop).map(again)
            }
            made => made,
        };
    }
    let mut made = growth(
        body,
        plan,
        asks,
        corner,
        opts,
        curved,
        Bend::Ball,
        budget,
        stop,
    );
    // the ball's point holds a turn's fill close to the least it may take off where its walls
    // are near flat (from about 135 degrees): the fill bends one way without it.
    // Retry, declared (row PF8521; scx's own, [`Owed::ScxRetry`] on the fill): no closed test
    // tells which corners these are, the certificates do
    if is_turn(corner) && made.as_ref().is_err_and(refused) {
        made = growth(
            body,
            plan,
            asks,
            corner,
            opts,
            curved,
            Bend::OneWay,
            budget,
            stop,
        )
        .map(again);
    }
    let nowhere = |e: &FillError| {
        refused(e)
            && !matches!(
                e,
                FillError::SetbackTooShort {
                    builds: Some(_),
                    ..
                }
            )
    };
    if sharp && made.as_ref().is_err_and(nowhere) {
        // Retry, declared, as above
        made = fill_bending(body, plan, asks, corner, opts, Bend::Either, budget, stop).map(again);
    }
    made
}

/// [`grown_fill`]'s search, each fill bending as `bend` says.
#[allow(clippy::too_many_arguments)] // setback_fill's, the curved corner and the bend
fn growth(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    curved: Option<&CurvedCorner>,
    bend: Bend,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SetbackFill, FillError> {
    let fill_at = |opts: &BlendOptions, margin: bool, budget: &mut Budget| match curved {
        Some(c) => {
            let hole = setback_hole(body, plan, asks, corner, opts, budget, stop)?;
            curved_graph(body, hole, c, margin, &mut Work { budget, stop })
        }
        None => fill_bending(body, plan, asks, corner, opts, bend, budget, stop),
    };
    let not_certified = NOT_CERTIFIED;
    match fill_at(opts, false, budget) {
        Err(e) if e == not_certified => {}
        made => return made,
    }
    let v = corner.vertex();
    // asked setbacks grow, not held at their rooms, so that the refusal names the setbacks
    // that build (the pin's `CertifiedScale` and `grow_curved` with a setback asked)
    let asked = corner.blended().iter().any(|&e| opts.asked(e, v).is_some());
    let too_short_why = if curved.is_some() {
        TooShortWhy::ConcaveFill
    } else {
        TooShortWhy::ConvexFill
    };
    // each round's most: its room less a quarter of its radius, and its rail reach where a
    // far corner cuts its round (the pin's `grow_curved` growth bounds, #13647), or its own
    // setback where that is longer
    let hole = setback_hole(body, plan, asks, corner, opts, budget, stop)?;
    // on nets, the rooms solved on the faces (row PF6266)
    let nets = if general::takes(body, plan, corner) {
        general::ends(body, plan, asks, corner, opts, budget, stop).map_err(HoleError::from)?
    } else {
        Vec::new()
    };
    let solved = |e: EdgeId| {
        let ends = curved.map_or(nets.as_slice(), |c| c.ends.as_slice());
        ends.iter().find(|x| x.set.edge == e)
    };
    let mut most = Vec::with_capacity(hole.sections.len());
    let mut rooms = Vec::with_capacity(hole.sections.len());
    // the least rail reach that holds a setback below twice it, where one does
    let mut rail_bound: Option<f64> = None;
    // asked: the scale of them at which the first reaches its rail reach
    let mut reach_scale = f64::INFINITY;
    for (section, set) in hole.sections.iter().zip(&hole.setbacks) {
        let SectionForm::Arc { radius, .. } = section.form else {
            return Err(not_certified);
        };
        // beside curved faces the room along the edge's own length (an arc's, not its chord)
        let (room, cut) = match solved(set.edge) {
            Some(end) => (end.room, end.cut),
            None => {
                room_and_cut(body, plan, asks, opts, set.edge, v).map_err(HoleError::Setback)?
            }
        };
        let chosen = set.chosen.mm();
        // where the far corner's rails cut the round, the room is the rail reach: the cut
        // less the fit margin (the pin's `gather_ends`)
        let reach = (cut > 0.0).then_some(room);
        rooms.push((chosen, room, reach.is_some()));
        let held = if asked {
            if let Some(reach) = reach.filter(|_| chosen > 0.0) {
                reach_scale = reach_scale.min((reach / chosen).max(1.0));
            }
            f64::INFINITY
        } else {
            // the room the pin's rule holds a setback in leaves out the far corner's cut
            let fit = chosen.max(room + cut - 0.25 * radius.mm());
            match reach {
                Some(reach) => {
                    let limit = chosen.max(reach);
                    if limit < 2.0 * chosen && limit <= fit {
                        rail_bound = Some(rail_bound.map_or(limit, |b: f64| b.min(limit)));
                    }
                    fit.min(limit)
                }
                None => fit,
            }
        };
        most.push((set.edge, held));
    }
    if asked && reach_scale < 2.0 {
        rail_bound = rooms
            .iter()
            .filter(|&&(_, _, cut)| cut)
            .map(|&(_, room, _)| room)
            .reduce(f64::min);
    }
    let rails_refusal = |reach: f64| FillError::SetbackUncertifiedWithinRails {
        reach: Length::from_mm(reach),
    };
    // asked setbacks grown past their rail reach are held there, all at one scale
    let held_scale = |k: f64| if asked { k.min(reach_scale) } else { k };
    let at = |k: f64, budget: &mut Budget| -> Result<BlendOptions, FillError> {
        let mut at = scaled_options(body, plan, asks, corner, opts, held_scale(k), budget, stop)?;
        for s in &mut at.setbacks {
            if let Some(&(_, m)) = most.iter().find(|(e, _)| *e == s.edge) {
                s.distance = Length::from_mm(s.distance.mm().min(m));
            }
        }
        Ok(at)
    };
    // asked setbacks are searched only up to the scale at which each still fits on its edge
    // (strictly inside its room): past that the hole is not placed, so no fill is tried
    // there; one held at its rail reach is tried there, as the pin's growth holds it
    let grid = if asked {
        let mut hi = 2000.0f64;
        for &(chosen, room, cut) in &rooms {
            if chosen > 0.0 && !cut {
                hi = hi.min((room / chosen * 1000.0).ceil() - 1.0);
            }
        }
        // the grid stays the pin's (to twice them): a scale past the rail reach tries the
        // fill held at the reach (`held_scale`), as the pin's `grow_curved` does
        if rail_bound.is_some() && (reach_scale * 1000.0).ceil() > hi {
            // a room not cut by a far corner binds first
            rail_bound = None;
        }
        // thousandths in (1000, 2000]: exact in f64, so the cast is exact
        let top = ScaleGrid::new(1000, hi.max(1000.0) as u32, 1000);
        let Some(top) = top else {
            if let Some(reach) = rail_bound {
                return Err(rails_refusal(reach));
            }
            return Err(FillError::SetbackTooShort {
                builds: None,
                why: too_short_why,
            });
        };
        top
    } else {
        ScaleGrid::THOUSANDTHS
    };
    // scales whose setbacks are all held (at their rooms or rail reach) try one and the same
    // fill: each set of setbacks is tried once, keyed by its distances
    let key =
        |o: &BlendOptions| -> Vec<f64> { o.setbacks.iter().map(|s| s.distance.mm()).collect() };
    let mut built: Vec<(Vec<f64>, BlendOptions, _)> = Vec::new();
    let mut failed: Vec<Vec<f64>> = Vec::new();
    let search = search_scale(grid, Monotone::unproven(), |k| {
        // the corner's own setbacks have just failed
        if k == 1.0 {
            return Ok(false);
        }
        let opts = at(k, budget)?;
        let tried = key(&opts);
        if built.iter().any(|(t, ..)| *t == tried) {
            return Ok(true);
        }
        if failed.contains(&tried) {
            return Ok(false);
        }
        match fill_at(&opts, true, budget) {
            Ok(fill) => {
                built.push((tried, opts, fill));
                Ok(true)
            }
            Err(
                FillError::Planar(_)
                | FillError::Curved(_)
                | FillError::Hole(HoleError::Pinched { .. }),
            ) => {
                failed.push(tried);
                Ok(false)
            }
            // asked setbacks grown past where they are placed
            Err(FillError::Hole(_)) if asked => {
                failed.push(tried);
                Ok(false)
            }
            Err(e) => Err(e),
        }
    })?;
    match search.found {
        ScaleFound::At { scale, .. } => {
            let found = key(&at(scale, budget)?);
            let scale = held_scale(scale);
            let (grown, fill) = built
                .into_iter()
                .find(|(k, ..)| *k == found)
                .map(|(_, opts, fill)| (opts, fill))
                .ok_or(defect("the grown fill"))?;
            // the grown setbacks keep every spring curve on its face and take no piece of a
            // face that holds another edge of it, or none is taken (the pin's `grow_curved`,
            // #2343 (d)): a spring off its face at these is taken to stay off at every larger
            // one, as the pin takes it
            if curved.is_some() {
                let off = match curved_setbacks(body, plan, asks, corner, &grown) {
                    Ok(Some(at)) => springs_off(body, &fill.hole, &at, stop)?,
                    _ => Some(Off::Holds(curved_face_of(&fill.hole)?)),
                };
                match off {
                    Some(Off::Leaves(face)) => {
                        return Err(FillError::Curved(CurvedFillWhy::GrownSpringLeaves {
                            face,
                            grown: scale,
                        }));
                    }
                    Some(Off::Holds(face)) => {
                        return Err(FillError::Curved(CurvedFillWhy::GrownPieceHolds {
                            face,
                            grown: scale,
                        }));
                    }
                    None => {}
                }
            }
            // setbacks asked: refused, naming the scale of them that builds where those fit
            // on their edges (the pin's `SetbackTooShort`)
            if asked {
                // one held at its rail reach fits there: the reach keeps the fit margin
                let fits = rooms.iter().all(|&(chosen, room, cut)| {
                    scale * chosen < room || (cut && scale * chosen <= room)
                });
                return Err(FillError::SetbackTooShort {
                    builds: fits.then_some(scale),
                    why: too_short_why,
                });
            }
            Ok(fill)
        }
        // none certified up to where a far corner's cut on a round's rail held the growth
        // (the pin's `SetbackUncertifiedWithinRails`, #13647)
        ScaleFound::Nowhere { .. } if rail_bound.is_some() => {
            Err(rails_refusal(rail_bound.unwrap_or(0.0)))
        }
        // asked, with no fitting scale certified: none named (the pin's either names none or
        // finds none up to twice them; scx does not build past the rooms to tell which)
        ScaleFound::Nowhere { .. } if asked && grid != ScaleGrid::THOUSANDTHS => {
            Err(FillError::SetbackTooShort {
                builds: None,
                why: too_short_why,
            })
        }
        ScaleFound::Nowhere { .. } => Err(not_certified),
    }
}

/// The first face, in the hole's order, on which a spring curve of `hole` is not proved clear
/// of every edge of the face but those at the corner's vertex (the pin's `springs_on_faces`,
/// #2343 (d), the owner's ruling B there, condition 1): by more than the corner's tolerance
/// and the edge's accuracy ([`Curve::proved_apart`], on boxes of the curves as defined). Each
/// spring starts inside its face, so it stays inside where it keeps clear of those edges; the
/// edges at the vertex are left out whole, the spring lying past their rounds' rails there.
fn spring_off_face(
    body: &Brep,
    hole: &SetbackHole,
    stop: &Stop,
) -> Result<Option<FaceId>, FillError> {
    let tol = body.resolution().approx().mm();
    let v = hole.vertex;
    for spring in &hole.springs {
        let mut faces = spring.faces.to_vec();
        faces.dedup();
        for f in faces {
            let face = body.face(f).ok_or(defect("a spring's face"))?;
            let mut seen = BTreeSet::new();
            for edge in face
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .map(scx_brep::Use::edge)
            {
                if !seen.insert(edge.id()) || edge.ends().contains(&v) {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    return Ok(Some(f));
                };
                let gap = Length::from_mm(tol + crate::chain::accuracy(body, edge));
                let apart = spring
                    .curve
                    .proved_apart(spring.over, curve, *interval, gap, stop)
                    .map_err(|_| FillError::Patch(PatchError::Stopped))?;
                if !apart {
                    return Ok(Some(f));
                }
            }
        }
    }
    Ok(None)
}

/// How many times [`largest_clear_scale`] halves the last cell of its grid at most (the
/// pin's `REFINE`: a thousandth of a setback of a metre is halved below 1e-9 in 30).
const REFINE: usize = 30;

/// What keeps a setback corner's springs from their faces ([`springs_off`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Off {
    /// A spring curve on the face may leave it ([`spring_off_face`], condition 1).
    Leaves(FaceId),
    /// The corner's piece of the face may hold another edge of it ([`pieces_hold`],
    /// condition 2).
    Holds(FaceId),
}

/// Whether the springs of `hole`, with the corner's setbacks at `curved`, keep on their faces
/// and take no piece of a face that holds another edge of it (the pin's `springs_on_faces`,
/// #2343 (d), both conditions): `None` where both hold.
fn springs_off(
    body: &Brep,
    hole: &SetbackHole,
    curved: &CurvedCorner,
    stop: &Stop,
) -> Result<Option<Off>, FillError> {
    if let Some(face) = spring_off_face(body, hole, stop)? {
        return Ok(Some(Off::Leaves(face)));
    }
    Ok(pieces_hold(body, hole, curved, stop)?.map(Off::Holds))
}

/// The face of the hole's first spring: the face named where the setbacks are not placed.
fn curved_face_of(hole: &SetbackHole) -> Result<FaceId, FillError> {
    hole.springs
        .first()
        .map(|s| s.faces[0])
        .ok_or(defect("a hole's spring"))
}

/// The first face, in the hole's order, whose piece the corner takes out ([`CornerPiece`]) holds
/// another edge or loop of it, or is not shown not to (the pin's `pieces_hold`, #2343 (d)
/// condition 2). On the face of the spring from round `a` to round `b` the piece runs from
/// the vertex along `b`'s edge to its setback point, along `b`'s end section's trace on the
/// face to its rail end ([`section_trace`]), back along the spring to `a`'s rail end, along
/// `a`'s end section's trace to its setback point and back along `a`'s edge to the vertex;
/// each other edge of the face (not at the vertex, each once) is decided against it
/// ([`CornerPiece::decide`]) with the gap the springs keep ([`spring_off_face`]). A face
/// whose piece is not made (a spring split across two faces, a side the face's plane does
/// not map, a trace not found) is named as undecided.
fn pieces_hold(
    body: &Brep,
    hole: &SetbackHole,
    curved: &CurvedCorner,
    stop: &Stop,
) -> Result<Option<FaceId>, FillError> {
    let tol = body.resolution().approx().mm();
    let v = hole.vertex;
    for spring in &hole.springs {
        let [f, g] = spring.faces;
        let Some(piece) = corner_piece(body, spring, curved, tol).filter(|_| f == g) else {
            return Ok(Some(f));
        };
        let face = body.face(f).ok_or(defect("a spring's face"))?;
        let mut others = Vec::new();
        let mut seen = BTreeSet::new();
        for edge in face
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(scx_brep::Use::edge)
        {
            if !seen.insert(edge.id()) || edge.ends().contains(&v) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Ok(Some(f));
            };
            let points = [interval.min(), interval.mid(), interval.max()]
                .map(|t| curve.point(t))
                .to_vec();
            others.push(OtherEdge {
                curve: curve.clone(),
                over: *interval,
                gap: tol + crate::chain::accuracy(body, edge),
                points,
            });
        }
        let holds = piece
            .decide(&others, stop)
            .map_err(|_| FillError::Patch(PatchError::Stopped))?;
        if holds != Holds::Clear {
            return Ok(Some(f));
        }
    }
    Ok(None)
}

/// The piece the corner takes out of the face of `spring` ([`pieces_hold`]), in the face's
/// parameter plane from the spring's ends; `None` where a side is not made.
fn corner_piece(
    body: &Brep,
    spring: &Spring,
    curved: &CurvedCorner,
    tol: f64,
) -> Option<CornerPiece> {
    let end = |e: EdgeId| curved.ends.iter().find(|c| c.set.edge == e);
    let (from, to) = (end(spring.from)?, end(spring.to)?);
    let (form, _) = curved.world_form(spring.faces[0])?;
    let [m, s] = spring.ends;
    let mut piece = CornerPiece::new(Chart::new(&form, s, m)?);
    // a round's edge from the vertex to its setback, run outward or back
    let edge = |end: &CurvedEnd| -> Option<(Curve, Extent1d, bool)> {
        let EdgeShape::Curve { curve, .. } = body.edge(end.set.edge)?.shape() else {
            return None;
        };
        let [at_vertex, at_set] = end.run;
        let over = Extent1d::new(at_vertex.min(at_set), at_vertex.max(at_set))?;
        Some((curve.clone(), over, at_vertex > at_set))
    };
    let (curve, over, inward) = edge(to)?;
    let made = piece.push_curve(&curve, over, inward, 0.0, false);
    let (net, off) = section_trace(&form, to.along, to.point, s, tol)?;
    let made = made && piece.push_net(net, off);
    let made = made && piece.push_curve(&spring.curve, spring.over, true, 0.0, true);
    let (mut net, off) = section_trace(&form, from.along, from.point, m, tol)?;
    net.reverse();
    let made = made && piece.push_net(net, off);
    let (curve, over, inward) = edge(from)?;
    let made = made && piece.push_curve(&curve, over, !inward, 0.0, false);
    made.then_some(piece)
}

/// Where a spring curve may leave its face at the corner's setbacks ([`spring_off_face`]),
/// or the corner's piece of a face may hold another edge of it ([`pieces_hold`]), the refusal
/// naming the largest common scale of them, at or above their least, at which neither does
/// (the pin's `springs_refusal`, with `largest_clear_scale`): the first thousandth at or
/// above the least, then bisection of the thousandths below 1 (every scale is tried with its
/// setbacks placed afresh; a hole or setbacks not made count as off), then the last cell
/// halved to the corner's tolerance along the longest setback. `None` where every spring is
/// clear and no piece holds an edge.
#[allow(clippy::too_many_arguments)] // the corner's and its setbacks
fn springs_refusal(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    hole: &SetbackHole,
    curved: &CurvedCorner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FillError>, FillError> {
    let Some(at_base) = springs_off(body, hole, curved, stop)? else {
        return Ok(None);
    };
    let (mut least, mut longest) = (0.0_f64, 0.0_f64);
    for s in &hole.setbacks {
        least = least.max(s.least.mm() / s.chosen.mm());
        longest = longest.max(s.chosen.mm());
    }
    let mut off = |k: f64| -> Result<bool, FillError> {
        let Ok(at) = scaled_options(body, plan, asks, corner, opts, k, budget, stop) else {
            return Ok(true);
        };
        let (Ok(h), Ok(Some(c))) = (
            setback_hole(body, plan, asks, corner, &at, budget, stop),
            curved_setbacks(body, plan, asks, corner, &at),
        ) else {
            return Ok(true);
        };
        Ok(springs_off(body, &h, &c, stop)?.is_some())
    };
    let tol = body.resolution().approx().mm();
    let clear = largest_clear_scale(least, longest, tol, &mut off)?;
    Ok(Some(FillError::Curved(match at_base {
        Off::Leaves(face) => CurvedFillWhy::SpringLeaves { face, clear },
        Off::Holds(face) => CurvedFillWhy::PieceHolds { face, clear },
    })))
}

/// The largest scale at or above `least` at which `off` is false, `off(1)` known true
/// ([`springs_refusal`]); `None` where it is true at the first thousandth at or above `least`.
fn largest_clear_scale(
    least: f64,
    longest: f64,
    tol: f64,
    mut off: impl FnMut(f64) -> Result<bool, FillError>,
) -> Result<Option<f64>, FillError> {
    let at = |i: u32| f64::from(i) / 1000.0;
    let Some(lo) = (1..1000).find(|&i| at(i) >= least) else {
        return Ok(None);
    };
    if off(at(lo))? {
        return Ok(None);
    }
    let (mut clear, mut out) = (lo, 1000);
    while out - clear > 1 {
        let mid = u32::midpoint(clear, out);
        if off(at(mid))? {
            out = mid;
        } else {
            clear = mid;
        }
    }
    let (mut clear, mut out) = (at(clear), at(out));
    for _ in 0..REFINE {
        if (out - clear) * longest <= tol {
            break;
        }
        let mid = 0.5 * (clear + out);
        if off(mid)? {
            out = mid;
        } else {
            clear = mid;
        }
    }
    Ok(Some(clear))
}

/// The corners of Gⁿ rounds the pin builds no Setback at (`classify_setback`; PF1005), from
/// the asks and the faces alone: a round beside a face that is not a plane
/// ([`FillError::BelowG2`]; the pin's setback there is circular rounds' G1 fill, smlib#85);
/// at a corner of three or more rounds and nothing else, which [`smooth_planar`] has not
/// taken, a circular round ([`FillError::UnlikeSections`]) or a size that is not one radius
/// ([`HoleError::NotCircle`]; the pin's rounds there are of a constant radius).
fn gn_refusal(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Result<(), FillError> {
    // the pin's order: the rounds, then the faces
    if corner.others().is_empty() && corner.blended().len() >= 3 {
        for &edge in corner.blended() {
            let ask = ask_of(plan, asks, edge).ok_or(defect("a round without an ask"))?;
            if ask.size.radius().is_none() {
                return Err(FillError::Hole(HoleError::NotCircle { edge }));
            }
            if !matches!(ask.section, Section::Smooth { .. }) {
                return Err(FillError::UnlikeSections { edge });
            }
        }
    }
    match curved_face(body, corner) {
        Some(face) => Err(FillError::BelowG2 { face }),
        None => Ok(()),
    }
}

/// The order-2 fill of a corner of rounds of one Gⁿ section between planes
/// ([`smooth_planar`]), proved clear of its faces. At a corner of one convexity the least
/// degree certified to bend one way ([`certify`]) is taken; where none is, the least that
/// builds, its sheet's inner edges recorded as owing that certificate
/// ([`Owed::ConvexFill`]): the pin builds that fill too, its certificate a degree preference
/// only (#13775). A corner of both convexities asks no shape beyond the fold test every fill
/// is held to.
/// Builds one `order2_fill` attempt at the setbacks given by `opts`.
fn order2_fill_at(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    work: &mut Work<'_>,
) -> Result<(SetbackHole, crate::planar_fill::PlanarFill), FillError> {
    let mut hole = hole(body, plan, asks, corner, opts, true, work.budget, work.stop)?;
    let mut memo = SectionMemo::new();
    let mut sides = Vec::with_capacity(hole.sections.len());
    for section in &mut hole.sections {
        let [face, _] = section.faces;
        let kind = ask_of(plan, asks, section.edge)
            .map(|a| a.section)
            .ok_or(defect("a round without an ask"))?;
        let section_hom = match kind {
            Section::Smooth { .. } => {
                let curve = round_section(body, section, kind, &mut memo)?.0;
                one_span(&curve)?
            }
            // A single-span exact rational quadratic arc works for any sweep < 180°,
            // including acute dihedral corners (> 120°) where Section::Circle emits 2 spans.
            Section::Circle => {
                let SectionForm::Arc { centre, .. } = section.form else {
                    return Err(FillError::Hole(HoleError::NotCircle { edge: section.edge }));
                };
                arc_bezier(centre, section.ends)
                    .ok_or(defect("a circular round section of 180 degrees or more"))?
            }
            _ => {
                return Err(FillError::UnlikeSections { edge: section.edge });
            }
        };
        sides.push(FillSide {
            section: section_hom,
            toward: -section.along,
            face: FacePlane {
                point: section.ends[0],
                normal: outward(body, face).ok_or(FillError::NotPlane { face })?,
            },
        });
    }
    let tolerance = body.resolution().approx().mm();
    let vertex = body.vertex(corner.vertex()).map(scx_brep::Vertex::point);
    let vertex = vertex.ok_or(defect("the corner's vertex"))?;
    let fill = match opts.order2_fill {
        Order2Fill::Planar => match certify::axis(&sides) {
            Some(e) => {
                let mut convex = |nets: &[HomNet], work: &mut Work<'_>| {
                    let marks = certify::sides_on_planes(&sides, nets);
                    certify::certified_convex(nets, &marks, e, work)
                };
                planar_fill(&sides, tolerance, &mut convex, work)?
            }
            None => {
                if sides.len() >= 3 && sides.iter().all(|s| s.section.len() >= 3) {
                    star_fill_g2(&sides, vertex, tolerance, work)?
                } else {
                    mvs_fill_g2(&sides, vertex, tolerance, work)?
                }
            }
        },
        // asked for by the caller: its refusal is the corner's, never the planar fill instead
        Order2Fill::MinimumVariation => {
            let fill = if sides.len() >= 3 && sides.iter().all(|s| s.section.len() >= 3) {
                star_fill_g2(&sides, vertex, tolerance, work)?
            } else {
                mvs_fill_g2(&sides, vertex, tolerance, work)?
            };
            if !fill.shaped {
                return Err(FillError::Planar(
                    PlanarFillRefusal::MinimumVariationNotCertified,
                ));
            }
            fill
        }
    };
    // Both `star_fill_g2` and `mvs_fill_g2` prove face clearance before returning `Ok`.
    if opts.order2_fill == Order2Fill::Planar
        && fill.topology == FillTopology::SetbackAndInterior
        && !clear_of_faces(&sides, &fill.nets, vertex, tolerance, work)?
    {
        return Err(FillError::Planar(PlanarFillRefusal::ReachesFace));
    }
    Ok((hole, fill))
}

fn order2_fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    work: &mut Work<'_>,
) -> Result<CornerFill, FillError> {
    needs_exact(plan, asks, corner, opts)?;
    let v = corner.vertex();
    let asked = corner.blended().iter().any(|&e| opts.asked(e, v).is_some());
    // When no setback was explicitly asked at a strongly asymmetric unequal-radius corner
    // (e.g. r=[4, 2, 1]), the default `max(1.5*r, least + 0.25*r)` leaves the smallest edge
    // pinched right next to a wide pullback (e.g. 0.25 mm vs 4.0 mm). Pre-balancing the
    // pinched edge to `0.5 * max_pb` avoids wasting seconds certifying an unsolvable sliver.
    let initial_opts: std::borrow::Cow<'_, BlendOptions> =
        if opts.order2_fill == Order2Fill::MinimumVariation && !asked {
            let base = hole(body, plan, asks, corner, opts, true, work.budget, work.stop)?;
            let mut min_pb = f64::INFINITY;
            let mut max_pb = 0.0_f64;
            for s in &base.setbacks {
                let pb = (s.chosen.mm() - s.least.mm()).max(0.0);
                min_pb = min_pb.min(pb);
                max_pb = max_pb.max(pb);
            }
            if max_pb > 3.0 * min_pb.max(1.0e-9) {
                let target_pb = 0.5 * max_pb;
                let mut balanced = opts.clone();
                balanced.setbacks.retain(|sb| {
                    !(sb.vertex == Some(v) && base.setbacks.iter().any(|s| s.edge == sb.edge))
                });
                for (s, sec) in base.setbacks.iter().zip(&base.sections) {
                    let r = match sec.form {
                        SectionForm::Arc { radius, .. } => radius.mm(),
                        _ => 0.0,
                    };
                    let (room, _) = room_and_cut(body, plan, asks, opts, s.edge, v)
                        .map_err(HoleError::Setback)?;
                    let cap = (room - 0.25 * r).max(s.chosen.mm());
                    let dist = s.chosen.mm().max(s.least.mm() + target_pb).min(cap);
                    balanced.setbacks.push(crate::SetBack {
                        edge: s.edge,
                        vertex: Some(v),
                        distance: Length::from_mm(dist),
                    });
                }
                std::borrow::Cow::Owned(balanced)
            } else {
                std::borrow::Cow::Borrowed(opts)
            }
        } else {
            std::borrow::Cow::Borrowed(opts)
        };
    let (hole, fill) = match order2_fill_at(body, plan, asks, corner, &initial_opts, work) {
        Err(FillError::Planar(
            first_why @ (PlanarFillRefusal::MinimumVariationNotCertified
            | PlanarFillRefusal::ReachesFace
            | PlanarFillRefusal::NetTurnsBack
            | PlanarFillRefusal::MayFold),
        )) if opts.order2_fill == Order2Fill::MinimumVariation && !asked => {
            // When no setback was explicitly asked at an unequal-radius or tight corner, the
            // rule's default `max(1.5*r, least + 0.25*r)` can leave the smallest edge pinched
            // right next to a wide pullback (e.g. 0.375 mm vs 7.0 mm on r=[1.5, 5, 8]).
            // Escalate through balanced pullbacks past each edge's crossing, capped at the
            // edge's available room, stopping at the first certified star.
            let base_hole = hole(body, plan, asks, corner, opts, true, work.budget, work.stop)?;
            let mut max_pb = 0.0_f64;
            let mut max_r = 0.0_f64;
            let mut info = Vec::with_capacity(base_hole.setbacks.len());
            for (s, sec) in base_hole.setbacks.iter().zip(&base_hole.sections) {
                let r = match sec.form {
                    SectionForm::Arc { radius, .. } => radius.mm(),
                    _ => 0.0,
                };
                let (room, _) =
                    room_and_cut(body, plan, asks, opts, s.edge, v).map_err(HoleError::Setback)?;
                let cap = (room - 0.25 * r).max(s.chosen.mm());
                let least = s.least.mm();
                max_pb = max_pb.max(s.chosen.mm() - least);
                max_r = max_r.max(r);
                info.push((s.edge, least, s.chosen.mm(), cap));
            }
            let targets = [0.5 * max_pb, max_pb, 1.0 * max_r, 1.5 * max_r, 2.0 * max_r];
            let mut prev_dists: Vec<f64> = info.iter().map(|x| x.2).collect();
            let mut found = None;
            for target_pb in targets {
                let next_dists: Vec<f64> = info
                    .iter()
                    .map(|&(_, least, chosen, cap)| chosen.max(least + target_pb).min(cap))
                    .collect();
                if next_dists
                    .iter()
                    .zip(&prev_dists)
                    .all(|(a, b)| (*a - *b).abs() <= 1.0e-6)
                {
                    continue;
                }
                prev_dists = next_dists.clone();
                let mut trial = opts.clone();
                trial.setbacks.retain(|sb| {
                    !(sb.vertex == Some(v) && info.iter().any(|&(e, ..)| e == sb.edge))
                });
                for (&(edge, ..), &dist) in info.iter().zip(&next_dists) {
                    trial.setbacks.push(crate::SetBack {
                        edge,
                        vertex: Some(v),
                        distance: Length::from_mm(dist),
                    });
                }
                match order2_fill_at(body, plan, asks, corner, &trial, work) {
                    Ok(ok) => {
                        found = Some(ok);
                        break;
                    }
                    Err(FillError::Planar(
                        PlanarFillRefusal::MinimumVariationNotCertified
                        | PlanarFillRefusal::ReachesFace
                        | PlanarFillRefusal::NetTurnsBack
                        | PlanarFillRefusal::MayFold,
                    )) => continue,
                    Err(e) => return Err(e),
                }
            }
            found.ok_or(FillError::Planar(first_why))?
        }
        other => other?,
    };
    let doc = Document::with_resolution(body.resolution());
    let owed = (!fill.shaped).then_some(Owed::ConvexFill);
    let FillSheet { body, faces, rims } = match fill.topology {
        FillTopology::SetbackAndInterior => sheet(&fill.surfaces, doc, owed)?,
        FillTopology::RadialStar => star_sheet(&fill.surfaces, doc, owed)?,
    };
    Ok(CornerFill {
        retried: None,
        hole,
        sheet: body,
        faces,
        rims,
        sides: Vec::new(),
    })
}

/// A one-span section's homogeneous points.
fn one_span(curve: &NurbsCurve<3>) -> Result<Vec<[f64; 4]>, FillError> {
    let points = curve.points();
    if points.len() != curve.degree() + 1 {
        return Err(defect("a section of more than one span"));
    }
    Ok(match curve.weights() {
        Some(weights) => {
            let points = points.iter().zip(weights);
            points
                .map(|(&[x, y, z], &w)| [x * w, y * w, z * w, w])
                .collect()
        }
        None => points.iter().map(|&[x, y, z]| [x, y, z, 1.0]).collect(),
    })
}

/// Refuses a Gⁿ round under a fit other than exact.
fn needs_exact(
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Result<(), FillError> {
    if opts.fit == NetFit::Exact {
        return Ok(());
    }
    for &edge in corner.blended() {
        if let Some(Section::Smooth { order, .. }) = ask_of(plan, asks, edge).map(|a| a.section) {
            let cause = NetError::ContactNeedsExact {
                fit: opts.fit,
                order,
            };
            return Err(FillError::Net { edge, cause });
        }
    }
    Ok(())
}

/// The first face of `corner`'s rounds that is not a plane, in the rounds' order and each
/// round's fin order.
fn curved_face(body: &Brep, corner: &Corner) -> Option<FaceId> {
    corner
        .blended()
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .find(|&f| {
            body.face(f)
                .is_some_and(|x| !matches!(x.surface(), Surface::Plane(_)))
        })
}

/// Puts the round's own Gⁿ section in place of `section`'s circle ([`smooth_section`]), over
/// `[0, 1]`; with it and the circle's axis.
fn round_section(
    body: &Brep,
    section: &mut HoleSection,
    smooth: Section,
    memo: &mut SectionMemo,
) -> Result<(Arc<NurbsCurve<3>>, Vec3), FillError> {
    let (Curve::Circle(circle), SectionForm::Arc { centre, radius }) =
        (&section.curve, section.form)
    else {
        return Err(FillError::Hole(HoleError::NotCircle { edge: section.edge }));
    };
    let axis = circle.frame().z().as_vec();
    let curve = smooth_section(body, section, (centre, radius), axis, smooth, memo)?;
    let curve = Arc::new(curve);
    section.curve = Curve::Nurbs(curve.clone());
    section.over = Extent1d::new(0.0, 1.0).ok_or(defect("the unit interval"))?;
    Ok((curve, axis))
}

/// The Gⁿ section of `section`'s round (direction `axis` along its edge) at the setback:
/// the round's blend between its two planes, the spine the edge's line, each rail the line
/// through its rail end along the edge in the plane's uv, the ball's radius, `smooth`; its
/// section at the station in the section's plane ([`Blend::section_at`]), from `ends[0]`
/// to `ends[1]` as the arc runs.
pub(crate) fn smooth_section(
    body: &Brep,
    section: &HoleSection,
    (centre, radius): (Point3, Length),
    axis: Vec3,
    smooth: Section,
    memo: &mut SectionMemo,
) -> Result<NurbsCurve<3>, FillError> {
    let edge = section.edge;
    let net = |cause| FillError::Net { edge, cause };
    let mut supports = Vec::with_capacity(2);
    for (end, face) in section.ends.into_iter().zip(section.faces) {
        let Some(Surface::Plane(plane)) = body.face(face).map(|x| x.surface().clone()) else {
            return Err(FillError::NotPlane { face });
        };
        let f = plane.frame();
        let (o, x, y, z) = (f.origin(), f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
        let uv = Point2::new((end - o).dot(x), (end - o).dot(y));
        let rail = Line2::new(uv, Vec2::new(axis.dot(x), axis.dot(y)))
            .map_err(|_| defect("a rail along the edge"))?;
        let side = if (centre - end).dot(z) > 0.0 {
            Side::Front
        } else {
            Side::Back
        };
        supports.push(Support::new(
            Arc::new(Surface::Plane(plane)),
            side,
            Curve2::Line(rail),
        ));
    }
    let [s0, s1] = <[Support; 2]>::try_from(supports).map_err(|_| defect("two supports"))?;
    // the edge's point in the section's plane: from the first rail end along its plane,
    // square to the edge, to the second plane (through the second rail end)
    let [p, q] = section.ends;
    let [n0, n1] = section.faces.map(|f| plane_normal(body, f));
    let (n0, n1) = (n0?, n1?);
    let u = axis.cross(n0);
    let foot = p + u * ((q - p).dot(n1) / u.dot(n1));
    let spine = Line::new(foot, axis).map_err(|_| defect("the section's spine"))?;
    let blend = Blend::new(
        [s0, s1],
        Curve::Line(spine),
        BallSize::Constant(radius),
        smooth,
    )
    .map_err(|_| defect("the round's blend"))?;
    let station = blend
        .station_in(0.0, &mut StationCache::new())
        .map_err(|e| net(NetError::Station(e)))?;
    let curve = blend
        .section_at(&station, memo)
        .map_err(|e| net(NetError::Section(e)))?;
    Ok(curve.curve().clone())
}

/// What lies across a section's side of the fill: an arc's round, the cylinder about the
/// ball's centre along the edge; a chord's chamfer, its plane (row `BL14g`).
pub(crate) fn section_neighbour(section: &HoleSection) -> Result<Neighbour, FillError> {
    match (section.form, &section.curve) {
        (SectionForm::Arc { centre, .. }, Curve::Circle(circle)) => Ok(Neighbour::Cylinder {
            origin: centre,
            axis: circle.frame().z().as_vec(),
        }),
        (SectionForm::Chord { normal, .. }, Curve::Line(_)) => Ok(Neighbour::Plane { normal }),
        // a law round's parallel (row `PF1244`): its cone, which the parallel runs round
        (
            SectionForm::Cone {
                origin,
                axis,
                radius,
                slope,
            },
            Curve::Circle(_),
        ) => Ok(Neighbour::Cone {
            origin,
            axis,
            radius,
            slope,
        }),
        _ => Err(FillError::Hole(HoleError::NotCircle { edge: section.edge })),
    }
}

/// A defect of the fill's own construction.
pub(crate) const fn defect(why: &'static str) -> FillError {
    FillError::Patch(PatchError::Defect { why })
}

/// A spring's sides of the fill, each with what lies across it ([`spring_side`]); across a
/// sharp edge between two rounds ([`SpringForm::Crease`], rows `BL14f`, `PF5177`) its two
/// halves, each the parabola on its own face with that face's plane across it, meeting in a
/// cusp at the edge's cut: the fill is tangent to each face up to the cut, where the sharp
/// edge ends.
pub(crate) fn spring_sides(
    body: &Brep,
    spring: &Spring,
) -> Result<Vec<(PatchSide, Neighbour)>, FillError> {
    let SpringForm::Crease {
        inner: [a, b], at, ..
    } = spring.form
    else {
        return Ok(vec![spring_side(body, spring)?]);
    };
    let [p, q] = spring.ends;
    let half = |controls: [Point3; 3], k: usize| -> Result<_, FillError> {
        let curve = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
                .map_err(|_| defect("a crease half's knots"))?,
            controls.iter().map(|x| x.to_array()).collect(),
            None,
        )
        .map_err(|_| defect("a crease half's curve"))?;
        let over = Extent1d::new(0.0, 1.0).ok_or(defect("a crease half's interval"))?;
        Ok((
            PatchSide::new(Curve::Nurbs(Arc::new(curve)), over),
            Neighbour::Plane {
                normal: spring_normal(body, spring, k)?,
            },
        ))
    };
    Ok(vec![half([p, a, at], 0)?, half([at, b, q], 1)?])
}

/// A spring's side of the fill and what lies across it: its face's plane (a crease, two
/// sides, is [`spring_sides`]').
pub(crate) fn spring_side(
    body: &Brep,
    spring: &Spring,
) -> Result<(PatchSide, Neighbour), FillError> {
    match spring.form {
        SpringForm::Crease { .. } => Err(defect("a crease spring is two sides")),
        // on a curved face (#2343): the face itself, which the side runs on any way
        SpringForm::Curved { face } => Ok((
            PatchSide::new(spring.curve.clone(), spring.over),
            match face {
                CurvedFace::Round {
                    origin,
                    axis,
                    radius,
                    slope,
                } => Neighbour::Cone {
                    origin,
                    axis,
                    radius,
                    slope,
                },
                CurvedFace::Sphere { centre, .. } => Neighbour::Sphere { centre },
            },
        )),
        _ => Ok((
            bezier(spring)?,
            Neighbour::Plane {
                normal: spring_normal(body, spring, 0)?,
            },
        )),
    }
}

/// The spring as its Bezier over `[0, 1]` ([`Spring::controls`], [`Spring::weights`]): the
/// parabola `P, X, Q` itself, a join's cubic, or a law hole's rail-rail interpolant.
fn bezier(spring: &Spring) -> Result<PatchSide, FillError> {
    let controls: Vec<[f64; 3]> = spring.controls().iter().map(|p| p.to_array()).collect();
    let degree = controls.len().saturating_sub(1);
    let mut knots = vec![0.0; degree + 1];
    knots.resize(2 * (degree + 1), 1.0);
    let knots =
        KnotVector::new(degree, knots).map_err(|e| FillError::Patch(PatchError::Compatible(e)))?;
    let curve = NurbsCurve::new(knots, controls, spring.weights())
        .map_err(|e| FillError::Patch(PatchError::Compatible(e)))?;
    let unit = Extent1d::new(0.0, 1.0).ok_or(FillError::Patch(PatchError::Defect {
        why: "the unit interval",
    }))?;
    Ok(PatchSide::new(Curve::Nurbs(Arc::new(curve)), unit))
}

/// The normal of the face of `spring`'s half `k` along it: the one proved on a net
/// ([`Spring::normals`]), else the plane's.
pub(crate) fn spring_normal(body: &Brep, spring: &Spring, k: usize) -> Result<Vec3, FillError> {
    match (spring.normals.get(k), spring.faces.get(k)) {
        (Some(Some(n)), _) => Ok(*n),
        (_, Some(&f)) => plane_normal(body, f),
        _ => Err(defect("a spring's half")),
    }
}

/// The normal of a plane face.
fn plane_normal(body: &Brep, face: FaceId) -> Result<Vec3, FillError> {
    let x = body.face(face).ok_or(FillError::NotPlane { face })?;
    match x.surface() {
        Surface::Plane(p) => Ok(Vec3::from(p.normal(Point2::new(0.0, 0.0)))),
        _ => Err(FillError::NotPlane { face }),
    }
}

/// The least scale on `grid` of the setbacks at `corner` under `opts` at which the hole has a
/// fill that builds and is G1 ([`setback_fill`], [`SetbackFill::is_g1`]): `BL14a`'s
/// [`search_scale`] with that predicate as it is. A pinched hole, or a graph fill refused
/// ([`FillError::Planar`]), fails the predicate. G1 is not proved monotone in
/// the scale, so the answer is [`ScaleClaim::Unproven`](crate::ScaleClaim::Unproven) unless
/// the grid's first scale holds.
///
/// # Errors
///
/// Any [`setback_fill`] error but [`HoleError::Pinched`] and [`FillError::Planar`], at the
/// first scale it meets.
#[allow(clippy::too_many_arguments)] // the corner's inputs, the grid and the limits
pub fn g1_scale(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    grid: ScaleGrid,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ScaleSearch, FillError> {
    // read once, for every scale of the search
    let asks = &*crate::touching::as_balls(asks, budget, stop)
        .map_err(|e| FillError::Hole(HoleError::Setback(e.into())))?;
    search_scale(grid, Monotone::unproven(), |k| {
        let at = scaled_options(body, plan, asks, corner, opts, k, budget, stop)?;
        match setback_fill(body, plan, asks, corner, &at, budget, stop) {
            Ok(fill) => Ok(fill.is_g1()),
            Err(FillError::Hole(HoleError::Pinched { .. }) | FillError::Planar(_)) => Ok(false),
            Err(e) => Err(e),
        }
    })
}

impl scx_brep::Located for FillError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Hole(c0) => c0.loci(),
            Self::NotPlane { face } | Self::BelowG2 { face } => face.loci(),
            Self::Patch(c0) => c0.loci(),
            Self::Net { edge, .. } | Self::UnlikeSections { edge } | Self::TangentOnly { edge } => {
                edge.loci()
            }
            Self::Curved(c0) => c0.loci(),
            Self::BallUnread(c0) => c0.loci(),
            Self::LawNotG1 { vertex }
            | Self::ConvexNxNNotG1 { vertex }
            | Self::ConvexNxNNotOneToOne { vertex }
            | Self::RollingBall { vertex, .. }
            | Self::Setback { vertex, .. } => vertex.loci(),
            Self::Planar(..)
            | Self::SetbackTooShort { .. }
            | Self::SetbackUncertifiedWithinRails { .. } => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests;
