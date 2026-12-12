// Written for solidcorex. Apache-2.0.
//! [`patch_edges`]: the hole of a body bounded by the edges picked, patched (research 88
//! PT32, the pin's kernel `patch_edges`, `patch_edges_with` and `patch_edges_report`).
//!
//! Each pick is a point; the edge it picks is the body's edge nearest it within a reach of a
//! twentieth of the body's size (its box's diagonal) and a micrometre, found by each edge
//! curve's closest point over the edge's interval (a NURBS curve's a certified search; an
//! analytic curve's foot outside the interval gives way to the nearer end, exact for a line
//! or an arc and for another conic the nearest unless a second foot lies inside), where the
//! pin samples 33 points along each edge. The picks are validated as the pin's: one to 10,000 of them, every one
//! finite; a crown in `[MIN_CROWN, MAX_CROWN]`; at most 10,000 continuity picks and
//! [`MAX_FILL_POINTS`] points, all finite; each continuity pick on an edge of the loop. The
//! edges then go to [`scx_repair::patch_loop`], which refuses edges that are not one loop
//! by name, patches a loop of edges not all open (a solid's rim) alone, a new sheet at G0
//! as the pin's `patch_edges` does (row PF2701), and patches a hole with the faces round it
//! ([`scx_repair`]'s module notes):
//! a plane, a Coons or n-sided patch, with G1 asked the n-sided patch made tangent to the
//! planes and cylinders round it, and with G2 the pin's curvature-matching fill (or a typed
//! refusal where no grid meets its tolerances). Points to pass through, at G0, G1 or G2, go
//! to the same matched fill (row PF1797, [`scx_make::fill_matched`]): one height field over
//! the loop's plane through each point within the fill's tolerance, else a typed refusal.
//! A patch that closes the body's last hole gives a solid, proved at the exit
//! ([`crate::exit_since`]); one that leaves open edges (a sheet tube capped at one end, a
//! rim patched alone) gives the sheet, as the pin does, unproved: a sheet has no contract
//! ([`Filled`], row PF3221).
//!
//! A crown at G1 or G2 takes the pin's general fill whatever the loop ([`scx_make::iso_fill`],
//! PF1848), crowned along its own normals clear of the rows its sides hold; at G0 through
//! points it is refused as the pin refuses it; at G0 with none (the pin's
//! `patch_edges_crowned`) a planar loop is its plane, any other the height field crowned
//! ([`scx_repair::patch_loop`]).
//!
//! G3 and G4 take the pin's general fill whatever the loop ([`scx_make::iso_fill`], row
//! PF3029), each face beside the loop read as its height jet to the order asked and held
//! best-effort, as tightly as the finest space allows; what it reached is reported in
//! [`scx_repair::Hole::iso`] (sampled); a loop its layouts do not take is refused by name.
//!
//! What the pin's general fill does beyond that is refused by name as unsupported, the work
//! Open in 88 PT32 as built: points to pass through on a loop that
//! bounds no height field and that the general fill's layouts do not take, and orders that
//! differ edge to edge.

use core::fmt;
use std::borrow::Cow;

use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape};
use scx_check::Contacts;
use scx_curve::CurveError;
use scx_curve::Inversion;
use scx_make::{PatchError, PatchUnsupported};
use scx_num::error::ErrorKind;
use scx_num::vector3d::Point3;
use scx_repair::{Hole, PatchCause, RepairCause, RepairDefect, RepairError, patch_loop};
use scx_stitch::open_edges;

use crate::error::Feature;
use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::exit::{Featured, exit_since};

/// The most edges picked, the pin's.
pub const MAX_PICKS: usize = 10_000;
/// The least crown, the pin's.
pub const MIN_CROWN: f64 = scx_make::MIN_CROWN;
/// The greatest crown, the pin's.
pub const MAX_CROWN: f64 = scx_make::MAX_CROWN;
/// The most points a patch passes through, the pin's.
pub const MAX_FILL_POINTS: usize = scx_make::MAX_FILL_POINTS;

/// How a patch meets the face beside an edge, the pin's orders.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Continuity {
    /// Position.
    G0,
    /// Tangent planes.
    G1,
    /// Curvature. The matched fill's, or, where the general fill takes the loop (a crown, or
    /// points), its `jumps[2]` read at the stations (sampled, `Owed::IsoOrderJump`).
    G2,
    /// The curvature's rate of change, held best-effort at the fill's stations and reported
    /// in [`scx_repair::Hole::iso`] (sampled), not refused on a miss.
    G3,
    /// That rate's, held and reported as [`Continuity::G3`].
    G4,
}

impl fmt::Display for Continuity {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::G0 => "G0",
            Self::G1 => "G1",
            Self::G2 => "G2",
            Self::G3 => "G3",
            Self::G4 => "G4",
        })
    }
}

/// What a patch is asked to meet, the pin's `PatchSpec`.
#[derive(Debug, Clone, PartialEq)]
pub struct PatchSpec {
    /// The order at every edge of the loop not picked in `edges`.
    pub continuity: Continuity,
    /// Edges picked by a point on each, with their own order.
    pub edges: Vec<(Point3, Continuity)>,
    /// Points the patch passes through.
    pub points: Vec<Point3>,
    /// The patch's fullness, a fraction of the loop's size.
    pub crown: f64,
}

impl Default for PatchSpec {
    fn default() -> Self {
        Self {
            continuity: Continuity::G0,
            edges: Vec::new(),
            points: Vec::new(),
            crown: 0.0,
        }
    }
}

/// Why [`patch_edges`] gave no body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FillCause {
    /// No edge, or more than [`MAX_PICKS`], picked.
    Picks {
        /// How many.
        count: usize,
    },
    /// The crown is outside `[MIN_CROWN, MAX_CROWN]` or not a number.
    Crown {
        /// The crown given.
        crown: f64,
    },
    /// More than [`MAX_PICKS`] continuity picks, or one not finite.
    EdgePicks {
        /// How many.
        count: usize,
    },
    /// More than [`MAX_FILL_POINTS`] points, or one not finite.
    Points {
        /// How many.
        count: usize,
    },
    /// No edge within reach of the pick.
    NoEdgeAt {
        /// The pick.
        at: Point3,
    },
    /// An edge's closest point to a pick was not found.
    Nearest {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: CurveError,
    },
    /// A continuity pick is on no edge of the loop.
    NotOnLoop {
        /// The pick.
        at: Point3,
    },
    /// The edges' orders differ; one order for the loop has a fill here.
    MixedOrders,
    /// Points to pass through on a loop that bounds no height field over its plane, or beside
    /// a face standing along that plane's normal, other than four sides meeting at corners:
    /// the pin's general fill's other layouts there have no port yet (row PF1799 ports the
    /// four-sided one).
    ThroughPoints {
        /// How many.
        count: usize,
    },
    /// The hole was not patched.
    Patch(RepairError),
}

impl Caused for FillCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Picks { .. }
            | Self::Crown { .. }
            | Self::EdgePicks { .. }
            | Self::Points { .. }
            | Self::NoEdgeAt { .. }
            | Self::NotOnLoop { .. } => ErrorKind::Refused,
            Self::MixedOrders | Self::ThroughPoints { .. } => ErrorKind::Unsupported,
            Self::Nearest { cause, .. } => cause.kind(),
            Self::Patch(cause) => cause.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Picks { .. } => "fill_picks",
            Self::Crown { .. } => "fill_crown",
            Self::EdgePicks { .. } => "fill_edge_picks",
            Self::Points { .. } => "fill_points",
            Self::NoEdgeAt { .. } => "fill_no_edge_at",
            Self::Nearest { cause, .. } => cause.name(),
            Self::NotOnLoop { .. } => "fill_not_on_loop",
            Self::MixedOrders => "fill_mixed_orders",
            Self::ThroughPoints { .. } => "fill_through_points",
            Self::Patch(cause) => cause.name(),
        }
    }
}

impl fmt::Display for FillCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Picks { count } => write!(
                f,
                "pick the edges of a closed loop: {count} picks, one to {MAX_PICKS}"
            ),
            Self::Crown { crown } => write!(
                f,
                "a patch's crown must be between {MIN_CROWN} and {MAX_CROWN}, not {crown}"
            ),
            Self::EdgePicks { count } => write!(
                f,
                "pick at most {MAX_PICKS} edges, each by a finite point, for their continuity \
                 ({count} picked)"
            ),
            Self::Points { count } => write!(
                f,
                "a patch passes through at most {MAX_FILL_POINTS} finite points ({count} given)"
            ),
            Self::NoEdgeAt { .. } => write!(f, "no edge within reach of the pick"),
            Self::Nearest { cause, .. } => write!(f, "the picked edge: {cause}"),
            Self::NotOnLoop { .. } => {
                write!(f, "a continuity pick is not on an edge of the loop")
            }
            Self::MixedOrders => {
                f.write_str("not supported yet: a patch meeting its faces in different orders")
            }
            Self::ThroughPoints { count } => {
                write!(f, "not supported yet: a patch through {count} points")
            }
            Self::Patch(cause) => write!(f, "the hole was not patched: {cause}"),
        }
    }
}

impl std::error::Error for FillCause {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Nearest { cause, .. } => Some(cause),
            Self::Patch(cause) => Some(cause),
            _ => None,
        }
    }
}

/// A patched body and its hole.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Patch {
    /// The body; its changes name the patch's faces as made.
    pub body: Filled,
    /// The hole: its edges in loop order, the fill, the faces and the joins measured.
    pub hole: Hole,
}

/// What a patch made of the body ([`patch_edges`]).
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum Filled {
    /// The patch closed the body's last hole: a solid, proved at the exit.
    Solid(Featured<PatchCause>),
    /// Open edges are left: a sheet, as a stitch of sheets returns it (records consistent,
    /// no contract: a sheet bounds no material). A sheet with another hole (a tube capped at
    /// one end), or a rim patched alone.
    Sheet(Done<PatchCause>),
}

impl Filled {
    /// The solid, when the patch closed the body.
    #[must_use]
    pub const fn solid(&self) -> Option<&Featured<PatchCause>> {
        match self {
            Self::Solid(f) => Some(f),
            Self::Sheet(_) => None,
        }
    }

    /// The report.
    #[must_use]
    pub const fn report(&self) -> &Report<PatchCause> {
        match self {
            Self::Solid(f) => &f.report,
            Self::Sheet(d) => &d.report,
        }
    }
}

impl Outcome for Filled {
    fn body(&self) -> &Brep {
        match self {
            Self::Solid(f) => f.body.body(),
            Self::Sheet(d) => &d.body,
        }
    }

    fn changes(&self) -> Cow<'_, Changes> {
        match self {
            Self::Solid(f) => Cow::Borrowed(&f.changes),
            Self::Sheet(d) => Cow::Borrowed(&d.changes),
        }
    }

    fn into_body(self) -> Brep {
        match self {
            Self::Solid(f) => f.body.into_body(),
            Self::Sheet(d) => d.body,
        }
    }
}

type Error = FeatureError<FillCause>;

fn fail(stage: Stage, cause: FillCause) -> Error {
    FeatureError::Op {
        step: StepName::new(Feature::Fill, stage),
        cause,
    }
}

/// `body`'s hole bounded by the edges picked by `at`, patched to meet its faces as `spec`
/// asks (module notes). The pin's `patch_edges_report`; `PatchSpec::default()` is its
/// `patch_edges`.
///
/// # Errors
///
/// At [`Stage::Params`], [`FillCause::Picks`], [`FillCause::Crown`],
/// [`FillCause::EdgePicks`] and [`FillCause::Points`] for a spec out of range,
/// [`FillCause::NoEdgeAt`] and [`FillCause::NotOnLoop`] for picks off the edges, and the
/// unsupported [`FillCause::MixedOrders`]; at [`Stage::Select`], [`FillCause::Nearest`]; at [`Stage::Make`],
/// [`FillCause::Patch`] with [`scx_repair::patch_loop`]'s causes, and the unsupported
/// [`FillCause::ThroughPoints`] for points on a loop the matched fill cannot take; the
/// contract at the exit when the patch closes the body.
pub fn patch_edges(
    body: &Brep,
    at: &[Point3],
    spec: &PatchSpec,
    cx: &mut Cx<'_>,
) -> Result<Patch, Error> {
    let params = |cause| fail(Stage::Params, cause);
    if at.is_empty() || at.len() > MAX_PICKS {
        return Err(params(FillCause::Picks { count: at.len() }));
    }
    // A range test also throws out NaN.
    if !(MIN_CROWN..=MAX_CROWN).contains(&spec.crown) {
        return Err(params(FillCause::Crown { crown: spec.crown }));
    }
    if spec.edges.len() > MAX_PICKS || spec.edges.iter().any(|(p, _)| !p.is_finite()) {
        return Err(params(FillCause::EdgePicks {
            count: spec.edges.len(),
        }));
    }
    if spec.points.len() > MAX_FILL_POINTS || spec.points.iter().any(|p| !p.is_finite()) {
        return Err(params(FillCause::Points {
            count: spec.points.len(),
        }));
    }
    let reach = body.bounding_box().map_or(0.0, |b| b.size().length()) * 0.05 + 1e-6;
    let mut picked: Vec<EdgeId> = Vec::with_capacity(at.len());
    for &p in at {
        let e = nearest_edge(body, p, reach, cx)?;
        if !picked.contains(&e) {
            picked.push(e);
        }
    }
    // Each edge's order, the last pick of it standing, as the pin's.
    let mut orders = vec![spec.continuity; picked.len()];
    for &(p, g) in &spec.edges {
        let e = nearest_edge(body, p, reach, cx)?;
        let slot = picked
            .iter()
            .position(|&x| x == e)
            .and_then(|k| orders.get_mut(k))
            .ok_or_else(|| params(FillCause::NotOnLoop { at: p }))?;
        *slot = g;
    }
    let order = orders.first().copied().unwrap_or(spec.continuity);
    if orders.iter().any(|&g| g != order) {
        return Err(params(FillCause::MixedOrders));
    }
    let continuity = match order {
        Continuity::G0 => scx_repair::Continuity::G0,
        Continuity::G1 => scx_repair::Continuity::G1,
        Continuity::G2 => scx_repair::Continuity::G2,
        Continuity::G3 => scx_repair::Continuity::G3,
        Continuity::G4 => scx_repair::Continuity::G4,
    };
    let patched =
        patch_loop(body, &picked, continuity, &spec.points, spec.crown, cx).map_err(|e| {
            let count = spec.points.len();
            let cause = if count > 0 && beyond_height_field(&e) {
                FillCause::ThroughPoints { count }
            } else {
                FillCause::Patch(e)
            };
            fail(Stage::Make, cause)
        })?;
    let hole = patched.holes.into_iter().next().ok_or_else(|| {
        fail(
            Stage::Make,
            FillCause::Patch(RepairError::Defect(RepairDefect::Draft)),
        )
    })?;
    // The repair closed the body (its closing stitch oriented it as a solid) exactly when
    // no open edge is left: its own test, read once. Only a closed body has a contract to
    // prove; a sheet with a hole left, or a rim's patch alone, is returned as the pin returns
    // it (row PF3221).
    let body = if open_edges(&patched.done.body).is_empty() {
        Filled::Solid(exit_since(
            Feature::Fill,
            body,
            patched.done,
            cx,
            Contacts::Refused,
        )?)
    } else {
        Filled::Sheet(patched.done)
    };
    Ok(Patch { body, hole })
}

/// Whether the matched fill refused the loop as no height field, or a face beside it as
/// standing along the plane's normal: where points need the pin's general fill (PF1799).
fn beyond_height_field(e: &RepairError) -> bool {
    matches!(
        e,
        RepairError::Cause(RepairCause::Patch(PatchCause::Patch {
            cause: PatchError::Unsupported(
                PatchUnsupported::NotHeightField | PatchUnsupported::StandsAlong
            ),
            ..
        }))
    )
}

/// The edge of `body` nearest `p` within `reach`, by each edge curve's closest point over
/// its interval; the first in edge order on a tie.
fn nearest_edge(body: &Brep, p: Point3, reach: f64, cx: &mut Cx<'_>) -> Result<EdgeId, Error> {
    if !p.is_finite() {
        return Err(fail(Stage::Params, FillCause::NoEdgeAt { at: p }));
    }
    let mut budget = cx.budget();
    let mut best: Option<(f64, EdgeId)> = None;
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let foot = curve
            .invert_within(p, Some(interval), &mut budget, cx.stop)
            .map_err(|cause| {
                fail(
                    Stage::Select,
                    FillCause::Nearest {
                        edge: e.id(),
                        cause,
                    },
                )
            })?;
        // An analytic kind's foot outside the interval is its own, not moved to an end: the
        // nearer end is then the nearest point of a line or an arc, the distance unimodal
        // in the parameter on each side of the foot (module notes for the other conics).
        let d = match foot {
            Inversion::Inside(f) => f.distance,
            Inversion::Outside(_) => [interval.min(), interval.max()]
                .map(|t| (curve.point(t) - p).length())
                .into_iter()
                .fold(f64::INFINITY, f64::min),
        };
        if best.is_none_or(|(bd, _)| d < bd) {
            best = Some((d, e.id()));
        }
    }
    best.filter(|(d, _)| *d <= reach)
        .map(|(_, e)| e)
        .ok_or_else(|| fail(Stage::Params, FillCause::NoEdgeAt { at: p }))
}
