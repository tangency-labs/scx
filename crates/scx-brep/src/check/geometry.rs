// Written for solidcorex. Apache-2.0.
//! The cheap geometry check (research 60 V1, 63 D10): at a fixed set of samples per edge and
//! per use, the geometry fits the structure within the recorded accuracies.
//!
//! - Edges, in id order: each curve's ends lie within its vertices' balls (the pin's Edge
//!   16, 17), and the curve is longer than its own accuracy (Edge 7).
//! - Faces, in id order, each loop and use in order:
//!   - each use's lifted ends lie within its vertices' balls;
//!   - each sample lies in the surface's domain, and lifts onto the edge's curve (onto the
//!     vertex, for a collapsed edge);
//!   - no pcurve jumps across a period (Edgeuse 7): a step of its regular samples that far
//!     apart is halved until followed, each new sample on the edge, else a jump;
//!   - at a pole, a pcurve only arrives or leaves: no run along the pole's line (Edgeuse
//!     20, the dog-leg) and no pass through it inside the use (Face 24);
//!   - each loop is closed in uv, so a seam is an edge and a pole's line is a collapsed
//!     edge's pcurve, and turns the way its place in the face says;
//!   - the loops cover no place twice across a period of a closed direction, past the zone.
//!
//! Distances add (truth, and the pin's `tau_e + tau_v`): a curve end is within its edge's
//! reach of the true end and the vertex point within its own reach of the same place, so
//! the two are within the sum. A reach is the recorded accuracy, or the resolution's zone
//! where none is recorded (`None` means within the resolution, 01 §4.1).

use core::cmp::Ordering;
use std::cell::OnceCell;
use std::collections::BTreeSet;
use std::sync::Arc;
use std::sync::OnceLock;

use scx_curve::{AngleAxis, Curve2};
use scx_num::cert::{Basis, Recorded};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::tol::least_apart_along;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{Collapse, CollapseCause, NurbsSurfaceError, ParamAxis};
use scx_surface::{Definition, Pole, Surface};

use super::{Sel, each};
use crate::boundary::{Boundary, part_work, undone_work};
use crate::content::{BLOCK, Pay};
use crate::finish::GeometryCause;
use crate::id::{EdgeId, FaceId, VertexId};
use crate::paying::{READ_PER_UNIT, net, uses};
use crate::pcurve::shifted;
use crate::record::{EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, UseGeom};
use crate::tables::Tables;

/// Segments per edge and per use: `SEGMENTS + 1` samples, the ends exact.
pub(crate) const SEGMENTS: usize = 8;

/// Consecutive samples this fraction of a period apart in a closed direction are a jump
/// (the pin's Edgeuse 7 threshold, on its control points).
const JUMP: f64 = 0.9;

/// The most pieces [`pole_pass`] examines for one use and one pole: a cap on its work, not
/// a tolerance. The SolidCraft census uses passing near a pole (PF2707) clear in at most 8;
/// past the cap the use is refused as passing the pole, so the cap only ever refuses.
const POLE_PIECES: usize = 256;

/// Probes toward an end at a pole, at `2^-1` to `2^-PROBES` of the interval from it: a
/// dog-leg shorter than an eighth of the use falls between the regular samples.
const PROBES: usize = 10;

/// The slack, relative to the period, on the span of a face's loops in a closed direction:
/// the rounding of a pcurve's ends at a seam, not a distance.
const WRAP_SLACK: f64 = 1e-9;

/// The points and speeds [`near_domain`] evaluates at most for one point, and [`closure`] for one joint
/// open by more than its speed tells.
const JOINT_POINTS: usize = 8;

/// What a row of an edge's or a use's samples comes to: a unit for each point of a curve or a surface
/// that `stores` poles, and one for each [`READ_PER_UNIT`] begun of any other, whose points take
/// some hundredths of a microsecond each.
///
/// One unit a point at every degree: at 31, the highest, it takes some 11,000 instructions on a curve and
/// up to 39,000 on a net (3 to 5 us), at degree 3 some 500 and 2,000, and a unit stands for 1 to 18 us
/// ([`Budget`](scx_num::budget::Budget)).
const fn row(stores: bool) -> usize {
    let points = SEGMENTS + 1;
    if stores {
        points
    } else {
        points.div_ceil(READ_PER_UNIT)
    }
}

/// [`row`] on `edge`; nothing on a collapsed one, which has no curve.
const fn edge_row(edge: &EdgeGeom) -> usize {
    match &edge.shape {
        EdgeShape::Curve { curve, .. } => row(matches!(curve, scx_curve::Curve::Nurbs(_))),
        EdgeShape::Collapsed => 0,
    }
}

/// What one enclosure of `surface` over `uv` comes to: for a net a unit for each 16 control points of each
/// patch it meets, for any other kind one and one for each [`READ_PER_UNIT`] of the numbers its definition
/// reads there.
fn boxed(surface: &Surface, uv: Option<Extent2d>) -> usize {
    let Some(uv) = uv else {
        return 1;
    };
    let net = match surface {
        Surface::Nurbs(_) => true,
        Surface::Procedural(p) => p.exact_shared_net().is_some(),
        _ => return 1,
    };
    if net {
        usize::try_from(surface.partials_units(uv)).unwrap_or(usize::MAX)
    } else {
        1 + surface.box_work(uv) / READ_PER_UNIT
    }
}

/// What a joint from `end` to `start` is held to at most ([`joint_by`], [`along_collapsed`]), once its gap
/// is past the larger speed's reach: its points, its net's lines, and the surface enclosed between the two,
/// and the other way round a closed net.
fn joint_work(surface: &Surface, end: Point2, start: Point2) -> usize {
    (JOINT_POINTS + net(surface) / READ_PER_UNIT)
        .saturating_add(boxed(surface, Extent2d::hull([end, start])).saturating_mul(2))
}

/// The poles and knots of a use's image, which a compare with another goes through.
fn stored(u: &EdgeUse) -> usize {
    match &u.geom {
        UseGeom::Pcurve { curve, .. } => crate::boundary::poles(curve),
        UseGeom::Point(_) => 0,
    }
}

/// Pays for a pass over `entries`: a unit for each [`READ_PER_UNIT`] begun.
fn pass<E>(entries: usize, pay: &mut Pay<'_, E>) -> Result<(), E> {
    pay(entries.div_ceil(READ_PER_UNIT))
}

/// How far an entity may stand from what it stands for.
pub(super) fn reach(recorded: Option<&Arc<Recorded>>, res: Resolution) -> f64 {
    reach_over(recorded, res.zone())
}

/// [`reach`] at the coincidence distance `zone`.
pub(crate) fn reach_over(recorded: Option<&Arc<Recorded>>, zone: Length) -> f64 {
    let zone = zone.mm();
    recorded.map_or(zone, |r| r.acc.length().mm().max(zone))
}

/// The least distance within which the check reads a use's end as at a surface's pole: the
/// use's budget plus its edge's (`rb + re` in [`use_check`]'s call of [`pole_check`]), each
/// at least the zone, so two zones when neither carries a recorded accuracy above it. A
/// pcurve ending nearer a pole than this runs along the pole's line as far as the check can
/// tell, which it reads as a dog-leg; a constructor keeps such a use off the pole.
pub fn least_pole_reach(res: Resolution) -> f64 {
    2.0 * reach(None, res)
}

/// `SEGMENTS + 1` parameters evenly across `over`, its ends exact.
pub(crate) fn params(over: Extent1d) -> [f64; SEGMENTS + 1] {
    let (lo, hi) = (over.min(), over.max());
    let mut ts = [0.0; SEGMENTS + 1];
    for (k, t) in ts.iter_mut().enumerate() {
        *t = match k {
            0 => lo,
            SEGMENTS => hi,
            _ => lo + (hi - lo) * (k as f64 / SEGMENTS as f64),
        };
    }
    ts
}

fn dist(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

/// The surface's speeds `(|S_u|, |S_v|)` at `uv`.
fn speeds(surface: &Surface, uv: Point2) -> (f64, f64) {
    let jet = surface.jet::<1>(uv, [Approach::Above; 2]);
    let len = |d: Option<Vec3>| d.map_or(0.0, Vec3::length);
    (len(jet.get(1, 0)), len(jet.get(0, 1)))
}

/// Whether a loop's joint from `end` to `start` holds within `budget` (3-D) away from any
/// pole: the two lifted points within `budget`, and the joint's image too: each direction's
/// gap taken to 3-D by that direction's own speed, summed, or where that sum is over the
/// budget, the enclosed displacement along the joint ([`Surface::displacement`]). The larger speed
/// alone, the rule kept within `budget` of a pole, overstates a gap along the slower
/// direction by the ratio of the speeds: a cone's slant gap of 2.3e-7 against a budget of
/// 6e-5 was refused because its turn is 300 times faster (`QK3c`). The sum overstates a gap
/// along both directions where the partials are not parallel: a B-spline face's joint of
/// 4.77e-3 in 3-D (the displacement, to its enclosure) against a budget of 4.89e-3 summed to
/// 6.3e-3 and was refused, a solid the pin builds (PF2070).
///
/// A joint that moves along a net's line proved collapsed within `budget` on its control
/// points ([`along_collapsed`]) is at a pole, never off one: its two ends lift to one point,
/// but the loop jumps along the pole's line, which a collapsed edge's pcurve must run
/// (PF2813, the pole of an open Duffy triangle written as a point, PF2699).
pub(crate) fn joint_off_pole(surface: &Surface, end: Point2, start: Point2, budget: f64) -> bool {
    joint_by(surface, end, start, budget, true)
        && along_collapsed(surface, end, start, budget).is_none()
}

/// [`joint_off_pole`] without its net's-line test ([`near_domain`] makes its own), the
/// enclosed displacement looked at only when `enclose`: the speeds' sum alone where the
/// caller decides first whether the displacement is wanted.
fn joint_by(surface: &Surface, end: Point2, start: Point2, budget: f64, enclose: bool) -> bool {
    let p = surface.point(end);
    if at_pole(surface, p, budget) || dist(surface.point(start), p) > budget {
        return false;
    }
    let (su, sv) = speeds(surface, end);
    (end.x - start.x).abs() * su + (end.y - start.y).abs() * sv <= budget
        || enclose
            && surface
                .displacement(end, start)
                .is_some_and(|d| d <= budget)
}

/// The axis along which the joint from `end` to `start` moves on a NURBS net's iso line that is one
/// point within `budget` over the whole of the net's range: certified on the control points
/// ([`NurbsSurface::collapsed`](scx_nurbs_surface::NurbsSurface::collapsed)), no sampling.
/// The whole line, not the part the joint crosses: any short enough part of a line is
/// within `budget`, and a short joint along a slow direction holds by that direction's own
/// speed (`QK3c`). The parameter across the line is `end`'s, held to the domain. A line not
/// decided (a rounding not bounded) is taken as collapsed, as [`near_domain`] takes it: the
/// joint is then held to the larger speed, the rule at a pole. [`poles`] does not list a net's
/// collapsed lines; this is how a joint finds one.
///
/// perf: one control-row reduction per axis the joint moves along, on a net only, and only
/// for a joint already past the larger speed's reach (rare: a loop's uses meet in uv to
/// rounding almost everywhere).
pub(crate) fn along_collapsed(
    surface: &Surface,
    end: Point2,
    start: Point2,
    budget: f64,
) -> Option<ParamAxis> {
    let Surface::Nurbs(n) = surface else {
        return None;
    };
    let dom = surface.domain();
    let at = [nearest_in(&dom.u, end.x), nearest_in(&dom.v, end.y)];
    [
        (ParamAxis::U, end.x, start.x),
        (ParamAxis::V, end.y, start.y),
    ]
    .into_iter()
    .find(|&(axis, a, b)| {
        a != b
            && matches!(
                n.collapsed(axis, at, budget, None),
                Ok(true)
                    | Err(NurbsSurfaceError::Collapse(
                        CollapseCause::NotCertified { .. }
                    ))
            )
    })
    .map(|(axis, ..)| axis)
}

/// The vertex at a loop's joint: its point, its reach and the body's zone.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Corner {
    pub id: VertexId,
    pub point: Point3,
    pub reach: f64,
    pub zone: f64,
}

/// The corner `at` of a loop where it stands clear of the corners `before` and `after` it, each
/// farther from it than the larger of their two reaches; `None` where one is not known. Two
/// corners within that are one place to the full check, and a turn from one to the other there is
/// no corner's own: [`joint_beside_pole`] is not asked of it. A loop's closed edge has one vertex
/// at both its ends, which is no neighbour of itself.
///
/// A Boolean beside a cone's tip joined two places into a corner of reach 1.35e-5 and left the
/// next corner 1.29e-5 from it: the joint there went by the tip, and the body it closed had two
/// corners in one place.
pub(crate) fn clear_corner(
    before: Option<Corner>,
    at: Option<Corner>,
    after: Option<Corner>,
) -> Option<Corner> {
    let (c, beside) = (at?, [before?, after?]);
    (beside.iter())
        .all(|b| b.id == c.id || dist(b.point, c.point) > b.reach.max(c.reach))
        .then_some(c)
}

/// Whether a loop's joint from `end` to `start` beside a pole of `surface` stays on its side of
/// it: the vertex the two uses share (`held`) does not reach a pole, both ends are farther than the
/// zone from one, the joint turns by less than half the period, and the way from one end to the
/// other is within `budget` and shorter than the two ends' distances from the nearest pole
/// together. The way's length is bounded over the whole of the joint's image
/// ([`Surface::displacement`]), and one that reached the pole would be at least as long as the two
/// distances: so the joint goes by the pole on one side, less than half round, and needs no
/// collapsed edge. Near equality those lengths are read to their rounding only, so that the two
/// ends stand on one side of every pole's line (a horn torus runs on past its pole) is asked of
/// their parameters, which is exact. The turn is asked on its own: on a narrow cone a whole turn is shorter than the
/// two distances. A vertex that reaches the pole is at it, and the turn there is the collapsed
/// edge's; so is any joint whose vertex is not known, or not clear of the loop's next one
/// ([`clear_corner`]).
///
/// Two corners that stand apart by less than the tolerance are one vertex, and beside a pole the
/// uses that meet there end at angles far apart: a cylinder's cut 1.5e-5 from a ball's pole
/// meets the ball's seam 4.6e-6 beside the cylinder's own, a twentieth of a turn round the pole.
/// The larger speed takes that turn for 0.4 mm.
///
/// perf: the poles' distances and one enclosure, only for a joint the other rules refused.
pub(crate) fn joint_beside_pole(
    surface: &Surface,
    end: Point2,
    start: Point2,
    budget: f64,
    held: Option<Corner>,
) -> bool {
    let (Some(corner), Some(period)) = (held, surface.domain().u.period()) else {
        return false;
    };
    let nearest = |p: Point3| {
        (poles(surface).into_iter().flatten())
            .map(|q| dist(q.point, p))
            .min_by(f64::total_cmp)
    };
    let [from, to] = [end, start].map(|uv| nearest(surface.point(uv)));
    let (Some(from), Some(to), Some(off)) = (from, to, nearest(corner.point)) else {
        return false;
    };
    off > corner.reach
        && from > corner.zone
        && to > corner.zone
        && (start.x - end.x).abs() < 0.5 * period
        && (poles(surface).into_iter().flatten()).all(|q| one_side(surface, q, end, start))
        && surface
            .displacement(end, start)
            .is_some_and(|d| d <= budget && d < from + to)
}

/// Whether `a` and `b` stand on one side of the line of the pole `q`, neither on it: the straight
/// way between them in uv doesn't meet it, nor its copies where `v` is periodic.
fn one_side(surface: &Surface, q: Pole, a: Point2, b: Point2) -> bool {
    let round = surface.domain().v.period();
    let side = |y: f64| match round {
        Some(period) => ((y - q.v) / period).floor(),
        None => f64::from(u8::from(y > q.v)),
    };
    a.y != q.v && b.y != q.v && side(a.y) == side(b.y)
}

/// Whether `p` stands within `budget` of one of the surface's [`poles`].
fn at_pole(surface: &Surface, p: Point3, budget: f64) -> bool {
    poles(surface)
        .into_iter()
        .flatten()
        .any(|q| dist(q.point, p) <= budget)
}

/// The surface's poles: a sphere's two, a cone's apex, a horn torus's one, a revolution's
/// generator ends on its axis. A NURBS surface's collapsed boundary rows are not found here
/// (an open question in 63 §6.7); a joint along one is found by [`along_collapsed`].
fn poles(surface: &Surface) -> [Option<Pole>; 2] {
    match surface {
        Surface::Sphere(s) => s.poles().map(Some),
        Surface::Cone(c) => [Some(c.pole()), None],
        Surface::Torus(t) => [t.pole(), None],
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => {
                let ps = r.poles();
                [ps.first().copied(), ps.get(1).copied()]
            }
            _ => [None, None],
        },
        _ => [None, None],
    }
}

/// Whether `x` lies outside `dom` by more than `slack` parameter units.
fn outside(dom: &ParamDomain, x: f64) -> f64 {
    match *dom {
        ParamDomain::Bounded(e) => (e.min() - x).max(x - e.max()).max(0.0),
        ParamDomain::AtLeast { from, .. } => (from - x).max(0.0),
        ParamDomain::AtMost { to, .. } => (x - to).max(0.0),
        // A NaN coordinate is outside every domain.
        _ if x.is_nan() => f64::INFINITY,
        _ => 0.0,
    }
}

/// The parameter of `dom` nearest `x`: `x` itself inside it, else the end it is past.
fn nearest_in(dom: &ParamDomain, x: f64) -> f64 {
    match *dom {
        ParamDomain::Bounded(e) => x.clamp(e.min(), e.max()),
        ParamDomain::AtLeast { from, .. } => x.max(from),
        ParamDomain::AtMost { to, .. } => x.min(to),
        _ => x,
    }
}

/// Whether `uv`, past `surface`'s domain, stands within `budget` (3-D) of the surface at the
/// domain's nearest parameter.
///
/// Away from a pole that is the rule of a loop's joint ([`joint_off_pole`]): each
/// direction's overshoot by its own speed at `uv`, summed, and the distance between the two
/// lifted points. The second is the distance itself, so a speed that changes over the
/// overshoot cannot hide one. Where the sum is over the budget the overshoot may still be
/// within it (two that cancel): the enclosed displacement decides ([`Surface::displacement`]), as it
/// does in the joint's rule.
///
/// At a pole, a NURBS side collapsed within `budget` included, a direction may have no speed
/// and any overshoot along it would pass: there the larger overshoot is taken by the larger
/// speed.
fn near_domain(surface: &Surface, uv: Point2, budget: f64) -> bool {
    let dom = surface.domain();
    let over = outside(&dom.u, uv.x).max(outside(&dom.v, uv.y));
    if !over.is_finite() {
        return false;
    }
    let nearest = Point2::new(nearest_in(&dom.u, uv.x), nearest_in(&dom.v, uv.y));
    let (su, sv) = speeds(surface, uv);
    let by_larger = over * su.max(sv) <= budget;
    let by_own = joint_by(surface, uv, nearest, budget, false);
    if by_larger && by_own {
        return true;
    }
    let collapsed = match surface {
        // a line not decided is taken as a pole
        Surface::Nurbs(n) => n.collapse([nearest.x, nearest.y], budget) != Ok(Collapse::Neither),
        _ => at_pole(surface, surface.point(uv), budget),
    };
    if collapsed {
        return by_larger;
    }
    if by_own {
        return true;
    }
    // a blend's face is read as the net it is: a procedural surface has no enclosure of its
    // own, and the sum alone refused an end 8.2e-6 off its corner (row PF9100)
    let net = surface.exact();
    let at_line = match (surface, &*net) {
        (Surface::Procedural(_), Surface::Nurbs(n)) => {
            n.collapse([nearest.x, nearest.y], budget) != Ok(Collapse::Neither)
        }
        _ => false,
    };
    !at_line && joint_by(&net, uv, nearest, budget, true)
}

/// Every check on the selected edges, then the selected faces. `pay` is told of each step before it is
/// taken: a unit for each point of a curve or a surface evaluated, those of the samples as [`row`]
/// says, and for each enclosure of one span of a curve, what [`boxed`] says for one of a surface, and one
/// for each [`READ_PER_UNIT`] entries of a pass over samples, sides or poles. `kept` is whether a box that
/// some read left of a loop may stand in for the searches at a pole ([`read_chain`]).
pub(super) fn check<E: From<GeometryCause>>(
    t: &Tables,
    res: Resolution,
    edges: Sel<'_, EdgeId>,
    faces: Sel<'_, FaceId>,
    kept: bool,
    pay: &mut Pay<'_, E>,
) -> Result<(), E> {
    // perf: a pass over the vertices, once a check, and only where an edge is about the resolution long.
    let at = OnceLock::new();
    // Touched edits walk the same immutable rows as the scheduled
    // path. Share only exact NURBS intervals, in the original order.
    let cache = match edges {
        Sel::Only(ids) => {
            pass(ids.len(), pay)?;
            Some(Rows::new(t, ids))
        }
        Sel::All => None,
    };
    let rows = cache.as_ref().filter(|c| !c.slots.is_empty());
    each(&t.edges, edges, |id, edge| {
        edge_check(rows, t, res, id, edge, &at, pay)
    })?;
    each(&t.faces, faces, |id, face| {
        face_from(rows, t, res, id, face, None, kept, pay)
    })
}

/// The first end of `edge` (start, then end) whose curve point stands off its vertex past
/// the edge's reach and the vertex's, [`GeometryCause::EdgeEndOffVertex`]: the edge check's
/// first rule, and [`Draft::edge_end_off`](crate::Draft::edge_end_off)'s. An edge with no
/// curve has no such end.
pub(crate) fn ends_on_vertices(
    t: &Tables,
    res: Resolution,
    id: EdgeId,
    edge: &EdgeGeom,
) -> Result<(), GeometryCause> {
    let EdgeShape::Curve { curve, interval } = &edge.shape else {
        return Ok(());
    };
    check_ends(
        t,
        res,
        id,
        edge,
        [interval.min(), interval.max()].map(|s| curve.point(s)),
    )
}

/// The end tests, in edge order. The full check already needs the two
/// curve points for the polygon measuring the edge.
fn check_ends(
    t: &Tables,
    res: Resolution,
    id: EdgeId,
    edge: &EdgeGeom,
    points: [Point3; 2],
) -> Result<(), GeometryCause> {
    let re = reach(edge.accuracy.as_ref(), res);
    for (&vertex, point) in edge.ends.iter().zip(points) {
        let Some(v) = t.vertices.get(vertex) else {
            continue;
        };
        let gap = dist(point, v.point);
        let allowed = re + reach(v.accuracy.as_ref(), res);
        if gap.is_nan() || gap > allowed {
            return Err(GeometryCause::EdgeEndOffVertex {
                edge: id,
                vertex,
                gap: Length::from_mm(gap),
                allowed: Length::from_mm(allowed),
            });
        }
    }
    Ok(())
}

/// The length of the polygon through the check's samples of a curve: its
/// measure of an edge's length (the pin's Edge 7).
fn polygon_length(points: &[Point3; SEGMENTS + 1]) -> f64 {
    points
        .windows(2)
        .map(|w| match w {
            [a, b] => dist(*a, *b),
            _ => 0.0,
        })
        .sum()
}

/// The length under which an edge is none: its `reach` where it records an accuracy past the resolution,
/// else the resolution less the rounding of its two ends along `chord`, from one to the other
/// ([`least_apart_along`]). An edge exactly the resolution long is one (Brett's D190, row PF10945). `at` is
/// the body's largest coordinate on each axis ([`farthest`]). Where the edge has no chord to speak of, a
/// closed one's, the worst direction is read; where the rounding hides the limit, the whole resolution.
///
/// `known` is what the edge's two vertices record of their own rounding, together ([`ends_rounding`]): a
/// body cut from a larger one says so there, where its own size no longer does.
#[must_use]
pub fn shortest_edge(res: Resolution, reach: f64, chord: Vec3, at: [f64; 3], known: f64) -> f64 {
    let zone = res.zone().mm();
    if reach > zone {
        return reach;
    }
    let along = if chord.length() > 0.5 * zone {
        chord
    } else {
        Vec3::new(at[0], at[1], at[2])
    };
    least_apart_along(res, along, at)
        .map_or(zone, Length::mm)
        .min(zone - known)
}

/// The rounding the vertices at an edge's two ends record of themselves, together, in mm: what
/// a map of a draft writes ([`Draft::transform`](crate::Draft::transform)). Any other record counts nothing: one
/// past a 32nd of the resolution is no rounding (the same bar as [`least_apart_along`]'s for both), and
/// one a file states is its writer's word.
#[must_use]
pub fn ends_rounding(ends: [Option<&Recorded>; 2], res: Resolution) -> f64 {
    let most = res.zone().mm() / 32.0;
    ends.into_iter()
        .flatten()
        .filter(|r| r.basis == Basis::Measured)
        .map(|r| r.acc.length().mm())
        .filter(|&a| a <= most)
        .sum()
}

/// [`ends_rounding`] of `edge` in `t`.
fn rounding_at(t: &Tables, edge: &EdgeGeom, res: Resolution) -> f64 {
    let of = |v| t.vertices.get(v)?.accuracy.as_deref();
    ends_rounding(edge.ends.map(of), res)
}

/// The largest coordinate of `points` on each axis.
pub fn farthest(points: impl IntoIterator<Item = Point3>) -> [f64; 3] {
    points.into_iter().fold([0.0; 3], |[x, y, z], p| {
        [x.max(p.x.abs()), y.max(p.y.abs()), z.max(p.z.abs())]
    })
}

/// [`farthest`] of the vertices of `t`.
pub(crate) fn farthest_vertex(t: &Tables) -> [f64; 3] {
    farthest(t.vertices.iter().map(|(_, v)| v.point))
}

/// [`shortest_edge`] of the edge through `points`.
fn short_of(
    points: &[Point3; SEGMENTS + 1],
    reach: f64,
    res: Resolution,
    at: [f64; 3],
    known: f64,
) -> f64 {
    shortest_edge(res, reach, points[SEGMENTS] - points[0], at, known)
}

/// Whether an edge `length` long is too short for the bar `allowed` ([`short_of`]), or its length no number.
fn is_short(length: f64, allowed: f64) -> bool {
    length.is_nan() || length < allowed
}

/// `Some(length)` when an edge along `curve` over `interval` recording no accuracy of its own
/// would be refused by the check as too short at `res` (the pin's Edge 7): its sampled length
/// is under the zone by more than its rounding, or not a number. A constructor asks this before it makes
/// such an edge, so it refuses the input rather than failing to finish.
#[must_use]
pub fn edge_too_short(
    curve: &scx_curve::Curve,
    interval: Extent1d,
    res: Resolution,
) -> Option<Length> {
    let ends = [curve.point(interval.min()), curve.point(interval.max())];
    shorter(curve, interval, reach(None, res), res, farthest(ends), 0.0)
}

/// Whether an edge along `curve` over `interval` is no longer than `limit`, by the check's own measure of its
/// length: for an operation that reads two places as one up to a limit of its own. False for a length that is
/// no number.
#[must_use]
pub fn edge_within(curve: &scx_curve::Curve, interval: Extent1d, limit: Length) -> bool {
    // The chord alone tells all but a short or a closed edge.
    let chord = curve
        .point(interval.min())
        .distance(curve.point(interval.max()));
    chord <= limit.mm() && polygon_length(&params(interval).map(|s| curve.point(s))) <= limit.mm()
}

/// The sampled length of `curve` over `interval` where an edge of it reaching `reach` is too short, or not
/// a number.
fn shorter(
    curve: &scx_curve::Curve,
    interval: Extent1d,
    reach: f64,
    res: Resolution,
    at: [f64; 3],
    known: f64,
) -> Option<Length> {
    let points = params(interval).map(|s| curve.point(s));
    let length = polygon_length(&points);
    is_short(length, short_of(&points, reach, res, at, known)).then(|| Length::from_mm(length))
}

/// [`edge_too_short`] for an edge as it stands, its recorded accuracy counted, as [`edge_check`] refuses it.
pub(crate) fn edge_short(
    t: &Tables,
    edge: &EdgeGeom,
    res: Resolution,
    at: [f64; 3],
) -> Option<Length> {
    let EdgeShape::Curve { curve, interval } = &edge.shape else {
        return None;
    };
    shorter(
        curve,
        *interval,
        reach(edge.accuracy.as_ref(), res),
        res,
        at,
        rounding_at(t, edge, res),
    )
}

// Scoped to one read-only walk of a single Tables. Both fins and the
// edge check ask for exactly the same nine 3D points on an ordinary
// spline edge. Never substitute a reversed, shortened or shifted row.
type Row = [Point3; SEGMENTS + 1];
struct Rows {
    slots: Vec<(EdgeId, OnceLock<Row>)>,
}
impl Rows {
    fn new(t: &Tables, edges: &[EdgeId]) -> Self {
        let mut slots: Vec<_> = edges
            .iter()
            .copied()
            .filter(|&id| {
                t.edges.get(id).is_some_and(|e| {
                    matches!(
                        &e.shape,
                        EdgeShape::Curve {
                            curve: scx_curve::Curve::Nurbs(_),
                            ..
                        }
                    )
                })
            })
            .map(|id| (id, OnceLock::new()))
            .collect();
        if !slots.is_sorted_by_key(|r| r.0) {
            slots.sort_unstable_by_key(|r| r.0);
        }
        Self { slots }
    }
    fn get(&self, id: EdgeId, edge: &EdgeGeom, over: Extent1d) -> Option<&Row> {
        let EdgeShape::Curve {
            curve: curve @ scx_curve::Curve::Nurbs(_),
            interval,
        } = &edge.shape
        else {
            return None;
        };
        if over.min().to_bits() != interval.min().to_bits()
            || over.max().to_bits() != interval.max().to_bits()
        {
            return None;
        }
        let i = self.slots.binary_search_by_key(&id, |x| x.0).ok()?;
        Some(self.slots.get(i)?.1.get_or_init(|| {
            let mut out = [Point3::ORIGIN; SEGMENTS + 1];
            curve.eval_many(&params(*interval), &mut out);
            out
        }))
    }
}

fn edge_check<E: From<GeometryCause>>(
    rows: Option<&Rows>,
    t: &Tables,
    res: Resolution,
    id: EdgeId,
    edge: &EdgeGeom,
    at: &OnceLock<[f64; 3]>,
    pay: &mut Pay<'_, E>,
) -> Result<(), E> {
    let EdgeShape::Curve { curve, interval } = &edge.shape else {
        return Ok(());
    };
    pay(edge_row(edge))?;
    let re = reach(edge.accuracy.as_ref(), res);
    let mut local;
    let points = if let Some(row) = rows.and_then(|m| m.get(id, edge, *interval)) {
        row
    } else {
        local = [Point3::ORIGIN; SEGMENTS + 1];
        curve.eval_many(&params(*interval), &mut local);
        &local
    };
    check_ends(t, res, id, edge, [points[0], points[SEGMENTS]])?;
    let length = polygon_length(points);
    if length > re {
        return Ok(());
    }
    if at.get().is_none() {
        pass(t.vertices.slots(), pay)?;
    }
    let at = at.get_or_init(|| farthest_vertex(t));
    let allowed = short_of(points, re, res, *at, rounding_at(t, edge, res));
    if is_short(length, allowed) {
        return Err(GeometryCause::EdgeTooShort {
            edge: id,
            length: Length::from_mm(length),
            allowed: Length::from_mm(allowed),
        }
        .into());
    }
    Ok(())
}

/// A use's uv ends, in its own direction, and the 3-D budget of each: its bound's reach,
/// its edge's and the reach of the vertex that end stands at.
struct Joint {
    start: Point2,
    end: Point2,
    start_budget: f64,
    end_budget: f64,
    /// The vertex it starts at.
    start_vertex: Option<Corner>,
}

#[allow(clippy::too_many_arguments)]
fn face_from<E: From<GeometryCause>>(
    rows: Option<&Rows>,
    t: &Tables,
    res: Resolution,
    id: FaceId,
    face: &FaceRecord,
    mut seed: Option<ChainPart>,
    kept: bool,
    pay: &mut Pay<'_, E>,
) -> Result<(), E> {
    let surface = &face.surface;
    let dom = surface.domain();
    // The hull of every sample, per closed direction.
    let mut hull: [Option<(f64, f64)>; 2] = [None, None];
    let mut grow = |uv: Point2| {
        for (h, x) in hull.iter_mut().zip([uv.x, uv.y]) {
            *h = Some(h.map_or((x, x), |(lo, hi)| (lo.min(x), hi.max(x))));
        }
    };
    let mut rings: Vec<Vec<Point2>> = Vec::with_capacity(face.loops.len());
    for (lp, l) in face.loops.iter().enumerate() {
        let ChainPart {
            ring,
            joints,
            has_area,
        } = match seed.take() {
            Some(part) => part,
            None => read_chain(rows, t, res, id, face, lp, &l.uses, kept, pay)?,
        };
        pass(2 * (joints.len() + ring.len()), pay)?;
        for joint in &joints {
            grow(joint.start);
        }
        for p in &ring {
            grow(*p);
        }
        closure(surface, id, lp, &joints, pay)?;
        if has_area {
            let area = shoelace(&ring);
            // The first loop may run clockwise only on a surface with a direction without
            // both ends: the face then has no outer loop and is unbounded.
            let open = [dom.u, dom.v].iter().any(|d| {
                matches!(
                    d,
                    ParamDomain::AtLeast { .. }
                        | ParamDomain::AtMost { .. }
                        | ParamDomain::Unbounded
                )
            });
            let ok_for = |outer: bool| if lp == 0 { outer || open } else { !outer };
            let mut ok = if lp == 0 {
                area > 0.0 || (open && area < 0.0)
            } else {
                area < 0.0
            };
            // Where the sampled polygon's sign refuses the loop, its certified sign decides
            // (EC2: a chord's sag can turn a thin loop's polygon): the face's own where it
            // has one loop (a cell, filled on first read), else the loop's alone. A valid
            // body whose polygons agree does no more work.
            if !ok {
                pass(4 * l.uses.len(), pay)?;
                let outer = if face.loops.len() == 1 {
                    let b = Boundary::of_by(face, &mut *pay)?;
                    b.is_decided().then(|| b.is_bounded_region())
                } else {
                    l.is_outer_paid(surface, &mut *pay)?
                };
                ok = outer.is_some_and(ok_for);
            }
            // Asked only where the area's sign refused it, so a valid body does no more work.
            if !ok && !self_reverse(l, pay)? {
                return Err(GeometryCause::LoopOrientation { face: id, lp }.into());
            }
        }
        rings.push(ring);
    }
    // Where the sampled polygons cover a place twice, the loops themselves decide (PF5100): a
    // valid body whose polygons do not does no more work.
    let zone = res.zone().mm();
    for direction in [0, 1] {
        if wrapped_along(surface, hull, &rings, direction, res, pay)?
            && !held_to_one_place(face, direction, zone, pay)?
        {
            return Err(GeometryCause::FaceWraps {
                face: id,
                direction,
            }
            .into());
        }
    }
    Ok(())
}

/// Whether the face of `surface` with the samples `rings`, spanning `hull`, covers a place
/// twice by more than the zone along the direction `k` (`0` for `u`), which is closed.
fn wrapped_along<E>(
    surface: &Surface,
    hull: [Option<(f64, f64)>; 2],
    rings: &[Vec<Point2>],
    k: usize,
    res: Resolution,
    pay: &mut Pay<'_, E>,
) -> Result<bool, E> {
    let (Some(period), Some(h)) = (period_of(surface, k), hull.get(k).copied()) else {
        return Ok(false);
    };
    match covered_twice(period, h, rings, k, pay)? {
        Some(cover) => Ok(!one_place(surface, rings, k, period, &cover, res, pay)?),
        None => Ok(false),
    }
}

/// The period of `surface` along `k` (`0` for `u`), where it is closed there.
fn period_of(surface: &Surface, k: usize) -> Option<f64> {
    let dom = surface.domain();
    if k == 0 { dom.u } else { dom.v }.period()
}

/// The most pieces [`held_to_one_place`] cuts a face's loops into: a cap on its work, not a
/// tolerance. Past it the face keeps the refusal its regular samples gave.
const FOLLOWED_PIECES: usize = 1 << 12;

/// The most pairs of sides one [`Followed::read`] compares: a cap on its work, as
/// [`FOLLOWED_PIECES`].
const FOLLOWED_PAIRS: usize = 1 << 22;

/// Whether what `face` covers twice along the closed direction `k` is proved to be one place
/// within `zone`, its regular samples having read it as more.
///
/// A chord of the samples leaves its pcurve by its sag, and two sides of a loop sampled at
/// different places leave theirs by different sags: a slot narrower than those (a coil's, a
/// tenth of a millimetre high, one side of it cut at the cylinder's seam and the other not)
/// has its sides cross as polygons, and the face reads as covering the slot's place twice
/// (PF5100). Finer samples alone cannot clear it: whatever their step, a loop may leave its
/// chords between two of them.
///
/// So each side is read, row by row, with the most it may stand off its chord *in that row*
/// ([`Lane`]): how far the pcurve is from the chord at one parameter does not say that, since
/// on a side that slants a small step across the rows moves its place in a row by many times as
/// much. Every side is moved outward by that, the face's starts back and its ends on, and one
/// that runs along the rows more than across them is moved across them instead, away from the
/// face. The count of a place then only grows, so what the face covers twice lies in what is
/// read so, and each such stretch is held to the zone on the surface over all its rows. A
/// stretch that is not has its sides' pieces halved and is read again. The answer is `false`,
/// and the refusal stands, where the pieces beside it are followed and it is still too long,
/// where one can be cut no further, and past the caps on the work.
///
/// Every row between two others is read, however close they are: how high the rest of the face
/// is says nothing of how wide the face covers a place twice there. Only a single row is not
/// read by itself: it is the edge of the rows on both its sides, which are read up to it, and a
/// piece that lies in it bounds the face there without a width of its own.
///
/// A loop's corners are taken where they are evaluated, as [`closure`] takes them.
///
/// One edge that bounds the face on both sides, its two images whole periods apart ([`mated`]: a
/// helix two walls touch along, the strip of the wall between two of its turns; a seam), is read by
/// its chord on both. Each side moved outward on its own would read the strip as wider than the period
/// by twice the image's own bow, along rows it slants little across.
fn held_to_one_place<E>(
    face: &FaceRecord,
    k: usize,
    zone: f64,
    pay: &mut Pay<'_, E>,
) -> Result<bool, E> {
    let Some(period) = period_of(&face.surface, k) else {
        return Ok(false);
    };
    let Some(mut pieces) = pieces_of(face, k, period, pay)? else {
        return Ok(false);
    };
    let read = Followed {
        surface: &face.surface,
        k,
        period,
        zone,
        grain: 0.0,
    };
    while let Some(cut) = read.read(&pieces, pay)? {
        if !cut.contains(&true) {
            return Ok(true);
        }
        let mut halved = Vec::with_capacity(2 * pieces.len());
        for (piece, cut) in pieces.iter().zip(cut) {
            if !cut {
                halved.push(*piece);
            } else if let Some(halves) = piece.halves(pay)? {
                halved.extend(halves);
            } else {
                return Ok(false);
            }
            if halved.len() > FOLLOWED_PIECES {
                return Ok(false);
            }
        }
        pieces = halved;
    }
    Ok(false)
}

/// A piece of a loop with the chord that stands for it.
#[derive(Clone, Copy)]
struct Piece<'a> {
    /// Its pcurve, whether the loop runs against it, and its parameters: none for the straight
    /// step over a joint's gap or a pcurve's break.
    of: Option<(&'a Curve2, bool, [f64; 2])>,
    /// The chord's ends, in the loop's direction.
    ends: [Point2; 2],
    /// At most how far, in `u` and in `v`, it leaves the chord at one parameter. Infinite where
    /// its derivative has no enclosure.
    off: [f64; 2],
}

impl<'a> Piece<'a> {
    /// The straight step from `p` to `q`.
    fn step(p: Point2, q: Point2) -> Self {
        Self {
            of: None,
            ends: [p, q],
            off: [0.0; 2],
        }
    }

    /// `curve` between `a` and `b`, where it stands at `pa` and `pb`, with no break between,
    /// `against` it or along it.
    ///
    /// Its difference from the chord run evenly between its ends is nought at both, and its
    /// rate lies in the derivative's enclosure less a mean the enclosure holds, so in each
    /// direction it is at most a quarter of the interval by the enclosure's width.
    fn new(
        (curve, against): (&'a Curve2, bool),
        (a, pa): (f64, Point2),
        (b, pb): (f64, Point2),
    ) -> Self {
        let [d] = curve.enclose_jet_over(a, b).d;
        let quarter = (Ivl::from(b) - Ivl::from(a)) * Ivl::from(0.25);
        let off = [d.x, d.y].map(|d| {
            let off = ((Ivl::from(d.hi) - Ivl::from(d.lo)) * quarter).hi;
            if off.is_nan() { f64::INFINITY } else { off }
        });
        Self {
            of: Some((curve, against, [a, b])),
            ends: if against { [pb, pa] } else { [pa, pb] },
            off,
        }
    }

    /// Its two halves, in the loop's direction; `None` where no parameter parts them.
    fn halves<E>(&self, pay: &mut Pay<'_, E>) -> Result<Option<[Self; 2]>, E> {
        let Some((curve, against, [a, b])) = self.of else {
            return Ok(None);
        };
        let mid = a + 0.5 * (b - a);
        if !(a < mid && mid < b) {
            return Ok(None);
        }
        pay(1 + 2 * part_work(curve, a, b))?;
        let [p, q] = self.ends;
        let (pa, pb) = if against { (q, p) } else { (p, q) };
        let pm = curve.point(mid);
        let first = Self::new((curve, against), (a, pa), (mid, pm));
        let last = Self::new((curve, against), (mid, pm), (b, pb));
        Ok(Some(if against {
            [last, first]
        } else {
            [first, last]
        }))
    }
}

/// Whether the image `b` is `a` moved by whole periods of the closed direction `k` alone, one count
/// of them all along, proved over one interval:
///
/// - both are one curve on one chart, and their lifts are held to one count there
///   ([`scx_curve::OnChart::periods_on`]), none across `k`. The chart's period has to be `period`, the
///   face's own, for a place and its image to be one place of it;
/// - or `a` moved by that count ([`shifted`]) is `b`'s form, with the same numbers but for the
///   rounding of the sum along `k` ([`same_but_rounding`]): a seam up a rod, round it and up again
///   (row PF14082). A spline's numbers are its controls, and they bound the difference of two only
///   inside the knots' domain, where the weights of the controls are none negative and add up to one.
///   Past it the end polynomials run on and part by any multiple of it, so the whole interval has to
///   lie inside.
///
/// Run opposite ways by the loops, the two then undo each other in how often a place is covered,
/// and so do any other two curves a like count apart between the same ends, taken for them. What the
/// rounding leaves between the moved numbers and `b`'s is at most some [`PLACE_GRAIN`] of a period
/// along `k`: on a round wall under the resolution up to 1e8 mm about. That is the comparison after
/// the move. The sum that moves `a` rounds too, by a part of the place itself, so for images very
/// many periods out the bound does not hold of the curves as they are stored.
fn mated(a: &UseGeom, b: &UseGeom, k: usize, period: f64) -> bool {
    let (
        UseGeom::Pcurve {
            curve: ca,
            interval: ia,
        },
        UseGeom::Pcurve {
            curve: cb,
            interval: ib,
        },
    ) = (a, b)
    else {
        return false;
    };
    let inside = |c: &Curve2| match c {
        Curve2::Nurbs(n) => {
            let domain = n.domain();
            domain.min() <= ia.min() && ia.max() <= domain.max()
        }
        _ => true,
    };
    if ia != ib || !inside(ca) || !inside(cb) {
        return false;
    }
    if let (Curve2::OnChart(ca), Curve2::OnChart(cb)) = (ca, cb) {
        return ca.chart().periods().get(k) == Some(&Some(period))
            && ca
                .periods_on(cb, ia.min(), ia.max())
                .is_some_and(|on| on.get(1 - k) == Some(&0.0));
    }
    let (p, q) = (ca.point(ia.min()), cb.point(ib.min()));
    let along = if k == 0 { q.x - p.x } else { q.y - p.y };
    let n = (along / period).round();
    let (turns, periods) = if k == 0 {
        ([n, 0.0], [Some(period), None])
    } else {
        ([0.0, n], [None, Some(period)])
    };
    shifted(ca, turns, periods).is_some_and(|moved| same_but_rounding(&moved, cb, k, period))
}

/// Whether `a` and `b` are one form with the same numbers, those of their place along `k` to
/// [`PLACE_GRAIN`] of a period. `false` for a kind not read here.
///
/// The part is of the period and not of the place: a part of a place a billion millimetres round would
/// be more than the resolution. Images so far round that one sum rounds by more are followed piece
/// by piece.
fn same_but_rounding(a: &Curve2, b: &Curve2, k: usize, period: f64) -> bool {
    // `turn` is a whole period in the numbers' own unit.
    let near = |x: f64, y: f64, turn: f64| (x - y).abs() <= PLACE_GRAIN * turn;
    let same = |[pu, pv]: [f64; 2], [qu, qv]: [f64; 2]| {
        if k == 0 {
            near(pu, qu, period) && pv == qv
        } else {
            pu == qu && near(pv, qv, period)
        }
    };
    let tau = core::f64::consts::TAU;
    match (a, b) {
        (Curve2::Line(a), Curve2::Line(b)) => {
            let (p, q) = (a.origin(), b.origin());
            a.direction() == b.direction() && same([p.x, p.y], [q.x, q.y])
        }
        (Curve2::AngleLine(a), Curve2::AngleLine(b)) => {
            let own = (a.axis() == AngleAxis::U) == (k == 0);
            let angle = if own {
                // A single arc's map steepens without bound towards its far end.
                let start = if a.arcs().is_mobius() {
                    a.start() == b.start()
                } else {
                    near(a.start(), b.start(), tau)
                };
                start && near(a.offset(), b.offset(), period)
            } else {
                a.start() == b.start() && a.offset() == b.offset()
            };
            let other = if own {
                a.other() == b.other()
            } else {
                near(a.other(), b.other(), period)
            };
            let form = a.arcs() == b.arcs() && a.axis() == b.axis() && a.sense() == b.sense();
            form && a.rate() == b.rate() && angle && other
        }
        (Curve2::AngleWave(a), Curve2::AngleWave(b)) => {
            k == 0
                && a.arcs() == b.arcs()
                && a.sense() == b.sense()
                && a.amplitudes() == b.amplitudes()
                && a.mean() == b.mean()
                && near(a.start(), b.start(), tau)
        }
        (Curve2::Nurbs(a), Curve2::Nurbs(b)) => {
            a.degree() == b.degree()
                && a.knots() == b.knots()
                && a.weights() == b.weights()
                && a.points().len() == b.points().len()
                && a.points().iter().zip(b.points()).all(|(&p, &q)| same(p, q))
        }
        _ => false,
    }
}

/// The loops of `face` in pieces, for the closed direction `k` of period `period`: each use broken at
/// its pcurve's knots, and the straight steps over the joints' gaps and the pcurves' breaks, which
/// close each loop as [`overlaps`] does. `None` once they are more than [`FOLLOWED_PIECES`].
///
/// - Uses that undo each other ([`LoopRecord::undone`]: a slit's two) are left out, the steps at
///   their ends kept: they change the count of no place. Followed as pieces they would be read apart:
///   where a slit slants little across the rows (a coil's helix on the rod it touches, row PF7888),
///   moving it by a zone moves it many zones along a row.
/// - A use and its mate, the edge's only other one ([`mated`]), are a chord each.
fn pieces_of<'a, E>(
    face: &'a FaceRecord,
    k: usize,
    period: f64,
    pay: &mut Pay<'_, E>,
) -> Result<Option<Vec<Piece<'a>>>, E> {
    let all = uses(face, |loops| pass(loops, pay))?;
    pass(4 * all, pay)?;
    // Two uses of one edge are compared, pole by pole.
    pay(undone_work(face))?;
    let undone: Vec<Vec<usize>> = face.loops.iter().map(LoopRecord::undone).collect();
    let kept = face.loops.iter().zip(&undone).flat_map(|(l, undone)| {
        let uses = l.uses.iter().enumerate();
        uses.filter_map(|(i, u)| undone.binary_search(&i).is_err().then_some(u))
    });
    // The edges whose two uses are mates, in order: each edge's uses are met once. The sort, and the
    // searches of every use after it.
    pass(
        2 * all * (1 + all.checked_ilog2().unwrap_or(0) as usize),
        pay,
    )?;
    let mut by_edge: Vec<&EdgeUse> = kept.collect();
    by_edge.sort_by_key(|u| u.edge);
    let mut mates: Vec<EdgeId> = Vec::new();
    for uses in by_edge.chunk_by(|a, b| a.edge == b.edge) {
        let [a, b] = uses else { continue };
        if a.sense != b.sense {
            // A point of each, the one moved (a copy), and the two read pole by pole.
            pay(2 + (2 * (stored(a) + stored(b))).div_ceil(READ_PER_UNIT))?;
            if mated(&a.geom, &b.geom, k, period) {
                mates.push(a.edge);
            }
        }
    }
    let has_mate = |u: &EdgeUse| mates.binary_search(&u.edge).is_ok();
    let mut pieces: Vec<Piece<'a>> = Vec::new();
    for (l, undone) in face.loops.iter().zip(&undone) {
        // Where each piece of the loop starts and ends, those left out with them.
        let mut ring: Vec<[Point2; 2]> = Vec::with_capacity(l.uses.len());
        for (i, u) in l.uses.iter().enumerate() {
            let from = pieces.len();
            match &u.geom {
                UseGeom::Point(p) => pieces.push(Piece::step(*p, *p)),
                UseGeom::Pcurve { curve, interval } => {
                    let against = u.sense == Sense::Reversed;
                    let gone = undone.binary_search(&i).is_ok();
                    pay(2 + part_work(curve, interval.min(), interval.max()))?;
                    if gone || has_mate(u) {
                        let at = |t: f64, side| curve.jet::<0>(t, side).point;
                        let p = at(interval.min(), Approach::Above);
                        let q = at(interval.max(), Approach::Below);
                        let (p, q) = if against { (q, p) } else { (p, q) };
                        if gone {
                            ring.push([p, q]);
                            continue;
                        }
                        pieces.push(Piece::step(p, q));
                    } else {
                        if broken((curve, against), *interval, &mut pieces, pay)?.is_none() {
                            return Ok(None);
                        }
                        if against && let Some(run) = pieces.get_mut(from..) {
                            run.reverse();
                        }
                    }
                }
            }
            if pieces.len() > FOLLOWED_PIECES {
                return Ok(None);
            }
            ring.extend(pieces.iter().skip(from).map(|p| p.ends));
        }
        let next = ring.iter().cycle().skip(1);
        pieces.extend(
            ring.iter()
                .zip(next)
                .filter(|(a, b)| a[1] != b[0])
                .map(|(a, b)| Piece::step(a[1], b[0])),
        );
    }
    Ok((pieces.len() <= FOLLOWED_PIECES).then_some(pieces))
}

/// The pieces of `curve` over `interval` between its knots, along it, into `pieces`. `None` once
/// those are more than [`FOLLOWED_PIECES`]: the knots left are not read.
fn broken<'a, E>(
    (curve, against): (&'a Curve2, bool),
    interval: Extent1d,
    pieces: &mut Vec<Piece<'a>>,
    pay: &mut Pay<'_, E>,
) -> Result<Option<()>, E> {
    let (lo, hi) = (interval.min(), interval.max());
    let knots = match curve {
        Curve2::Nurbs(n) => n.knots(),
        _ => &[],
    };
    let at = |t: f64, side| curve.jet::<0>(t, side).point;
    pass(knots.len(), pay)?;
    let mut a = lo;
    for &b in knots.iter().chain([&hi]) {
        if !(a < b && b <= hi) {
            continue;
        }
        if pieces.len() >= FOLLOWED_PIECES {
            return Ok(None);
        }
        pay(2 + part_work(curve, a, b))?;
        let ends = (at(a, Approach::Above), at(b, Approach::Below));
        pieces.push(Piece::new((curve, against), (a, ends.0), (b, ends.1)));
        a = b;
    }
    Ok(Some(()))
}

/// Where a piece crosses the rows, a row being one value of the direction across the closed one.
#[derive(Clone, Copy)]
struct Lane {
    /// The rows it meets, the first and the last.
    rows: [f64; 2],
    /// Where its chord stands in those two rows; for [`Course::Within`] the least and the most
    /// place it takes in any.
    at: [f64; 2],
    /// At most how far it stands off the chord in a row.
    off: f64,
    /// About how far along a row halving its piece may still bring it nearer the piece. It
    /// decides which pieces to halve, never that a stretch is held.
    loose: f64,
    course: Course,
}

/// How a piece crosses the rows of its [`Lane`].
#[derive(Clone, Copy, PartialEq, Eq)]
enum Course {
    /// Each once, down: along `u` the face starts there.
    Down,
    /// Each once, up: along `u` the face ends there.
    Up,
    /// Not proved: any number of times, between two places.
    Within,
}

impl Lane {
    /// `piece`'s, for the closed direction `k`, the face lying past the sides that run up where
    /// `back` and past those that run down where not. `row_grain` is the rounding of a row.
    ///
    /// `along` and `across` are the most the piece leaves its chord by in the two directions at
    /// one parameter. Its rate in either leaves the chord's by at most the width of the rate's
    /// enclosure, so where the chord's step there is more than that over the piece, four times
    /// `along` or `across`, the piece runs one way in it.
    ///
    /// - One that runs one way along the rows, and further along than across, takes each place
    ///   between its ends once. The chord takes that place within `|rise / run| along` of its
    ///   own row at the piece's parameter, and the piece is within `across` more. So the chord
    ///   moved across the rows by the two together, away from the face, and joined to the
    ///   piece's ends along their places, has the piece on the face's side all the way: the
    ///   count grows by one between them and changes nowhere else.
    /// - One that runs one way across them crosses each row between its ends once and no other,
    ///   and there stands within `along + |run / rise| across` of the chord's place, as above.
    /// - Any other may cross the rows of its box any number of times. Its crossing in all is
    ///   kept, at its start's place, and stands for it outside the box.
    fn of(piece: &Piece<'_>, k: usize, back: bool, row_grain: f64) -> [Option<Self>; 3] {
        let split = |p: Point2| if k == 0 { (p.x, p.y) } else { (p.y, p.x) };
        let [(pa, pr), (qa, qr)] = piece.ends.map(split);
        let [u, v] = piece.off;
        let (along, across) = if k == 0 { (u, v) } else { (v, u) };
        let (run, rise) = (Ivl::from(qa) - Ivl::from(pa), Ivl::from(qr) - Ivl::from(pr));
        // The straight side from one place and row to another; none along one row, which it
        // does not cross.
        let chord = |(a, r): (f64, f64), (b, t): (f64, f64), off: f64, loose: f64| {
            let (rows, at, course) = if r < t {
                ([r, t], [a, b], Course::Up)
            } else {
                ([t, r], [b, a], Course::Down)
            };
            (r != t).then_some(Self {
                rows,
                at,
                off,
                loose,
                course,
            })
        };
        let bounded = along.is_finite() && across.is_finite();
        if bounded && run.mig() > 4.0 * along && run.mig() >= rise.mag() {
            let slope = Ivl::from(rise.mag()) / Ivl::from(run.mig());
            // An exact chord's is nought, which the outward rounding of the sum would not give.
            let by = if along == 0.0 && across == 0.0 {
                0.0
            } else {
                (Ivl::from(across) + slope * Ivl::from(along)).hi
            };
            let down = (pa < qa) != back;
            let moved = |r: f64| {
                if down {
                    (Ivl::from(r) - Ivl::from(by)).lo
                } else {
                    (Ivl::from(r) + Ivl::from(by)).hi
                }
            };
            // An exact chord stays where it is.
            let (pm, qm) = if by > 0.0 {
                (moved(pr), moved(qr))
            } else {
                (pr, qr)
            };
            let loose = if by <= row_grain {
                0.0
            } else {
                // The whole run where the chord lies in one row.
                run.mag() * (by / rise.mag()).min(1.0)
            };
            return [
                chord((pa, pr), (pa, pm), 0.0, loose),
                chord((pa, pm), (qa, qm), 0.0, loose),
                chord((qa, qm), (qa, qr), 0.0, loose),
            ];
        }
        if bounded && rise.mig() > 4.0 * across {
            let slant = Ivl::from(run.mag()) / Ivl::from(rise.mig());
            let off = (Ivl::from(along) + slant * Ivl::from(across)).hi;
            return [chord((pa, pr), (qa, qr), off, off), None, None];
        }
        let about = |p: f64, q: f64, off: f64| {
            let all = Ivl::from(p).hull(Ivl::from(q)) + Ivl::new(-off, off);
            [all.lo, all.hi]
        };
        let within = Self {
            rows: about(pr, qr, across),
            at: about(pa, qa, along),
            off: 0.0,
            loose: f64::INFINITY,
            course: Course::Within,
        };
        [
            Some(within),
            chord((pa, pr), (pa, qr), 0.0, f64::INFINITY),
            None,
        ]
    }

    /// Between which places it stands in `row`, one of its own, `grain` more to each side.
    fn places(&self, row: f64, grain: f64) -> Ivl {
        let [a, b] = self.at;
        let at = if self.course == Course::Within {
            Ivl::new(a, b)
        } else {
            let [lo, hi] = self.rows.map(Ivl::from);
            let part = (Ivl::from(row) - lo) / (hi - lo);
            let on = Ivl::from(a) + part * (Ivl::from(b) - Ivl::from(a));
            on + Ivl::new(-self.off, self.off)
        };
        at + Ivl::new(-grain, grain)
    }

    /// Its sides across the gap `rows`, moved outward, and by `grain` more, for [`Lane::of`]'s
    /// `back`.
    fn edges(
        &self,
        piece: usize,
        rows: [f64; 2],
        back: bool,
        grain: f64,
    ) -> impl Iterator<Item = Edge> {
        let at = rows.map(|row| self.places(row, grain));
        let edge = |start: bool, count: f64| Edge {
            side: Side {
                at: at.map(|x| if start { x.lo } else { x.hi }),
                start,
            },
            step: if start { count } else { -count },
            loose: self.loose,
            piece,
        };
        let [first, second] = match self.course {
            Course::Within => [Some(edge(true, ANY_COUNT)), Some(edge(false, ANY_COUNT))],
            Course::Down => [Some(edge(!back, 1.0)), None],
            Course::Up => [Some(edge(back, 1.0)), None],
        };
        first.into_iter().chain(second)
    }
}

/// A side of the gap between two rows, moved outward ([`held_to_one_place`]).
struct Edge {
    side: Side,
    /// How much the count of a place grows past it.
    step: f64,
    /// Its lane's `loose`, and which piece's that is.
    loose: f64,
    piece: usize,
}

/// More than a place may be covered by all the pieces together: what a [`Course::Within`] piece
/// may cover it by.
const ANY_COUNT: f64 = 4.0 * FOLLOWED_PIECES as f64;

/// Halvings of a stretch's rows before its length is taken as past the zone: they bring the
/// bound on the surface's step along a row to where the stretch is, on a side that slants.
const STRETCH_DEPTH: u32 = 8;

/// The rounding of the places [`Followed::read`] reads, as a part of the largest it handles, `m`:
/// 64 units in the last place.
///
/// Two sides cross where the difference of their places, a straight line in the fraction of the
/// gap, is a whole number of periods. That fraction is a rounded quotient, and near-by
/// crossings of other pairs may come out in the other order. But what the rounding is worth is
/// bounded in places, whatever the slope: with `e` the machine epsilon, the two differences are
/// off by `e m` each, the whole periods by `e m`, and with the subtractions and the quotient the
/// difference stands within `12 e m` of the whole periods at the fraction found, and at a gap's
/// end where the crossing was found outside it. The order at a part's middle is read from places
/// each within `5 e m`. So where two sides stand in another order anywhere in the part than the
/// one read, they are less than `32 e m` apart there (a line that is `x` at an interval's middle
/// and does not change its sign inside is at most `2 x` on it).
///
/// So with each side moved outward by twice that, there are sides in the order read, all over
/// the part, that stand off the moved ones by at most `32 e m` and still outward of the loops':
/// what is covered twice lies in the stretches read, each a grain wider ([`Followed::within`]
/// takes two, its own arithmetic with them).
const PLACE_GRAIN: f64 = 64.0 * f64::EPSILON;

/// The part of a stretch's width a side may stand off its chord by and be taken as followed:
/// halving it further would not bring the stretch to the zone, or only one within some
/// hundredths of it. It decides when to stop, for the refusal, never that a stretch is held.
const FOLLOWED_PART: f64 = 1.0 / 64.0;

/// The reading of [`held_to_one_place`].
struct Followed<'a> {
    surface: &'a Surface,
    k: usize,
    period: f64,
    zone: f64,
    /// [`PLACE_GRAIN`] of the largest place read.
    grain: f64,
}

/// A stretch covered twice between two fractions of a gap: its first and last sides, and the
/// periods the last is moved on by to stand past the first.
struct Stretch<'a> {
    from: &'a Side,
    to: &'a Side,
    on: f64,
}

impl Stretch<'_> {
    /// Its width at the fraction `s` of the gap.
    fn width(&self, s: f64) -> f64 {
        self.to.place(s) - self.from.place(s) + self.on
    }
}

impl Followed<'_> {
    /// Which of `pieces` to halve, none where every stretch covered twice is held to the zone.
    /// `None` where one is not and halving cannot help, or the work is past its caps.
    fn read<E>(&self, pieces: &[Piece<'_>], pay: &mut Pay<'_, E>) -> Result<Option<Vec<bool>>, E> {
        pass(4 * pieces.len(), pay)?;
        let mut cut: Vec<bool> = pieces
            .iter()
            .map(|piece| !piece.off.iter().all(|x| x.is_finite()))
            .collect();
        if cut.contains(&true) {
            return Ok(Some(cut));
        }
        // The largest place and row of the pieces. A lane moved along its rows moves by less
        // than half of its run more, so no side stands past twice the first.
        let most = |of: fn(Point2) -> f64, off: fn([f64; 2]) -> f64| {
            pieces
                .iter()
                .flat_map(|p| p.ends.map(|e| of(e).abs() + off(p.off)))
                .fold(0.0, f64::max)
        };
        let most = [most(|p| p.x, |o| o[0]), most(|p| p.y, |o| o[1])];
        let (place, row) = if self.k == 0 {
            (most[0], most[1])
        } else {
            (most[1], most[0])
        };
        if !(place.is_finite() && row.is_finite()) {
            return Ok(None);
        }
        let read = Self {
            grain: PLACE_GRAIN * (2.0 * place + self.period),
            ..*self
        };
        let mut left = [CROSSINGS, FOLLOWED_PAIRS];
        // The count either way round: a clockwise face, or one read along `v`, counts down.
        for back in [false, true] {
            let grain = PLACE_GRAIN * row;
            let held = read.one_way(pieces, back, grain, &mut left, &mut cut, pay)?;
            if held.is_none() {
                return Ok(None);
            }
        }
        Ok(Some(cut))
    }

    /// [`Followed::read`] for the face lying one way of its sides ([`Lane::of`]'s `back`),
    /// marking in `cut`, with the crossings and pairs `left` to read.
    fn one_way<E>(
        &self,
        pieces: &[Piece<'_>],
        back: bool,
        row_grain: f64,
        [left, pairs]: &mut [usize; 2],
        cut: &mut [bool],
        pay: &mut Pay<'_, E>,
    ) -> Result<Option<()>, E> {
        // Up to three lanes a piece, sorted, and their rows.
        pass(12 * pieces.len(), pay)?;
        let mut lanes: Vec<(usize, Lane)> = Vec::with_capacity(pieces.len());
        for (i, piece) in pieces.iter().enumerate() {
            let of = Lane::of(piece, self.k, back, row_grain);
            lanes.extend(of.into_iter().flatten().map(|l| (i, l)));
        }
        let mut rows: Vec<f64> = lanes.iter().flat_map(|(_, l)| l.rows).collect();
        if !rows.iter().all(|r| r.is_finite()) {
            return Ok(None);
        }
        rows.sort_by(f64::total_cmp);
        rows.dedup();
        lanes.sort_by(|a, b| a.1.rows[0].total_cmp(&b.1.rows[0]));
        let mut coming = lanes.iter().peekable();
        let mut across: Vec<&(usize, Lane)> = Vec::new();
        for w in rows.windows(2) {
            let &[lo, hi] = w else { continue };
            pass(2 * across.len(), pay)?;
            across.retain(|(_, l)| l.rows[1] >= hi);
            while let Some(next) = coming.next_if(|(_, l)| l.rows[0] <= lo) {
                if next.1.rows[1] >= hi {
                    across.push(next);
                }
            }
            let edges: Vec<Edge> = across
                .iter()
                .flat_map(|(i, l)| l.edges(*i, [lo, hi], back, self.grain))
                .collect();
            let mut reads = vec![0.0, 1.0];
            for (i, a) in edges.iter().enumerate() {
                let others = edges.iter().skip(i + 1);
                pass(others.len(), pay)?;
                for b in others {
                    let Some(rest) = pairs.checked_sub(1) else {
                        return Ok(None);
                    };
                    *pairs = rest;
                    if !crossings(&a.side, &b.side, self.period, &mut reads, left) {
                        return Ok(None);
                    }
                }
            }
            pass(reads.len(), pay)?;
            reads.sort_by(f64::total_cmp);
            reads.dedup();
            for w in reads.windows(2) {
                let &[s, e] = w else { continue };
                let held = self.hold(&edges, [lo, hi], [s, e], cut, pay)?;
                if held.is_none() {
                    return Ok(None);
                }
            }
        }
        Ok(Some(()))
    }

    /// Holds each stretch `edges` cover twice between the fractions `part` of the gap `rows`,
    /// where no two of them cross but by rounding ([`PLACE_GRAIN`]), to the zone, marking in `cut` the pieces to halve for one
    /// that is not. `None` where its pieces are followed already.
    fn hold<E>(
        &self,
        edges: &[Edge],
        rows: [f64; 2],
        part: [f64; 2],
        cut: &mut [bool],
        pay: &mut Pay<'_, E>,
    ) -> Result<Option<()>, E> {
        pass(4 * edges.len(), pay)?;
        let mid = 0.5 * (part[0] + part[1]);
        // Each edge with its place round the period and the whole periods before that.
        let mut round: Vec<(f64, f64, &Edge)> = edges
            .iter()
            .map(|e| {
                let at = e.side.place(mid);
                let before = (at / self.period).floor() * self.period;
                (at - before, before, e)
            })
            .collect();
        round.sort_by(|a, b| a.0.total_cmp(&b.0));
        // The loops are closed, so a row's steps add up to nought, and the count before the
        // first edge is what the edges' whole periods make it.
        let turns = |(_, before, e): &(f64, f64, &Edge)| e.step * (before / self.period).round();
        let mut count = -round.iter().map(turns).sum::<f64>();
        let twice: Vec<bool> = round
            .iter()
            .map(|(_, _, e)| {
                count += e.step;
                count > 1.5
            })
            .collect();
        if !twice.contains(&true) {
            return Ok(Some(()));
        }
        let Some(once) = twice.iter().position(|t| !t) else {
            return Ok(loosen(round.iter().map(|x| x.2), self.period, cut));
        };
        // From a place covered once round to itself, past the period's end.
        let ring = || {
            round
                .iter()
                .zip(&twice)
                .cycle()
                .skip(once + 1)
                .take(round.len())
        };
        let wraps = round.len() - once - 1;
        let mut open: Option<(usize, &(f64, f64, &Edge))> = None;
        for (i, (edge, twice)) in ring().enumerate() {
            match open {
                None if *twice => open = Some((i, edge)),
                Some((j, first)) if !twice => {
                    let wrap = if j < wraps && i >= wraps {
                        self.period
                    } else {
                        0.0
                    };
                    let stretch = Stretch {
                        from: &first.2.side,
                        to: &edge.2.side,
                        on: first.1 - edge.1 + wrap,
                    };
                    if !self.within(&stretch, rows, part, STRETCH_DEPTH, pay)? {
                        let width = stretch.width(part[0]).max(stretch.width(part[1]));
                        let sides = ring().skip(j).take(i - j + 1).map(|(x, _)| x.2);
                        if loosen(sides, width, cut).is_none() {
                            return Ok(None);
                        }
                    }
                    open = None;
                }
                _ => {}
            }
        }
        Ok(Some(()))
    }

    /// Whether the places of `stretch` over the fractions `part` of the gap `rows` stand within
    /// the zone of each other, row by row: its width by the most the surface steps along a row
    /// over the box that holds it, the part halved where that is too much. A stretch of half
    /// the period is a wrap whatever its length, as in [`one_place`].
    fn within<E>(
        &self,
        stretch: &Stretch<'_>,
        rows: [f64; 2],
        part: [f64; 2],
        depth: u32,
        pay: &mut Pay<'_, E>,
    ) -> Result<bool, E> {
        let [s, e] = part;
        let width = stretch.width(s).max(stretch.width(e)) + 2.0 * self.grain;
        if width <= 0.0 {
            return Ok(true);
        }
        if width.is_nan() || width >= 0.5 * self.period {
            return Ok(false);
        }
        let over = {
            let row = |s: f64| {
                Ivl::from(rows[0]) + Ivl::from(s) * (Ivl::from(rows[1]) - Ivl::from(rows[0]))
            };
            let across = row(s).hull(row(e));
            let from = Ivl::from(stretch.from.place(s)).hull(Ivl::from(stretch.from.place(e)));
            let along = from + Ivl::new(-self.grain, width);
            let (u, v) = if self.k == 0 {
                (along, across)
            } else {
                (across, along)
            };
            Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)
        };
        pay(boxed(self.surface, over))?;
        let length = || {
            let jet = self.surface.jet1_over(over?)?;
            let rate = if self.k == 0 { jet.su } else { jet.sv };
            Some((rate.norm() * Ivl::from(width)).hi)
        };
        if length().is_some_and(|l| l <= self.zone) {
            return Ok(true);
        }
        let mid = 0.5 * (s + e);
        Ok(depth > 0
            && self.within(stretch, rows, [s, mid], depth - 1, pay)?
            && self.within(stretch, rows, [mid, e], depth - 1, pay)?)
    }
}

/// Marks in `cut` the pieces of the `edges` of a stretch `width` wide that may stand off their
/// chords by a part of it that counts ([`FOLLOWED_PART`]). `None` where there are none.
fn loosen<'a>(edges: impl Iterator<Item = &'a Edge>, width: f64, cut: &mut [bool]) -> Option<()> {
    let mut any = None;
    for e in edges {
        if e.loose > FOLLOWED_PART * width {
            *cut.get_mut(e.piece)? = true;
            any = Some(());
        }
    }
    any
}

/// Whether the stretches along the closed direction `k` the face covers twice ([`overlaps`])
/// are one place: where each lies (its far end in its own row, and every sample of that row
/// whose place along `k` falls in it), the point its width back along `k` lies within the
/// zone. A loop whose vertex at a seam stands off the seam by less than the zone (a merged
/// point's gap within the resolution, recorded as exact) covers the stretch between them
/// twice, and within the zone two places are one. A stretch of half the period or more is a
/// wrap whatever its points (a whole extra turn lands every point on itself).
///
/// The width is read on the surface where the stretch is, not at every sample: a parameter's
/// step is not the same length everywhere. A cylinder's `u` runs its rational quarter arcs,
/// where a step is `2 sqrt(2) / pi` of it on the wall at a quarter's ends and more towards its
/// middle, so a vertex a zone off the seam, its stretch read a quarter round, stood 1.17 zones
/// off (PF670: a screw 0.86 to 1 zones off its hole, its wall's piece below the plate).
///
/// Each stretch of a row is held to its own width, not the widest's: on a cone the same width in
/// `u` is longer where the radius is larger, and the widest stretch need not be where the
/// face is widest. A face cut along a ruling whose vertices stand off it by under the zone,
/// a little more at the small end than at the large (a rod turned a hair about a cone ruling,
/// its merged feet midway between the ruling's and the rest's, PF3390), covers its large end
/// twice over less of `u` than its small end, or not at all; read with the small end's width
/// there it stood a zone off (`FaceWraps` on a valid union). A row the face covers once holds
/// no stretch. A folded face may cover one row twice in several stretches, and each is held:
/// on a surface whose step in `u` varies along the row, the longest in `u` may be well within
/// the zone while a shorter one stands zones off (PF3453).
///
/// The stretch is what the face covers twice, not the loops' span past a period: a strip wound
/// round a cylinder spans several periods and covers each place once, and where its two sides
/// meet across a seam a hair over a period apart, that hair is how far the places are apart
/// (PF940). The zone is the resolution's, the same for every face.
fn one_place<E>(
    surface: &Surface,
    rings: &[Vec<Point2>],
    k: usize,
    period: f64,
    cover: &Overlaps,
    res: Resolution,
    pay: &mut Pay<'_, E>,
) -> Result<bool, E> {
    let zone = res.zone().mm();
    let place = |along: f64, row: f64| {
        if k == 0 {
            Point2::new(along, row)
        } else {
            Point2::new(row, along)
        }
    };
    let split = |p: &Point2| if k == 0 { (p.x, p.y) } else { (p.y, p.x) };
    // A place `along` in `row` inside the stretch `t` stands within the zone of the place its
    // width back.
    let held = |t: &Twice, along: f64, row: f64, pay: &mut Pay<'_, E>| {
        if (along - t.from).rem_euclid(period) > t.width {
            return Ok(true);
        }
        pay(2)?;
        let at = |along: f64| surface.point(place(along, row));
        Ok(dist(at(along), at(along - t.width)) <= zone)
    };
    let reads = &cover.reads;
    // The reads in the row `row`: `reads` is sorted by row.
    let in_row = |row: f64| {
        let lo = reads.partition_point(|t| t.row < row - cover.tol);
        let hi = reads.partition_point(|t| t.row <= row + cover.tol);
        reads.get(lo..hi).unwrap_or_default()
    };
    let widest = cover.widest.width;
    if widest.is_nan() || widest >= 0.5 * period {
        return Ok(false);
    }
    pass(reads.len(), pay)?;
    for t in reads {
        if !held(t, t.from + t.width, t.row, pay)? {
            return Ok(false);
        }
    }
    for ring in rings {
        pass(ring.len(), pay)?;
        for p in ring {
            let (along, row) = split(p);
            let here = in_row(row);
            pass(here.len(), pay)?;
            for t in here {
                if !held(t, along, row, pay)? {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

/// The widest stretch the face covers more than once along the closed direction `k` of period
/// `period`, its loops' samples in `rings` spanning `(lo, hi)`: `None` where that is rounding.
/// A face spanning no more than a period covers no place twice, and its rows are not read.
fn covered_twice<E>(
    period: f64,
    h: Option<(f64, f64)>,
    rings: &[Vec<Point2>],
    k: usize,
    pay: &mut Pay<'_, E>,
) -> Result<Option<Overlaps>, E> {
    let slack = period * WRAP_SLACK;
    if !h.is_some_and(|(lo, hi)| hi - lo > period + slack) {
        return Ok(None);
    }
    let mut cover = overlaps(rings, k, period, pay)?;
    let widest = cover.widest.width;
    if widest.is_nan() || widest <= slack {
        return Ok(None);
    }
    cover.reads.retain(|t| t.width > slack);
    Ok(Some(cover))
}

/// The stretches a face covers more than once along a closed direction, row by row
/// ([`overlaps`]).
#[derive(Clone, Debug)]
struct Overlaps {
    /// The widest.
    widest: Twice,
    /// Every stretch at every row read (each gap's ends and the crossings inside it), sorted
    /// by row; none where a side is not finite.
    reads: Vec<Twice>,
    /// Rows this close are one.
    tol: f64,
}

/// A stretch a face covers more than once along a closed direction ([`overlaps`]).
#[derive(Clone, Copy, Debug)]
struct Twice {
    /// How wide it is along the direction.
    width: f64,
    /// Where it starts along the direction, within one period.
    from: f64,
    /// The row (the other parameter) it was read at.
    row: f64,
}

/// The first of a pcurve's samples `uvs` that is [`JUMP`] of a period or more from the one
/// before it, in a closed direction of `domain`.
fn jump(domain: UvDomain, uvs: &[Point2; SEGMENTS + 1]) -> Option<usize> {
    let far = |d: &ParamDomain, delta: f64| d.period().is_some_and(|p| delta.abs() >= JUMP * p);
    uvs.windows(2)
        .position(|w| matches!(w, [a, b] if far(&domain.u, b.x - a.x) || far(&domain.v, b.y - a.y)))
        .map(|k| k + 1)
}

/// Whether the pcurve `curve` over `interval` turns so far round a closed direction of
/// `domain` that two of its [`SEGMENTS`] + 1 regular samples step [`JUMP`] of a period or
/// more apart: more than about seven turns. The check itself follows any number of turns
/// ([`followed`]); this is the joining rule a caller keeps (`turns_past_check`), which
/// leaves a thread's crest in its pieces a turn each.
pub(crate) fn jumps(domain: UvDomain, curve: &Curve2, interval: Extent1d) -> bool {
    jump(domain, &params(interval).map(|t| curve.point(t))).is_some()
}

/// Halvings of a flagged step before a span whose ends still stand [`JUMP`] of a period
/// apart is a jump: a span 2^-48 of the step wide.
const JUMP_DEPTH: u32 = 48;

/// Samples [`followed`] may take for one step before it stops and calls the step a jump, as
/// the regular samples alone would: enough for a line of about 7000 turns in one step.
const JUMP_SAMPLES: usize = 1 << 14;

/// Whether the pcurve `curve` is followed from its sample at `a` to the one at `b`, `a < b`,
/// which stand [`JUMP`] of a period or more apart in a closed direction of `domain`: the step
/// is halved until each piece's ends are closer than that, every new sample held to the edge
/// by `on_edge` as the regular samples are (its error returned). So a pcurve turning with its
/// edge passes however many turns it makes, and one turning faster than its edge between the
/// regular samples is still refused. Each halving of a line halves the step exactly, so a
/// line takes `ceil(log2(step / (JUMP period)))` halvings. `Ok(false)` when followed;
/// `Ok(true)` (a jump) for a piece whose ends still stand that far apart after [`JUMP_DEPTH`]
/// halvings (the curve moves most of a period in no parameter: a break at a full knot), or a
/// step needing more than [`JUMP_SAMPLES`] samples.
fn followed<E>(
    domain: UvDomain,
    curve: &Curve2,
    (a, b): (f64, f64),
    (pa, pb): (Point2, Point2),
    on_edge: impl Fn(f64, Point2, &mut Pay<'_, E>) -> Result<(), E>,
    pay: &mut Pay<'_, E>,
) -> Result<bool, E> {
    let far = |d: &ParamDomain, delta: f64| !d.period().is_none_or(|p| delta.abs() < JUMP * p);
    let apart = |p: Point2, q: Point2| far(&domain.u, q.x - p.x) || far(&domain.v, q.y - p.y);
    // Most steps are not flagged: decided before anything is allocated.
    if !apart(pa, pb) {
        return Ok(false);
    }
    let mut stack = vec![(a, pa, b, pb, 0_u32)];
    let mut samples = 0_usize;
    while let Some((lo, plo, hi, phi, depth)) = stack.pop() {
        if !apart(plo, phi) {
            continue;
        }
        let mid = 0.5 * (lo + hi);
        samples += 1;
        if depth >= JUMP_DEPTH || samples > JUMP_SAMPLES || !(lo < mid && mid < hi) {
            return Ok(true);
        }
        // The sample, its lift and the edge's point.
        pay(3)?;
        let pm = curve.point(mid);
        on_edge(mid, pm, pay)?;
        stack.push((mid, pm, hi, phi, depth + 1));
        stack.push((lo, plo, mid, pm, depth + 1));
    }
    Ok(false)
}

/// Per direction of `domain`, whether the samples of `loops` (their uses' pcurves; a point use
/// adds its point, as `use_check` does) span more than a period there. Only such a face can
/// cover a place twice ([`covered_twice`]): for a writer to leave the others as they are.
pub(crate) fn past_a_period(domain: UvDomain, loops: &[LoopRecord]) -> [bool; 2] {
    let mut hull = [(f64::INFINITY, f64::NEG_INFINITY); 2];
    let mut take = |p: Point2| {
        for ((lo, hi), x) in hull.iter_mut().zip([p.x, p.y]) {
            (*lo, *hi) = (lo.min(x), hi.max(x));
        }
    };
    for u in loops.iter().flat_map(|l| &l.uses) {
        match &u.geom {
            UseGeom::Point(p) => take(*p),
            UseGeom::Pcurve { curve, interval } => {
                for t in params(*interval) {
                    take(curve.point(t));
                }
            }
        }
    }
    let [u, v] = hull;
    [(domain.u, u), (domain.v, v)].map(|(d, (lo, hi))| {
        d.period()
            .is_some_and(|period| hi - lo > period + period * WRAP_SLACK)
    })
}

/// The widest stretch the face covers more than once along the closed direction `k` (`0` for
/// `u`) of period `period`, at any one value of the other: each loop a closed polygon of its
/// samples (`closure` holds them closed in uv), places a period apart one place. A face whose
/// loops span more than a period may still cover each place once: a seam sheared along the
/// face (a cylinder's seam twisted to a helix) makes its strip a parallelogram, a period wide
/// in every row. And one no row of which is a period wide may cover a place twice: an arch
/// whose feet stand a period apart.
///
/// Between two samples' rows the loops' sides are straight, so a stretch's width is linear in
/// the row until two sides cross at one place. Its largest is at an end of the gap or at such a
/// crossing. Rows within a billionth of the height are taken as one, so no read falls across a
/// segment flat to rounding. Infinite where a side is not finite, or the sides cross more than
/// [`CROSSINGS`] times. The stretch carries where it starts and the row it was read at.
///
/// With it, every stretch at every row read (each gap's ends and the crossings inside it),
/// for [`one_place`] to hold each to its own width.
fn overlaps<E>(
    rings: &[Vec<Point2>],
    k: usize,
    period: f64,
    pay: &mut Pay<'_, E>,
) -> Result<Overlaps, E> {
    // The samples' rows in order, the sides between them, and where each is taken up and put down.
    pass(8 * rings.iter().map(Vec::len).sum::<usize>(), pay)?;
    let split = |p: &Point2| if k == 0 { (p.x, p.y) } else { (p.y, p.x) };
    let mut rows: Vec<f64> = rings.iter().flatten().map(|p| split(p).1).collect();
    rows.sort_by(f64::total_cmp);
    let tol = match (rows.first(), rows.last()) {
        (Some(lo), Some(hi)) => (hi - lo) * 1e-9,
        _ => 0.0,
    };
    rows.dedup_by(|b, a| *b - *a <= tol);
    let sides: Vec<_> = rings
        .iter()
        .flat_map(|ring| ring.iter().zip(ring.iter().cycle().skip(1)))
        .map(|(p, q)| (split(p), split(q)))
        .collect();
    let mut widest = Twice {
        width: 0.0,
        from: 0.0,
        row: rows.first().copied().unwrap_or(0.0),
    };
    let mut every: Vec<Twice> = Vec::new();
    let mut left = CROSSINGS;
    let mut sweep = Sweep::new(&rows, sides.iter().map(|((_, pb), (_, qb))| [*pb, *qb]));
    for (gap, w) in rows.windows(2).enumerate() {
        let &[lo, hi] = w else { continue };
        // The sides across the gap, at its ends, and whether the face starts there.
        let over = sweep.across(gap);
        pass(over.len(), pay)?;
        let across: Vec<Side> = over
            .filter_map(|i| sides.get(i))
            .map(|&((pa, pb), (qa, qb))| {
                #[cfg(test)]
                tests::look();
                let at = |c: f64| pa + (c - pb) / (qb - pb) * (qa - pa);
                Side {
                    at: [at(lo), at(hi)],
                    start: qb < pb,
                }
            })
            .collect();
        let mut reads = vec![0.0, 1.0];
        let read = across.iter().flat_map(|s| s.at).all(f64::is_finite)
            && all_crossings(&across, period, &mut reads, &mut left, pay)?;
        if !read {
            return Ok(Overlaps {
                widest: Twice {
                    width: f64::INFINITY,
                    from: 0.0,
                    row: lo,
                },
                reads: Vec::new(),
                tol,
            });
        }
        for s in reads {
            pass(2 * across.len(), pay)?;
            let row = lo + s * (hi - lo);
            for (width, from) in overlap_at(&across, s, period) {
                let read = Twice { width, from, row };
                if width > widest.width {
                    widest = read;
                }
                every.push(read);
            }
        }
    }
    pass(every.len(), pay)?;
    every.sort_by(|a, b| a.row.total_cmp(&b.row));
    Ok(Overlaps {
        widest,
        reads: every,
        tol,
    })
}

/// The sides across each gap between two rows, the gaps asked in order.
/// perf: each side is taken up at the first gap it is across and put down past the last, so a gap
/// costs what is across it. A face of many holes was read whole for each of its rows (#2478).
struct Sweep {
    /// By gap, the sides first across it, and those no longer across it, the last first.
    up: Vec<(usize, usize)>,
    down: Vec<(usize, usize)>,
    across: BTreeSet<usize>,
}

impl Sweep {
    /// Of the sides between the rows `ends`, against the gaps of `rows`, which are in order. A side
    /// is across a gap where one of its ends alone is at or below the gap's middle.
    fn new(rows: &[f64], ends: impl Iterator<Item = [f64; 2]>) -> Self {
        let mids: Vec<f64> = rows
            .windows(2)
            .filter_map(|w| match w {
                [lo, hi] => Some(lo + 0.5 * (hi - lo)),
                _ => None,
            })
            .collect();
        // Nothing is across a gap with no middle: rows not finite, first and last of all.
        let first = mids.iter().take_while(|m| m.is_nan()).count();
        let told = mids.get(first..).unwrap_or_default();
        let told = told.split(|m| m.is_nan()).next().unwrap_or_default();
        // The first gap whose middle `row` is at or below; past the last for a NaN.
        let from = |row: f64| {
            let below =
                |m: &f64| !matches!(row.partial_cmp(m), Some(Ordering::Less | Ordering::Equal));
            first + told.partition_point(below)
        };
        let (mut up, mut down) = (Vec::new(), Vec::new());
        for (i, [p, q]) in ends.enumerate() {
            let (p, q) = (from(p), from(q));
            if p != q {
                up.push((p.min(q), i));
                down.push((p.max(q), i));
            }
        }
        for by_gap in [&mut up, &mut down] {
            by_gap.sort_unstable_by(|a, b| b.cmp(a));
        }
        Self {
            up,
            down,
            across: BTreeSet::new(),
        }
    }

    /// The sides across `gap`, in their own order.
    fn across(&mut self, gap: usize) -> impl ExactSizeIterator<Item = usize> + '_ {
        while let Some((_, i)) = self.up.pop_if(|(at, _)| *at <= gap) {
            self.across.insert(i);
        }
        while let Some((_, i)) = self.down.pop_if(|(at, _)| *at <= gap) {
            self.across.remove(&i);
        }
        self.across.iter().copied()
    }
}

/// [`crossings`] of every two of `sides`, in order; `false` at the first that is.
/// perf: only the pairs of [`may_cross`] are asked, or every two where those are too many to hold.
fn all_crossings<E>(
    sides: &[Side],
    period: f64,
    out: &mut Vec<f64>,
    left: &mut usize,
    pay: &mut Pay<'_, E>,
) -> Result<bool, E> {
    let mut near = Vec::new();
    if !may_cross(sides, period, PAIRS, &mut near, pay)? {
        for (i, a) in sides.iter().enumerate() {
            for some in sides.get(i + 1..).unwrap_or_default().chunks(BLOCK) {
                pass(some.len(), pay)?;
                if !some.iter().all(|b| crossings(a, b, period, out, left)) {
                    return Ok(false);
                }
            }
        }
        return Ok(true);
    }
    // A block at a time, so that a stop is heard on the way.
    for some in near.chunks(BLOCK) {
        pass(some.len(), pay)?;
        let mut pairs = (some.iter()).filter_map(|&(i, j)| sides.get(i).zip(sides.get(j)));
        if !pairs.all(|(a, b)| crossings(a, b, period, out, left)) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The most pairs [`may_cross`] holds: 16 MiB of them, and as they grow into that the 8 MiB they
/// grow out of. Sides that each run most of the way round the period all meet, and a row through
/// thousands has too many to list.
const PAIRS: usize = 1 << 20;

/// The pairs of `sides` that may stand at one place in the gap, whole periods apart, in order, into
/// `out`, which is empty: all for which [`crossings`] does anything. `false` where they pass `most`,
/// one found from both of its sides counted twice: `out` never holds more.
/// perf: a side stays between its places at the gap's two rows, so two whose spans round the period
/// are apart cross nowhere. A row through many holes asked each of its sides about every other
/// (#2478).
///
/// `pay` is asked for each [`READ_PER_UNIT`] spans, and each as many pairs, before the first of them is
/// gone through or listed.
fn may_cross<E>(
    sides: &[Side],
    period: f64,
    most: usize,
    out: &mut Vec<(usize, usize)>,
    pay: &mut Pay<'_, E>,
) -> Result<bool, E> {
    pass(sides.len(), pay)?;
    // Each span as its start in the period and its length, grown by far more than the rounding of
    // the places and of the turns between them.
    let mut spans: Vec<(f64, f64, usize)> = sides
        .iter()
        .enumerate()
        .map(|(i, s)| {
            let [a, b] = s.at;
            let grain = (a.abs().max(b.abs()) + period) * SPAN_GRAIN;
            let (lo, hi) = (a.min(b) - grain, a.max(b) + grain);
            (lo.rem_euclid(period), hi - lo, i)
        })
        .collect();
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    for (k, &(start, length, i)) in spans.iter().enumerate() {
        if k.is_multiple_of(READ_PER_UNIT) {
            pay(1)?;
        }
        let (before, after) = spans.split_at(k);
        let ahead = after.iter().skip(1).map(|x| (x.0, x.2));
        let round = before.iter().map(|x| (x.0 + period, x.2));
        // A span that is no number is asked about every other.
        let near = (ahead.chain(round))
            .take_while(|(at, _)| at.partial_cmp(&(start + length)) != Some(Ordering::Greater));
        for (_, j) in near {
            if out.len() == most {
                return Ok(false);
            }
            if out.len().is_multiple_of(READ_PER_UNIT) {
                pay(1)?;
            }
            out.push((i.min(j), i.max(j)));
        }
    }
    out.sort_unstable();
    out.dedup();
    Ok(true)
}

/// How much a span of [`may_cross`] is grown by, as a share of its place and the period: 2^-40,
/// 4,096 roundings.
const SPAN_GRAIN: f64 = f64::EPSILON * 4096.0;

/// A loop's side across the gap between two rows.
struct Side {
    /// Where it stands at the gap's first and last row.
    at: [f64; 2],
    /// Whether the face lies past it (it runs down) or before it.
    start: bool,
}

impl Side {
    /// Where it stands at the fraction `s` of the gap.
    fn place(&self, s: f64) -> f64 {
        let [a, b] = self.at;
        a + s * (b - a)
    }
}

/// The most places at which a face's sides may cross, over all its rows, whole periods apart
/// counted each: a cap on the work of [`overlaps`], not a tolerance. Past it the face is read
/// as covering a place twice without end, so it is refused.
const CROSSINGS: usize = 1 << 18;

/// The fractions inside the gap at which `a` and `b` stand at one place, whole periods apart,
/// into `out`, each taken off `left`. `false` where `left` does not hold them, or they stand so
/// many periods apart that one turn more is no longer another number, or nowhere finite.
#[must_use]
fn crossings(a: &Side, b: &Side, period: f64, out: &mut Vec<f64>, left: &mut usize) -> bool {
    #[cfg(test)]
    tests::look();
    let (d0, d1) = (a.at[0] - b.at[0], a.at[1] - b.at[1]);
    // Asked first: `min` and `max` pass over a NaN.
    if !(d0.is_finite() && d1.is_finite()) {
        return false;
    }
    let (lo, hi) = ((d0.min(d1) / period).ceil(), (d0.max(d1) / period).floor());
    if lo > hi {
        return true;
    }
    // 2^52, half the count to which every whole number is an `f64`.
    let exact = 1.0 / f64::EPSILON;
    let turns = hi - lo + 1.0;
    if !(lo >= -exact && hi <= exact && turns <= *left as f64) {
        return false;
    }
    let turns = turns as usize;
    *left -= turns;
    out.extend((0..turns).filter_map(|i| {
        let s = ((lo + i as f64) * period - d0) / (d1 - d0);
        (s > 0.0 && s < 1.0).then_some(s)
    }));
    true
}

/// Every stretch covered more than once at the fraction `s` of the gap `sides` cross, round
/// one period, each as its width and where it starts.
///
/// How often a place is covered steps up by one past each start and down past each end, and its
/// mean round the period is the row's width over the period, which gives the count before the
/// first side. A gap as wide as rounding does not part two stretches: the row is one where the
/// sides beside it cross, and past it they are one stretch. A folded face covers one row twice
/// in more than one stretch, and each is held on its own ([`one_place`]): the longest in `u`
/// need not be the longest on the surface (PF3453).
fn overlap_at(sides: &[Side], s: f64, period: f64) -> Vec<(f64, f64)> {
    let mut steps: Vec<(f64, f64)> = Vec::with_capacity(sides.len());
    let mut width = 0.0;
    for x in sides {
        let (at, step) = (x.place(s), if x.start { 1.0 } else { -1.0 });
        width -= step * at;
        steps.push((at.rem_euclid(period), step));
    }
    steps.sort_by(|a, b| a.0.total_cmp(&b.0));
    // Each step counts from its place to the period's end.
    let stepped: f64 = steps.iter().map(|(at, step)| step * (period - at)).sum();
    let mut count = ((width - stepped) / period).round();
    // Each run as (width, start). The first closed is kept apart: the stretch open at the
    // period's start joins the one open at its end.
    let (mut runs, mut run, mut first) = (Vec::new(), (0.0_f64, 0.0), None);
    let mut from = 0.0;
    for (at, step) in steps.into_iter().chain([(period, 0.0)]) {
        if count.abs() >= 2.0 {
            if run.0 == 0.0 {
                run.1 = from;
            }
            run.0 += at - from;
        } else if at - from > period * WRAP_SLACK {
            if first.is_none() {
                first = Some(run);
            } else {
                runs.push(run);
            }
            run = (0.0, 0.0);
        }
        count += step;
        from = at;
    }
    match first {
        Some((head, _)) if run.0 > 0.0 => runs.push((run.0 + head, run.1)),
        Some(head) => runs.push(head),
        None => runs.push(run),
    }
    runs.retain(|r| r.0 > 0.0);
    for r in &mut runs {
        r.0 = r.0.min(period);
    }
    runs
}

/// Twice the signed area of the closed polygon `ring`.
fn shoelace(ring: &[Point2]) -> f64 {
    let n = ring.len();
    (0..n)
        .filter_map(|i| Some((ring.get(i)?, ring.get((i + 1) % n)?)))
        .map(|(a, b)| a.x * b.y - b.x * a.y)
        .sum()
}

/// Whether `l` is its own reverse: each use is matched by another use of the loop along the
/// same edge the other way with the same image in uv (a slit, or a tree of slits). Read
/// backwards, such a loop is the same uses, so it has no way to turn; its area is zero in
/// exact arithmetic and its computed sign is rounding. A seam's two uses have different
/// pcurves, so a loop up a seam and back is not one: it encloses a period's strip.
fn self_reverse<E>(l: &LoopRecord, pay: &mut Pay<'_, E>) -> Result<bool, E> {
    let mut paired = vec![false; l.uses.len()];
    for (i, u) in l.uses.iter().enumerate() {
        if paired.get(i) == Some(&true) {
            continue;
        }
        pass(2 * (l.uses.len() - i), pay)?;
        // Its image is compared with that of each later use of its edge the other way, each paid for
        // before it is read.
        let mut partner = None;
        for (j, w) in l.uses.iter().enumerate().skip(i + 1) {
            if paired.get(j) != Some(&false) || w.edge != u.edge || w.sense != u.sense.reversed() {
                continue;
            }
            pass(stored(u), pay)?;
            if w.geom == u.geom {
                partner = Some(j);
                break;
            }
        }
        let Some(j) = partner else {
            return Ok(false);
        };
        for k in [i, j] {
            if let Some(p) = paired.get_mut(k) {
                *p = true;
            }
        }
    }
    Ok(!l.uses.is_empty())
}

/// Each use ends where the next starts in uv, within the budgets of the two ends that meet
/// (`a`'s end and `b`'s start, both at the vertex they share) taken to uv by the surface's
/// larger speed there: the tighter of the two, so a pole's line is crossed only by a
/// pcurve along it. Away from a pole, [`joint_off_pole`]'s per-direction reading holds too,
/// and beside one [`joint_beside_pole`]'s.
fn closure<E: From<GeometryCause>>(
    surface: &Surface,
    id: FaceId,
    lp: usize,
    joints: &[Joint],
    pay: &mut Pay<'_, E>,
) -> Result<(), E> {
    let n = joints.len();
    for (i, a) in joints.iter().enumerate() {
        let Some(b) = joints.get((i + 1) % n) else {
            continue;
        };
        let gap = (a.end.x - b.start.x).abs().max((a.end.y - b.start.y).abs());
        if gap == 0.0 {
            continue;
        }
        pay(1)?;
        let (su, sv) = speeds(surface, a.end);
        let speed = su.max(sv);
        let allowed = if speed > 0.0 {
            (a.end_budget + b.start_budget) / speed
        } else {
            0.0
        };
        let budget = a.end_budget + b.start_budget;
        let corner = || {
            let after = joints.get((i + 2) % n).and_then(|c| c.start_vertex);
            clear_corner(a.start_vertex, b.start_vertex, after)
        };
        // Beside a pole the ends' turn parameter is read to within its rounding only
        // ([`crate::pcurve::turn_rounded`]), as the writer reads the joint.
        let rounded = || {
            let s = crate::pcurve::turn_rounded(surface, a.end, b.start);
            (a.end.x - s.x).abs().max((a.end.y - s.y).abs()) <= allowed
        };
        let past = gap > allowed;
        if past {
            pay(joint_work(surface, a.end, b.start))?;
        }
        let mut open = gap.is_nan();
        if past && !joint_off_pole(surface, a.end, b.start, budget) && !rounded() {
            pay(joint_work(surface, a.end, b.start))?;
            open = !joint_beside_pole(surface, a.end, b.start, budget, corner());
        }
        if open {
            return Err(GeometryCause::LoopOpenInUv {
                face: id,
                lp,
                at: i,
                gap,
                allowed,
            }
            .into());
        }
    }
    Ok(())
}

/// One use's checks ([`use_check`]) asked of the use `u` of face `id` alone, its samples
/// dropped: what the finish refuses in that use, without the loop and face checks
/// (closure, orientation, wrap) that read its neighbours.
pub(crate) fn one_use(
    t: &Tables,
    res: Resolution,
    id: FaceId,
    face: &FaceRecord,
    u: &EdgeUse,
    edge: &EdgeGeom,
) -> Result<(), GeometryCause> {
    let mut ring = Vec::with_capacity(SEGMENTS);
    use_check::<GeometryCause>(
        None,
        t,
        res,
        id,
        face,
        u,
        edge,
        None,
        &mut ring,
        &mut |_| Ok(()),
    )
    .map(|_| ())
}

/// One use's checks; pushes its samples onto `ring` and gives its joint. `around` is a box that holds
/// the use's lift, where one is known ([`pole_checks`]).
#[allow(clippy::too_many_arguments)]
fn use_check<E: From<GeometryCause>>(
    rows: Option<&Rows>,
    t: &Tables,
    res: Resolution,
    id: FaceId,
    face: &FaceRecord,
    u: &EdgeUse,
    edge: &EdgeGeom,
    around: Option<Extent3d>,
    ring: &mut Vec<Point2>,
    pay: &mut Pay<'_, E>,
) -> Result<Joint, E> {
    let surface = &face.surface;
    let dom = surface.domain();
    let rb = reach(u.bound.as_ref(), res);
    let re = reach(edge.accuracy.as_ref(), res);
    let (first, last) = (edge.start(u.sense), edge.end(u.sense));
    let vertex = |v| {
        t.vertices
            .get(v)
            .map(|r| (r.point, reach(r.accuracy.as_ref(), res)))
    };
    let cause = |at: f64| (id, u.edge, u.sense, at);
    let off_domain = |uv: Point2, at: f64, pay: &mut Pay<'_, E>| -> Result<(), E> {
        let off = outside(&dom.u, uv.x).max(outside(&dom.v, uv.y));
        if off > 0.0 {
            let nearest = Point2::new(nearest_in(&dom.u, uv.x), nearest_in(&dom.v, uv.y));
            pay(joint_work(surface, uv, nearest))?;
        }
        if off > 0.0 && !near_domain(surface, uv, rb) {
            let (face, edge, sense, at) = cause(at);
            return Err(GeometryCause::OutsideDomain {
                face,
                edge,
                sense,
                at,
            }
            .into());
        }
        Ok(())
    };
    let start_vertex = vertex(first).map(|(point, reach)| Corner {
        id: first,
        point,
        reach,
        zone: res.zone().mm(),
    });
    let end_off = |lift: Point3, v, at: f64| -> Result<f64, GeometryCause> {
        let Some((p, rv)) = vertex(v) else {
            return Ok(rb + re);
        };
        let gap = dist(lift, p);
        let allowed = rb + re + rv;
        if gap.is_nan() || gap > allowed {
            let (face, edge, sense, _) = cause(at);
            return Err(GeometryCause::UseEndOffVertex {
                face,
                edge,
                sense,
                vertex: v,
                gap: Length::from_mm(gap),
                allowed: Length::from_mm(allowed),
            });
        }
        Ok(allowed)
    };
    let (curve, interval) = match &u.geom {
        UseGeom::Point(p) => {
            pay(1)?;
            off_domain(*p, 0.0, pay)?;
            let lift = surface.point(*p);
            let start_budget = end_off(lift, first, 0.0)?;
            let end_budget = end_off(lift, last, 0.0)?;
            ring.push(*p);
            return Ok(Joint {
                start: *p,
                end: *p,
                start_budget,
                end_budget,
                start_vertex,
            });
        }
        UseGeom::Pcurve { curve, interval } => (curve, *interval),
    };
    let ts = params(interval);
    // Each sample, its lift and, on an edge with a curve, the edge's point.
    let curved = matches!(edge.shape, EdgeShape::Curve { .. });
    let on_poles = matches!(curve, Curve2::Nurbs(_) | Curve2::OnChart(_));
    pay(row(on_poles) + row(net(surface) > 1) + edge_row(edge))?;
    // Lift the whole row once. The endpoint checks read the very same
    // samples as the checks against the edge, in the use's direction.
    let mut uvs = [Point2::ORIGIN; SEGMENTS + 1];
    curve.eval_many(&ts, &mut uvs);
    let mut lifts = [Point3::ORIGIN; SEGMENTS + 1];
    surface.eval_many(&uvs, &mut lifts);
    let lo = (ts[0], uvs[0], lifts[0]);
    let hi = (ts[SEGMENTS], uvs[SEGMENTS], lifts[SEGMENTS]);
    let ((a, uv_first, start), (b, uv_last, end)) = match u.sense {
        Sense::Forward => (lo, hi),
        Sense::Reversed => (hi, lo),
    };
    let start_budget = end_off(start, first, a)?;
    let end_budget = end_off(end, last, b)?;
    let check = |s: f64,
                 uv: Point2,
                 lift: Point3,
                 known: Option<Point3>,
                 pay: &mut Pay<'_, E>|
     -> Result<(), E> {
        off_domain(uv, s, pay)?;
        let (target, allowed) = match &edge.shape {
            EdgeShape::Curve { curve: c, .. } => (Some(known.unwrap_or_else(|| c.point(s))), rb),
            EdgeShape::Collapsed => match vertex(first) {
                Some((p, rv)) => (Some(p), rb + re + rv),
                None => (None, 0.0),
            },
        };
        if let Some(target) = target {
            let gap = dist(lift, target);
            if gap.is_nan() || gap > allowed {
                let (face, edge, sense, at) = cause(s);
                return Err(GeometryCause::PcurveOffEdge {
                    face,
                    edge,
                    sense,
                    at,
                    gap: Length::from_mm(gap),
                    allowed: Length::from_mm(allowed),
                }
                .into());
            }
        }
        Ok(())
    };
    let row = rows.and_then(|m| m.get(u.edge, edge, interval));
    for (i, ((&s, &uv), &p)) in ts.iter().zip(&uvs).zip(&lifts).enumerate() {
        check(s, uv, p, row.and_then(|v| v.get(i).copied()), pay)?;
    }
    let on_edge =
        |s: f64, uv: Point2, pay: &mut Pay<'_, E>| check(s, uv, surface.point(uv), None, pay);
    let mut broken = None;
    for (k, (t, uv)) in ts.windows(2).zip(uvs.windows(2)).enumerate() {
        if let ([a, b], [pa, pb]) = (t, uv)
            && followed(dom, curve, (*a, *b), (*pa, *pb), on_edge, pay)?
        {
            broken = Some(k + 1);
            break;
        }
    }
    if let Some(k) = broken {
        let (face, edge, sense, at) = cause(ts.get(k).copied().unwrap_or(0.0));
        return Err(GeometryCause::PeriodJump {
            face,
            edge,
            sense,
            at,
        }
        .into());
    }
    if curved {
        let within = (rb + re, res.zone().mm());
        let (lo, hi) = match u.sense {
            Sense::Forward => (first, last),
            Sense::Reversed => (last, first),
        };
        let held = [vertex(lo), vertex(hi)];
        pole_checks(surface, around, within, held, curve, &ts, &uvs, cause, pay)?;
    }
    match u.sense {
        Sense::Forward => ring.extend(uvs.iter().take(SEGMENTS)),
        Sense::Reversed => ring.extend(uvs.iter().rev().take(SEGMENTS)),
    }
    Ok(Joint {
        start: uv_first,
        end: uv_last,
        start_budget,
        end_budget,
        start_vertex,
    })
}

/// Whether the check would read `curve` over `interval` on `surface` as a dog-leg at a pole
/// it ends at ([`pole_check`]'s `DogLeg`), with `tol` the use's bound plus its edge's reach:
/// the same samples and the same rule, for a writer to take another pcurve where the one in
/// hand would be refused (PF3997: a weld's circle cut beside a pole, whose chart form turns
/// its `u` there). The vertices are not given, so a curve that goes by the pole between vertices
/// off it, which the check passes, is still read as one here: it is fitted, as it was. `zone` is
/// the resolution. A pass through a pole is not asked about: only a pole an end of the use lifts
/// within `tol` of is checked.
// perf: two lifts per pole; at a pole an end is at, the check's samples and probes.
pub(crate) fn dog_legs(
    surface: &Surface,
    curve: &Curve2,
    interval: Extent1d,
    (tol, zone): (f64, f64),
) -> bool {
    let ts = params(interval);
    let uvs = ts.map(|s| curve.point(s));
    let ends = [uvs[0], uvs[SEGMENTS]];
    poles(surface).into_iter().flatten().any(|p| {
        // Only a pole the use ends at (as the check reads it): a pass is not this
        // question, and `pole_pass`'s search is not run.
        let at = |uv: Point2| dist(surface.point(uv), p.point) <= tol;
        if !ends.into_iter().any(at) {
            return false;
        }
        let r = pole_check::<GeometryCause>(
            surface,
            p,
            tol,
            zone,
            [None; 2],
            curve,
            &ts,
            &uvs,
            &OnceCell::new(),
            |at| (FaceId::from_raw(0), EdgeId::from_raw(0), Sense::Forward, at),
            &mut |_| Ok(()),
        );
        matches!(r, Err(GeometryCause::DogLeg { .. }))
    })
}

/// [`pole_check`] of a use at each pole of `surface`, but one farther from `around`, a box that holds
/// the use's lift, than either tolerance: no sample is at that pole and the use passes it nowhere,
/// so the rules hold.
#[allow(clippy::too_many_arguments)]
fn pole_checks<E: From<GeometryCause>>(
    surface: &Surface,
    around: Option<Extent3d>,
    (tol, zone): (f64, f64),
    held: [Option<(Point3, f64)>; 2],
    curve: &Curve2,
    ts: &[f64; SEGMENTS + 1],
    uvs: &[Point2; SEGMENTS + 1],
    cause: impl Fn(f64) -> (FaceId, EdgeId, Sense, f64),
    pay: &mut Pay<'_, E>,
) -> Result<(), E> {
    // One whole-arcs box of the use, for every pole it is asked against (PF4907).
    let whole = OnceCell::new();
    for p in poles(surface).into_iter().flatten() {
        if around.is_some_and(|b| clear_of(&b, p.point, tol.max(zone))) {
            continue;
        }
        pole_check(
            surface, p, tol, zone, held, curve, ts, uvs, &whole, &cause, pay,
        )?;
    }
    Ok(())
}

/// The pole rules for one pcurve of an edge with a curve. A sample is at the pole when it
/// lifts within `tol` of it. A use may arrive at or leave the pole at an end; then every
/// sample at the pole near that end (the regular samples nearer it than the other end, and
/// probes toward it) has the end's `u`, within `tol` taken to uv by the surface's `v` speed
/// there; one that does not runs along the pole's line (a dog-leg). A use with no end at
/// the pole passes the pole inside itself where its lift comes within `zone` of it,
/// anywhere along it, not only at the regular samples ([`pole_pass`]); one that comes only
/// within `tol` stays off the pole, its `u` defined all along it (PF2707: census lines
/// passing a sphere's pole 9 um off, their budget 15 um). So does one at a fixed `v` more than
/// `zone` from the pole, ends and all: it is a parallel round the pole, no nearer to it at its ends
/// than between them, and its `u` turns with it (PF7797: the rim an arc's end 1.1e-5 off the axis
/// turns). And so does a use that goes a whole turn round the pole, its two ends one place, and is
/// proved to stay more than `zone` from it: its `u` turns by the period, and its ends are where a
/// seam meets it, not at the pole (PF9224: an ellipse round a cone's apex, 1.0e-5 off at its seam).
/// A piece of such a curve is told from one that ends at a vertex on the pole by the vertices
/// (`held`, the point and reach of each end's, where the caller has them): one whose vertices do not
/// reach the pole, and which is proved to stay more than `zone` from it, turns its `u` as it goes by
/// (a corner 1.4e-5 from a ball's pole, the section leaving it across the pole). Without the
/// vertices it is held to the rule.
// perf: a whole turn with its ends between `zone` and `tol` of a pole is asked as a pass is.
#[allow(clippy::too_many_arguments)]
fn pole_check<E: From<GeometryCause>>(
    surface: &Surface,
    p: Pole,
    tol: f64,
    zone: f64,
    held: [Option<(Point3, f64)>; 2],
    curve: &Curve2,
    ts: &[f64; SEGMENTS + 1],
    uvs: &[Point2; SEGMENTS + 1],
    whole: &OnceCell<Option<Extent3d>>,
    cause: impl Fn(f64) -> (FaceId, EdgeId, Sense, f64),
    pay: &mut Pay<'_, E>,
) -> Result<(), E> {
    // The ends' lifts.
    pay(2)?;
    let at_pole = |uv: Point2| dist(surface.point(uv), p.point) <= tol;
    let ends = [(0, ts[0], uvs[0]), (SEGMENTS, ts[SEGMENTS], uvs[SEGMENTS])];
    let on: [bool; 2] = ends.map(|(_, _, uv)| at_pole(uv));
    let apart = ends
        .iter()
        .all(|&(_, _, uv)| dist(surface.point(uv), p.point) > zone);
    let parallel = apart && uvs.iter().all(|uv| uv.y == uvs[0].y);
    // a line's height is one all along where it is at the samples; another curve is asked as a
    // pass is, everywhere on it
    if parallel && matches!(curve, Curve2::Line(_) | Curve2::AngleLine(_)) {
        return Ok(());
    }
    if parallel || on == [false, false] {
        let over = [ts[0], ts[SEGMENTS]];
        return match pole_pass(surface, p.point, zone, curve, over, whole, pay)? {
            Some(s) => {
                let (face, edge, sense, at) = cause(s);
                Err(GeometryCause::PoleNotVertex {
                    face,
                    edge,
                    sense,
                    at,
                }
                .into())
            }
            None => Ok(()),
        };
    }
    let whole_turn = || {
        let [a, b] = [uvs[0], uvs[SEGMENTS]];
        let turned = surface.domain().u.period();
        turned.is_some_and(|p| (b.x - a.x).abs() > 0.5 * p)
            && dist(surface.point(a), surface.point(b)) <= crate::pcurve::POLE_ROUNDING * zone
    };
    if apart
        && whole_turn()
        && pole_pass(
            surface,
            p.point,
            zone,
            curve,
            [ts[0], ts[SEGMENTS]],
            whole,
            pay,
        )?
        .is_none()
    {
        return Ok(());
    }
    let goes_by = |pay: &mut Pay<'_, E>| -> Result<bool, E> {
        let off = apart
            && held
                .iter()
                .all(|v| v.is_some_and(|(v, reach)| dist(v, p.point) > reach.max(zone)));
        let over = [ts[0], ts[SEGMENTS]];
        Ok(off && pole_pass(surface, p.point, zone, curve, over, whole, pay)?.is_none())
    };
    let span = ts[SEGMENTS] - ts[0];
    for (side, &(k_end, t_end, uv_end)) in ends.iter().enumerate() {
        if !on.get(side).copied().unwrap_or(false) {
            continue;
        }
        // The speed there, the samples' lifts, and the probes and theirs.
        pay(1 + SEGMENTS / 2 + 1 + 2 * PROBES)?;
        let (_, sv) = speeds(surface, Point2::new(uv_end.x, p.v));
        let tol_u = if sv > 0.0 { tol / sv } else { 0.0 };
        let toward = if side == 0 { 1.0 } else { -1.0 };
        // The regular samples on this end's half, then the probes toward it.
        let half = ts
            .iter()
            .zip(uvs)
            .enumerate()
            .filter(|&(k, _)| k.abs_diff(k_end) * 2 <= SEGMENTS)
            .map(|(_, (&s, &uv))| (s, uv));
        // Halving is exact, so the probes are the same on every platform.
        let probes = (0..PROBES).scan(span, |h, _| {
            *h *= 0.5;
            let s = t_end + toward * *h;
            Some((s, curve.point(s)))
        });
        for (s, uv) in half.chain(probes) {
            let du = (uv.x - uv_end.x).abs();
            if at_pole(uv) && (du.is_nan() || du > tol_u) {
                if !du.is_nan() && goes_by(pay)? {
                    return Ok(());
                }
                let (face, edge, sense, at) = cause(s);
                return Err(GeometryCause::DogLeg {
                    face,
                    edge,
                    sense,
                    at,
                }
                .into());
            }
        }
    }
    Ok(())
}

/// Whether all of `bx` is farther than `by` from `p`: the squared distance rounded down, against
/// the square of `by` rounded up.
fn clear_of(bx: &Extent3d, p: Point3, by: f64) -> bool {
    let gap = |lo: f64, hi: f64, x: f64| {
        let below = Ivl::from(lo) - Ivl::from(x);
        let above = Ivl::from(x) - Ivl::from(hi);
        Ivl::from(below.lo.max(above.lo).max(0.0))
    };
    let (lo, hi) = (bx.min(), bx.max());
    let [dx, dy, dz] = [
        gap(lo.x, hi.x, p.x),
        gap(lo.y, hi.y, p.y),
        gap(lo.z, hi.z, p.z),
    ];
    let by = Ivl::from(by);
    (dx * dx + dy * dy + dz * dz).lo > (by * by).hi
}

/// Where the lift of `curve` over `[a, b]` comes within `zone` of the pole at `pole`, or
/// `None` where it is proved not to: a piece of the parameter range is clear where the box
/// holding the surface over the pcurve's enclosure there ([`Surface::box_over`] of
/// [`Curve2::enclose_over`]) stands more than `zone` from the pole, rounded toward it. A
/// piece not clear is halved, first trying its middle's lift; a piece too narrow to halve
/// (two neighbouring floats) is decided by its ends' lifts, its box then their rounding. A
/// piece with no enclosure is halved like one not clear; where the surface has no box even
/// at the piece's middle, nothing is proved and the middle is taken as the pass.
///
/// A piece the enclosure does not clear is tried again in centred form before it is
/// halved: the uv at the middle plus the derivative's enclosure over the piece times the
/// half-width (the mean value theorem). Either box holds the lift, so either clearing it
/// proves the piece clear. The plain enclosure of an [`OnChart`](scx_curve::OnChart)
/// pcurve charts the 3-D curve's box, whose wrapping in the chart's `v` the surface can
/// magnify: on a nearly flat cone (PF4239: half-angle 89.8 degrees, slope 267, a corner
/// join's mitre hyperbola 5.4 from the apex) a piece 0.05 long has a `v` range 0.055 wide,
/// 7 of radius, so the halving needed some 500 pieces and refused as a pass. The centred
/// form's `v` range shrinks with the square of the piece's width.
///
/// The pass is found wherever it is, not only at the regular samples: a pcurve arching
/// through the pole between two samples that lift a little off it passes through it (a
/// review's counterexample to PF2707's first rule).
///
/// The halving examines at most [`POLE_PIECES`] pieces. A use not cleared by then (one
/// running along a row just past `zone` from the pole, whose boxes clear it only when ever
/// finer) is not proved off the pole and is taken as passing it at the piece in hand: a
/// refusal ([`GeometryCause::PoleNotVertex`]), never a pass.
// perf: halving runs only where a piece's box comes within `zone` of the pole; a use far
// from it is cleared by its first box. A use that never clears costs `POLE_PIECES` boxes
// and lifts before it refuses (PF2707 slice 2: the SolidCraft census cases need at most 8).
// A piece the first box does not clear adds one point and one derivative enclosure (the
// centred form) before it is halved. On an analytic kind each piece first tries the box with
// each arc whole (one evaluation per arc a piece meets); where it does not clear, that is
// added to the finer box's parts (PF4907).
fn pole_pass<E>(
    surface: &Surface,
    pole: Point3,
    zone: f64,
    curve: &Curve2,
    [a, b]: [f64; 2],
    whole: &OnceCell<Option<Extent3d>>,
    pay: &mut Pay<'_, E>,
) -> Result<Option<f64>, E> {
    #[cfg(test)]
    tests::search();
    let near = |t: f64| dist(surface.point(curve.point(t)), pole) <= zone;
    let clear = |bx: &Extent3d| clear_of(bx, pole, zone);
    // The surface's box over the centred form's uv on `[lo, hi]` about `mid`: the uv at
    // `mid` plus the derivative's enclosure over the piece times `[lo - mid, hi - mid]`,
    // every step rounded outward.
    let centred = |lo: f64, mid: f64, hi: f64| {
        let m = curve.point_over(Ivl::from(mid));
        let [d] = curve.enclose_jet_over(lo, hi).d;
        let span = (Ivl::from(lo) - Ivl::from(mid)).hull(Ivl::from(hi) - Ivl::from(mid));
        let (u, v) = (m.x + d.x * span, m.y + d.y * span);
        Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi).and_then(|uv| surface.box_over(uv))
    };
    // Coarser than `box_over` only on the analytic kinds; a NURBS or procedural surface
    // would compute the same box twice.
    let whole_arcs = !matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_));
    let mut todo = vec![(a, b)];
    let mut pieces = 0usize;
    while let Some((lo, hi)) = todo.pop() {
        let mid = lo + 0.5 * (hi - lo);
        pieces += 1;
        if pieces > POLE_PIECES {
            // Not proved off the pole within the cap: refused here, never taken as clear.
            return Ok(Some(mid));
        }
        // The pcurve's enclosures, plain and of its derivative, then the surface's three boxes.
        pay(2 * part_work(curve, lo, hi))?;
        let uv = curve.enclose_over(lo, hi);
        let uv = Extent2d::from_bounds(uv.x.lo, uv.y.lo, uv.x.hi, uv.y.hi);
        pay(boxed(surface, uv).saturating_mul(3))?;
        // An analytic kind's box with each arc whole first: the pole is mostly far off, and
        // a use's enclosure straddles its arc breaks by a rounding, which `box_over` cuts
        // into four parts each (PF4907). The whole range's box is the caller's, shared by
        // the surface's poles.
        if whole_arcs {
            let whole_box = || uv.and_then(|uv| surface.box_over_whole_arcs(uv));
            let coarse = if (lo, hi) == (a, b) {
                *whole.get_or_init(whole_box)
            } else {
                whole_box()
            };
            if coarse.is_some_and(|b| clear(&b)) {
                continue;
            }
        }
        let bx = uv.and_then(|uv| surface.box_over(uv));
        if bx.as_ref().is_some_and(clear) || centred(lo, mid, hi).is_some_and(|b| clear(&b)) {
            continue;
        }
        if bx.is_none() {
            // A pcurve's enclosure may have none over a wide piece (a chart's inverse of a
            // box round the axis) and one over its halves; a surface with no box even at
            // one point has none to halve to.
            let m = curve.point(mid);
            let here = Extent2d::from_bounds(m.x, m.y, m.x, m.y);
            if here.and_then(|uv| surface.box_over(uv)).is_none() {
                return Ok(Some(mid));
            }
        }
        if !(lo < mid && mid < hi) {
            if let Some(t) = [lo, hi].into_iter().find(|&t| near(t)) {
                return Ok(Some(t));
            }
            continue;
        }
        if near(mid) {
            return Ok(Some(mid));
        }
        todo.push((mid, hi));
        todo.push((lo, mid));
    }
    Ok(None)
}

struct ChainPart {
    ring: Vec<Point2>,
    joints: Vec<Joint>,
    has_area: bool,
}
impl ChainPart {
    fn new(n: usize) -> Self {
        Self {
            ring: Vec::with_capacity(n * SEGMENTS),
            joints: Vec::with_capacity(n),
            has_area: false,
        }
    }

    fn extend(&mut self, other: Self) {
        self.ring.extend(other.ring);
        self.joints.extend(other.joints);
        self.has_area |= other.has_area;
    }
}

#[allow(clippy::too_many_arguments)]
fn read_chain<E: From<GeometryCause>>(
    rows: Option<&Rows>,
    t: &Tables,
    res: Resolution,
    id: FaceId,
    face: &FaceRecord,
    lp: usize,
    uses: &[EdgeUse],
    kept: bool,
    pay: &mut Pay<'_, E>,
) -> Result<ChainPart, E> {
    // Where the whole loop lies, if the face's cells tell and nobody pays: off a pole, none of its
    // uses is asked about that pole ([`use_check`]). A caller who pays has every search made, as
    // what it comes to must not hang on what somebody read before.
    // perf: a box of the surface for each loop an edit kept, in place of a search along each of
    // its uses; none on a surface with no pole (#2478).
    let surface = &face.surface;
    pass(uses.len(), pay)?;
    let poled = || poles(surface).iter().any(Option::is_some);
    let around = (kept && poled())
        .then(|| surface.box_over_whole_arcs(face.cells.loop_box(lp)?))
        .flatten();
    let mut part = ChainPart::new(uses.len());
    for u in uses {
        let Some(edge) = t.edges.get(u.edge) else {
            continue;
        };
        let joint = use_check(rows, t, res, id, face, u, edge, around, &mut part.ring, pay)?;
        part.has_area |= matches!(edge.shape, EdgeShape::Curve { .. });
        part.joints.push(joint);
    }
    Ok(part)
}

/// Use the same geometry predicates as the serial walk. A single expensive
/// rim can own more spline evaluations than all its short neighbors combined.
/// Partition that rim over the host scheduler, restoring the original
/// sample order for the closure, orientation and wrapping predicates. Nobody pays here: a caller with
/// a budget takes the serial walk ([`check`]).
pub(super) fn grouped(
    t: &Tables,
    res: Resolution,
    edges: &[EdgeId],
    faces: &[FaceId],
    schedule: &crate::check::Schedule<'_>,
) -> Result<(), GeometryCause> {
    #[derive(Copy, Clone)]
    enum Job<'a> {
        Edges(&'a [EdgeId]),
        Face(FaceId, &'a FaceRecord),
        Part(FaceId, &'a FaceRecord, &'a [EdgeUse], bool),
    }
    let mut jobs: Vec<_> = edges.chunks(16).map(Job::Edges).collect();
    for &id in faces {
        let Some(rec) = t.faces.get(id) else { continue };
        if let [lp] = &rec.loops[..]
            && lp.uses.len() >= 32
        {
            let mut chunks = lp.uses.chunks(12).peekable();
            while let Some(uses) = chunks.next() {
                jobs.push(Job::Part(id, rec, uses, chunks.peek().is_none()));
            }
        } else {
            jobs.push(Job::Face(id, rec));
        }
    }
    let cache = Rows::new(t, edges);
    let rows = (!cache.slots.is_empty()).then_some(&cache);
    let at = OnceLock::new();
    let free = |_: usize| Ok::<(), GeometryCause>(());
    let calculate = |job| match job {
        Job::Edges(e) => each(&t.edges, Sel::Only(e), |id, edge| {
            edge_check(rows, t, res, id, edge, &at, &mut { free })
        })
        .map(|()| None),
        Job::Face(id, f) => {
            face_from(rows, t, res, id, f, None, true, &mut { free }).map(|()| None)
        }
        Job::Part(id, f, uses, _) => {
            read_chain(rows, t, res, id, f, 0, uses, true, &mut { free }).map(Some)
        }
    };
    let mut order: Vec<_> = (0..jobs.len()).collect();
    order.sort_by_key(|&i| {
        std::cmp::Reverse(match jobs.get(i).copied() {
            None => 0,
            Some(Job::Edges(e)) => e.len(),
            Some(Job::Face(_, f)) => f.loops.iter().map(|lp| lp.uses.len() * 3).sum(),
            Some(Job::Part(_, _, u, _)) => u.len() * 3,
        })
    });
    let slots: Vec<_> = jobs.iter().map(|_| OnceLock::new()).collect();
    schedule(jobs.len(), &|i| {
        if let Some(&j) = order.get(i)
            && let (Some(slot), Some(&job)) = (slots.get(j), jobs.get(j))
        {
            let _ = slot.get_or_init(|| calculate(job));
        }
    });
    let mut chain: Option<ChainPart> = None;
    for (job, slot) in jobs.into_iter().zip(slots) {
        let result = slot.into_inner().unwrap_or_else(|| calculate(job))?;
        if let (Job::Part(id, rec, _, last), Some(part)) = (job, result) {
            chain
                .get_or_insert_with(|| {
                    ChainPart::new(rec.loops.first().map_or(0, |lp| lp.uses.len()))
                })
                .extend(part);
            if last {
                face_from(rows, t, res, id, rec, chain.take(), true, &mut { free })?;
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_curve::{Curve2, Line2};
    use scx_num::frame::Frame;
    use scx_num::vector2d::Vec2;
    use scx_surface::Sphere;
    use scx_testkit::topology::{dog_leg, passes_pole};

    /// Row PF14082: the two images of a seam's piece are mates where they stand whole periods apart
    /// along `k`, to rounding, and nowhere else: not shifted across, nor by part of a period, nor over
    /// another stretch.
    #[test]
    fn images_whole_periods_apart_are_mates() {
        let tau = core::f64::consts::TAU;
        let line = |u: f64, v: f64, to: f64| UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(Point2::new(u, v), Vec2::new(0.25, 0.5)).unwrap()),
            interval: Extent1d::new(0.0, to).unwrap(),
        };
        let a = line(0.1, 3.0, 1.0);
        assert!(mated(&a, &line(0.1 + tau, 3.0, 1.0), 0, tau));
        assert!(mated(&a, &line(0.1 - 2.0 * tau, 3.0, 1.0), 0, tau));
        assert!(!mated(&a, &line(0.1 + tau, 3.0 + 1e-9, 1.0), 0, tau));
        assert!(!mated(&a, &line(0.1 + tau + 1e-9, 3.0, 1.0), 0, tau));
        assert!(!mated(&a, &line(0.1 + tau, 3.0, 0.5), 0, tau));
        assert!(mated(&a, &line(0.1, 3.0 + tau, 1.0), 1, tau));
        let net = |u: f64, bow: f64| UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(
                scx_nurbs::NurbsCurve::new(
                    scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                    vec![[u, 0.0], [u + 0.5, bow], [u + 1.0, 0.0]],
                    None,
                )
                .unwrap(),
            )),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        assert!(mated(&net(0.3, 0.2), &net(0.3 + tau, 0.2), 0, tau));
        assert!(!mated(&net(0.3, 0.2), &net(0.3 + tau, 0.3), 0, tau));
        assert!(!mated(&net(0.3, 0.2), &a, 0, tau));
    }

    /// An exact chord along one row stays in it: it crosses no row, whichever side the face lies.
    #[test]
    fn an_exact_chord_along_a_row_crosses_none() {
        let along = Piece::step(Point2::new(1.0, 5.0), Point2::new(9.0, 5.0));
        for back in [false, true] {
            let lanes = Lane::of(&along, 0, back, 0.0);
            assert!(lanes.iter().all(Option::is_none));
        }
    }

    // The checks as nobody pays for them.
    #[allow(clippy::unnecessary_wraps)] // it stands in for a payment that can fail
    fn free(_: usize) -> Result<(), GeometryCause> {
        Ok(())
    }

    /// What `read` gives where it is paid for: the same with exactly the units it takes, and no answer
    /// with one less.
    fn paid<T: PartialEq + core::fmt::Debug>(
        read: impl Fn(&mut Pay<'_, usize>) -> Result<T, usize>,
    ) -> T {
        let within = |limit: usize| {
            let mut used = 0_usize;
            let got = read(&mut |units| {
                used = used.saturating_add(units);
                if used > limit { Err(used) } else { Ok(()) }
            });
            (got, used)
        };
        let (got, used) = within(usize::MAX);
        assert_eq!(within(used).0, got);
        if used > 0 {
            assert!(within(used - 1).0.is_err() && within(used / 2).0.is_err());
        }
        got.unwrap()
    }

    fn wrapped_along(
        surface: &Surface,
        hull: [Option<(f64, f64)>; 2],
        rings: &[Vec<Point2>],
        k: usize,
        res: Resolution,
    ) -> bool {
        paid(|pay| super::wrapped_along(surface, hull, rings, k, res, pay))
    }

    fn held_to_one_place(face: &FaceRecord, k: usize, zone: f64) -> bool {
        paid(|pay| super::held_to_one_place(face, k, zone, pay))
    }

    fn pieces_of(face: &FaceRecord, k: usize, period: f64) -> Option<Vec<Piece<'_>>> {
        super::pieces_of(face, k, period, &mut free).unwrap()
    }

    fn overlaps(rings: &[Vec<Point2>], k: usize, period: f64) -> Overlaps {
        super::overlaps(rings, k, period, &mut free).unwrap()
    }

    fn all_crossings(sides: &[Side], period: f64, out: &mut Vec<f64>, left: &mut usize) -> bool {
        super::all_crossings(sides, period, out, left, &mut free).unwrap()
    }

    fn may_cross(sides: &[Side], period: f64, most: usize, out: &mut Vec<(usize, usize)>) -> bool {
        super::may_cross(sides, period, most, out, &mut free).unwrap()
    }

    fn self_reverse(l: &LoopRecord) -> bool {
        super::self_reverse(l, &mut free).unwrap()
    }

    fn closure(
        surface: &Surface,
        id: FaceId,
        lp: usize,
        joints: &[Joint],
    ) -> Result<(), GeometryCause> {
        super::closure(surface, id, lp, joints, &mut free)
    }

    fn pole_pass(
        surface: &Surface,
        pole: Point3,
        zone: f64,
        curve: &Curve2,
        a: f64,
        b: f64,
        whole: &OnceCell<Option<Extent3d>>,
    ) -> Option<f64> {
        super::pole_pass(surface, pole, zone, curve, [a, b], whole, &mut free).unwrap()
    }

    /// The first closed direction in which [`wrapped_along`] holds.
    fn wrapped(
        surface: &Surface,
        hull: [Option<(f64, f64)>; 2],
        rings: &[Vec<Point2>],
        res: Resolution,
    ) -> Option<usize> {
        [0, 1]
            .into_iter()
            .find(|k| wrapped_along(surface, hull, rings, *k, res))
    }

    fn sphere() -> Surface {
        Surface::Sphere(Sphere::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap())
    }

    /// The threads that asked [`pole_pass`], once for each time.
    static SEARCHED: std::sync::Mutex<Vec<std::thread::ThreadId>> = std::sync::Mutex::new(vec![]);

    /// Notes one search.
    pub(super) fn search() {
        SEARCHED.lock().unwrap().push(std::thread::current().id());
    }

    /// How many searches this thread has made.
    fn searched() -> usize {
        let me = std::thread::current().id();
        SEARCHED
            .lock()
            .unwrap()
            .iter()
            .filter(|t| **t == me)
            .count()
    }

    /// The rectangle in the chart from `lo` to `hi`, clockwise: a hole.
    fn rectangle((x, y): (f64, f64), (right, top): (f64, f64)) -> LoopRecord {
        let corners = [(x, y), (x, top), (right, top), (right, y)];
        let ways = [
            (0.0, top - y),
            (right - x, 0.0),
            (0.0, y - top),
            (x - right, 0.0),
        ];
        let uses = corners.into_iter().zip(ways).zip(0..).map(|((o, d), id)| {
            let geom = UseGeom::Pcurve {
                curve: uv_line(o, d),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            EdgeUse::new(EdgeId::from_raw(id), Sense::Forward, geom)
        });
        LoopRecord::new(uses.collect())
    }

    /// A hole an edit of the face left as it was has its box from the face before, with nothing
    /// evaluated. Off both poles of a ball, that box answers for each of its uses, and no search is
    /// made; with no box, or one that reaches a pole, the searches are made, and say the same (#2478).
    #[test]
    fn the_uses_of_a_kept_hole_off_the_poles_are_not_searched() {
        let s = sphere();
        let sides = [crate::ShellId::from_raw(0); 2];
        let [mid, high] = [
            rectangle((1.0, 0.1), (1.2, 0.3)),
            rectangle((0.5, 1.3), (4.5, 1.5706)),
        ];
        let outline = |x: f64| rectangle((x, 0.0), (x + 0.1, 0.1));
        let was = FaceRecord::new(
            s.clone(),
            sides,
            vec![outline(4.8), mid.clone(), high.clone()],
        );
        assert!(was.cells.loop_box(1).is_none(), "nothing has been read");
        let _ = was.is_bounded_region();
        let mut now = FaceRecord::new(s.clone(), sides, vec![outline(5.0), mid, high]);
        now.cells = crate::cells::FaceCells::seeded(&was, &now);
        assert!(now.cells.loop_box(0).is_none(), "a loop the edit made");
        let searches = |lp: usize, around: Option<Extent3d>| {
            let before = searched();
            for u in &now.loops[lp].uses {
                let UseGeom::Pcurve { curve, interval } = &u.geom else {
                    unreachable!()
                };
                let ts = params(*interval);
                let uvs = ts.map(|t| curve.point(t));
                let cause = |at| (FaceId::from_raw(0), u.edge, u.sense, at);
                pole_checks(
                    &s,
                    around,
                    (2e-5, 1e-5),
                    [None; 2],
                    curve,
                    &ts,
                    &uvs,
                    cause,
                    &mut free,
                )
                .unwrap();
            }
            searched() - before
        };
        let around = |lp| s.box_over_whole_arcs(now.cells.loop_box(lp).unwrap());
        // four uses, two poles; a parallel is told by its height
        assert_eq!((searches(1, None), searches(1, around(1))), (4, 0));
        // the box of the hole most of the way round the north pole holds it, and is clear of the south one
        assert_eq!((searches(2, None), searches(2, around(2))), (4, 2));
        assert!(!now.cells.has_boundary(), "nothing was filled");
    }

    fn uv_line(o: (f64, f64), d: (f64, f64)) -> Curve2 {
        Curve2::Line(Line2::new(Point2::new(o.0, o.1), Vec2::new(d.0, d.1)).unwrap())
    }

    /// The pole rules for `curve` over `[0, 1]` on the unit sphere, both poles.
    fn poles_of(curve: &Curve2) -> Result<(), GeometryCause> {
        let s = sphere();
        let ts = params(Extent1d::new(0.0, 1.0).unwrap());
        let uvs = ts.map(|t| curve.point(t));
        let cause = |at| (FaceId::from_raw(0), EdgeId::from_raw(0), Sense::Forward, at);
        for p in poles(&s).into_iter().flatten() {
            pole_check(
                &s,
                p,
                2e-5,
                1e-5,
                [None; 2],
                curve,
                &ts,
                &uvs,
                &OnceCell::new(),
                cause,
                &mut free,
            )?;
        }
        Ok(())
    }

    /// A joint beside a ball's pole holds where its way is within the budget and goes less than half
    /// round the pole, both ends past the zone and the vertex off the pole: a twentieth of a turn
    /// 1.4e-5 from the pole is 4.4e-6 long. Half a turn may go round either side, an end within the
    /// zone is at the pole, a way past the budget is no joint, a vertex that reaches the pole is at it,
    /// and one that is not known may be.
    #[test]
    fn a_joint_beside_a_pole_holds_where_it_does_not_go_round_it() {
        let s = sphere();
        let v = |off: f64| 1.0 - off / core::f64::consts::PI;
        let holds = |off: f64, turn: f64, budget: f64, reach: Option<f64>| {
            let (end, start) = (Point2::new(0.0, v(off)), Point2::new(turn, v(off)));
            assert!(!joint_off_pole(&s, end, start, budget));
            joint_beside_pole(&s, end, start, budget, corner(&s, end, reach))
        };
        let zone = Some(1e-5);
        assert!(holds(1.4e-5, 0.05, 6e-5, zone));
        assert!(holds(1.4e-5, -0.1, 6e-5, zone));
        assert!(!holds(1.4e-5, 0.5, 6e-5, zone));
        assert!(!holds(1.4e-5, 0.95, 6e-5, zone));
        assert!(!holds(0.9e-5, 0.05, 6e-5, zone));
        assert!(!holds(5e-5, 0.2, 5.5e-5, zone));
        assert!(!holds(1.4e-5, 0.05, 6e-5, Some(1.5e-5)));
        assert!(!holds(1.4e-5, 0.05, 6e-5, None));
        // a plane has no pole to stand beside
        let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let (a, b) = (Point2::new(0.0, 0.0), Point2::new(1e-6, 0.0));
        assert!(!joint_beside_pole(
            &plane,
            a,
            b,
            1e-5,
            corner(&plane, a, zone)
        ));
    }

    /// A joint the other rules refuse is paid for again before it is asked whether it stands beside a
    /// pole, held or not; where nobody pays for that, the answer is the payer's and not that the loop
    /// is open.
    #[test]
    fn a_joint_beside_a_pole_is_paid_for_before_it_is_read() {
        use crate::finish::FinishCause;
        use scx_num::budget::Stopped;
        let s = sphere();
        let v = 1.0 - 1.4e-5 / core::f64::consts::PI;
        let (a, b) = (Point2::new(0.0, v), Point2::new(0.05, v));
        // One way at the first joint, back at the second.
        let ring = |reach: Option<f64>| {
            [a, b].map(|uv| Joint {
                start: uv,
                end: uv,
                start_budget: 3e-5,
                end_budget: 3e-5,
                start_vertex: corner(&s, uv, reach),
            })
        };
        let within = |joints: &[Joint], limit: usize| {
            let mut used = 0;
            let got = super::closure(&s, FaceId::from_raw(0), 0, joints, &mut |units| {
                used += units;
                if used > limit {
                    Err(FinishCause::Stopped(Stopped))
                } else {
                    Ok(())
                }
            });
            (got, used)
        };
        let one = 1 + 2 * joint_work(&s, a, b);
        let (held, open) = (ring(Some(1e-5)), ring(None));
        assert_eq!(within(&held, usize::MAX), (Ok(()), 2 * one));
        for limit in 0..2 * one {
            let (got, _) = within(&held, limit);
            assert_eq!(got, Err(FinishCause::Stopped(Stopped)), "{limit}");
        }
        let (got, used) = within(&open, one);
        let refused = matches!(
            got,
            Err(FinishCause::Geometry(GeometryCause::LoopOpenInUv {
                at: 0,
                ..
            }))
        );
        assert!(refused, "{got:?}");
        assert_eq!(used, one);
        assert_eq!(within(&open, one - 1).0, Err(FinishCause::Stopped(Stopped)));
    }

    /// On a cone of 10 degrees a whole turn 2e-5 from the apex is 2.2e-5 long, less than the two
    /// ends' distances from it together, and beside a horn torus's pole a turn is shorter still: the
    /// length alone does not tell that a loop goes round, the turn does.
    #[test]
    fn a_short_joint_round_a_narrow_pole_is_no_joint_beside_it() {
        let half = 10_f64.to_radians();
        let (sin, cos) = scx_num::fmath::sin_cos(half);
        let cone = Surface::Cone(
            scx_surface::Cone::new(Frame::WORLD, Length::from_mm(1.0), half, Sense::Forward)
                .unwrap(),
        );
        let torus = Surface::Torus(
            scx_surface::Torus::horn(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap(),
        );
        for (s, v) in [
            (&cone, 2e-5 * cos - cos / sin),
            (&torus, 0.5 + 2e-5 / core::f64::consts::TAU),
        ] {
            let holds = |turn: f64| {
                let (end, start) = (Point2::new(0.0, v), Point2::new(turn, v));
                joint_beside_pole(s, end, start, 6e-5, corner(s, end, Some(1e-5)))
            };
            // the length alone would take half a turn
            let half = s.displacement(Point2::new(0.0, v), Point2::new(0.5, v));
            assert!(half.unwrap() < 3.9e-5);
            for turn in [0.05, -0.05, 0.45, -0.45] {
                assert!(holds(turn), "{turn}");
            }
            for turn in [0.5, -0.5, 0.95, 1.0] {
                assert!(!holds(turn), "{turn}");
            }
        }
    }

    /// Half a turn exactly may go either way and is refused; the number before it is less. Ends on
    /// the two sides of a horn torus's pole are refused at every turn, however small.
    #[test]
    fn a_joint_beside_a_pole_is_read_to_the_last_bit() {
        let torus = Surface::Torus(
            scx_surface::Torus::horn(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap(),
        );
        let off = 2e-5 / core::f64::consts::TAU;
        let holds = |from: f64, to: f64, turn: f64| {
            let (end, start) = (Point2::new(0.0, from), Point2::new(turn, to));
            joint_beside_pole(&torus, end, start, 6e-5, corner(&torus, end, Some(1e-5)))
        };
        for side in [0.5 + off, 0.5 - off] {
            for half in [0.5_f64, -0.5] {
                assert!(!holds(side, side, half));
                assert!(holds(side, side, half.signum() * 0.5_f64.next_down()));
            }
        }
        for turn in [1e-15, 1e-9, 1e-4, 0.05, 0.3, 0.49] {
            for turn in [turn, -turn] {
                assert!(!holds(0.5 + off, 0.5 - off, turn), "{turn}");
                assert!(!holds(0.5 - off, 0.5 + off, turn), "{turn}");
            }
        }
    }

    /// Joints that each turn by less than half round do not add up to a turn round the pole: a loop
    /// is closed in uv, so what three or four of them turn together is asked of the joint that
    /// closes it, and that one is past half a turn. So it is where the uses turn by what the
    /// joints leave of a whole turn. Two joints that turn there and back close.
    #[test]
    fn joints_beside_a_pole_do_not_add_up_to_a_turn_round_it() {
        let half = 10_f64.to_radians();
        let (sin, cos) = scx_num::fmath::sin_cos(half);
        let s = Surface::Cone(
            scx_surface::Cone::new(Frame::WORLD, Length::from_mm(1.0), half, Sense::Forward)
                .unwrap(),
        );
        let v = 2e-5 * cos - cos / sin;
        // `n` uses, each turning by `own`, each joint but the closing one by `turn`
        let closes = |n: u32, own: f64, turn: f64| {
            let joints: Vec<Joint> = (0..n)
                .map(|k| {
                    let start = Point2::new(f64::from(k) * (own + turn), v);
                    // the corners are one vertex here, so that each joint is asked on its own
                    Joint {
                        start,
                        end: Point2::new(start.x + own, v),
                        start_budget: 3e-5,
                        end_budget: 3e-5,
                        start_vertex: corner(&s, start, Some(1e-5)),
                    }
                })
                .collect();
            closure(&s, FaceId::from_raw(0), 0, &joints)
        };
        for turn in [0.3, 0.4, 0.49] {
            for way in [1.0, -1.0] {
                let turn = way * turn;
                assert_eq!(closes(2, 0.0, turn), Ok(()), "{turn}");
                for n in [3, 4] {
                    let own = (way - f64::from(n) * turn) / f64::from(n);
                    for own in [0.0, own] {
                        let last = n as usize - 1;
                        assert!(
                            matches!(
                                closes(n, own, turn),
                                Err(GeometryCause::LoopOpenInUv { at, .. }) if at == last
                            ),
                            "{n} of {turn}, {own}"
                        );
                    }
                }
            }
        }
    }

    /// A corner is clear where both its neighbours stand farther from it than either's reach,
    /// whichever of them is the wider one and on whichever side it is; its own vertex again is no
    /// neighbour, and one not known is not clear.
    #[test]
    fn a_corner_within_its_neighbours_reach_is_not_clear() {
        let at = |id: u32, x: f64, reach: f64| {
            Some(Corner {
                id: VertexId::from_raw(id),
                point: Point3::new(x, 0.0, 0.0),
                reach,
                zone: 1e-5,
            })
        };
        let (c, far) = (at(1, 0.0, 1e-5), at(2, 1.0, 1e-5));
        let clear = |b, c, a| clear_corner(b, c, a).is_some();
        assert!(clear(far, c, far));
        assert!(clear(far, c, at(3, 1.3e-5, 1.2e-5)));
        assert!(clear(c, c, c));
        for (c, near) in [
            (c, at(3, 1.3e-5, 1.35e-5)),
            (at(1, 0.0, 1.35e-5), at(3, 1.3e-5, 1e-5)),
            (c, at(3, 1e-5, 1e-5)),
            (c, None),
        ] {
            assert!(!clear(far, c, near));
            assert!(!clear(near, c, far));
        }
    }

    /// The vertex at `uv` of `s`, of the given reach, in a body with a zone of 1e-5.
    fn corner(s: &Surface, uv: Point2, reach: Option<f64>) -> Option<Corner> {
        reach.map(|reach| Corner {
            id: VertexId::from_raw(0),
            point: s.point(uv),
            reach,
            zone: 1e-5,
        })
    }

    /// An edge that goes by a pole between 1.2e-5 and 1.6e-5 off turns its `u` there. It is no
    /// dog-leg where its vertices are known not to reach the pole; where one does, or they are not
    /// known, or the edge comes within the zone, it is one.
    #[test]
    fn an_edge_between_vertices_off_a_pole_may_turn_as_it_goes_by() {
        let s = sphere();
        let pole = s_pole(&s);
        let v = |off: f64| 1.0 - off / core::f64::consts::PI;
        let goes = |from: f64, to: f64, reach: Option<f64>| {
            let line = uv_line((0.0, v(from)), (0.3, v(to) - v(from)));
            let ts = params(Extent1d::new(0.0, 1.0).unwrap());
            let uvs = ts.map(|t| line.point(t));
            let held = [0, SEGMENTS].map(|k| reach.map(|r| (s.point(uvs[k]), r)));
            let cause = |at| (FaceId::from_raw(0), EdgeId::from_raw(0), Sense::Forward, at);
            pole_check(
                &s,
                pole,
                2e-5,
                1e-5,
                held,
                &line,
                &ts,
                &uvs,
                &OnceCell::new(),
                cause,
                &mut free,
            )
        };
        assert!(goes(1.6e-5, 1.2e-5, Some(1e-5)).is_ok());
        for bad in [
            goes(1.6e-5, 1.2e-5, None),
            goes(1.6e-5, 1.2e-5, Some(1.3e-5)),
            goes(1.6e-5, 0.9e-5, Some(1e-6)),
        ] {
            assert!(matches!(bad, Err(GeometryCause::DogLeg { .. })), "{bad:?}");
        }
    }

    /// The pole of the unit sphere `s` at `v = 1`.
    fn s_pole(s: &Surface) -> Pole {
        poles(s).into_iter().flatten().find(|p| p.v == 1.0).unwrap()
    }

    /// The oracle's verdicts on 1001 samples of `curve` at the north pole: (dog-leg, pass).
    fn oracle(curve: &Curve2) -> (bool, bool) {
        let uv: Vec<[f64; 2]> = (0..=1000)
            .map(|k| {
                let p = curve.point(f64::from(k) / 1000.0);
                [p.x, p.y]
            })
            .collect();
        (
            dog_leg(&uv, 1.0, 1e-12, 1e-12).is_some(),
            passes_pole(&uv, 1.0, 1e-12).is_some(),
        )
    }

    /// The cone of a profile 400 wide and 1.5 high turned about an axis 2 from its middle
    /// (radius 398 at `z = 0`, slope 400 / 1.5), and the hyperbola a plane parallel to its
    /// axis, `d` from its apex, cuts from it over `[t0, t1]` (`apex + d x + (d / k) cosh t z -
    /// d sinh t y`): its pcurve on the cone's chart, and the apex; all turned by `turn`
    /// about the x axis.
    fn flat_cone_hyperbola(d: f64, t0: f64, t1: f64, turn: f64) -> (Surface, Curve2, Point3) {
        use scx_curve::{Curve, Hyperbola, OnChart};
        let (sin, cos) = scx_num::fmath::sin_cos(turn);
        let v = |x: f64, y: f64, z: f64| Vec3::new(x, y * cos - z * sin, y * sin + z * cos);
        let p = |x: f64, y: f64, z: f64| Point3::ORIGIN + v(x, y, z);
        let k = 400.0 / 1.5;
        let axis = Frame::new(Point3::ORIGIN, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap();
        let cone = Surface::Cone(
            scx_surface::Cone::new(
                axis,
                Length::from_mm(398.0),
                scx_num::fmath::atan(k),
                Sense::Forward,
            )
            .unwrap(),
        );
        let apex = p(0.0, 0.0, -398.0 / k);
        let frame = Frame::new(p(d, 0.0, -398.0 / k), v(1.0, 0.0, 0.0), v(0.0, 0.0, 1.0)).unwrap();
        let h = Curve::Hyperbola(
            Hyperbola::new(
                frame,
                Length::from_mm(d / k),
                Length::from_mm(d),
                Sense::Forward,
            )
            .unwrap(),
        );
        let chart = cone.chart().unwrap();
        let ends = [chart.inverse(h.point(t0)), chart.inverse(h.point(t1))];
        let pc = OnChart::new(h, chart, Extent1d::new(t0, t1).unwrap(), ends).unwrap();
        (cone, Curve2::OnChart(Arc::new(pc)), apex)
    }

    /// PF4239: a corner join's mitre hyperbola on a nearly flat cone (half-angle 89.8
    /// degrees), 0.0657 off its apex and never nearer it than 5.4, is proved off the pole,
    /// in the cone's own frame and turned 0.31 rad about x. Turned, the chart of the 3-D
    /// curve's box no longer hugs the curve: 0.055 wide in `v` over a piece 0.05 long, 7 of
    /// radius at slope 267, so only pieces under 0.01 in `t` cleared and the halving gave
    /// up at its cap, a refusal read as a pass through the apex (`PoleNotVertex` at `t`
    /// 6.17). The same hyperbola 1e-7 off the apex, over `t = 0`, passes it.
    #[test]
    fn a_hyperbola_off_a_flat_cones_apex_is_proved_clear_of_it() {
        let zone = 1e-5;
        for turn in [0.0, 0.31] {
            let (cone, far, apex) = flat_cone_hyperbola(0.065_658_096_802_906, 5.1, 9.4, turn);
            assert!(
                poles(&cone)
                    .iter()
                    .flatten()
                    .any(|p| p.point.distance(apex) < 1e-12)
            );
            let nearest = (0..=1000)
                .map(|i| {
                    dist(
                        cone.point(far.point(5.1 + 4.3 * f64::from(i) / 1000.0)),
                        apex,
                    )
                })
                .fold(f64::INFINITY, f64::min);
            assert!(nearest > 5.0, "{turn}: {nearest}");
            let none = OnceCell::new();
            assert_eq!(
                pole_pass(&cone, apex, zone, &far, 5.1, 9.4, &none),
                None,
                "{turn}"
            );
            let (cone, near, apex) = flat_cone_hyperbola(1e-7, -1.0, 1.0, turn);
            assert!(
                pole_pass(&cone, apex, zone, &near, -1.0, 1.0, &OnceCell::new()).is_some(),
                "{turn}"
            );
        }
    }

    /// The pole rules for the ellipse a plane `d` from a cone's apex cuts, the cone of slope 3/4
    /// leaning by half a radian, taken as a whole turn from the ellipse's parameter `from`.
    fn about_an_apex(d: f64, from: f64) -> Result<(), GeometryCause> {
        use scx_curve::{Curve, Ellipse};
        use scx_num::fmath;
        let (k, mm) = (0.75, Length::from_mm);
        let cone = Surface::Cone(
            scx_surface::Cone::new(Frame::WORLD, mm(0.05), fmath::atan(k), Sense::Forward).unwrap(),
        );
        let (sin, cos) = fmath::sin_cos(0.5);
        let end = |way: f64| {
            let h = d / (cos + way * k * sin);
            Point3::new(way * k * h, 0.0, h - 0.05 / k)
        };
        let (near, far) = (end(1.0), end(-1.0));
        let frame = Frame::new(
            near + (far - near) * 0.5,
            Vec3::new(sin, 0.0, cos),
            near - far,
        )
        .unwrap();
        let across = d * k / (cos * cos - k * k * sin * sin).sqrt();
        let e = Ellipse::new(
            frame,
            mm(0.5 * near.distance(far)),
            mm(across),
            Sense::Forward,
        );
        let over = Extent1d::new(from, from + core::f64::consts::TAU).unwrap();
        let e = Curve::Ellipse(e.unwrap());
        let curve = scx_surface::pcurve_of(&e, &cone, over, Resolution::default()).unwrap();
        let ts = params(over);
        let uvs = ts.map(|t| curve.point(t));
        let cause = |at| (FaceId::from_raw(0), EdgeId::from_raw(0), Sense::Forward, at);
        for p in poles(&cone).into_iter().flatten() {
            let whole = OnceCell::new();
            pole_check(
                &cone, p, 2e-5, 1e-5, [None; 2], &curve, &ts, &uvs, &whole, cause, &mut free,
            )?;
        }
        Ok(())
    }

    /// PF9224: an ellipse round a cone's apex, all of it farther from the apex than the
    /// resolution, turns its `u` by the whole period: its ends 1.04e-5 to 1.6e-5 off the apex,
    /// within the use's budget of it, are no ends at the pole. One 9.8e-6 off it at its nearest
    /// is refused still, its ends there or on the far side.
    #[test]
    fn an_ellipse_round_an_apex_past_the_resolution_is_no_dog_leg() {
        for from in [0.0, 0.5, 1.5, -0.7] {
            assert_eq!(about_an_apex(1.03e-5, from), Ok(()), "{from}");
        }
        for from in [0.0, core::f64::consts::PI] {
            assert!(about_an_apex(0.97e-5, from).is_err(), "{from}");
        }
    }

    /// The degree one patch on `c`: its corners at (0, 0), (0, 1), (1, 0) and (1, 1).
    fn patch(c: [[f64; 3]; 4]) -> Surface {
        let line = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = scx_nurbs_surface::Net::new(2, 2, c.to_vec()).unwrap();
        let n = scx_nurbs_surface::NurbsSurface::new(line(), line(), net, None).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// A flat patch 50 long in `u` and 2 in `v`, the budget 1e-5: an overshoot is off the
    /// domain by its own direction's speed.
    #[test]
    fn an_overshoot_is_measured_by_its_own_directions_speed() {
        let s = patch([
            [0.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [50.0, 0.0, 0.0],
            [50.0, 2.0, 0.0],
        ]);
        let near = |u: f64, v: f64| near_domain(&s, Point2::new(u, v), 1e-5);
        // 8e-6 along v, and the same parameters along u: 2e-4
        assert!(near(0.5, 1.0 + 4e-6) && near(0.5, -4e-6));
        assert!(!near(1.0 + 4e-6, 0.5) && !near(-4e-6, 0.5));
        // just over and just under the budget, each way
        assert!(!near(0.5, 1.0 + 5.1e-6) && !near(0.5, -5.1e-6));
        assert!(near(0.5, 1.0 + 4.9e-6) && near(0.5, -4.9e-6));
        assert!(!near(1.0 + 2.04e-7, 0.5) && !near(-2.04e-7, 0.5));
        assert!(near(1.0 + 1.96e-7, 0.5) && near(-1.96e-7, 0.5));
        assert!(!near(0.5, f64::INFINITY));
    }

    /// Both directions past the domain of a square patch, the budget 1e-5: 6e-6 each is
    /// 8.5e-6 off it (the sum, 1.2e-5, is over); 8e-6 each is 1.13e-5 off it, which the
    /// larger overshoot alone would take as 8e-6.
    #[test]
    fn two_overshoots_are_off_by_their_displacement() {
        let s = patch([
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ]);
        let near = |d: f64| near_domain(&s, Point2::new(1.0 + d, 1.0 + d), 1e-5);
        assert!(near(4e-6) && near(6e-6) && !near(8e-6));
        let d = s.displacement(Point2::new(1.0, 1.0), Point2::new(1.0 + 3e-6, 1.0 + 4e-6));
        assert!((d.unwrap() - 5e-6).abs() < 1e-14);
    }

    /// PF2070: a joint inside a square patch's domain, the budget 1e-5, moving along both
    /// directions at once. 6e-6 each is 8.5e-6 in 3-D: the summed speeds (1.2e-5) are over
    /// the budget, the enclosed displacement is within it, so it holds; 8e-6 each (1.13e-5)
    /// does not. A joint whose lifted points are past the budget never holds.
    #[test]
    fn a_joint_along_both_directions_holds_by_its_displacement() {
        let s = patch([
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ]);
        let end = Point2::new(0.5, 0.5);
        let joint = |d: f64| joint_off_pole(&s, end, Point2::new(0.5 + d, 0.5 - d), 1e-5);
        assert!(joint(4e-6) && joint(6e-6) && !joint(8e-6) && !joint(1e-4));
        assert!(joint_off_pole(&s, end, Point2::new(0.5, 0.5 + 9e-6), 1e-5));
        assert!(!joint_off_pole(
            &s,
            end,
            Point2::new(0.5, 0.5 + 1.1e-5),
            1e-5
        ));
    }

    /// At a pole the larger speed decides: a patch whose side `v = 0` is one point has no
    /// speed along `u` there, and an overshoot of a half in `u` moves nothing, but is
    /// outside.
    #[test]
    fn at_a_pole_the_larger_speed_decides() {
        let o = [0.0; 3];
        let s = patch([o, [0.0, 1.0, 0.0], o, [1.0, 1.0, 0.0]]);
        let near = |u: f64, v: f64| near_domain(&s, Point2::new(u, v), 1e-5);
        let (su, _) = speeds(&s, Point2::new(1.5, 0.0));
        assert!(su <= 0.0);
        assert!(!near(1.5, 0.0) && !near(1.0 + 1e-4, 0.0));
        assert!(near(1.0 + 1e-6, 0.0));
        // a sphere's: past the north pole by 1e-4 and by 1e-6
        let ball = sphere();
        let top = poles_at(&ball);
        assert!(!near_domain(&ball, Point2::new(0.3, top + 1e-4), 1e-5));
        assert!(near_domain(&ball, Point2::new(0.3, top + 1e-6), 1e-5));
    }

    /// The largest `v` of a sphere's domain: its north pole.
    fn poles_at(s: &Surface) -> f64 {
        match s.domain().v {
            ParamDomain::Bounded(e) => e.max(),
            _ => f64::NAN,
        }
    }

    /// Two uses meeting at the origin of the world plane (speed 1). `a` ends there within
    /// `a_end`; `b` starts `gap` along u within `b_start` and ends far off within `b_end`.
    fn joint(gap: f64, a_end: f64, b_start: f64, b_end: f64) -> Result<(), GeometryCause> {
        let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let at = |x: f64| Point2::new(x, 0.0);
        let joints = [
            Joint {
                start: at(-1.0),
                end: at(0.0),
                start_budget: 0.0,
                end_budget: a_end,
                start_vertex: None,
            },
            Joint {
                start: at(gap),
                end: at(-1.0),
                start_budget: b_start,
                end_budget: b_end,
                start_vertex: None,
            },
        ];
        closure(&plane, FaceId::from_raw(0), 0, &joints)
    }

    #[test]
    fn a_joint_is_measured_by_the_ends_that_meet() {
        // The joint is between `a`'s end and `b`'s start, which stand at one vertex: its
        // budgets are theirs. `b`'s far end, at another vertex, does not count.
        assert_eq!(joint(1.5e-4, 1e-4, 1e-4, 1e-6), Ok(()));
        assert!(matches!(
            joint(1.5e-4, 1e-4, 1e-6, 1e-4),
            Err(GeometryCause::LoopOpenInUv { at: 0, .. })
        ));
    }

    /// PF2813: a loop that jumps along a net's collapsed side is open in uv. The degree one
    /// patch whose side `v = 0` is one point (a Duffy triangle's pole) has no speed along
    /// `u` there, so the joint from `(0.1, 0)` to `(0.9, 0)` moves nothing in 3-D, and each
    /// direction's own speed passed it: the pole's line must be a collapsed edge's pcurve.
    /// A short joint along the side within the budget by the larger speed still holds, as
    /// it does at a sphere's pole, and a joint along an uncollapsed side is not affected.
    #[test]
    fn a_jump_along_a_nets_collapsed_side_is_open() {
        let o = [0.0; 3];
        let s = patch([o, [0.0, 1.0, 0.0], o, [1.0, 1.0, 0.0]]);
        let (a, b) = (Point2::new(0.1, 0.0), Point2::new(0.9, 0.0));
        assert_eq!(dist(s.point(a), s.point(b)), 0.0);
        assert!(along_collapsed(&s, a, b, 1e-5).is_some());
        assert!(!joint_off_pole(&s, a, b, 1e-5));
        let joints = [
            Joint {
                start: Point2::new(0.9, 1.0),
                end: a,
                start_budget: 1e-5,
                end_budget: 1e-5,
                start_vertex: None,
            },
            Joint {
                start: b,
                end: Point2::new(0.9, 1.0),
                start_budget: 1e-5,
                end_budget: 1e-5,
                start_vertex: None,
            },
        ];
        assert!(matches!(
            closure(&s, FaceId::from_raw(0), 0, &joints),
            Err(GeometryCause::LoopOpenInUv { at: 0, .. })
        ));
        // within the budget by the larger speed (1 along v): no finding
        let near = Point2::new(0.1 + 1e-6, 0.0);
        let joints = [
            Joint {
                start: Point2::new(0.9, 1.0),
                end: a,
                start_budget: 1e-5,
                end_budget: 1e-5,
                start_vertex: None,
            },
            Joint {
                start: near,
                end: Point2::new(0.9, 1.0),
                start_budget: 1e-5,
                end_budget: 1e-5,
                start_vertex: None,
            },
        ];
        assert_eq!(closure(&s, FaceId::from_raw(0), 0, &joints), Ok(()));
        // the side v = 1 is not collapsed: its own rule
        let top = patch([o, [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]);
        let (c, d) = (Point2::new(0.5, 1.0), Point2::new(0.5 + 4e-6, 1.0));
        assert!(along_collapsed(&top, c, d, 1e-5).is_none());
        assert!(joint_off_pole(&top, c, d, 1e-5));
    }

    #[test]
    fn a_pcurve_arriving_at_a_pole_passes() {
        let up = uv_line((0.25, 0.5), (0.0, 0.5));
        assert_eq!(poles_of(&up), Ok(()));
        assert_eq!(oracle(&up), (false, false));
    }

    #[test]
    fn a_pcurve_along_a_poles_line_is_a_dog_leg() {
        // Every sample lifts to the north pole; the use's u moves from 0 to 1/2.
        let leg = uv_line((0.0, 1.0), (0.5, 0.0));
        assert!(matches!(
            poles_of(&leg),
            Err(GeometryCause::DogLeg { at, .. }) if at == 0.125
        ));
        assert_eq!(oracle(&leg), (true, false));
    }

    /// `PF7797`: a parallel round a pole just past the resolution from it, within the budget the
    /// pole rules read an end at the pole by.
    #[test]
    fn a_parallel_round_a_pole_past_the_resolution_is_no_dog_leg() {
        let s = sphere();
        let pole = s.point(Point2::new(0.0, 1.0));
        let per = dist(s.point(Point2::new(0.25, 1.0 - 1e-6)), pole) / 1e-6;
        for (off, passes) in [(1.1e-5, true), (1.9e-5, true), (0.9e-5, false)] {
            let ring = uv_line((0.0, 1.0 - off / per), (0.5, 0.0));
            assert_eq!(poles_of(&ring).is_ok(), passes, "{off}");
        }
        // a line that leans toward the pole as it turns arrives there
        let leaning = uv_line((0.0, 1.0 - 1.9e-5 / per), (0.5, 0.8e-5 / per));
        assert!(poles_of(&leaning).is_err());
    }

    #[test]
    fn a_pcurve_through_a_pole_inside_the_use_is_refused() {
        // Up through v = 1 at t = 1/2, neither end at the pole.
        let through = uv_line((0.25, 0.5), (0.0, 1.0));
        assert!(matches!(
            poles_of(&through),
            Err(GeometryCause::PoleNotVertex { at, .. }) if at == 0.5
        ));
        assert_eq!(oracle(&through), (false, true));
    }

    #[test]
    fn a_pcurve_arching_through_a_pole_between_its_samples_is_at_the_pole() {
        // A review's counterexample to taking a pass through a pole only where a regular
        // sample comes within the zone (PF2707): a uv parabola `1 - v = a (t - 9/16)^2`, `u`
        // running from 0 to 1/2, truly passes the north pole at t = 9/16, between the regular
        // samples at 1/2 and 5/8. They stand off the pole by more than the zone (1e-5 here)
        // and within the pole rules' budget (2e-5 here), so the use is at the pole there.
        let s = sphere();
        let pole = s.point(Point2::new(0.0, 1.0));
        let off = |dv: f64| dist(s.point(Point2::new(0.25, 1.0 - dv)), pole);
        let per = off(1e-6) / 1e-6;
        let (c, step) = (0.5625, 0.0625);
        let a = 1.5e-5 / per / (step * step);
        // The quadratic's Bezier points: `v` from `1 - a c^2`, its slope `2 a c` at 0.
        let v0 = 1.0 - a * c * c;
        let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![
            [0.0, v0],
            [0.25, v0 + a * c],
            [0.5, 1.0 - a * (1.0 - c) * (1.0 - c)],
        ];
        let arch = Curve2::Nurbs(Arc::new(
            scx_nurbs::NurbsCurve::new(knots, points, None).unwrap(),
        ));
        assert!((arch.point(c).y - 1.0).abs() < 1e-15);
        let sample = off(1.0 - arch.point(0.5).y);
        assert!(sample > 1e-5 && sample < 2e-5, "{sample:e}");
        assert!(matches!(
            poles_of(&arch),
            Err(GeometryCause::PoleNotVertex { at, .. }) if at == 0.5625
        ));
    }

    #[test]
    fn a_pcurve_passing_a_pole_within_its_budget_but_off_it_passes() {
        // PF2707 (a SolidCraft census line on a sphere 9 um from its pole, its budget 15 um): a
        // use rising toward the north pole and back, its ends well below it, lifts within the
        // pole rules' budget (2e-5 here) of the pole at its top but never onto it, so its `u`
        // is defined all along it and it passes; one whose top comes within the zone (1e-5
        // here) of the pole is at the pole there.
        let s = sphere();
        let pole = s.point(Point2::new(0.0, 1.0));
        let off = |dv: f64| dist(s.point(Point2::new(0.25, 1.0 - dv)), pole);
        let per = off(1e-6) / 1e-6;
        // A parabola in uv over [0, 1] from (0, 1/2) to (1/2, 1/2), its top `1 - dv` at t = 1/2.
        let arch = |dv: f64| {
            let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![[0.0, 0.5], [0.25, 1.5 - 2.0 * dv], [0.5, 0.5]];
            Curve2::Nurbs(Arc::new(
                scx_nurbs::NurbsCurve::new(knots, points, None).unwrap(),
            ))
        };
        let dv = 1.5e-5 / per;
        assert!(off(dv) > 1e-5 && off(dv) < 2e-5, "{}", off(dv));
        assert_eq!(poles_of(&arch(dv)), Ok(()));
        let dv = 0.5e-5 / per;
        assert!(matches!(
            poles_of(&arch(dv)),
            Err(GeometryCause::PoleNotVertex { at, .. }) if at == 0.5
        ));
    }

    fn p(u: f64, v: f64) -> Point2 {
        Point2::new(u, v)
    }

    /// The threads that took a side across a gap of rows or asked two of them where they cross, once
    /// for each.
    static LOOKED: std::sync::Mutex<Vec<std::thread::ThreadId>> = std::sync::Mutex::new(vec![]);

    /// Notes one look.
    pub(super) fn look() {
        LOOKED.lock().unwrap().push(std::thread::current().id());
    }

    /// How many looks this thread has made.
    fn looks() -> usize {
        let me = std::thread::current().id();
        LOOKED.lock().unwrap().iter().filter(|t| **t == me).count()
    }

    /// [`overlaps`] as it reads with every side asked at every gap, and every two of them.
    fn overlaps_of_all(rings: &[Vec<Point2>], k: usize, period: f64) -> Overlaps {
        let split = |p: &Point2| if k == 0 { (p.x, p.y) } else { (p.y, p.x) };
        let mut rows: Vec<f64> = rings.iter().flatten().map(|p| split(p).1).collect();
        rows.sort_by(f64::total_cmp);
        let tol = (rows[rows.len() - 1] - rows[0]) * 1e-9;
        rows.dedup_by(|b, a| *b - *a <= tol);
        let twice = |width, from, row| Twice { width, from, row };
        let (mut widest, mut every) = (twice(0.0, 0.0, rows[0]), Vec::new());
        let mut left = CROSSINGS;
        for w in rows.windows(2) {
            let (lo, hi) = (w[0], w[1]);
            let mid = lo + 0.5 * (hi - lo);
            let mut across = Vec::new();
            for ring in rings {
                for (i, p) in ring.iter().enumerate() {
                    let ((pa, pb), (qa, qb)) = (split(p), split(&ring[(i + 1) % ring.len()]));
                    if (pb <= mid) != (qb <= mid) {
                        let at = |c: f64| pa + (c - pb) / (qb - pb) * (qa - pa);
                        let (at, start) = ([at(lo), at(hi)], qb < pb);
                        across.push(Side { at, start });
                    }
                }
            }
            let mut reads = vec![0.0, 1.0];
            let mut read = across.iter().flat_map(|s| s.at).all(f64::is_finite);
            for (i, a) in across.iter().enumerate() {
                for b in &across[i + 1..] {
                    read = read && crossings(a, b, period, &mut reads, &mut left);
                }
            }
            if !read {
                let (widest, reads) = (twice(f64::INFINITY, 0.0, lo), Vec::new());
                return Overlaps { widest, reads, tol };
            }
            for s in reads {
                let row = lo + s * (hi - lo);
                for (width, from) in overlap_at(&across, s, period) {
                    if width > widest.width {
                        widest = twice(width, from, row);
                    }
                    every.push(twice(width, from, row));
                }
            }
        }
        every.sort_by(|a, b| a.row.total_cmp(&b.row));
        let reads = every;
        Overlaps { widest, reads, tol }
    }

    /// A round hole of 16 sides about `(x, y)`, clockwise.
    fn round_hole(x: f64, y: f64, r: f64) -> Vec<Point2> {
        (0..16)
            .map(|i| scx_num::fmath::sin_cos(-core::f64::consts::TAU * f64::from(i) / 16.0))
            .map(|(s, c)| p(x + r * c, y + r * s))
            .collect()
    }

    /// The sides taken by gap, and only those near one another asked where they cross, give what
    /// every side and every two of them do, bit for bit: over random rings that cross themselves, one
    /// another and the period many times, along either parameter, over the sheared strips and holes
    /// drawn turns away, and where a sample is no number.
    #[test]
    fn the_stretches_covered_twice_are_those_every_pair_of_sides_gives() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1_u64 << 53) as f64
        };
        let (mut covered, mut crossed) = (0, 0);
        for case in 0..600 {
            let period = [1.0, core::f64::consts::TAU, 1e-3][case % 3];
            // Places on a coarse grid meet in ties; others anywhere.
            let grid = case % 2 == 0;
            let wide = [0.6, 2.5, 40.0][case / 3 % 3] * period;
            let far = [0.0, 1e6][case / 9 % 2] * period;
            let mut rings: Vec<Vec<Point2>> = (0..=case % 5)
                .map(|_| {
                    (0..3 + case % 7)
                        .map(|_| {
                            let (a, b) = (next(), next());
                            let snap = |x: f64| if grid { (x * 8.0).round() / 8.0 } else { x };
                            p(far + wide * snap(a), 3.0 * snap(b))
                        })
                        .collect()
                })
                .collect();
            for i in 0..case % 4 {
                let x = far + period * (next() + f64::from(i as u32) - 1.0);
                rings.push(round_hole(x, 3.0 * next(), 0.1 * period));
            }
            if case % 50 == 49 {
                let bad = [f64::NAN, -f64::NAN, f64::INFINITY, f64::NEG_INFINITY];
                let bad = bad[case / 50 % 4];
                rings[0][1] = if case % 100 == 99 {
                    p(bad, 1.0)
                } else {
                    p(0.0, bad)
                };
            }
            let turned: Vec<Vec<Point2>> = rings
                .iter()
                .map(|r| r.iter().map(|q| p(q.y, q.x)).collect())
                .collect();
            for (k, rings) in [(0, &rings), (1, &turned)] {
                let got = overlaps(rings, k, period);
                let want = overlaps_of_all(rings, k, period);
                assert_eq!(format!("{got:?}"), format!("{want:?}"), "{case} {k}");
                covered += usize::from(got.widest.width > 0.0);
                crossed += got.reads.len();
            }
        }
        assert!(covered > 600 && crossed > 10_000, "{covered} {crossed}");
    }

    /// Sides that each run most of the way round the period all meet. Their pairs are not listed past
    /// the most that may be held, and asked one by one they cross where the listed ones do.
    #[test]
    fn sides_with_too_many_pairs_to_list_are_asked_one_by_one() {
        let sides: Vec<Side> = (0..60)
            .map(|i| {
                let x = f64::from(i) / 60.0;
                let lean = if i % 7 == 0 { -0.8 } else { 0.8 };
                Side {
                    at: [x, x + lean],
                    start: i % 2 == 0,
                }
            })
            .collect();
        let mut listed = vec![];
        assert!(may_cross(&sides, 1.0, PAIRS, &mut listed));
        assert!(listed.len() > 1000, "{}", listed.len());
        listed.clear();
        assert!(!may_cross(&sides, 1.0, 1000, &mut listed));
        assert_eq!(listed.len(), 1000);
        let (mut near, mut every) = (vec![], vec![]);
        let (mut a, mut b) = (CROSSINGS, CROSSINGS);
        assert!(all_crossings(&sides, 1.0, &mut near, &mut a));
        for (i, x) in sides.iter().enumerate() {
            for y in &sides[i + 1..] {
                assert!(crossings(x, y, 1.0, &mut every, &mut b));
            }
        }
        assert_eq!((near, a), (every, b));
        // 1,500 sides have over a million pairs: none are listed, and the caps hold as before
        let many: Vec<Side> = (0..1500)
            .map(|i| {
                let x = f64::from(i) / 1500.0;
                let (at, start) = ([x, x + 0.9], i % 2 == 0);
                Side { at, start }
            })
            .collect();
        // (the list is full when it is given up, and no larger: 16 MiB)
        let mut full = vec![];
        assert!(!may_cross(&many, 1.0, PAIRS, &mut full));
        assert_eq!((full.len(), full.capacity()), (PAIRS, PAIRS));
        assert_eq!(size_of_val(full.as_slice()), 16 << 20);
        let (mut out, mut left) = (vec![], CROSSINGS);
        assert!(all_crossings(&many, 1.0, &mut out, &mut left));
        assert_eq!(
            (out.len(), left),
            (0, CROSSINGS),
            "side by side they cross nowhere"
        );
    }

    /// A wall a period wide with a grid of holes, some drawn a turn away: twice the rows of holes, and
    /// holes at twice as many heights, take twice the looks, not four times (#2478).
    #[test]
    fn a_wall_of_many_holes_is_read_by_what_crosses_each_row() {
        let looked = |rows: u32, columns: u32, step: f64| {
            let height = f64::from(rows);
            let mut rings = vec![vec![
                p(0.0, 0.0),
                p(1.0, 0.0),
                p(1.0, height),
                p(0.0, height),
            ]];
            for (r, c) in (0..rows).flat_map(|r| (0..columns).map(move |c| (r, c))) {
                let x = (f64::from(c) + 0.5) / f64::from(columns);
                let y = f64::from(r) + 0.2 + step * f64::from(c) / f64::from(columns);
                let turn = if c % 3 == 0 { -1.0 } else { 0.0 };
                rings.push(round_hole(x + turn, y, 0.3 / f64::from(columns)));
            }
            let before = looks();
            let w = overlaps(&rings, 0, 1.0).widest.width;
            assert!(w < 1e-12, "{w}");
            looks() - before
        };
        // Holes in line, and each at its own height.
        for step in [0.0, 0.6] {
            let (few, tall) = (looked(8, 20, step), looked(16, 20, step));
            assert!(tall < 2 * few + few / 4, "{step}: {few} {tall}");
        }
        // In line, a row through twice the holes.
        let (few, wide) = (looked(8, 20, 0.0), looked(8, 40, 0.0));
        assert!(wide < 2 * few + few / 4, "{few} {wide}");
    }

    #[test]
    fn a_sheared_strip_covers_each_place_once_and_two_turns_twice() {
        // A cylinder's wall with its seam twisted to a helix: a parallelogram a period wide,
        // sheared 7.5 along it over a height of 3, its hull wider than the period.
        let period = 4.0 * core::f64::consts::PI;
        let strip =
            |w: f64, shear: f64| vec![p(0.0, 0.0), p(w, 0.0), p(w + shear, 3.0), p(shear, 3.0)];
        let over = |rings: &[Vec<Point2>], k| overlaps(rings, k, period).widest.width;
        assert!(over(&[strip(period, 7.5)], 0) < 1e-12 * period);
        // Wound three times round, and the same a thousandth too wide.
        assert!(over(&[strip(period, 3.0 * period)], 0) < 1e-12 * period);
        let w = over(&[strip(period + 1e-3, 3.0 * period)], 0);
        assert!((w - 1e-3).abs() < 1e-12 * period, "{w}");
        // Its rims sampled flat to rounding still read one row each.
        let rim = vec![
            p(0.0, 0.0),
            p(0.5 * period, -4e-16),
            p(period, 0.0),
            p(period + 7.5, 3.0),
            p(7.5, 3.0),
        ];
        assert!(over(&[rim], 0) < 1e-9 * period);
        // Once and a quarter round, and twice: a quarter, and the whole period, covered twice.
        let w = over(&[strip(1.25 * period, 0.0)], 0);
        assert!((w - 0.25 * period).abs() < 1e-12 * period, "{w}");
        let w = over(&[strip(2.0 * period, 0.0)], 0);
        assert!((w - period).abs() < 1e-12 * period, "{w}");
        // The same turned about, as the hole of an unbounded face runs.
        let mut back = strip(1.25 * period, 0.0);
        back.reverse();
        let w = over(&[back], 0);
        assert!((w - 0.25 * period).abs() < 1e-12 * period, "{w}");
        // A hole leaves its places to the turn that covers them, wherever its loop stands:
        // the wall 1.25 round in `v`, the hole over all of the overlap but 0.1 at each end.
        let outer = vec![
            p(0.0, 0.0),
            p(3.0, 0.0),
            p(3.0, 1.25 * period),
            p(0.0, 1.25 * period),
        ];
        let hole = |at: f64| {
            let (lo, hi) = (at + 0.1, at + 0.25 * period - 0.1);
            vec![p(-0.5, lo), p(-0.5, hi), p(3.5, hi), p(3.5, lo)]
        };
        for at in [0.0, period] {
            let w = over(&[outer.clone(), hole(at)], 1);
            assert!((w - 0.1).abs() < 1e-12 * period, "{w}");
        }
    }

    #[test]
    fn an_arch_whose_feet_stand_a_period_apart_covers_them_twice() {
        // Legs 0.2 wide rising 2 to an apex: no row is wider than 0.4 of the period 1, and the
        // feet, a period apart, are one place.
        let arch = |apart: f64| {
            let top = 0.5 * apart;
            vec![
                p(0.0, 0.0),
                p(0.2, 0.0),
                p(top + 0.1, 1.8),
                p(apart, 0.0),
                p(apart + 0.2, 0.0),
                p(top + 0.1, 2.0),
            ]
        };
        let w = overlaps(&[arch(1.0)], 0, 1.0).widest.width;
        assert!((w - 0.2).abs() < 1e-12, "{w}");
        // The feet wide of the period by half a leg share half of it; by a leg, they touch.
        let w = overlaps(&[arch(0.9)], 0, 1.0).widest.width;
        assert!((w - 0.1).abs() < 1e-12, "{w}");
        assert!(overlaps(&[arch(0.8)], 0, 1.0).widest.width < 1e-12);
        // Feet past the period by 0.25 stand clear, and the legs cross above them: the overlap
        // is widest between two samples' rows.
        let w = overlaps(&[arch(1.25)], 0, 1.0).widest.width;
        assert!(w > 0.1, "{w}");
    }

    #[test]
    fn two_stretches_meeting_where_their_sides_cross_are_one() {
        // Once round the period 1, and over it once more in [0.1, 0.3] and [0.3, 0.6].
        let side = |at: f64, start| Side {
            at: [at, at],
            start,
        };
        let sides = |gap: f64| {
            [
                side(0.0, true),
                side(1.0, false),
                side(0.1, true),
                side(0.3, false),
                side(0.3 + gap, true),
                side(0.6 + gap, false),
            ]
        };
        let widths = |gap| -> Vec<f64> {
            overlap_at(&sides(gap), 0.0, 1.0)
                .iter()
                .map(|r| r.0)
                .collect()
        };
        assert!(matches!(widths(0.0)[..], [w] if (w - 0.5).abs() < 1e-12));
        // Parted by 0.1, each stretch is its own.
        assert!(
            matches!(widths(0.1)[..], [a, b] if (a - 0.2).abs() < 1e-12 && (b - 0.3).abs() < 1e-12)
        );
    }

    #[test]
    fn a_face_wraps_past_the_zone_however_far_its_strip_winds() {
        // Strips on a cylinder of radius 2 and 5 high, wound `turns` times as they rise, their
        // two sides a period and a hair apart: `gap` mm on the wall. The corners stand at whole
        // quarters, the ends of the wall's rational arcs, where a step in `u` is
        // `2 sqrt(2) / pi` of it on the wall.
        let r = 2.0;
        let round = core::f64::consts::TAU * r;
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap(),
        );
        let period = s.domain().u.period().unwrap();
        let res = Resolution::default();
        let zone = res.zone().mm();
        let speed = 2.0 * core::f64::consts::SQRT_2 * core::f64::consts::FRAC_1_PI;
        let wraps = |gap: f64, turns: f64| {
            let (w, shear) = (period * (1.0 + gap / speed / round), turns * period);
            let strip = vec![p(0.0, 0.0), p(w, 0.0), p(w + shear, 5.0), p(shear, 5.0)];
            wrapped(
                &s,
                [Some((0.0, w + shear)), Some((0.0, 5.0))],
                &[strip],
                res,
            )
        };
        for turns in [0.0, 0.25, 1.0, 4.0] {
            for within in [0.0, 1e-7, 0.5 * zone, 0.99 * zone] {
                assert_eq!(wraps(within, turns), None, "{within:e} {turns}");
            }
            for past in [
                1.01 * zone,
                2.0 * zone,
                1e-3,
                1.0,
                0.75 * round,
                round,
                2.0 * round,
            ] {
                assert_eq!(wraps(past, turns), Some(0), "{past:e} {turns}");
            }
        }
        // An arch on the wall, its feet a period apart.
        let q = |u: f64, v: f64| p(u * period, v);
        let arch = vec![
            q(0.0, 0.0),
            q(0.2, 0.0),
            q(0.6, 1.8),
            q(1.0, 0.0),
            q(1.2, 0.0),
            q(0.6, 2.0),
        ];
        let hull = [Some((0.0, 1.2 * period)), Some((0.0, 2.0))];
        assert_eq!(wrapped(&s, hull, &[arch], res), Some(0));
    }

    #[test]
    fn a_cone_cut_along_a_ruling_is_held_row_by_row() {
        // PF3390: the cone r 4 at z 0 to r 1 at z 6, its face cut along the ruling at a
        // quarter turn (a rod turned a hair about it, united), its rims' vertices standing
        // `bottom` and `top` (in `u`) past the ruling at the far end of the turn: the face covers
        // only the top end twice. Read row by row each place lies within the zone of the
        // place a period on; held to the top's width, the bottom rim (four times the radius)
        // stood past the zone (FaceWraps on the union of the rod turned by -5e-6).
        let s = Surface::Cone(
            scx_surface::Cone::new(
                Frame::WORLD,
                Length::from_mm(4.0),
                scx_num::fmath::atan(-0.5),
                Sense::Forward,
            )
            .unwrap(),
        );
        let period = s.domain().u.period().unwrap();
        let res = Resolution::default();
        let zone = res.zone().mm();
        let wraps = |bottom: f64, top: f64| {
            let (start, end) = (0.25 * period, 1.25 * period);
            let eighth = period / 8.0;
            let mut ring: Vec<Point2> = (0..8)
                .map(|i| p(start + bottom + f64::from(i) * eighth, 0.0))
                .collect();
            ring.extend((0..8).map(|i| p(end, 0.75 * f64::from(i))));
            ring.extend((0..8).map(|i| p(end + top - f64::from(i) * eighth, 6.0)));
            ring.extend((0..8).map(|i| p(start, 6.0 - 0.75 * f64::from(i))));
            wrapped(
                &s,
                [Some((start, end + top)), Some((0.0, 6.0))],
                &[ring],
                res,
            )
        };
        // How far a step in `u` at the quarter turn goes on the top rim (radius 1).
        let a = s.point(p(0.25 * period, 6.0));
        let step = 1e-9 * period;
        let speed = dist(a, s.point(p(0.25 * period + step, 6.0))) / step;
        // The union's: the feet 1.8e-7 and 4.7e-7 of a turn along, 0.47 and 0.29 zones.
        assert_eq!(
            wraps(1.805_897_309e-7 * period, 4.665_700_524e-7 * period),
            None
        );
        for within in [0.5 * zone, 0.99 * zone] {
            assert_eq!(
                wraps(0.25 * within / speed, within / speed),
                None,
                "{within:e}"
            );
        }
        for past in [1.01 * zone, 2.0 * zone] {
            assert_eq!(
                wraps(0.25 * past / speed, past / speed),
                Some(0),
                "{past:e}"
            );
        }
    }

    #[test]
    fn every_stretch_a_folded_face_covers_twice_in_a_row_is_held() {
        // PF3453: a serpentine face (four legs) on an ellipse 3 by 0.1 extruded 3 along z,
        // which covers its rows twice in two stretches. A, where a step in `u` is shortest on the
        // wall, is the longer in `u` but half a zone on the wall; B, where a step is longest, is
        // narrower in `u`. Held to the longest stretch alone, B passed at three zones.
        let e = scx_curve::Curve::Ellipse(
            scx_curve::Ellipse::new(
                Frame::WORLD,
                Length::from_mm(3.0),
                Length::from_mm(0.1),
                Sense::Forward,
            )
            .unwrap(),
        );
        let tau = core::f64::consts::TAU;
        let ext = |a, b| Extent1d::new(a, b).unwrap();
        let x =
            scx_surface::Extrusion::new(&e, ext(0.0, tau), Vec3::new(0.0, 0.0, 3.0), ext(0.0, 1.0))
                .unwrap();
        let s = Surface::Procedural(Arc::new(scx_surface::Procedural::new(x).unwrap()));
        let d = s.domain();
        let period = d.u.period().unwrap();
        let u0 = match d.u {
            ParamDomain::Periodic { base, .. } => base,
            _ => 0.0,
        };
        let res = Resolution::default();
        let zone = res.zone().mm();
        let speed = |u: f64| {
            let step = 1e-9 * period;
            dist(s.point(p(u, 0.5)), s.point(p(u + step, 0.5))) / step
        };
        let us: Vec<f64> = (0..64)
            .map(|i| u0 + period * (f64::from(i) + 0.5) / 64.0)
            .collect();
        let slow = us
            .iter()
            .copied()
            .min_by(|a, b| speed(*a).total_cmp(&speed(*b)))
            .unwrap();
        let fast = us
            .iter()
            .copied()
            .max_by(|a, b| speed(*a).total_cmp(&speed(*b)))
            .unwrap();
        let a_w = 0.5 * zone / speed(slow);
        // B `zones` on the wall, narrower in `u` than A.
        let wraps = |zones: f64| {
            let b_w = zones * zone / speed(fast);
            assert!(b_w < 0.8 * a_w, "{zones}");
            let (l1, w1, l2, w2) = if slow < fast {
                (slow, a_w, fast, b_w)
            } else {
                (fast, b_w, slow, a_w)
            };
            let q = period;
            let ring = vec![
                p(l1, 0.1),
                p(l1 + w1, 0.1),
                p(l1 + w1, 0.8),
                p(l2, 0.8),
                p(l2, 0.0),
                p(l1 + q + w1, 0.0),
                p(l1 + q + w1, 0.9),
                p(l2 + q, 0.9),
                p(l2 + q, 0.1),
                p(l2 + q + w2, 0.1),
                p(l2 + q + w2, 1.0),
                p(l1 + q, 1.0),
                p(l1 + q, 0.1),
                p(l2 + w2, 0.1),
                p(l2 + w2, 0.9),
                p(l1, 0.9),
            ];
            assert!(shoelace(&ring) > 0.0);
            wrapped(
                &s,
                [Some((l1, l2 + q + w2)), Some((0.0, 1.0))],
                &[ring],
                res,
            )
        };
        assert_eq!(wraps(3.0), Some(0));
        assert_eq!(wraps(1.01), Some(0));
        assert_eq!(wraps(0.99), None);
        assert_eq!(wraps(0.5), None);
    }

    #[test]
    fn a_rim_ending_a_zone_past_the_seam_is_one_place_wherever_the_wall_is_sampled() {
        // PF670: a wall piece of radius 1.5 and 2 high, its seams the period apart, its top rim
        // running from `gap` past one seam round to `gap` past the other, sampled every eighth
        // of a turn. The rim's ends stand at a quarter's end, where a step in `u` is
        // `2 sqrt(2) / pi` of it on the wall; read at a quarter's middle the same step is about
        // 1.17 times as far, and the stretch covered twice is only beside the seam.
        let r = 1.5;
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap(),
        );
        let period = s.domain().u.period().unwrap();
        let res = Resolution::default();
        let zone = res.zone().mm();
        let speed = 2.0 * core::f64::consts::SQRT_2 * core::f64::consts::FRAC_1_PI;
        let wraps = |gap: f64| {
            let du = gap / speed;
            let eighth = period / 8.0;
            let mut ring: Vec<Point2> = (0..=8).map(|i| p(f64::from(i) * eighth, 0.0)).collect();
            ring.push(p(period, 1.0));
            ring.extend((0..=8).rev().map(|i| p(du + f64::from(i) * eighth, 2.0)));
            ring.extend([p(0.0, 2.0), p(0.0, 1.0)]);
            wrapped(
                &s,
                [Some((0.0, period + du)), Some((0.0, 2.0))],
                &[ring],
                res,
            )
        };
        for within in [0.5 * zone, 0.9 * zone, 0.99 * zone] {
            assert_eq!(wraps(within), None, "{within:e}");
        }
        for past in [1.01 * zone, 2.0 * zone, 1e-3] {
            assert_eq!(wraps(past), Some(0), "{past:e}");
        }
    }

    #[test]
    fn a_joints_gap_at_the_rows_end_explains_no_stretch_covered_twice() {
        // Counterexamples to a widening of the zone by a joint's gap (scn-review-2 on PF2707
        // slice 2), on the PF670 wall of radius 1.5 and 2 high: the face covers `g` (nearly)
        // twice with all its joints exact but one, `g` wide, where the stretch is not read,
        // or one end of a forward gap standing in it. It wraps for `g` past the zone.
        let r = 1.5;
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap(),
        );
        let period = s.domain().u.period().unwrap();
        let res = Resolution::default();
        let zone = res.zone().mm();
        let speed = 2.0 * core::f64::consts::SQRT_2 * core::f64::consts::FRAC_1_PI;
        let eighth = period / 8.0;
        for g in [2.0 * zone, 1e-3] {
            let du = g / speed;
            let hull = [Some((0.0, period + du)), Some((0.0, 2.0))];
            // The right side stands 0.999 `du` past the seam from row 0 to 1.9 and reaches
            // `du` only at row 2, where the top rim meets the left side `g` apart: row 0
            // covers 0.999 `g` twice, 2 from that joint.
            let a = 0.999 * du;
            let mut ring: Vec<Point2> = (0..=8).map(|i| p(f64::from(i) * eighth, 0.0)).collect();
            ring.extend([p(period + a, 0.0), p(period + a, 1.0), p(period + a, 1.9)]);
            ring.extend((0..=8).rev().map(|i| p(du + f64::from(i) * eighth, 2.0)));
            ring.extend([p(0.0, 2.0), p(0.0, 1.0)]);
            assert_eq!(wrapped(&s, hull, &[ring], res), Some(0), "{g:e}");
            // The right side slants to `du` past the seam at the top, where the top rim has a
            // forward gap `g` wide (half a `du` each side of the seam), one end in the stretch.
            let mut ring: Vec<Point2> = (0..=8).map(|i| p(f64::from(i) * eighth, 0.0)).collect();
            ring.extend([
                p(period, 1.0),
                p(period + du, 2.0),
                p(period + 0.5 * du, 2.0),
            ]);
            ring.extend(
                (0..=8)
                    .rev()
                    .map(|i| p((period - 0.5 * du) * f64::from(i) / 8.0, 2.0)),
            );
            ring.push(p(0.0, 1.0));
            assert_eq!(wrapped(&s, hull, &[ring], res), Some(0), "{g:e}");
        }
    }

    /// A polyline in uv through `pts`, its parameter over `[0, 1]`.
    fn polyline(pts: &[[f64; 2]]) -> Curve2 {
        let n = pts.len() - 1;
        let mut k = vec![0.0, 0.0];
        k.extend((1..n).map(|i| i as f64 / n as f64));
        k.extend([1.0, 1.0]);
        let knots = scx_nurbs::KnotVector::new(1, k).unwrap();
        Curve2::Nurbs(Arc::new(
            scx_nurbs::NurbsCurve::new(knots, pts.to_vec(), None).unwrap(),
        ))
    }

    #[test]
    fn a_pcurve_running_along_a_row_just_past_the_zone_from_a_pole_is_decided_promptly() {
        // scn-review-2 on PF2707 slice 2: a use climbing from v = 1/2 to the row whose circle
        // stands `zone (1 + eps)` from the north pole, running a quarter turn along it, and
        // back down. Proving every piece of the row clear takes boxes ever finer as `eps`
        // falls (past a million pieces at 1e-6); the halving stops at its cap and refuses, the
        // use not proved off the pole (it hung without one).
        let s = sphere();
        let pole = s.point(Point2::new(0.0, 1.0));
        let off = |dv: f64| dist(s.point(Point2::new(0.25, 1.0 - dv)), pole);
        for eps in [1e-6, 1e-9] {
            let target = 1e-5 * (1.0 + eps);
            let (mut lo, mut hi) = (0.0_f64, 1e-3_f64);
            for _ in 0..200 {
                let m = 0.5 * (lo + hi);
                if off(m) < target {
                    lo = m;
                } else {
                    hi = m;
                }
            }
            let dv = hi;
            let c = polyline(&[[0.0, 0.5], [0.1, 1.0 - dv], [0.35, 1.0 - dv], [0.45, 0.5]]);
            let r = poles_of(&c);
            assert!(
                matches!(r, Err(GeometryCause::PoleNotVertex { .. })),
                "{eps:e}: {r:?}"
            );
        }
    }

    /// A use of edge `e` along `curve` over `[0, 1]`.
    fn use_of(e: u32, sense: Sense, curve: Curve2) -> EdgeUse {
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        EdgeUse::new(
            EdgeId::from_raw(e),
            sense,
            UseGeom::Pcurve { curve, interval },
        )
    }

    /// The regular samples of `face`'s loops, as the face check takes them.
    fn regular(face: &FaceRecord) -> Vec<Vec<Point2>> {
        let of = |u: &EdgeUse| {
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                panic!("a pcurve")
            };
            let mut at: Vec<Point2> = params(*interval).iter().map(|t| curve.point(*t)).collect();
            if u.sense == Sense::Reversed {
                at.reverse();
            }
            at.pop();
            at
        };
        let ring = |l: &LoopRecord| l.uses.iter().flat_map(of).collect();
        face.loops.iter().map(ring).collect()
    }

    /// What the regular samples of `face` say along `u`, and what its loops do.
    fn read_both(face: &FaceRecord) -> [Option<usize>; 2] {
        let rings = regular(face);
        let span = |x: fn(&Point2) -> f64| {
            let xs = || rings.iter().flatten().map(x);
            Some((
                xs().fold(f64::INFINITY, f64::min),
                xs().fold(f64::NEG_INFINITY, f64::max),
            ))
        };
        let (hull, res) = ([span(|p| p.x), span(|p| p.y)], Resolution::default());
        let sampled = wrapped(&face.surface, hull, &rings, res);
        let held = held_to_one_place(face, 0, res.zone().mm());
        [sampled, (!held).then_some(0)]
    }

    /// Two controls of PF5100's reading. On a cylinder of period `P` the face lies between a
    /// left side joining `(P v^2, v)` at `v = i/16`, in two uses, and a right side in one use
    /// with a point at every `i/32`, `P - P/512` along: it covers each place once, and its
    /// regular samples read it `P/512` too wide. With the right side's point at `1/32` moved
    /// `P/256` on it covers places twice there, `P/512 = 0.12 mm`, between samples at 8 and at
    /// 16 a use alike. The first is no wrap, the second is one.
    #[test]
    fn a_wrap_between_samples_is_not_cleared_by_finer_ones() {
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward)
                .unwrap(),
        );
        let period = s.domain().u.period().unwrap();
        let square = |i: u32| period * f64::from(i * i) / 256.0;
        // The left side at `v = i/32`: its own points at even `i`, midway between at odd.
        let left = |i: u32| 0.5 * (square(i / 2) + square(i.div_ceil(2)));
        let side = |is: core::ops::RangeInclusive<u32>| {
            let at = |i: u32| [square(i), f64::from(i) / 16.0];
            polyline(&is.map(at).collect::<Vec<_>>())
        };
        for (bump, wraps) in [(0.0, None), (period / 256.0, Some(0))] {
            let right: Vec<[f64; 2]> = (0..=32)
                .map(|i| {
                    let on = if i == 1 { bump } else { 0.0 };
                    let u = left(i) + period - period / 512.0 + on;
                    [u, f64::from(i) / 32.0]
                })
                .collect();
            let (foot, head) = (right[0], right[32]);
            let uses = vec![
                use_of(1, Sense::Forward, polyline(&[[0.0, 0.0], foot])),
                use_of(2, Sense::Forward, polyline(&right)),
                use_of(3, Sense::Forward, polyline(&[head, [period, 1.0]])),
                use_of(4, Sense::Reversed, side(8..=16)),
                use_of(5, Sense::Reversed, side(0..=8)),
            ];
            let shell = crate::id::ShellId::from_raw(0);
            let face = FaceRecord::new(s.clone(), [shell; 2], vec![LoopRecord::new(uses)]);
            assert_eq!(read_both(&face), [Some(0), wraps], "{bump}");
        }
    }

    /// A strip of a rod's wall between two turns of one helix, a hundredth of the radius up a turn
    /// (row PF7888: a coil that touches its rod for two whole turns): one edge on both its sides, the
    /// images a period apart, covers each place once. With the one side's curve turned about the axis
    /// by a thousandth, a hundredth of a millimetre and a thousand zones, it covers that much twice.
    #[test]
    fn a_strip_between_two_turns_of_one_helix_is_no_wrap() {
        use scx_curve::{Chart, ChartKind, Curve, OnChart};
        use scx_num::fmath::{cos, sin};
        let radius = Length::from_mm(10.0);
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(Frame::WORLD, radius, Sense::Forward).unwrap(),
        );
        let kind = ChartKind::Cylinder { radius };
        let chart = Chart::new(Frame::WORLD, Sense::Forward, kind).unwrap();
        let period = s.domain().u.period().unwrap();
        let (whole, rise) = (Extent1d::new(0.0, 1.0).unwrap(), 0.1);
        // A turn of the helix as a polygon of 64 sides, its image from `u` on.
        let helix = |u: f64, turned: f64| {
            let n = 64;
            let points = (0..=n).map(|i| {
                let t = f64::from(i) / f64::from(n);
                let a = core::f64::consts::TAU * t + turned;
                [10.0 * cos(a), 10.0 * sin(a), rise * t]
            });
            let mut knots = vec![0.0, 0.0];
            knots.extend((1..n).map(|i| f64::from(i) / f64::from(n)));
            knots.extend([1.0, 1.0]);
            let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
            let c = scx_nurbs::NurbsCurve::new(knots, points.collect(), None).unwrap();
            let ends = [Point2::new(u, 0.0), Point2::new(u + period, rise)];
            let c = OnChart::new(Curve::Nurbs(Arc::new(c)), chart, whole, ends).unwrap();
            Curve2::OnChart(Arc::new(c))
        };
        for (turned, held) in [(0.0, true), (1e-3, false)] {
            let (left, right) = (helix(0.0, 0.0), helix(period, turned));
            let [a, b, c, d] = [&left, &right]
                .map(|c| [c.point(0.0), c.point(1.0)])
                .concat()[..]
            else {
                panic!("four corners")
            };
            let line = |p: Point2, q: Point2| polyline(&[[p.x, p.y], [q.x, q.y]]);
            let uses = vec![
                use_of(1, Sense::Forward, line(a, c)),
                use_of(2, Sense::Forward, right),
                use_of(3, Sense::Forward, line(d, b)),
                use_of(2, Sense::Reversed, left),
            ];
            let shell = crate::id::ShellId::from_raw(0);
            let face = FaceRecord::new(s.clone(), [shell; 2], vec![LoopRecord::new(uses)]);
            let zone = Resolution::default().zone().mm();
            assert_eq!(held_to_one_place(&face, 0, zone), held, "{turned}");
        }
    }

    /// The two runs of a slit are followed as nothing, and the steps to its foot as steps, wherever
    /// the loop's list starts (row PF7888).
    #[test]
    fn a_slits_foot_is_stepped_to_and_its_runs_are_not_followed() {
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap(),
        );
        let period = s.domain().u.period().unwrap();
        let slit = polyline(&[[0.0, 1e-6], [0.5, 1.0]]);
        let mut uses = vec![
            use_of(1, Sense::Forward, slit.clone()),
            use_of(1, Sense::Reversed, slit),
            use_of(2, Sense::Forward, polyline(&[[1e-6, 0.0], [1.0, 1.0]])),
            use_of(3, Sense::Forward, polyline(&[[1.0, 1.0], [0.0, 0.0]])),
        ];
        for _ in 0..uses.len() {
            let shell = crate::id::ShellId::from_raw(0);
            let lp = LoopRecord::new(uses.clone());
            let face = FaceRecord::new(s.clone(), [shell; 2], vec![lp]);
            let mut ends: Vec<_> = pieces_of(&face, 0, period)
                .unwrap()
                .iter()
                .map(|p| p.ends.map(|q| [q.x, q.y]))
                .collect();
            ends.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let (o, foot, on) = ([0.0, 0.0], [0.0, 1e-6], [1e-6, 0.0]);
            let far = [1.0, 1.0];
            assert_eq!(ends, [[o, foot], [foot, on], [on, far], [far, o]]);
            uses.rotate_left(1);
        }
    }

    /// Two sides that slant by a hundred along for one across, one place apart but for a hair:
    /// how far a side stands off its chord at one parameter says nothing of how far it does in
    /// a row. On a cylinder of period `P` the left side is `(t, H t)`, `H = 0.01`, and the right
    /// one, `W = P - Z` along with `Z` the zone, a quadratic bowed `e` down at its middle. In
    /// the row `H/2 - e` it stands `e / H` further along, so the face covers `e / H - Z` twice
    /// there: 4.8e-5 mm at `e = Z/16`, where the bow is under a sixteenth of the zone.
    #[test]
    fn a_slanted_sides_bow_is_read_along_the_row() {
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward)
                .unwrap(),
        );
        let period = s.domain().u.period().unwrap();
        let zone = Resolution::default().zone().mm();
        let (high, wide) = (0.01, period - zone);
        let knots = || scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        // The parts of the zone `e` is, and whether what is covered twice is longer than it.
        for (part, wraps) in [
            (0.0, None),
            (1.0 / 64.0, None),
            (1.0 / 32.0, Some(0)),
            (1.0 / 16.0, Some(0)),
            (1.0 / 8.0, Some(0)),
        ] {
            let bowed = vec![
                [wide, 0.0],
                [wide + 0.5, 0.5 * high - 2.0 * part * zone],
                [wide + 1.0, high],
            ];
            let right = scx_nurbs::NurbsCurve::new(knots(), bowed, None).unwrap();
            let uses = vec![
                use_of(1, Sense::Forward, polyline(&[[0.0, 0.0], [wide, 0.0]])),
                use_of(2, Sense::Forward, Curve2::Nurbs(Arc::new(right))),
                use_of(
                    3,
                    Sense::Reversed,
                    polyline(&[[1.0, high], [wide + 1.0, high]]),
                ),
                use_of(4, Sense::Reversed, polyline(&[[0.0, 0.0], [1.0, high]])),
            ];
            let shell = crate::id::ShellId::from_raw(0);
            let face = FaceRecord::new(s.clone(), [shell; 2], vec![LoopRecord::new(uses)]);
            assert_eq!(read_both(&face)[1], wraps, "{part}");
        }
    }

    /// t2's control on the rows not read. On a cylinder of radius 10 and period `P` a loop of
    /// five pieces: along the bottom to `W - 1`, up to the row -1, straight to `(W, 0)`, back to
    /// `(0, 0)` over a bow 1.5e-4 high, and down. The face is `W + r` wide in the row `r < 0`,
    /// so at `W = P + 1e-4` it covers up to 9 zones twice under the row 0. The bow's box holds
    /// those rows: at a height of 1e7 it was under the billionth of that taken as one row, and
    /// they were not read. How tall the face is decides nothing. At `W = P + Z / 2`, `Z` the
    /// zone, what is covered twice is one place.
    #[test]
    fn a_strip_under_a_bow_is_read_however_tall_the_face_is() {
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward)
                .unwrap(),
        );
        let period = s.domain().u.period().unwrap();
        let zone = Resolution::default().zone().mm();
        let knots = || scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        for low in [-1e7, -1e3, -2.0] {
            for (over, wraps) in [(1e-4, Some(0)), (0.5 * zone, None), (-1e-4, None)] {
                let wide = period + over;
                let bow = vec![[wide, 0.0], [0.5 * wide, 3e-4], [0.0, 0.0]];
                let bow = scx_nurbs::NurbsCurve::new(knots(), bow, None).unwrap();
                let line = |a: [f64; 2], b: [f64; 2]| polyline(&[a, b]);
                let uses = vec![
                    use_of(1, Sense::Forward, line([0.0, low], [wide - 1.0, low])),
                    use_of(
                        2,
                        Sense::Forward,
                        line([wide - 1.0, low], [wide - 1.0, -1.0]),
                    ),
                    use_of(3, Sense::Forward, line([wide - 1.0, -1.0], [wide, 0.0])),
                    use_of(4, Sense::Forward, Curve2::Nurbs(Arc::new(bow))),
                    use_of(5, Sense::Forward, line([0.0, 0.0], [0.0, low])),
                ];
                let shell = crate::id::ShellId::from_raw(0);
                let face = FaceRecord::new(s.clone(), [shell; 2], vec![LoopRecord::new(uses)]);
                assert_eq!(read_both(&face)[1], wraps, "{low} {over}");
            }
        }
    }

    /// Ends of a face that lie along a row but for rounding, up and down by an ulp or two: the
    /// rows they lie in are read like any others, and a face a turn round is still one.
    #[test]
    fn an_end_along_a_row_to_rounding_is_no_wrap() {
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward)
                .unwrap(),
        );
        let period = s.domain().u.period().unwrap();
        let knots = || scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        for (over, wraps) in [(0.0, None), (1e-3, Some(0))] {
            let wide = period + over;
            let ulp = 7.0 * f64::EPSILON;
            let end = |row: f64, rows: [f64; 3]| {
                let at = [0.0, 0.5 * wide, wide];
                let at = at.iter().zip(rows).map(|(u, n)| [*u, row + n * ulp]);
                let end = scx_nurbs::NurbsCurve::new(knots(), at.collect(), None).unwrap();
                Curve2::Nurbs(Arc::new(end))
            };
            let uses = vec![
                use_of(1, Sense::Forward, end(7.0, [0.0, -1.0, 1.0])),
                use_of(
                    2,
                    Sense::Forward,
                    polyline(&[[wide, 7.0 + ulp], [wide, 9.0]]),
                ),
                use_of(3, Sense::Reversed, end(9.0, [0.0, 2.0, 0.0])),
                use_of(4, Sense::Reversed, polyline(&[[0.0, 7.0], [0.0, 9.0]])),
            ];
            let shell = crate::id::ShellId::from_raw(0);
            let face = FaceRecord::new(s.clone(), [shell; 2], vec![LoopRecord::new(uses)]);
            assert_eq!(read_both(&face)[1], wraps, "{over}");
        }
    }

    /// Sides that cross at nearly one fraction of a gap, all pairs, whole periods apart too: in
    /// each part between the fractions found, two sides that stand in another order than at its
    /// middle are within half of [`PLACE_GRAIN`] of each other there.
    #[test]
    fn sides_that_cross_together_are_out_of_order_by_less_than_the_grain() {
        let period = 0.7;
        let mut seed = 1_u64;
        let mut next = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            (seed >> 11) as f64 / (1_u64 << 53) as f64 - 0.5
        };
        let mut found = 0;
        let steeps = [1e-3, 1e-2, 0.1, 1.0, 10.0, 1e2, 1e3];
        for (round, steep) in steeps.into_iter().cycle().take(200).enumerate() {
            // Through one place but for a few ulps, at a third of the gap, at slopes from 1e-3
            // to 1e3.
            let sides: Vec<Side> = (0..6)
                .map(|i| {
                    let slope = next() * steep;
                    let on = 5.0 + f64::from(i) * period + next() * 4e-15;
                    Side {
                        at: [on - slope / 3.0, on + slope * 2.0 / 3.0],
                        start: false,
                    }
                })
                .collect();
            let most = sides.iter().flat_map(|s| s.at).map(f64::abs);
            let grain = PLACE_GRAIN * (most.fold(0.0, f64::max) + period);
            for (i, a) in sides.iter().enumerate() {
                for b in &sides[i + 1..] {
                    let (mut all, mut left) = (vec![0.0, 1.0], CROSSINGS);
                    assert!(crossings(a, b, period, &mut all, &mut left));
                    found += all.len() - 2;
                    all.sort_by(f64::total_cmp);
                    for w in all.windows(2) {
                        let mid = 0.5 * (w[0] + w[1]);
                        let apart = |s: f64| {
                            let at = |x: &Side| {
                                let [p, q] = x.at.map(Ivl::from);
                                p + Ivl::from(s) * (q - p)
                            };
                            at(a) - at(b)
                        };
                        // The whole periods the pair is between at the middle.
                        let turn = (apart(mid).lo / period).floor();
                        for s in [w[0], w[1]] {
                            let on = apart(s);
                            let under = Ivl::from(turn) * Ivl::from(period) - on;
                            let past = on - Ivl::from(turn + 1.0) * Ivl::from(period);
                            assert!(under.hi.max(past.hi) < 0.5 * grain, "{round} {s}");
                        }
                    }
                }
            }
        }
        assert!(found > 3000, "{found}");
    }

    /// A face so many turns round that its places are rounded by about the zone is not cleared;
    /// the same face near the start is.
    #[test]
    fn places_rounded_past_the_zone_clear_nothing() {
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward)
                .unwrap(),
        );
        let period = s.domain().u.period().unwrap();
        for (turns, wraps) in [(0.0, None), (1e10, Some(0))] {
            let at = turns * period;
            let ring = [
                [at, 0.0],
                [at + period, 0.0],
                [at + period, 1.0],
                [at, 1.0],
                [at, 0.0],
            ];
            let uses = vec![use_of(1, Sense::Forward, polyline(&ring))];
            let shell = crate::id::ShellId::from_raw(0);
            let face = FaceRecord::new(s.clone(), [shell; 2], vec![LoopRecord::new(uses)]);
            assert_eq!(read_both(&face)[1], wraps, "{turns}");
        }
    }

    /// Sides that turn back between two rows: a hump on the right side reaching over the left
    /// one a period on, and the same hump short of it, each the middle of one smooth use.
    #[test]
    fn a_side_that_turns_back_is_read_to_its_turn() {
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward)
                .unwrap(),
        );
        let period = s.domain().u.period().unwrap();
        let knots = || scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        // The foot runs down to `low` at its middle, and back. The head, a period on and
        // `0.5` lower, stands under it: they are apart where the foot stays over `-0.5`.
        for (low, wraps) in [(-0.49, None), (-0.51, Some(0))] {
            let foot = vec![[0.0, 0.0], [2.0, 2.0 * low], [4.0, 0.0]];
            let foot = scx_nurbs::NurbsCurve::new(knots(), foot, None).unwrap();
            let uses = vec![
                use_of(1, Sense::Forward, Curve2::Nurbs(Arc::new(foot))),
                use_of(
                    2,
                    Sense::Forward,
                    polyline(&[[4.0, 0.0], [period - 1.0, -2.0], [period + 5.0, -2.0]]),
                ),
                use_of(
                    3,
                    Sense::Forward,
                    polyline(&[
                        [period + 5.0, -2.0],
                        [period + 5.0, -0.5],
                        [period - 1.0, -0.5],
                        [period - 1.0, 1.0],
                    ]),
                ),
                use_of(
                    4,
                    Sense::Forward,
                    polyline(&[[period - 1.0, 1.0], [0.0, 1.0]]),
                ),
                use_of(5, Sense::Forward, polyline(&[[0.0, 1.0], [0.0, 0.0]])),
            ];
            let shell = crate::id::ShellId::from_raw(0);
            let face = FaceRecord::new(s.clone(), [shell; 2], vec![LoopRecord::new(uses)]);
            assert_eq!(read_both(&face)[1], wraps, "{low}");
        }
    }

    /// A pcurve of more knots than the cap stops there, its others not taken.
    #[test]
    fn a_pcurve_of_too_many_knots_is_not_followed() {
        let of = |n: u32| {
            let at = |i| [f64::from(i), 0.0];
            let curve = polyline(&(0..=n).map(at).collect::<Vec<_>>());
            let mut pieces = Vec::new();
            let all = broken(
                (&curve, false),
                Extent1d::new(0.0, 1.0).unwrap(),
                &mut pieces,
                &mut free,
            )
            .unwrap();
            (all.is_some(), pieces.len())
        };
        assert_eq!(of(4096), (true, FOLLOWED_PIECES));
        assert_eq!(of(9000), (false, FOLLOWED_PIECES));
    }

    /// A pair of sides more turns apart than [`CROSSINGS`] holds, or so far apart that a turn
    /// more is the same number, ends the reading at once with the face refused; one within it
    /// is read turn by turn.
    #[test]
    fn sides_crossing_past_the_cap_are_refused() {
        let side = |at: [f64; 2]| Side { at, start: false };
        let read = |by: f64, off: f64| {
            let (mut out, mut left) = (Vec::new(), CROSSINGS);
            let held = crossings(
                &side([off, off + by]),
                &side([0.0, 0.0]),
                1.0,
                &mut out,
                &mut left,
            );
            (held, out.len(), CROSSINGS - left)
        };
        assert_eq!(read(3.5, 0.25), (true, 3, 3));
        assert_eq!(read(0.5, 0.25), (true, 0, 0));
        assert_eq!(read(1e9, 0.25), (false, 0, 0));
        assert_eq!(read(4.0, 1e17), (false, 0, 0));
        assert_eq!(read(f64::INFINITY, 0.0), (false, 0, 0));
        assert_eq!(read(f64::NAN, 0.0), (false, 0, 0));
        // The whole reading: a side running 1e9 turns between two rows.
        let ring = vec![p(0.0, 0.0), p(1.0, 0.0), p(1e9, 1.0), p(0.5, 1.0)];
        assert!(overlaps(&[ring], 0, 1.0).widest.width.is_infinite());
    }

    /// Crossings are asked for a block of pairs at a time, and a use's image is compared with one other
    /// at a time, so that a stop is heard on the way; nothing more is paid for once it is.
    #[test]
    fn a_stop_is_heard_within_many_crossings_and_compares() {
        let run = |read: &dyn Fn(&mut Pay<'_, usize>) -> Result<bool, usize>, end: usize| {
            let mut paid: Vec<usize> = Vec::new();
            let got = read(&mut |units| {
                paid.push(units);
                if paid.len() == end { Err(end) } else { Ok(()) }
            });
            (got, paid)
        };
        let sides: Vec<Side> = (0..200)
            .map(|i| {
                let x = f64::from(i) / 200.0;
                let (at, start) = ([x, x + 0.9], i % 2 == 0);
                Side { at, start }
            })
            .collect();
        let crossed = |pay: &mut Pay<'_, usize>| {
            let (mut out, mut left) = (vec![], CROSSINGS);
            super::all_crossings(&sides, 1.0, &mut out, &mut left, pay)
        };
        // One use and nine the other way, of which the last alone has its image.
        let image = |k: u32| uv_line((0.3, 0.5), (0.1 * f64::from(k), 0.0));
        let mut uses = vec![use_of(0, Sense::Forward, image(9))];
        uses.extend((1..=9).map(|k| use_of(0, Sense::Reversed, image(k))));
        let slit = LoopRecord::new(uses);
        let reversed = |pay: &mut Pay<'_, usize>| super::self_reverse(&slit, pay);
        let most = BLOCK / READ_PER_UNIT;
        for (read, steps) in [
            (
                &crossed as &dyn Fn(&mut Pay<'_, usize>) -> Result<bool, usize>,
                200 + 10,
            ),
            (&reversed, 1 + 9),
        ] {
            let (_, paid) = run(read, usize::MAX);
            assert!(paid.len() >= steps, "{}", paid.len());
            assert!(paid.iter().all(|&units| units <= most));
            for end in 1..=paid.len() {
                let (got, heard) = run(read, end);
                assert_eq!((got, heard.len()), (Err(end), end));
            }
        }
    }

    /// No pair is listed before the unit that holds it is paid for, whatever ends the list: the last
    /// span, the cap, a short budget or a stop.
    #[test]
    fn pairs_are_paid_for_before_they_are_listed() {
        let meeting = |n: u32| -> Vec<Side> {
            let side = |_| Side {
                at: [0.0, 1.0],
                start: false,
            };
            (0..n).map(side).collect()
        };
        // What is listed, and the units paid, where `grant` is all there is.
        let list = |sides: &[Side], most: usize, grant: usize| {
            let (mut out, mut used) = (vec![], 0);
            let got = super::may_cross(sides, 10.0, most, &mut out, &mut |units| {
                if used + units > grant {
                    return Err(());
                }
                used += units;
                Ok(())
            });
            (got, out.len(), used)
        };
        let sides = meeting(50);
        // (two passes over 50 sides take 4 units each; 1,225 pairs and a cap of 1,001 end in a part of a unit)
        let walks = 2 * 50_usize.div_ceil(READ_PER_UNIT);
        for (most, held, pairs) in [(PAIRS, true, 1225_usize), (1001, false, 1001)] {
            let (got, listed, used) = list(&sides, most, usize::MAX);
            assert_eq!((got, listed), (Ok(held), pairs));
            let past = if held {
                walks
            } else {
                used - pairs.div_ceil(READ_PER_UNIT)
            };
            assert!((walks / 2 + 1..=walks).contains(&past));
            assert_eq!(used, past + pairs.div_ceil(READ_PER_UNIT));
            assert_eq!(list(&sides, most, used), (Ok(held), pairs, used));
            for grant in 0..used {
                let (got, listed, used) = list(&sides, most, grant);
                // (the first pass is paid for at once)
                let first = walks / 2;
                assert_eq!(
                    (got, used),
                    (Err(()), if grant < first { 0 } else { grant })
                );
                assert!(listed <= grant.saturating_sub(first + 1) * READ_PER_UNIT);
            }
        }
        // One span of many meets all the others: its pairs are paid for on the way too.
        let many = meeting(4096);
        let (got, listed, used) = list(&many, PAIRS, 512);
        assert_eq!((got, used), (Err(()), 512));
        assert_eq!(listed, (512 - 256 - 1) * READ_PER_UNIT);
        let (got, listed, used) = list(&many, PAIRS, usize::MAX);
        assert_eq!((got, listed), (Ok(false), PAIRS));
        assert!(used > 256 + PAIRS / READ_PER_UNIT);
    }

    /// The loops of a face are paid for before the uses in them are counted.
    #[test]
    fn loops_are_paid_for_before_their_uses_are_counted() {
        let sides = [crate::id::ShellId::from_raw(0); 2];
        let n = 2 * BLOCK + 5;
        let one = || {
            LoopRecord::new(vec![use_of(
                0,
                Sense::Forward,
                uv_line((0.0, 0.0), (1.0, 0.0)),
            )])
        };
        let face = FaceRecord::new(sphere(), sides, (0..n).map(|_| one()).collect());
        for end in 1..=4 {
            let mut asked = vec![];
            let got = uses(&face, |loops| {
                asked.push(loops);
                if asked.len() == end { Err(end) } else { Ok(()) }
            });
            assert_eq!(got, if end < 4 { Err(end) } else { Ok(n) });
            assert_eq!(asked, [BLOCK, BLOCK, 5][..end.min(3)]);
        }
        // The first thing asked of a face in pieces is its loops, a block at most.
        let mut first = None;
        let got = super::pieces_of(&face, 0, core::f64::consts::TAU, &mut |units| {
            first = Some(units);
            Err(())
        });
        assert!(got.is_err());
        assert_eq!(first, Some(BLOCK / READ_PER_UNIT));
    }

    /// What two images are compared by, and what a surface is enclosed by, is in the price: poles and
    /// patches, not only how many uses or boxes there are.
    #[test]
    fn a_compare_and_an_enclosure_cost_what_they_read() {
        let knots = |spans: usize| {
            let inner = (0..=spans).map(|i| i as f64 / spans as f64);
            let all = core::iter::once(0.0).chain(inner).chain([1.0]).collect();
            scx_nurbs::KnotVector::new(1, all).unwrap()
        };
        let slit = |spans: usize| {
            let points = (0..=spans).map(|i| [i as f64 / spans as f64, 0.5]);
            let n = scx_nurbs::NurbsCurve::new(knots(spans), points.collect(), None).unwrap();
            // Two images that are equal, each with poles of its own.
            let image = || Curve2::Nurbs(Arc::new(n.clone()));
            let (f, r) = (Sense::Forward, Sense::Reversed);
            LoopRecord::new(vec![use_of(0, f, image()), use_of(0, r, image())])
        };
        let units = |read: &dyn Fn(&mut Pay<'_, GeometryCause>) -> Result<(), GeometryCause>| {
            let mut used = 0;
            read(&mut |units| {
                used += units;
                Ok(())
            })
            .unwrap();
            used
        };
        let more = (4096 - 64) / READ_PER_UNIT;
        let turned = |spans: usize| {
            let l = slit(spans);
            units(&|pay| super::self_reverse(&l, pay).map(|back| assert!(back)))
        };
        assert!(turned(4096) >= turned(64) + more);
        let pieces = |spans: usize| {
            let sides = [crate::id::ShellId::from_raw(0); 2];
            let face = FaceRecord::new(sphere(), sides, vec![slit(spans)]);
            units(&|pay| super::pieces_of(&face, 0, core::f64::consts::TAU, pay).map(|_| ()))
        };
        assert!(pieces(4096) >= pieces(64) + more);
        // The two images of a seam, a turn apart: a chord each, once every pole of both is read.
        let seam = |spans: usize| {
            let image = |turn: f64| {
                let points = (0..=spans).map(|i| [turn, i as f64 / spans as f64]);
                let n = scx_nurbs::NurbsCurve::new(knots(spans), points.collect(), None).unwrap();
                Curve2::Nurbs(Arc::new(n))
            };
            let (up, down) = (image(0.0), image(core::f64::consts::TAU));
            let uses = vec![
                use_of(0, Sense::Forward, up),
                use_of(0, Sense::Reversed, down),
            ];
            let sides = [crate::id::ShellId::from_raw(0); 2];
            let face = FaceRecord::new(sphere(), sides, vec![LoopRecord::new(uses)]);
            units(&|pay| {
                super::pieces_of(&face, 0, core::f64::consts::TAU, pay)
                    .map(|got| assert_eq!(got.unwrap().len(), 4))
            })
        };
        assert!(seam(4096) >= seam(64) + 3 * more);

        let wide = |spans: usize| {
            let points = (0..2 * (spans + 1)).map(|i| {
                let (row, col) = (i / 2, i % 2);
                [row as f64, col as f64, 0.0]
            });
            let net = scx_nurbs_surface::Net::new(spans + 1, 2, points.collect()).unwrap();
            let n = scx_nurbs_surface::NurbsSurface::new(knots(spans), knots(1), net, None);
            Surface::from(n.unwrap())
        };
        let s = wide(64);
        let over = |u: f64| boxed(&s, Extent2d::from_bounds(0.0, 0.0, u, 1.0));
        assert!(
            over(1.0) >= 64 && over(0.01) < 4,
            "{} {}",
            over(1.0),
            over(0.01)
        );
        let joint = |u: f64| joint_work(&s, Point2::ORIGIN, Point2::new(u, 0.5));
        assert!(joint(1.0) >= joint(0.01) + 64);
        assert_eq!(
            boxed(&sphere(), Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0)),
            1
        );
    }

    /// A slit (one edge out and back on one pcurve) and a tree of slits are their own
    /// reverse in either order; a seam up and back on its two pcurves, a loop of distinct
    /// edges, an unmatched use, and an empty loop are not (81 §39).
    #[test]
    fn only_a_loop_of_paired_uses_on_one_pcurve_is_its_own_reverse() {
        let (f, r) = (Sense::Forward, Sense::Reversed);
        let slit = |a: Sense| {
            let l = uv_line((0.3, 0.5), (0.4, 0.0));
            LoopRecord::new(vec![use_of(0, a, l.clone()), use_of(0, a.reversed(), l)])
        };
        assert!(self_reverse(&slit(f)));
        assert!(self_reverse(&slit(r)));
        // A T: three edges from (0.5, 0.5), each out and back.
        let arms = [(0.2, 0.0), (0.0, 0.2), (-0.2, 0.0)].map(|d| uv_line((0.5, 0.5), d));
        let tree: Vec<EdgeUse> = (0u32..3)
            .zip(&arms)
            .flat_map(|(e, c)| [use_of(e, f, c.clone()), use_of(e, r, c.clone())])
            .collect();
        assert!(self_reverse(&LoopRecord::new(tree)));
        let seam = LoopRecord::new(vec![
            use_of(0, f, uv_line((1.0, 0.0), (0.0, 1.0))),
            use_of(0, r, uv_line((0.0, 0.0), (0.0, 1.0))),
        ]);
        assert!(!self_reverse(&seam));
        let triangle = LoopRecord::new(vec![
            use_of(0, f, uv_line((0.0, 0.0), (1.0, 0.0))),
            use_of(1, f, uv_line((1.0, 0.0), (-1.0, 1.0))),
            use_of(2, f, uv_line((0.0, 1.0), (0.0, -1.0))),
        ]);
        assert!(!self_reverse(&triangle));
        let l = uv_line((0.3, 0.5), (0.4, 0.0));
        let same_way = LoopRecord::new(vec![use_of(0, f, l.clone()), use_of(0, f, l)]);
        assert!(!self_reverse(&same_way));
        assert!(!self_reverse(&LoopRecord::new(Vec::new())));
    }

    /// A ball of radius `1e4` less a cylinder passing `2e-5` from its poles (PF5274): the
    /// seam's end and the traced curve's end at the vertex `2e-5` from the pole differ by
    /// `3.7e-9` of a turn, which the larger speed (`pi 1e4` per unit of `v`) takes for
    /// `1.04e-4` against a budget of `6e-5`. The places round there to `2.1e-7` of a turn
    /// (`gamma(8)` of the ball's size over the `2e-5` radius about its axis), so the ends
    /// meet; a quarter turn is a turn and is kept for the pole's edge.
    #[test]
    fn a_joint_a_hair_off_a_balls_pole_reads_its_turn_to_the_rounding() {
        let r = 1e4;
        let ball =
            Surface::Sphere(Sphere::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap());
        let v = 1.0 - 2e-5 / r / core::f64::consts::PI;
        let end = Point2::new(0.0, v);
        let start = Point2::new(3.7e-9, v);
        assert!(!joint_off_pole(&ball, end, start, 6e-5));
        assert_eq!(crate::pcurve::turn_rounded(&ball, end, start), end);
        let turned = Point2::new(0.25, v);
        assert_eq!(crate::pcurve::turn_rounded(&ball, end, turned), turned);
        // on the pole itself no angle is read from the place: nothing is rounded away
        let on = Point2::new(0.0, 1.0);
        let off = Point2::new(3.7e-9, 1.0);
        assert_eq!(crate::pcurve::turn_rounded(&ball, on, off), off);
    }
}
