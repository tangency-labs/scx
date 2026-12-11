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

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::cert::Recorded;
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{Collapse, CollapseCause, NurbsSurfaceError, ParamAxis};
use scx_surface::{Definition, Pole, Surface};

use super::{Sel, each};
use crate::finish::GeometryCause;
use crate::id::{EdgeId, FaceId};
use crate::record::{EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, UseGeom};
use crate::tables::Tables;

/// Segments per edge and per use: `SEGMENTS + 1` samples, the ends exact.
const SEGMENTS: usize = 8;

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

/// How far an entity may stand from what it stands for.
pub(super) fn reach(recorded: Option<&Arc<Recorded>>, res: Resolution) -> f64 {
    let zone = res.zone().mm();
    recorded.map_or(zone, |r| r.acc.length().mm().max(zone))
}

/// `SEGMENTS + 1` parameters evenly across `over`, its ends exact.
fn params(over: Extent1d) -> [f64; SEGMENTS + 1] {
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
/// budget, the enclosed displacement along the joint ([`displacement`]). The larger speed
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
    joint_by(surface, end, start, budget, true) && !along_collapsed(surface, end, start, budget)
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
        || enclose && displacement(surface, end, start).is_some_and(|d| d <= budget)
}

/// Whether the joint from `end` to `start` moves along a NURBS net's iso line that is one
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
pub(crate) fn along_collapsed(surface: &Surface, end: Point2, start: Point2, budget: f64) -> bool {
    let Surface::Nurbs(n) = surface else {
        return false;
    };
    let dom = surface.domain();
    let at = [nearest_in(&dom.u, end.x), nearest_in(&dom.v, end.y)];
    [
        (ParamAxis::U, end.x, start.x),
        (ParamAxis::V, end.y, start.y),
    ]
    .into_iter()
    .any(|(axis, a, b)| {
        a != b
            && matches!(
                n.collapsed(axis, at, budget, None),
                Ok(true)
                    | Err(NurbsSurfaceError::Collapse(
                        CollapseCause::NotCertified { .. }
                    ))
            )
    })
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
/// within it (two that cancel): the enclosed displacement decides ([`displacement`]), as it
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
    by_own || joint_by(surface, uv, nearest, budget, true)
}

/// At least the distance between the surface's points at `from` and `to`: the length of
/// `S_u du + S_v dv`, the partials enclosed over the box between them (the mean value form).
/// `None` where they have no enclosure.
fn displacement(surface: &Surface, from: Point2, to: Point2) -> Option<f64> {
    let jet = surface.jet1_over(Extent2d::hull([from, to])?)?;
    let du = Ivl::from(to.x) - Ivl::from(from.x);
    let dv = Ivl::from(to.y) - Ivl::from(from.y);
    let along = |a: Ivl, b: Ivl| a * du + b * dv;
    let d = Vec3::new(
        along(jet.su.x, jet.sv.x),
        along(jet.su.y, jet.sv.y),
        along(jet.su.z, jet.sv.z),
    );
    Some(d.norm().hi)
}

/// Every check on the selected edges, then the selected faces.
pub(super) fn check(
    t: &Tables,
    res: Resolution,
    edges: Sel<'_, EdgeId>,
    faces: Sel<'_, FaceId>,
) -> Result<(), GeometryCause> {
    each(&t.edges, edges, |id, edge| edge_check(t, res, id, edge))?;
    each(&t.faces, faces, |id, face| face_check(t, res, id, face))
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
    let re = reach(edge.accuracy.as_ref(), res);
    for (end, t_end) in [(0, interval.min()), (1, interval.max())] {
        let Some(&vertex) = edge.ends.get(end) else {
            continue;
        };
        let Some(v) = t.vertices.get(vertex) else {
            continue;
        };
        let gap = dist(curve.point(t_end), v.point);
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

fn edge_check(
    t: &Tables,
    res: Resolution,
    id: EdgeId,
    edge: &EdgeGeom,
) -> Result<(), GeometryCause> {
    let EdgeShape::Curve { curve, interval } = &edge.shape else {
        return Ok(());
    };
    let re = reach(edge.accuracy.as_ref(), res);
    ends_on_vertices(t, res, id, edge)?;
    let ps = params(*interval).map(|s| curve.point(s));
    let length: f64 = ps
        .windows(2)
        .map(|w| match w {
            [a, b] => dist(*a, *b),
            _ => 0.0,
        })
        .sum();
    if length.is_nan() || length <= re {
        return Err(GeometryCause::EdgeTooShort {
            edge: id,
            length: Length::from_mm(length),
            allowed: Length::from_mm(re),
        });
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
}

fn face_check(
    t: &Tables,
    res: Resolution,
    id: FaceId,
    face: &FaceRecord,
) -> Result<(), GeometryCause> {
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
        let mut joints: Vec<Joint> = Vec::with_capacity(l.uses.len());
        // The loop's samples in its own direction, each use's last left to the next.
        let mut ring: Vec<Point2> = Vec::with_capacity(l.uses.len() * SEGMENTS);
        let mut has_area = false;
        for u in &l.uses {
            let Some(edge) = t.edges.get(u.edge) else {
                continue;
            };
            let joint = use_check(t, res, id, face, u, edge, &mut ring)?;
            has_area |= matches!(edge.shape, EdgeShape::Curve { .. });
            grow(joint.start);
            joints.push(joint);
        }
        for p in &ring {
            grow(*p);
        }
        closure(surface, id, lp, &joints)?;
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
                let outer = if face.loops.len() == 1 {
                    face.is_bounded_region()
                } else {
                    l.is_outer(surface)
                };
                ok = outer.is_some_and(ok_for);
            }
            // Asked only where the area's sign refused it, so a valid body does no more work.
            if !ok && !self_reverse(l) {
                return Err(GeometryCause::LoopOrientation { face: id, lp });
            }
        }
        rings.push(ring);
    }
    match wrapped(surface, hull, &rings, res) {
        Some(direction) => Err(GeometryCause::FaceWraps {
            face: id,
            direction,
        }),
        None => Ok(()),
    }
}

/// The first closed direction in which the face of `surface` with the samples `rings`, spanning
/// `hull`, covers a place twice by more than the zone.
fn wrapped(
    surface: &Surface,
    hull: [Option<(f64, f64)>; 2],
    rings: &[Vec<Point2>],
    res: Resolution,
) -> Option<usize> {
    let dom = surface.domain();
    [dom.u, dom.v]
        .iter()
        .zip(hull)
        .enumerate()
        .find_map(|(k, (d, h))| {
            let (period, h) = (d.period()?, h?);
            let twice = covered_twice(period, h, rings, k)?;
            (!one_place(surface, rings, k, period, twice, res)).then_some(k)
        })
}

/// Whether the stretch `twice` along the closed direction `k`, covered twice by the face
/// ([`widest_overlap`]), is one place: where it lies (its far end in its own row, and every
/// sample whose place along `k` falls in it), the point its width back along `k` lies within
/// the zone. A loop whose vertex at a seam stands off the seam by less than the zone (a merged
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
/// The stretch is what the face covers twice, not the loops' span past a period: a strip wound
/// round a cylinder spans several periods and covers each place once, and where its two sides
/// meet across a seam a hair over a period apart, that hair is how far the places are apart
/// (PF940). The zone is the resolution's, the same for every face.
fn one_place(
    surface: &Surface,
    rings: &[Vec<Point2>],
    k: usize,
    period: f64,
    twice: Twice,
    res: Resolution,
) -> bool {
    let zone = res.zone().mm();
    let over = twice.width;
    let along = |p: &Point2| if k == 0 { p.x } else { p.y };
    let back = |p: &Point2| {
        if k == 0 {
            Point2::new(p.x - over, p.y)
        } else {
            Point2::new(p.x, p.y - over)
        }
    };
    // The stretch's far end in its own row, and the samples standing in it.
    let end = if k == 0 {
        Point2::new(twice.from + over, twice.row)
    } else {
        Point2::new(twice.row, twice.from + over)
    };
    let inside = |p: &&Point2| {
        let past = (along(p) - twice.from).rem_euclid(period);
        past <= over
    };
    over < 0.5 * period
        && core::iter::once(&end)
            .chain(rings.iter().flatten().filter(inside))
            .all(|p| dist(surface.point(*p), surface.point(back(p))) <= zone)
}

/// The widest stretch the face covers more than once along the closed direction `k` of period
/// `period`, its loops' samples in `rings` spanning `(lo, hi)`: `None` where that is rounding.
/// A face spanning no more than a period covers no place twice, and its rows are not read.
fn covered_twice(
    period: f64,
    (lo, hi): (f64, f64),
    rings: &[Vec<Point2>],
    k: usize,
) -> Option<Twice> {
    let slack = period * WRAP_SLACK;
    (hi - lo > period + slack)
        .then(|| widest_overlap(rings, k, period))
        .filter(|twice| twice.width > slack)
}

/// A stretch a face covers more than once along a closed direction ([`widest_overlap`]).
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
fn followed(
    domain: UvDomain,
    curve: &Curve2,
    (a, b): (f64, f64),
    (pa, pb): (Point2, Point2),
    on_edge: &mut dyn FnMut(f64, Point2) -> Result<(), GeometryCause>,
) -> Result<bool, GeometryCause> {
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
        let pm = curve.point(mid);
        on_edge(mid, pm)?;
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
/// segment flat to rounding. Infinite where a side is not finite. The stretch carries where
/// it starts and the row it was read at.
fn widest_overlap(rings: &[Vec<Point2>], k: usize, period: f64) -> Twice {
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
    for w in rows.windows(2) {
        let &[lo, hi] = w else { continue };
        let mid = lo + 0.5 * (hi - lo);
        // The sides across the gap, at its ends, and whether the face starts there.
        let across: Vec<Side> = sides
            .iter()
            .filter(|((_, pb), (_, qb))| (*pb <= mid) != (*qb <= mid))
            .map(|&((pa, pb), (qa, qb))| {
                let at = |c: f64| pa + (c - pb) / (qb - pb) * (qa - pa);
                Side {
                    at: [at(lo), at(hi)],
                    start: qb < pb,
                }
            })
            .collect();
        if !across.iter().flat_map(|s| s.at).all(f64::is_finite) {
            return Twice {
                width: f64::INFINITY,
                from: 0.0,
                row: lo,
            };
        }
        let mut reads = vec![0.0, 1.0];
        for (i, a) in across.iter().enumerate() {
            for b in across.iter().skip(i + 1) {
                crossings(a, b, period, &mut reads);
            }
        }
        for s in reads {
            let (width, from) = overlap_at(&across, s, period);
            if width > widest.width {
                let row = lo + s * (hi - lo);
                widest = Twice { width, from, row };
            }
        }
    }
    widest
}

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

/// The fractions inside the gap at which `a` and `b` stand at one place, whole periods apart.
fn crossings(a: &Side, b: &Side, period: f64, out: &mut Vec<f64>) {
    let (d0, d1) = (a.at[0] - b.at[0], a.at[1] - b.at[1]);
    let (lo, hi) = (d0.min(d1) / period, d0.max(d1) / period);
    let mut n = lo.ceil();
    while n <= hi {
        let s = (n * period - d0) / (d1 - d0);
        if s > 0.0 && s < 1.0 {
            out.push(s);
        }
        n += 1.0;
    }
}

/// The longest stretch covered more than once at the fraction `s` of the gap `sides` cross,
/// round one period.
///
/// How often a place is covered steps up by one past each start and down past each end, and its
/// mean round the period is the row's width over the period, which gives the count before the
/// first side. A gap as wide as rounding does not part two stretches: the row is one where the
/// sides beside it cross, and past it they are one stretch. With it, where it starts.
fn overlap_at(sides: &[Side], s: f64, period: f64) -> (f64, f64) {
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
    // The stretch open at the period's start joins the one open at its end.
    // Each run as (width, start); the first is kept to join the last.
    let (mut longest, mut run, mut first) = ((0.0_f64, 0.0), (0.0, 0.0), None);
    let mut from = 0.0;
    for (at, step) in steps.into_iter().chain([(period, 0.0)]) {
        if count.abs() >= 2.0 {
            if run.0 == 0.0 {
                run.1 = from;
            }
            run.0 += at - from;
        } else if at - from > period * WRAP_SLACK {
            first.get_or_insert(run);
            if run.0 > longest.0 {
                longest = run;
            }
            run = (0.0, 0.0);
        }
        count += step;
        from = at;
    }
    let (head, _) = first.unwrap_or((0.0, 0.0));
    let last = if run.0 > 0.0 {
        (run.0 + head, run.1)
    } else {
        first.unwrap_or(run)
    };
    let (width, start) = if last.0 > longest.0 { last } else { longest };
    (width.min(period), start)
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
fn self_reverse(l: &LoopRecord) -> bool {
    let mut paired = vec![false; l.uses.len()];
    for (i, u) in l.uses.iter().enumerate() {
        if paired.get(i) == Some(&true) {
            continue;
        }
        let partner = l.uses.iter().enumerate().skip(i + 1).find(|(j, w)| {
            paired.get(*j) == Some(&false)
                && w.edge == u.edge
                && w.sense == u.sense.reversed()
                && w.geom == u.geom
        });
        let Some((j, _)) = partner else {
            return false;
        };
        for k in [i, j] {
            if let Some(p) = paired.get_mut(k) {
                *p = true;
            }
        }
    }
    !l.uses.is_empty()
}

/// Each use ends where the next starts in uv, within the budgets of the two ends that meet
/// (`a`'s end and `b`'s start, both at the vertex they share) taken to uv by the surface's
/// larger speed there: the tighter of the two, so a pole's line is crossed only by a
/// pcurve along it. Away from a pole, [`joint_off_pole`]'s per-direction reading holds too.
fn closure(
    surface: &Surface,
    id: FaceId,
    lp: usize,
    joints: &[Joint],
) -> Result<(), GeometryCause> {
    let n = joints.len();
    for (i, a) in joints.iter().enumerate() {
        let Some(b) = joints.get((i + 1) % n) else {
            continue;
        };
        let gap = (a.end.x - b.start.x).abs().max((a.end.y - b.start.y).abs());
        if gap == 0.0 {
            continue;
        }
        let (su, sv) = speeds(surface, a.end);
        let speed = su.max(sv);
        let allowed = if speed > 0.0 {
            (a.end_budget + b.start_budget) / speed
        } else {
            0.0
        };
        let budget = a.end_budget + b.start_budget;
        if gap.is_nan() || (gap > allowed && !joint_off_pole(surface, a.end, b.start, budget)) {
            return Err(GeometryCause::LoopOpenInUv {
                face: id,
                lp,
                at: i,
                gap,
                allowed,
            });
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
    use_check(t, res, id, face, u, edge, &mut ring).map(|_| ())
}

/// One use's checks; pushes its samples onto `ring` and gives its joint.
fn use_check(
    t: &Tables,
    res: Resolution,
    id: FaceId,
    face: &FaceRecord,
    u: &EdgeUse,
    edge: &EdgeGeom,
    ring: &mut Vec<Point2>,
) -> Result<Joint, GeometryCause> {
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
    let off_domain = |uv: Point2, at: f64| -> Result<(), GeometryCause> {
        let off = outside(&dom.u, uv.x).max(outside(&dom.v, uv.y));
        if off > 0.0 && !near_domain(surface, uv, rb) {
            let (face, edge, sense, at) = cause(at);
            return Err(GeometryCause::OutsideDomain {
                face,
                edge,
                sense,
                at,
            });
        }
        Ok(())
    };
    let end_off = |uv: Point2, v, at: f64| -> Result<f64, GeometryCause> {
        let Some((p, rv)) = vertex(v) else {
            return Ok(rb + re);
        };
        let gap = dist(surface.point(uv), p);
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
            off_domain(*p, 0.0)?;
            let start_budget = end_off(*p, first, 0.0)?;
            let end_budget = end_off(*p, last, 0.0)?;
            ring.push(*p);
            return Ok(Joint {
                start: *p,
                end: *p,
                start_budget,
                end_budget,
            });
        }
        UseGeom::Pcurve { curve, interval } => (curve, *interval),
    };
    let ts = params(interval);
    let uvs = ts.map(|s| curve.point(s));
    let (t_first, uv_first, t_last, uv_last) = match u.sense {
        Sense::Forward => (ts[0], uvs[0], ts[SEGMENTS], uvs[SEGMENTS]),
        Sense::Reversed => (ts[SEGMENTS], uvs[SEGMENTS], ts[0], uvs[0]),
    };
    let start_budget = end_off(uv_first, first, t_first)?;
    let end_budget = end_off(uv_last, last, t_last)?;
    let mut on_edge = |s: f64, uv: Point2| -> Result<(), GeometryCause> {
        off_domain(uv, s)?;
        let lift = surface.point(uv);
        let (target, allowed) = match &edge.shape {
            EdgeShape::Curve { curve: c, .. } => (Some(c.point(s)), rb),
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
                });
            }
        }
        Ok(())
    };
    for (&s, &uv) in ts.iter().zip(&uvs) {
        on_edge(s, uv)?;
    }
    let mut broken = None;
    for (k, (t, uv)) in ts.windows(2).zip(uvs.windows(2)).enumerate() {
        if let ([a, b], [pa, pb]) = (t, uv)
            && followed(dom, curve, (*a, *b), (*pa, *pb), &mut on_edge)?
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
        });
    }
    if matches!(edge.shape, EdgeShape::Curve { .. }) {
        for p in poles(surface).into_iter().flatten() {
            pole_check(
                surface,
                p,
                rb + re,
                res.zone().mm(),
                curve,
                &ts,
                &uvs,
                cause,
            )?;
        }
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
    })
}

/// The pole rules for one pcurve of an edge with a curve. A sample is at the pole when it
/// lifts within `tol` of it. A use may arrive at or leave the pole at an end; then every
/// sample at the pole near that end (the regular samples nearer it than the other end, and
/// probes toward it) has the end's `u`, within `tol` taken to uv by the surface's `v` speed
/// there; one that does not runs along the pole's line (a dog-leg). A use with no end at
/// the pole passes the pole inside itself where its lift comes within `zone` of it,
/// anywhere along it, not only at the regular samples ([`pole_pass`]); one that comes only
/// within `tol` stays off the pole, its `u` defined all along it (PF2707: census lines
/// passing a sphere's pole 9 um off, their budget 15 um).
#[allow(clippy::too_many_arguments)]
fn pole_check(
    surface: &Surface,
    p: Pole,
    tol: f64,
    zone: f64,
    curve: &Curve2,
    ts: &[f64; SEGMENTS + 1],
    uvs: &[Point2; SEGMENTS + 1],
    cause: impl Fn(f64) -> (FaceId, EdgeId, Sense, f64),
) -> Result<(), GeometryCause> {
    let at_pole = |uv: Point2| dist(surface.point(uv), p.point) <= tol;
    let ends = [(0, ts[0], uvs[0]), (SEGMENTS, ts[SEGMENTS], uvs[SEGMENTS])];
    let on: [bool; 2] = ends.map(|(_, _, uv)| at_pole(uv));
    if on == [false, false] {
        return match pole_pass(surface, p.point, zone, curve, ts[0], ts[SEGMENTS]) {
            Some(s) => {
                let (face, edge, sense, at) = cause(s);
                Err(GeometryCause::PoleNotVertex {
                    face,
                    edge,
                    sense,
                    at,
                })
            }
            None => Ok(()),
        };
    }
    let span = ts[SEGMENTS] - ts[0];
    for (side, &(k_end, t_end, uv_end)) in ends.iter().enumerate() {
        if !on.get(side).copied().unwrap_or(false) {
            continue;
        }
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
                let (face, edge, sense, at) = cause(s);
                return Err(GeometryCause::DogLeg {
                    face,
                    edge,
                    sense,
                    at,
                });
            }
        }
    }
    Ok(())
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
fn pole_pass(
    surface: &Surface,
    pole: Point3,
    zone: f64,
    curve: &Curve2,
    a: f64,
    b: f64,
) -> Option<f64> {
    let near = |t: f64| dist(surface.point(curve.point(t)), pole) <= zone;
    // The squared distance from the pole to `bx`, rounded down, against `zone`'s squared,
    // rounded up.
    let clear = |bx: &Extent3d| {
        let gap = |lo: f64, hi: f64, x: f64| {
            let below = Ivl::from(lo) - Ivl::from(x);
            let above = Ivl::from(x) - Ivl::from(hi);
            Ivl::from(below.lo.max(above.lo).max(0.0))
        };
        let (lo, hi) = (bx.min(), bx.max());
        let [dx, dy, dz] = [
            gap(lo.x, hi.x, pole.x),
            gap(lo.y, hi.y, pole.y),
            gap(lo.z, hi.z, pole.z),
        ];
        let z = Ivl::from(zone);
        (dx * dx + dy * dy + dz * dz).lo > (z * z).hi
    };
    let mut todo = vec![(a, b)];
    let mut pieces = 0usize;
    while let Some((lo, hi)) = todo.pop() {
        let mid = lo + 0.5 * (hi - lo);
        pieces += 1;
        if pieces > POLE_PIECES {
            // Not proved off the pole within the cap: refused here, never taken as clear.
            return Some(mid);
        }
        let uv = curve.enclose_over(lo, hi);
        let bx = Extent2d::from_bounds(uv.x.lo, uv.y.lo, uv.x.hi, uv.y.hi)
            .and_then(|uv| surface.box_over(uv));
        match bx {
            Some(bx) if clear(&bx) => continue,
            Some(_) => {}
            None => {
                // A pcurve's enclosure may have none over a wide piece (a chart's inverse
                // of a box round the axis) and one over its halves; a surface with no box
                // even at one point has none to halve to.
                let m = curve.point(mid);
                let here = Extent2d::from_bounds(m.x, m.y, m.x, m.y);
                if here.and_then(|uv| surface.box_over(uv)).is_none() {
                    return Some(mid);
                }
            }
        }
        if !(lo < mid && mid < hi) {
            if let Some(t) = [lo, hi].into_iter().find(|&t| near(t)) {
                return Some(t);
            }
            continue;
        }
        if near(mid) {
            return Some(mid);
        }
        todo.push((mid, hi));
        todo.push((lo, mid));
    }
    None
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

    fn sphere() -> Surface {
        Surface::Sphere(Sphere::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap())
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
            pole_check(&s, p, 2e-5, 1e-5, curve, &ts, &uvs, cause)?;
        }
        Ok(())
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
        let d = displacement(
            &s,
            Point2::new(1.0, 1.0),
            Point2::new(1.0 + 3e-6, 1.0 + 4e-6),
        );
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
            },
            Joint {
                start: at(gap),
                end: at(-1.0),
                start_budget: b_start,
                end_budget: b_end,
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
        assert!(along_collapsed(&s, a, b, 1e-5));
        assert!(!joint_off_pole(&s, a, b, 1e-5));
        let joints = [
            Joint {
                start: Point2::new(0.9, 1.0),
                end: a,
                start_budget: 1e-5,
                end_budget: 1e-5,
            },
            Joint {
                start: b,
                end: Point2::new(0.9, 1.0),
                start_budget: 1e-5,
                end_budget: 1e-5,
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
            },
            Joint {
                start: near,
                end: Point2::new(0.9, 1.0),
                start_budget: 1e-5,
                end_budget: 1e-5,
            },
        ];
        assert_eq!(closure(&s, FaceId::from_raw(0), 0, &joints), Ok(()));
        // the side v = 1 is not collapsed: its own rule
        let top = patch([o, [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]);
        let (c, d) = (Point2::new(0.5, 1.0), Point2::new(0.5 + 4e-6, 1.0));
        assert!(!along_collapsed(&top, c, d, 1e-5));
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

    #[test]
    fn a_sheared_strip_covers_each_place_once_and_two_turns_twice() {
        // A cylinder's wall with its seam twisted to a helix: a parallelogram a period wide,
        // sheared 7.5 along it over a height of 3, its hull wider than the period.
        let period = 4.0 * core::f64::consts::PI;
        let strip =
            |w: f64, shear: f64| vec![p(0.0, 0.0), p(w, 0.0), p(w + shear, 3.0), p(shear, 3.0)];
        let over = |rings: &[Vec<Point2>], k| widest_overlap(rings, k, period).width;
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
        let w = widest_overlap(&[arch(1.0)], 0, 1.0).width;
        assert!((w - 0.2).abs() < 1e-12, "{w}");
        // The feet wide of the period by half a leg share half of it; by a leg, they touch.
        let w = widest_overlap(&[arch(0.9)], 0, 1.0).width;
        assert!((w - 0.1).abs() < 1e-12, "{w}");
        assert!(widest_overlap(&[arch(0.8)], 0, 1.0).width < 1e-12);
        // Feet past the period by 0.25 stand clear, and the legs cross above them: the overlap
        // is widest between two samples' rows.
        let w = widest_overlap(&[arch(1.25)], 0, 1.0).width;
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
        assert!((overlap_at(&sides(0.0), 0.0, 1.0).0 - 0.5).abs() < 1e-12);
        assert!((overlap_at(&sides(0.1), 0.0, 1.0).0 - 0.3).abs() < 1e-12);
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
}
