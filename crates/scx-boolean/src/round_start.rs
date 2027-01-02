// Written for solidcorex. Apache-2.0.
//! An edge that starts at a corner on a plane and leaves it slowly, with the two faces beside it
//! (issue 3647: the edge between a curvature-continuous round and the round over its end): whether the
//! stretch of it within coincidence of the plane is a touch at the corner, or a line in the plane.
//!
//! Three things are proved ([`leaves_with_its_faces`]); one not decided makes the answer no.
//!
//! 1. **Off the plane.** Over the run but for its first eighth, by length, the edge stands off the plane
//!    on one side by at least `reach / 2^24` ([`off_past_an_eighth`]).
//! 2. **At once.** No part of that first eighth is level, however short ([`starts_off_level`]). It is
//!    told on one polynomial piece that covers the eighth: the control heights over the corner are zero up
//!    to some place, to the rounding the control points are read to, and all on one side from there on. So
//!    the height is a power of the parameter times a polynomial with no zero from the corner on. A level
//!    stretch is a polynomial piece of its own, with no control height off zero, wherever its knot stands.
//!    Only the stored edge is asked. That a face's own line beside it leaves at once says nothing of the
//!    edge: within any distance of that line another may be level first. So an edge stored as a fit of
//!    many pieces, whose first are all rounding, is not decided and its stretch stays: what makes a round
//!    stores the line itself, one piece from foot to foot (`scx_blend`'s rail on a support's line).
//! 3. **The faces with it.** Neither face crosses the plane beside the run, as far out as the run is long,
//!    by more than a share of the edge's own height past the eighth, or than the rounding of the numbers
//!    the face is stored by. That is read on each face alone, not on the edge: the face's own line under
//!    the edge does not dip further ([`line_stays`]), and from that line out the face does not fall
//!    further ([`stays_beside`]), by the slope across at the line and the bending across over the strip.
//!    A face that crosses the plane beside the edge, along a branch of its own from the corner, does fall.

use core::ops::ControlFlow;
use std::sync::Arc;

use scx_brep::{Edge, EdgeShape, Use, UseGeom};
use scx_curve::{Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::tol::rounding_along;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Plane, Surface};

use crate::error::BooleanError;

/// The share of the distance a run was read at by which its edge has to be proved off the plane: a
/// choice. A round of the highest order leaves by the sixth power of the way, so where the walk to the
/// eighth ends, between an eighth and a sixteenth, it is off by `2^-18` to `2^-24` of what it is at the
/// run's end; and it is well over the rounding of parts of common size.
const OFF: f64 = 1.0 / 16_777_216.0;

/// Most halvings of a run on the way to its first eighth, for a curve whose parameter runs unevenly.
const HALVINGS: u32 = 24;

/// Most patches of a net read for one strip beside an edge.
const PATCHES: usize = 256;

/// Most times a strip is widened to reach as far out as asked, where the surface runs slower past the
/// edge than at it.
const WIDENINGS: u32 = 4;

/// What reading one patch's partials is charged, about four of a curve piece's enclosures.
const PATCH_UNITS: u64 = 4;

/// Whether the run `[from, to]` of the edge `ed` from its vertex at `from`, read within `reach` of
/// `plane`, is a touch at that vertex: the module docs' three proofs.
///
/// perf: the edge's heights over some eight pieces of the run, the uses of two fins, and for each of the
/// two faces one line of a net and the partials over two strips; all charged, nothing before the edge has
/// two fins and a run off the plane.
pub(crate) fn leaves_with_its_faces(
    ed: Edge<'_>,
    [from, to]: [f64; 2],
    plane: &Plane,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let EdgeShape::Curve { curve, .. } = ed.shape() else {
        return Ok(false);
    };
    if ed.fins().len() != 2 {
        return Ok(false);
    }
    let off = OFF * reach;
    let up = plane.frame().z();
    let Some(start) = off_past_an_eighth(curve, [from, to], plane, off, budget, stop)? else {
        return Ok(false);
    };
    // each fin's use: a short walk of its face's loops, then a look in an index
    budget.charge(2)?;
    stop.check()?;
    let uses: Vec<Use<'_>> = ed.uses().collect();
    let run = [from, start.near, to];
    if !starts_off_level(curve, run, up, start.above, budget, stop)? {
        return Ok(false);
    }
    let corner = curve.point(from);
    let width = corner.distance(curve.point(to));
    let strip = Strip {
        run: [from, to],
        width,
        up: up.as_vec() * if start.above { 1.0 } else { -1.0 },
        most: off.max(rounding_beside(corner, width, up)),
    };
    for u in uses {
        let UseGeom::Pcurve { curve: image, .. } = u.geom() else {
            return Ok(false);
        };
        let Some((line, over)) = line_of(u, [from, to], budget, stop)? else {
            return Ok(false);
        };
        if !line_stays(&line, over, plane, &strip, budget, stop)? {
            return Ok(false);
        }
        if !stays_beside(u.face().surface(), image, &strip, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// What the height along `up` of a face within `width` of `corner` may be out by, for the rounding of the
/// numbers it is stored by and of what is read off them ([`rounding_along`], which counts the roundings).
/// A point of a net is a mean of its control points, so it is out by no more than they are.
fn rounding_beside(corner: Point3, width: f64, up: UnitVec3) -> f64 {
    let at = [corner.x, corner.y, corner.z].map(|x| x.abs() + width);
    rounding_along(up.as_vec(), at).mm()
}

/// Whether `line`, a face's own under the edge, comes nowhere over the run nearer to `plane` than
/// `strip.most` past it.
pub(crate) fn line_stays(
    line: &Curve,
    [from, to]: [f64; 2],
    plane: &Plane,
    strip: &Strip,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Some(over), Some(up)) = (Extent1d::spanning(from, to), strip.up.normalized()) else {
        return Ok(false);
    };
    let start = line.point(from);
    let tol = 0.25 * strip.most;
    let Some(heights) = read(line.heights_over(over, start, up, tol, budget, stop))? else {
        return Ok(false);
    };
    let level = level_of(plane, start, strip.up);
    Ok(heights.least.lo >= level.hi - strip.most)
}

/// The height of `plane` over `start` along `up`, its unit normal or its reverse, with room for the rounding of the
/// stored normal.
fn level_of(plane: &Plane, start: Point3, up: Vec3) -> Ivl {
    let room = 4.0 * f64::EPSILON;
    let up = up.map(|x| Ivl::new(x - room, x + room));
    (plane.frame().origin().map(Ivl::from) - start.map(Ivl::from)).dot(up)
}

/// How far the run `[from, to]` of `curve`, either way round, is proved to stay from `plane` all along, where
/// the points that hold it, as computed, are no farther than `most`: `most` and their own rounding. `None`
/// where one of them is farther, or the run has no such points.
///
/// The rounding is added and not taken off `most`: a rational line of a high degree, cut to a short piece, is
/// held by points whose rounding is bounded at several times that of its numbers, and nothing nearer could be
/// proved of it.
///
/// perf: the two ends' heights first, in closed form, then one hull a piece, charged before it is made.
pub(crate) fn level_within(
    curve: &Curve,
    [from, to]: [f64; 2],
    plane: &Plane,
    most: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    let up = plane.frame().z().as_vec();
    let off = |p: Point3| level_of(plane, p, up).mag();
    if !(off(curve.point(from)) <= most && off(curve.point(to)) <= most) {
        return Ok(None);
    }
    let mut rounding = 0.0_f64;
    let (a, b) = (from.min(to), from.max(to));
    let walked = curve.walk_hull(a, b, budget, stop, |points, r| {
        rounding = rounding.max(r);
        points.iter().all(|&p| off(p) <= most)
    });
    // the rounding is a coordinate's: along a unit way it is the three's shares of it
    let share = [up.y, up.z]
        .iter()
        .fold(Ivl::from(up.x.abs()), |s, x| s + Ivl::from(x.abs()));
    let bound = (Ivl::from(most) + share * Ivl::from(rounding)).hi;
    Ok((read(walked)? == Some(true) && bound.is_finite()).then_some(bound))
}

/// Where a run is proved off its plane from.
pub(crate) struct Off {
    /// The parameter, no farther from the run's start than an eighth of its length.
    pub(crate) near: f64,
    /// Whether it is on the side the plane's normal points to.
    pub(crate) above: bool,
}

/// The run `[from, to]` of `curve` proved to stand at least `off` from `plane`, on one side, from a place
/// within an eighth of the run's length of its start: the length is the chord, and every point of the
/// curve before that place is within the eighth. `None` where that is not proved.
pub(crate) fn off_past_an_eighth(
    curve: &Curve,
    [from, to]: [f64; 2],
    plane: &Plane,
    off: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Off>, BooleanError> {
    let (start, up) = (curve.point(from), plane.frame().z());
    let eighth = 0.125 * start.distance(curve.point(to));
    let level = level_of(plane, start, up.as_vec());
    let mut above = None;
    let mut far = to;
    for _ in 0..HALVINGS {
        let near = 0.5 * (from + far);
        let Some(piece) = Extent1d::spanning(near, far) else {
            return Ok(None);
        };
        let Some(heights) = read(curve.heights_over(piece, start, up, 0.25 * off, budget, stop))?
        else {
            return Ok(None);
        };
        let side = if heights.least.lo >= level.hi + off {
            true
        } else if heights.most.hi <= level.lo - off {
            false
        } else {
            return Ok(None);
        };
        if *above.get_or_insert(side) != side {
            return Ok(None);
        }
        far = near;
        let Some(rest) = Extent1d::spanning(from, near) else {
            return Ok(None);
        };
        // a coarse read, whose tolerance asks for no halving: only how far it reaches is wanted
        let coarse = curve.heights_and_far_over(rest, start, up, 4.0 * eighth, budget, stop);
        if read(coarse)?.is_some_and(|(_, reaches)| reaches <= eighth) {
            return Ok(Some(Off { near, above: side }));
        }
    }
    Ok(None)
}

/// The errors of a paid read of a curve, as this crate's: what is not the budget's or the stop's is no
/// answer.
fn read<T>(r: Result<Option<T>, CurveError>) -> Result<Option<T>, BooleanError> {
    match r {
        Ok(found) => Ok(found),
        Err(CurveError::Exhausted(e)) => Err(BooleanError::of_budget(e)),
        Err(CurveError::Stopped) => Err(BooleanError::Cancelled),
        Err(_) => Ok(None),
    }
}

/// Whether `line`, from its parameter `from`, leaves the plane through its point there square to `up` at
/// once, `above` or below it: no stretch of it from there to `near` is level (module docs, 2). `to` is
/// how far it may be read, `near` on the way.
///
/// Only a NURBS line is read, over the one polynomial piece that starts at `from`, which has to cover
/// `near`.
pub(crate) fn starts_off_level(
    line: &Curve,
    [from, near, to]: [f64; 3],
    up: UnitVec3,
    above: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Curve::Nurbs(n) = line else {
        return Ok(false);
    };
    let knots = n.knots();
    let end = if to > from {
        let next = knots.get(knots.partition_point(|&k| k <= from));
        next.map_or(to, |&k| k.min(to))
    } else {
        let before = knots.partition_point(|&k| k < from).checked_sub(1);
        let last = before.and_then(|i| knots.get(i));
        last.map_or(to, |&k| k.max(to))
    };
    let covers = if to > from {
        from < near && near <= end
    } else {
        end <= near && near < from
    };
    if !covers {
        return Ok(false);
    }
    let start = line.point(from);
    let mut off = false;
    let walked = line.walk_hull(
        from.min(end),
        from.max(end),
        budget,
        stop,
        |points, rounding| {
            off = one_sided(points, rounding, start, up, (above, end < from));
            false
        },
    );
    Ok(read(walked)?.is_some() && off)
}

/// Whether the control heights over `start` along `up` are zero, to the rounding of the points, up to
/// some place and all `above` (or all below) from there on, at least the last: with positive weights the
/// curve is on that side everywhere but at the start.
fn one_sided(
    points: &[Point3],
    rounding: f64,
    start: Point3,
    up: UnitVec3,
    (above, backwards): (bool, bool),
) -> bool {
    let k = up.as_vec().map(Ivl::from) * Ivl::from(if above { 1.0 } else { -1.0 });
    let r = Ivl::new(-rounding, rounding);
    let height = |p: &Point3| {
        let d = p.map(Ivl::from) - start.map(Ivl::from);
        // the point's rounding, and the start's, which is read from the same coordinates
        k.dot(Vec3::new(d.x + r + r, d.y + r + r, d.z + r + r))
    };
    let mut risen = false;
    let mut look = |p: &Point3| {
        let h = height(p);
        if h.lo > 0.0 {
            risen = true;
        } else if risen || h.hi < 0.0 || h.hi.is_nan() {
            return ControlFlow::Break(());
        }
        ControlFlow::Continue(())
    };
    let walked = if backwards {
        points.iter().rev().try_for_each(&mut look)
    } else {
        points.iter().try_for_each(&mut look)
    };
    walked.is_continue() && risen
}

/// The net a face's surface is, or itself.
fn net_of(s: &Surface) -> Surface {
    if let Surface::Procedural(p) = s
        && let Some(net) = p.exact_shared_net()
    {
        return Surface::Nurbs(net.clone());
    }
    s.clone()
}

/// The line of constant parameter of the face `u` is on that runs under the edge, with its parameters at
/// `run`'s; `None` where the edge runs across the parameters, or the face is no net.
///
/// perf: reads the net's points along the line's degree of rows, charged by their number.
fn line_of(
    u: Use<'_>,
    run: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Curve, [f64; 2])>, BooleanError> {
    let Surface::Nurbs(net) = net_of(u.face().surface()) else {
        return Ok(None);
    };
    // the image is one line of constant parameter: a line of the uv plane along an axis
    let UseGeom::Pcurve {
        curve: Curve2::Line(image),
        ..
    } = u.geom()
    else {
        return Ok(None);
    };
    let way = image.direction();
    let at = run.map(|t| u.uv_at(t));
    let (axis, across, along) = if way.x == 0.0 {
        (ParamAxis::U, at[0].x, at.map(|p| p.y))
    } else if way.y == 0.0 {
        (ParamAxis::V, at[0].y, at.map(|p| p.x))
    } else {
        return Ok(None);
    };
    let other = match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    let rows = net.knot_vector(axis).degree() + 1;
    let poles = net.knot_vector(other).knots().len();
    budget.charge((rows * poles).div_ceil(64) as u64)?;
    stop.check()?;
    Ok(net
        .iso(axis, across)
        .ok()
        .map(|c| (Curve::Nurbs(Arc::new(c)), along)))
}

/// What [`stays_beside`] is asked of a face.
pub(crate) struct Strip {
    /// The run, in the edge's parameter.
    pub(crate) run: [f64; 2],
    /// How far out from the edge, each way.
    pub(crate) width: f64,
    /// Square to the plane, to the side the edge is on.
    pub(crate) up: Vec3,
    /// How far past the plane the face's line under the edge may come, and how much nearer to it the face
    /// from that line out.
    pub(crate) most: f64,
}

/// Whether `surface` comes nowhere in `strip` nearer to the plane than its own line under the edge, `image`,
/// by more than `strip.most`: with `h` the height, `a` the parameter across, `m` the most `|h_a|` is along
/// the line and `c` the least `h_aa` is over the strip, a way `d` out it falls by no more than
/// `m d - c d^2 / 2`. Both sides of the line are read, where the surface goes on: which of them the face
/// is on isn't asked.
///
/// That the strip is as wide as asked is proved over all of it: the partial across, along its own way at
/// the line, is nowhere slower than what the parameters read take to get there. Where the surface slows
/// down past the line, the strip is widened, at most [`WIDENINGS`] times.
pub(crate) fn stays_beside(
    surface: &Surface,
    image: &Curve2,
    strip: &Strip,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let surface = net_of(surface);
    let [a, b] = strip.run;
    let held = image.enclose_over(a.min(b), a.max(b));
    // an edge on the surface's own boundary is held a rounding past it
    let domain = surface.domain();
    let within = |t: Ivl, domain: ParamDomain| match domain {
        ParamDomain::Bounded(d) => (t.lo.max(d.min()), t.hi.min(d.max())),
        _ => (t.lo, t.hi),
    };
    let ((u0, u1), (v0, v1)) = (within(held.x, domain.u), within(held.y, domain.v));
    let Some(line) = Extent2d::from_bounds(u0, v0, u1, v1) else {
        return Ok(false);
    };
    let partials = |uv: Extent2d, budget: &mut Budget| -> Result<_, BooleanError> {
        let Some(patches) = surface.jet_parts(uv, PATCHES) else {
            return Ok(None);
        };
        budget.charge(PATCH_UNITS * patches as u64)?;
        stop.check()?;
        Ok(surface.swept_jet_over(uv))
    };
    let up = strip.up.map(Ivl::from);
    let Some(on_edge) = partials(line, budget)? else {
        return Ok(false);
    };
    // the edge runs along the parameter it covers more of
    let along_u = line.max().x - line.min().x >= line.max().y - line.min().y;
    let across = if along_u { on_edge.sv } else { on_edge.su };
    // the way out, a unit vector to rounding; any fixed one will do, as what is covered along it is no
    // more than what is covered
    let Some(way) = across.map(Ivl::mid).normalized() else {
        return Ok(false);
    };
    let way = way.as_vec().map(Ivl::from);
    let slowest = |across: Vec3<Ivl>| across.dot(way).lo * (1.0 - 8.0 * f64::EPSILON);
    let slope = Ivl::from(up.dot(across).mag());
    let (lo, hi) = (line.min(), line.max());
    let mut speed = slowest(across);
    for _ in 0..=WIDENINGS {
        let out = strip.width / speed;
        if !(speed > 0.0 && out.is_finite()) {
            return Ok(false);
        }
        let widened = |lo: f64, hi: f64, domain| within(Ivl::new(lo - out, hi + out), domain);
        let (axis, ends) = if along_u {
            (ParamAxis::V, widened(lo.y, hi.y, domain.v))
        } else {
            (ParamAxis::U, widened(lo.x, hi.x, domain.u))
        };
        let wide = if along_u {
            Extent2d::from_bounds(lo.x, ends.0, hi.x, ends.1)
        } else {
            Extent2d::from_bounds(ends.0, lo.y, ends.1, hi.y)
        };
        if !is_smooth_across(&surface, axis, ends, budget, stop)? {
            return Ok(false);
        }
        let Some(wide) = wide else {
            return Ok(false);
        };
        let Some(beside) = partials(wide, budget)? else {
            return Ok(false);
        };
        let bends = if along_u { beside.svv } else { beside.suu };
        let least = up.dot(bends).lo;
        let d = Ivl::from(ends.1) - Ivl::from(ends.0);
        let falls = if least > 0.0 {
            // the most of `m d - c d^2 / 2` over any `d`
            (slope * slope / (Ivl::from(2.0) * Ivl::from(least))).hi
        } else {
            (slope * d - Ivl::from(0.5 * least) * d * d).hi
        };
        // a wider strip falls no less
        if falls.is_nan() || falls > strip.most {
            return Ok(false);
        }
        let over = slowest(if along_u { beside.sv } else { beside.su });
        if over * out >= strip.width {
            return Ok(true);
        }
        // the reach asked next is a little past what this strip's speed calls for: the wider one may be slower
        speed = 0.75 * over;
    }
    Ok(false)
}

/// Whether the surface's first partials are continuous from `lo` to `hi` along `axis`, so that the
/// second ones say how the first change: not across a net's knot repeated as often as its degree.
///
/// perf: a walk of the knots between, charged by their number before it is made.
fn is_smooth_across(
    surface: &Surface,
    axis: ParamAxis,
    (lo, hi): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Surface::Nurbs(net) = surface else {
        return Ok(true);
    };
    let knots = net.knot_vector(axis);
    let all = knots.knots();
    let inside = all
        .get(all.partition_point(|&k| k <= lo)..all.partition_point(|&k| k < hi))
        .unwrap_or_default();
    budget.charge(inside.len().div_ceil(64) as u64)?;
    stop.check()?;
    let mut at = inside.iter();
    let mut last = None;
    let mut times = 0_usize;
    Ok(at.all(|&k| {
        times = if last == Some(k) { times + 1 } else { 1 };
        last = Some(k);
        times < knots.degree()
    }))
}
