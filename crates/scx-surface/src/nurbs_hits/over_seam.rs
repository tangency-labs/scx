// Written for solidcorex. Apache-2.0.
//! A run told over the seam of a tube with straight rulings where the coincidence check follows
//! the curve over the seam (row `PF10413`): the net it is asked on, and the proof of the run.

use scx_curve::Curve;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{Gate, distance_squared, end_reach, float_foot, seam_home, slid_along};
use crate::error::SurfaceError;
use crate::nurbs_invert;
use crate::patch::Patch;
use crate::surface::Surface;

/// The most times a run is halved: a stretch of it a millionth of the run long that is still not
/// proved is left.
const HALVINGS: u32 = 20;

/// Whether `n` is a tube with straight rulings: closed smoothly in one direction, of degree one in
/// a single span in the other, neither end ring a point. A crease on another ruling is not looked
/// for: [`run_holds`] proves the run on the net as it is.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] where `budget` does not hold a unit for each point of the net, asked
/// before they are read; [`SurfaceError::Stopped`].
pub(super) fn straight_tube(
    n: &NurbsSurface<3>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    let pts = n.points();
    let (rows, cols) = (pts.nrows(), pts.ncols());
    for (round, up) in [(ParamAxis::U, ParamAxis::V), (ParamAxis::V, ParamAxis::U)] {
        let (count, rings) = match round {
            ParamAxis::U => (rows, cols),
            ParamAxis::V => (cols, rows),
        };
        if n.degree(up) != 1 || rings != 2 {
            continue;
        }
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget
            .charge(2 * count as u64)
            .map_err(SurfaceError::Exhausted)?;
        let at = |i: usize, ring: usize| match round {
            ParamAxis::U => pts.get(i, ring),
            ParamAxis::V => pts.get(ring, i),
        };
        let wide = |ring: usize| {
            (1..count).any(|i| {
                (at(0, ring).zip(at(i, ring)))
                    .is_some_and(|(a, b)| (Vec3::from(*a) - Vec3::from(*b)).length() > tol)
            })
        };
        if wide(0) && wide(1) && n.closes_smoothly(round) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the curve is proved within `reach` of the face `se` of `n` at every parameter of `run`.
/// `s` is `n`, `parts` the parts of `se` between the net's seams. [`end_reach`] of a tolerance is for
/// a run a search told, whose ends may stand so far; a run told by its ends alone has to lie within
/// the tolerance itself all the way.
///
/// The run is cut into stretches, each with a straight path on `se` between feet of its two ends.
/// The curve less the surface along that path is enclosed by its value at the middle and its
/// derivative over the stretch, on every piece of the net the path's box meets, so a crease or a
/// bent join counts as it stands. The feet, in floating point, only say where to measure. A path
/// over a seam counts the step the net has there as well, read once for the run. `false` is no proof that the curve
/// leaves the face.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`], [`SurfaceError::Stopped`], and those of the feet of the run's ends.
// perf: only for a run the coincidence check refused before: a foot at each end on each part, then
// two evaluations a stretch, paid for by the curve's knots it spans; the rows at a cut once.
#[allow(clippy::too_many_arguments)]
pub(super) fn run_holds(
    c: &Curve,
    s: &Surface,
    n: &NurbsSurface<3>,
    se: &Extent2d,
    parts: &[Extent2d],
    run: Extent1d,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    let reach = Ivl::from(reach);
    let mut steps = [None; 2];
    let mut ends = [Point2::new(0.0, 0.0); 2];
    for (end, t) in ends.iter_mut().zip([run.min(), run.max()]) {
        let mut least = f64::INFINITY;
        for part in parts {
            let foot =
                nurbs_invert::invert(n, c.point(t), None, Some(part), budget, stop)?.into_foot();
            if foot.distance < least {
                (least, *end) = (foot.distance, seam_home(n, se, foot.at));
            }
        }
        if !least.is_finite() {
            return Ok(false);
        }
    }
    let clip = [
        Ivl::new(se.min().x, se.max().x),
        Ivl::new(se.min().y, se.max().y),
    ];
    let onto = |p: Point2| {
        [
            p.x.clamp(clip[0].lo, clip[0].hi),
            p.y.clamp(clip[1].lo, clip[1].hi),
        ]
    };
    let [a, b] = ends.map(onto);
    let mut left = vec![((run.min(), a), (run.max(), b), 0_u32)];
    while let Some(((t0, a), (t1, b), cut)) = left.pop() {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        let tm = 0.5 * (t0 + t1);
        let middle = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
        if stretch_holds(
            c,
            s,
            n,
            [t0, tm, t1],
            [a, b],
            reach,
            &mut steps,
            budget,
            stop,
        )? {
            continue;
        }
        if cut == HALVINGS || !(t0 < tm && tm < t1) {
            return Ok(false);
        }
        // where the face's sides lean, the foot stopped on one may stop short of the nearest there
        let far = |uv: &[f64; 2]| {
            let q = n.point(*uv, [Approach::Above; 2]);
            q.map_or(f64::INFINITY, |q| c.point(tm).distance(Point3::from(q)))
        };
        let foot = float_foot(c, n, clip, tm, middle).and_then(|foot| {
            let slid = (0..2).filter_map(|a| slid_along(c, n, clip, tm, foot, a));
            slid.chain([foot]).min_by(|a, b| far(a).total_cmp(&far(b)))
        });
        let Some(foot) = foot else {
            return Ok(false);
        };
        left.push(((tm, foot), (t1, b), cut + 1));
        left.push(((t0, a), (tm, foot), cut + 1));
    }
    Ok(true)
}

/// Whether one of `runs`, each proved ([`run_holds`]) and in the curve's order, holds the `piece` of
/// `t` that a part told as points: `piece` lies in the run at the very numbers, or what sticks out
/// of it at an end is proved to be that end's own contact ([`tail_held`]). Two places near one
/// another say nothing of the curve between them. `false` is no proof that none holds it.
///
/// # Errors
///
/// As [`run_holds`].
// perf: a unit for the piece, whose run is found by halving; a proof only for a piece that sticks out
// of the run beside it, at most two such runs.
#[allow(clippy::too_many_arguments)]
pub(super) fn piece_held(
    c: &Curve,
    s: &Surface,
    n: &NurbsSurface<3>,
    se: &Extent2d,
    parts: &[Extent2d],
    runs: &[Extent1d],
    piece: Ivl,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    let gate = Gate { c, tol, stop };
    gate.step(budget)?;
    // the last run that starts by the piece's start, and the one after it
    let next = runs.partition_point(|r| r.min() <= piece.lo);
    for run in runs.iter().skip(next.saturating_sub(1)).take(2) {
        if run.max() < piece.lo || piece.hi < run.min() {
            continue;
        }
        let mut held = true;
        for (end, tail) in [
            (run.min(), [piece.lo, run.min()]),
            (run.max(), [run.max(), piece.hi]),
        ] {
            let [lo, hi] = tail;
            held = held
                && (hi <= lo || tail_held(c, s, n, se, parts, (end, tail), tol, budget, stop)?);
        }
        if held {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the curve over the `tail` beyond a proved run's `end` is proved to be the contact the run
/// ends with: all of it within `tol` of the curve's place at `end`, and within reach of the face,
/// read on its own pieces over the parts ([`run_holds`]). The first keeps a way that comes back to
/// the place from being taken for it, the second one that leaves the face there.
#[allow(clippy::too_many_arguments)]
fn tail_held(
    c: &Curve,
    s: &Surface,
    n: &NurbsSurface<3>,
    se: &Extent2d,
    parts: &[Extent2d],
    (end, [lo, hi]): (f64, [f64; 2]),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    Gate { c, tol, stop }.step(budget)?;
    let (at, way) = (c.point_over(Ivl::from(end)), c.enclose_over(lo, hi));
    let far = distance_squared([way.x, way.y, way.z], [at.x, at.y, at.z]);
    let tol2 = Ivl::from(tol) * Ivl::from(tol);
    if far.hi.is_nan() || far.hi > tol2.lo {
        return Ok(false);
    }
    let Some(tail) = Extent1d::new(lo, hi) else {
        return Ok(false);
    };
    run_holds(c, s, n, se, parts, tail, end_reach(tol), budget, stop)
}

/// Whether the curve over `[t0, t1]` is proved within `reach` of the surface along the straight
/// path from `a` at `t0` to `b` at `t1` ([`run_holds`]); `tm` is a parameter between, or an end.
///
/// The path is the segment itself, `a + (b - a) (t - t0) / (t1 - t0)`: its slope and its place at
/// `tm` are enclosed, and it never leaves the box of `a` and `b`, so never the face they are on.
///
/// `steps` keeps the step at the net's cut along each axis once it is read, infinite where it has no
/// bound: one of `n` alone.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] where `budget` does not hold a unit for each piece of the net past the
/// first, each knot of the curve inside the stretch and each block of a cut's rows
/// ([`NurbsSurface::cut_gap_paid`]), asked before they are read; [`SurfaceError::Stopped`].
#[allow(clippy::too_many_arguments)]
fn stretch_holds(
    c: &Curve,
    s: &Surface,
    n: &NurbsSurface<3>,
    [t0, tm, t1]: [f64; 3],
    [a, b]: [[f64; 2]; 2],
    reach: Ivl,
    steps: &mut [Option<f64>; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    if !(t0 <= tm && tm <= t1) {
        return Ok(false);
    }
    let t = Ivl::new(t0, t1);
    let (from, wide) = (Ivl::from(t0), Ivl::from(t1) - Ivl::from(t0));
    // One coordinate: the box, the slope and the place at `tm`. A stretch of no width stands at
    // both ends' feet, and `a` is one of them.
    let along = |a: f64, b: f64| {
        if t0 == t1 {
            return Some([Ivl::from(a), Ivl::from(0.0), Ivl::from(a)]);
        }
        let on = Ivl::new(a.min(b), a.max(b));
        let slope = (Ivl::from(b) - Ivl::from(a)) / wide;
        let at = Ivl::from(a) + slope * (Ivl::from(tm) - from);
        let at = Ivl::new(at.lo.max(on.lo), at.hi.min(on.hi));
        (slope.is_finite() && at.lo <= at.hi).then_some([on, slope, at])
    };
    let [a0, a1] = a;
    let [b0, b1] = b;
    let (Some([u, du, um]), Some([v, dv, vm])) = (along(a0, b0), along(a1, b1)) else {
        return Ok(false);
    };
    let mut over =
        |u: Ivl, v: Ivl| Patch::jet1_over_pieces(s, u, v, budget).map_err(SurfaceError::Exhausted);
    let (Some(over), Some(at)) = (over(u, v)?, over(um, vm)?) else {
        return Ok(false);
    };
    if let Curve::Nurbs(c) = c {
        let k = c.knots();
        let past = k.partition_point(|&k| k <= t0);
        let inside = k.partition_point(|&k| k < t1).saturating_sub(past);
        budget
            .charge(inside as u64)
            .map_err(SurfaceError::Exhausted)?;
        stop.check().map_err(|_| SurfaceError::Stopped)?;
    }
    let point = c.point_over(Ivl::from(tm));
    let [way] = c.enclose_derivs_over::<1>(t).d;
    let step = t - Ivl::from(tm);
    let gap =
        |c0: Ivl, s0: Ivl, dc: Ivl, su: Ivl, sv: Ivl| c0 - s0 + (dc - su * du - sv * dv) * step;
    let g = [
        gap(point.x, at.p.x, way.x, over.su.x, over.sv.x),
        gap(point.y, at.p.y, way.y, over.su.y, over.sv.y),
        gap(point.z, at.p.z, way.z, over.su.z, over.sv.z),
    ];
    let mut most = reach;
    for ((axis, x), step) in [(ParamAxis::U, u), (ParamAxis::V, v)]
        .into_iter()
        .zip(steps)
    {
        let Some(period) = n.period(axis) else {
            continue;
        };
        let d = n.knot_vector(axis).domain();
        // the copies' ends the box may hold, one of them at least where it holds any
        let turns = |x: f64| (x - d.min()) / period;
        if turns(x.lo).floor() != turns(x.hi).floor() || turns(x.lo).fract() == 0.0 {
            let jump = cut_step(n, axis, step, |units| {
                stop.check().map_err(|_| SurfaceError::Stopped)?;
                budget.charge(units).map_err(SurfaceError::Exhausted)
            })?;
            if !jump.is_finite() {
                return Ok(false);
            }
            most = most - Ivl::from(jump);
        }
    }
    let far = g[0] * g[0] + g[1] * g[1] + g[2] * g[2];
    Ok(most.lo > 0.0 && far.hi <= (most * most).lo)
}

/// The step at the net's cut along `axis`, read where `kept` has none yet and kept there; infinite
/// where it has no bound. One that `pay` ends is not kept.
///
/// # Errors
///
/// The first error of `pay` ([`NurbsSurface::cut_gap_paid`]); nothing more is read then.
fn cut_step<E>(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    kept: &mut Option<f64>,
    pay: impl FnMut(u64) -> Result<(), E>,
) -> Result<f64, E> {
    if let Some(step) = *kept {
        return Ok(step);
    }
    let step = n.cut_gap_paid(axis, pay)?;
    Ok(*kept.insert(step.unwrap_or(f64::INFINITY)))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::Net;

    /// A tube with a crowded ring is not read on a budget that does not hold its points, nor once
    /// stopped; with room it is a tube.
    #[test]
    fn a_crowded_ring_is_charged_before_it_is_read() {
        let count = 20_001_usize;
        let ring = |i: usize| {
            let a = core::f64::consts::TAU * (i % (count - 1)) as f64 / (count - 1) as f64;
            // straight over the seam
            let x = if i <= 1 || i + 2 >= count {
                1.0
            } else {
                scx_num::fmath::cos(a)
            };
            [x, scx_num::fmath::sin(a)]
        };
        let points = (0..count)
            .flat_map(|i| {
                let [x, y] = ring(i);
                [[x, y, 0.0], [x, y, 1.0]]
            })
            .collect();
        let mut knots = vec![0.0];
        knots.extend((0..count).map(|i| i as f64 / (count - 1) as f64));
        knots.push(1.0);
        let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(count, 2, points).unwrap();
        let n = NurbsSurface::new(KnotVector::new(1, knots).unwrap(), up, net, None).unwrap();
        let mut short = Budget::new(1_000);
        let got = straight_tube(&n, 1e-6, &mut short, &Stop::new());
        assert!(matches!(got, Err(SurfaceError::Exhausted(_))), "{got:?}");
        let stop = Stop::new();
        stop.set();
        let mut room = Budget::new(1_000_000);
        let got = straight_tube(&n, 1e-6, &mut room, &stop);
        assert!(matches!(got, Err(SurfaceError::Stopped)), "{got:?}");
        assert_eq!(room.used(), 0);
        assert!(straight_tube(&n, 1e-6, &mut room, &Stop::new()).unwrap());
    }

    /// Four cubic quarters of radius 2 about the z axis from z = 0 to 5, repeating, with the box
    /// a quarter to each side of its seam.
    fn tube() -> (NurbsSurface<3>, Extent2d) {
        let k = 4.0 / 3.0 * (scx_num::vector3d::sqrt(2.0) - 1.0);
        let mut round = Vec::new();
        for [x, y] in [[2.0, 0.0], [0.0, 2.0], [-2.0, 0.0], [0.0, -2.0]] {
            let turned = |a: f64, b: f64| [a * x - b * y, a * y + b * x];
            round.extend([turned(1.0, 0.0), turned(1.0, k), turned(k, 1.0)]);
        }
        round.push([2.0, 0.0]);
        let points = round.iter().flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 5.0]]);
        let mut knots = vec![0.0; 4];
        for at in [0.25, 0.5, 0.75] {
            knots.extend([at; 3]);
        }
        knots.extend([1.0; 4]);
        let around = KnotVector::new(3, knots).unwrap();
        let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(13, 2, points.collect()).unwrap();
        let n = NurbsSurface::new(around, up, net, None).unwrap();
        let n = n.with_period(ParamAxis::U).unwrap();
        (n, Extent2d::from_bounds(-0.25, 0.0, 0.25, 1.0).unwrap())
    }

    const TOL: f64 = 1e-6;

    /// A curve up the seam over `ulps` steps of the parameter from 1, from as many tolerances below
    /// the tube's end to `past` of them over it: a cubic with its middle 1e-8 off the wall, or a line.
    fn up_the_seam(ulps: u32, past: f64, cubic: bool) -> (Curve, Extent1d) {
        let (t0, t1) = (1.0, 1.0 + f64::from(ulps) * f64::EPSILON);
        let (z0, z1) = (5.0 - f64::from(ulps) * TOL, 5.0 + past * TOL);
        let h = (z1 - z0) / 3.0;
        let (degree, points) = if cubic {
            let off = 2.0 + 1e-8;
            let inner = [[off, 0.0, z0 + h], [off, 0.0, z1 - h]];
            (3, vec![[2.0, 0.0, z0], inner[0], inner[1], [2.0, 0.0, z1]])
        } else {
            (1, vec![[2.0, 0.0, z0], [2.0, 0.0, z1]])
        };
        let mut knots = vec![t0; degree + 1];
        knots.extend(vec![t1; degree + 1]);
        let c = NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), points, None).unwrap();
        (c.into(), Extent1d::new(t0, t1).unwrap())
    }

    /// A curve that ends 1.3 tolerances past the face is not proved on it, however few steps its
    /// parameter has: halfway between them rounds, and the path must end at the face's end all the
    /// same. One step cannot be halved. The same curves ending on the face, or within the tolerance
    /// of its end, are proved.
    #[test]
    fn a_run_of_few_steps_never_goes_on_past_the_face() {
        let (n, se) = tube();
        let s = Surface::from(n.clone());
        let parts = super::super::seam_parts(&n, &se, TOL).unwrap();
        for ulps in [1, 2, 5, 9, 101, 1001] {
            for cubic in [true, false] {
                for (past, on) in [(1.3, false), (-0.2, true), (0.9, true)] {
                    let (c, run) = up_the_seam(ulps, past, cubic);
                    let mut room = Budget::new(400_000);
                    let stop = Stop::new();
                    let got = run_holds(
                        &c,
                        &s,
                        &n,
                        &se,
                        &parts,
                        run,
                        end_reach(TOL),
                        &mut room,
                        &stop,
                    )
                    .unwrap();
                    assert_eq!(got, on, "{ulps} steps, cubic {cubic}, {past} past");
                }
            }
        }
    }

    /// One stretch between the feet of its two ends, asked at each parameter it holds, and a stretch
    /// of no width.
    #[test]
    fn a_stretch_stands_on_the_segment_between_its_feet() {
        let (n, _) = tube();
        let s = Surface::from(n.clone());
        let reach = Ivl::from(end_reach(TOL));
        let holds = |c: &Curve, t: [f64; 3], feet: [[f64; 2]; 2]| {
            let (mut room, stop) = (Budget::new(1_000), Stop::new());
            stretch_holds(c, &s, &n, t, feet, reach, &mut [None; 2], &mut room, &stop).unwrap()
        };
        for (past, on) in [(1.3, false), (0.9, true)] {
            let (c, run) = up_the_seam(5, past, false);
            let feet = [[0.0, 1.0 - TOL], [0.0, 1.0]];
            for k in 0..=5_u32 {
                let tm = 1.0 + f64::from(k) * f64::EPSILON;
                assert_eq!(
                    holds(&c, [run.min(), tm, run.max()], feet),
                    on,
                    "{past} {k}"
                );
            }
            let end = [run.max(); 3];
            assert_eq!(holds(&c, end, [[0.0, 1.0]; 2]), on, "{past}, no width");
        }
    }

    /// A square prism about the z axis of `rows` rows of points a unit apart, repeating, and the edge
    /// up its seam over the first row's height in `pieces` equal lines.
    fn tall(rows: usize, pieces: usize) -> (NurbsSurface<3>, Curve) {
        let even = |count: usize| {
            let last = (count - 1) as f64;
            let at = (0..count).map(|i| i as f64 / last);
            let knots = [0.0].into_iter().chain(at).chain([1.0]);
            KnotVector::new(1, knots.collect()).unwrap()
        };
        let ring = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
        let points = ring
            .iter()
            .flat_map(|&[x, y]| (0..rows).map(move |z| [x, y, z as f64]));
        let net = Net::new(5, rows, points.collect()).unwrap();
        let n = NurbsSurface::new(even(5), even(rows), net, None).unwrap();
        let up = (0..=pieces).map(|i| [1.0, 0.0, i as f64 / pieces as f64]);
        let c = NurbsCurve::new(even(pieces + 1), up.collect(), None).unwrap();
        (n.with_period(ParamAxis::U).unwrap(), c.into())
    }

    /// The rows at a net's cut are paid for before they are read, a block at a time, though the
    /// stretch spans one cell of them: a short grant ends inside them, and so does a stop. They are
    /// read once for all of a run's stretches.
    #[test]
    fn a_long_row_at_the_cut_is_paid_for_once() {
        const ROWS: usize = 20_001;
        let blocks = ROWS.div_ceil(64) as u64;
        let (n, c) = tall(ROWS, 1);
        let s = Surface::from(n.clone());
        let feet = [[0.0, 0.0], [0.0, 1.0 / (ROWS - 1) as f64]];
        let mut steps = [None; 2];
        let holds = |steps: &mut _, room: &mut Budget, stop: &Stop| {
            let reach = Ivl::from(TOL);
            stretch_holds(&c, &s, &n, [0.0, 0.5, 1.0], feet, reach, steps, room, stop)
        };
        let mut short = Budget::new(blocks / 2);
        let got = holds(&mut steps, &mut short, &Stop::new());
        assert!(matches!(got, Err(SurfaceError::Exhausted(_))), "{got:?}");
        assert_eq!(steps, [None; 2]);

        let mut room = Budget::new(10 * blocks);
        assert!(holds(&mut steps, &mut room, &Stop::new()).unwrap());
        let first = room.used();
        assert!(first >= blocks, "{first}");
        assert_eq!(steps, [Some(0.0), None]);
        assert!(holds(&mut steps, &mut room, &Stop::new()).unwrap());
        assert!(room.used() - first < 16, "{first} {}", room.used());

        let (stop, mut asked) = (Stop::new(), 0);
        let mut kept = None;
        let got = cut_step(&n, ParamAxis::U, &mut kept, |_| {
            asked += 1;
            if asked == 3 {
                stop.set();
            }
            stop.check()
        });
        assert!(got.is_err());
        assert_eq!((asked, kept), (3, None));
        let set = holds(&mut [None; 2], &mut Budget::new(10 * blocks), &stop);
        assert!(matches!(set, Err(SurfaceError::Stopped)), "{set:?}");
    }

    /// A stretch over many pieces of the curve is paid for by its knots.
    #[test]
    fn a_curve_of_many_pieces_is_paid_for() {
        const PIECES: usize = 20_000;
        let (n, c) = tall(3, PIECES);
        let s = Surface::from(n.clone());
        let holds = |limit: u64| {
            let (t, feet) = ([0.0, 0.5, 1.0], [[0.0, 0.0], [0.0, 0.5]]);
            let (mut steps, mut room) = ([None; 2], Budget::new(limit));
            let (reach, stop) = (Ivl::from(TOL), Stop::new());
            stretch_holds(&c, &s, &n, t, feet, reach, &mut steps, &mut room, &stop)
        };
        let got = holds(PIECES as u64 / 2);
        assert!(matches!(got, Err(SurfaceError::Exhausted(_))), "{got:?}");
        assert!(holds(2 * PIECES as u64).unwrap());
    }

    /// Whether the run `[1, 2]` along a flat sheet holds the piece `[from, 1]`, the curve over `[0, 1]`
    /// being of the control points `before` (`x` along the sheet and `z` off it, in tolerances), which
    /// end where the run starts.
    fn held(before: [[f64; 2]; 4], from: f64, runs: &[[f64; 2]]) -> bool {
        const T: f64 = 1e-6;
        let kv = |p, k: &[f64]| KnotVector::new(p, k.to_vec()).unwrap();
        let line = kv(1, &[0.0, 0.0, 1.0, 1.0]);
        let sheet = vec![
            [-1.0, -1.0, 0.0],
            [-1.0, 1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 1.0, 0.0],
        ];
        let net = Net::new(2, 2, sheet).unwrap();
        let n = NurbsSurface::new(line.clone(), line, net, None).unwrap();
        let s = Surface::from(n.clone());
        let after = [[10.0, 0.0], [20.0, 0.0], [30.0, 0.0]];
        let points = before
            .iter()
            .chain(&after)
            .map(|[x, z]| [x * T, 0.0, z * T]);
        let knots = kv(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0]);
        let c = Curve::from(NurbsCurve::new(knots, points.collect(), None).unwrap());
        let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let runs: Vec<Extent1d> = (runs.iter())
            .map(|[a, b]| Extent1d::new(*a, *b).unwrap())
            .collect();
        let (mut budget, stop) = (Budget::new(100_000), Stop::new());
        for &run in &runs {
            assert!(
                run_holds(
                    &c,
                    &s,
                    &n,
                    &se,
                    &[se],
                    run,
                    end_reach(T),
                    &mut budget,
                    &stop
                )
                .unwrap()
            );
        }
        let piece = Ivl::new(from, 1.0);
        piece_held(&c, &s, &n, &se, &[se], &runs, piece, T, &mut budget, &stop).unwrap()
    }

    /// A piece that starts and ends at the run's own first place, with a bow of two tolerances
    /// (`8 t (1 - t)`) or a way along the sheet between, is not held by the run.
    #[test]
    fn a_piece_that_comes_back_to_the_runs_end_is_not_held_by_it() {
        let run = [[1.0, 2.0]];
        let bow = [[0.0, 0.0], [0.0, 8.0 / 3.0], [0.0, 8.0 / 3.0], [0.0, 0.0]];
        assert!(!held(bow, 0.0, &run));
        let back = [[0.0, 0.0], [-9.0, 0.0], [-9.0, 0.0], [0.0, 0.0]];
        assert!(!held(back, 0.0, &run));
        // its last bit alone is the run's first contact, and so is a bow within the tolerance
        assert!(held(back, 0.98, &run));
        let low = [[0.0, 0.0], [0.0, 0.4], [0.0, 0.4], [0.0, 0.0]];
        assert!(held(low, 0.0, &run));
    }

    /// A short tail before the run is held by it; one longer than the tolerance, or that no run
    /// reaches, is not.
    #[test]
    fn a_short_tail_is_held_by_the_run_it_leads_to() {
        let lead = [[-0.6, 0.0], [-0.4, 0.0], [-0.2, 0.0], [0.0, 0.0]];
        assert!(held(lead, 0.0, &[[1.0, 2.0]]));
        assert!(held(lead, 0.0, &[[0.0, 2.0]]));
        assert!(!held(lead, 0.0, &[[1.5, 2.0]]));
        assert!(!held(lead, 0.0, &[]));
        let long = [[-6.0, 0.0], [-4.0, 0.0], [-2.0, 0.0], [0.0, 0.0]];
        assert!(!held(long, 0.0, &[[1.0, 2.0]]));
        assert!(held(long, 0.0, &[[0.0, 2.0]]));
    }
}
