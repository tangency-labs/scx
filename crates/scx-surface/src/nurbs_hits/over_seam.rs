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

use super::{end_reach, float_foot, seam_home, slid_along};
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

/// Whether the curve is proved within [`end_reach`] of the face `se` of `n` at every parameter of
/// `run`. `s` is `n`, `parts` the parts of `se` between the net's seams.
///
/// The run is cut into stretches, each with a straight path on `se` between feet of its two ends.
/// The curve less the surface along that path is enclosed by its value at the middle and its
/// derivative over the stretch, on every piece of the net the path's box meets, so a crease or a
/// bent join counts as it stands. The feet, in floating point, only say where to measure. A path
/// over a seam counts the step the net has there as well. `false` is no proof that the curve
/// leaves the face.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`], [`SurfaceError::Stopped`], and those of the feet of the run's ends.
// perf: only for a run the coincidence check refused before: a foot at each end on each part, then
// two evaluations a stretch.
#[allow(clippy::too_many_arguments)]
pub(super) fn run_holds(
    c: &Curve,
    s: &Surface,
    n: &NurbsSurface<3>,
    se: &Extent2d,
    parts: &[Extent2d],
    run: Extent1d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    let reach = Ivl::from(end_reach(tol));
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
        if stretch_holds(c, s, n, [t0, tm, t1], [a, b], reach, budget)? {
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

/// Whether the curve over `[t0, t1]` is proved within `reach` of the surface along the straight
/// path from `a` at `t0` to `b` at `t1` ([`run_holds`]); `tm` is a parameter between, or an end.
///
/// The path is the segment itself, `a + (b - a) (t - t0) / (t1 - t0)`: its slope and its place at
/// `tm` are enclosed, and it never leaves the box of `a` and `b`, so never the face they are on.
fn stretch_holds(
    c: &Curve,
    s: &Surface,
    n: &NurbsSurface<3>,
    [t0, tm, t1]: [f64; 3],
    [a, b]: [[f64; 2]; 2],
    reach: Ivl,
    budget: &mut Budget,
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
    for (axis, x) in [(ParamAxis::U, u), (ParamAxis::V, v)] {
        let Some(period) = n.period(axis) else {
            continue;
        };
        let d = n.knot_vector(axis).domain();
        // the copies' ends the box may hold, one of them at least where it holds any
        let turns = |x: f64| (x - d.min()) / period;
        if turns(x.lo).floor() != turns(x.hi).floor() || turns(x.lo).fract() == 0.0 {
            let Some(jump) = n.cut_gap(axis) else {
                return Ok(false);
            };
            most = most - Ivl::from(jump);
        }
    }
    let far = g[0] * g[0] + g[1] * g[1] + g[2] * g[2];
    Ok(most.lo > 0.0 && far.hi <= (most * most).lo)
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
                    let got =
                        run_holds(&c, &s, &n, &se, &parts, run, TOL, &mut room, &stop).unwrap();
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
            stretch_holds(c, &s, &n, t, feet, reach, &mut Budget::new(1_000)).unwrap()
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
}
