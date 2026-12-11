// Written for solidcorex. Apache-2.0.
//! Rail spans beside the places a blend's data may not be proved across ([`super::breaks`]):
//! each span's bounds against stations solved inside it.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_curve::{Circle, Curve, Curve2, Line2};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::super::{Blend, Section, Side, Size, Support};
use super::{KnotLine, RailError, RailJoint, RailKnot, RailSpan, secant, station};
use crate::{Cylinder, Plane, Surface};

const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn plane(o: Point3, z: Vec3, x: Vec3) -> Surface {
    Surface::Plane(Plane::new(Frame::new(o, z, x).unwrap()))
}

fn blend(supports: [Surface; 2], spine: Curve, r: f64) -> Blend {
    let rail = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let supports = supports.map(|s| Support::new(Arc::new(s), Side::Front, rail.clone()));
    Blend::new(supports, spine, Size::Constant(mm(r)), Section::Circle).unwrap()
}

/// A cubic spine over the edge between `z = 0` and `y = 0`, with a knot of multiplicity `m`
/// at `t`: its derivative of order `4 - m` jumps there.
fn knotted(m: usize, t: f64) -> Curve {
    let (points, knots): (&[[f64; 2]], _) = match m {
        1 => (
            &[[-2.0, 1.1], [-1.2, 1.3], [0.0, 1.1], [1.2, 1.2], [2.0, 1.3]],
            1,
        ),
        _ => (
            &[
                [-2.0, 1.1],
                [-1.4, 1.3],
                [-0.6, 1.2],
                [0.3, 1.05],
                [1.2, 1.2],
                [2.0, 1.3],
            ],
            2,
        ),
    };
    let mut k = vec![0.0; 4];
    k.resize(4 + knots, t);
    k.resize(8 + knots, 2.0);
    let points = points.iter().map(|&[x, y]| [x, y, 1.0]).collect();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, k).unwrap(), points, None).unwrap(),
    ))
}

fn corner(spine: Curve) -> Blend {
    let x = Vec3::new(1.0, 0.0, 0.0);
    blend(
        [
            plane(Point3::ORIGIN, UP, x),
            plane(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0), x),
        ],
        spine,
        1.0,
    )
}

fn knot(b: &Blend, t: f64, seed: [Point2; 2], side: Approach) -> RailKnot {
    b.rail_knot(&b.station_from(t, seed).unwrap(), side)
        .unwrap()
}

/// The farthest the stored rails are from the feet inside `s`, as shares of the span's
/// deviation and of its bound, and in space.
fn seen(b: &Blend, a: &RailKnot, s: &RailSpan) -> (f64, f64, f64) {
    let [t0, t1] = s.t();
    let mut out = (0.0_f64, 0.0_f64, 0.0_f64);
    for i in 1..64 {
        let w = f64::from(i) / 64.0;
        let at = s.controls().map(|c| {
            let v = 1.0 - w;
            let share = [v * v * v, 3.0 * v * v * w, 3.0 * v * w * w, w * w * w];
            let sum = |f: fn(Point2) -> f64| (0..4).map(|j| share[j] * f(c[j])).sum::<f64>();
            Point2::new(sum(|p| p.x), sum(|p| p.y))
        });
        let t = t0 + (t1 - t0) * w;
        let feet = b.station_from(t, a.ahead(t - a.t())).unwrap().uv();
        for j in 0..2 {
            let d = s.deviation();
            let rounding = 1e-14 * (1.0 + feet[j].x.abs() + feet[j].y.abs());
            let off = [(at[j].x - feet[j].x).abs(), (at[j].y - feet[j].y).abs()];
            for k in 0..2 {
                out.0 = out.0.max((off[k] - rounding) / d[2 * j + k]);
            }
            let face = b.supports()[j].surface();
            let gap = (face.point(at[j]) - face.point(feet[j])).length();
            out.1 = out.1.max((gap - rounding) / s.bound()[j]);
            out.2 = out.2.max(gap);
        }
    }
    out
}

/// Truth row (`PF791`): at a knot of the spine each side's rails have their own rate, the
/// spans on both sides are within their bounds, and no span is proved across it.
#[test]
fn a_rail_ends_at_a_spines_knot() {
    for m in [1, 2] {
        let b = corner(knotted(m, 1.0));
        let at = |t, side| knot(&b, t, station::solve(&b, t).unwrap().uv(), side);
        let (lo, hi) = (at(0.9, Approach::Above), at(1.1, Approach::Below));
        let (below, above) = (at(1.0, Approach::Below), at(1.0, Approach::Above));
        assert_eq!(below.x(), above.x());
        let jump = below.velocity()[0] - above.velocity()[0];
        // a knot of multiplicity 1 in a cubic keeps the second derivative
        assert_eq!(jump.abs() > 1e-3, m == 2, "{jump}");
        // and one side's knot serves the other's span exactly there
        let across = b.rail_knot_across(&below).unwrap();
        assert_eq!(across.side(), Approach::Above);
        for (p, q) in across.velocity().iter().zip(above.velocity()) {
            assert!((p - q).abs() <= 1e-12 * (1.0 + q.abs()), "{p} {q}");
        }
        assert!(b.rail_span(&across, &hi).unwrap().bound()[0] < 1e-3);
        for (p, q) in [(&lo, &below), (&above, &hi)] {
            let s = b.rail_span(p, q).unwrap();
            let (dev, gap, _) = seen(&b, p, &s);
            assert!(dev <= 1.0 && gap <= 1.0, "{dev} {gap} at multiplicity {m}");
            assert!(s.bound()[0] < 1e-3, "{:?}", s.bound());
        }
        for (p, q) in [(&lo, &hi), (&lo, &above), (&below, &hi)] {
            assert_eq!(
                b.rail_span(p, q),
                Err(RailError::SpineKnot { t: [p.t(), q.t()] })
            );
        }
    }
}

/// Truth row (`PF791`): where the spine's tangent turns at a knot, the section plane turns
/// with it and the feet stand at two places. The ball's centre runs on `y = z = 1`, 0.1 off
/// the spine, so a turn of slope `h` moves both feet by `0.1 h`; the span that ends at the
/// other side's feet has at least that bound.
#[test]
fn the_feet_jump_where_the_spine_turns() {
    for h in [0.0, 1e-3, 0.2] {
        let points = vec![[-2.0, 1.1, 1.0], [0.0, 1.1, 1.0], [2.0, 1.1 + 2.0 * h, 1.0]];
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let spine = NurbsCurve::new(knots, points, None).unwrap();
        let b = corner(Curve::Nurbs(Arc::new(spine)));
        let at = |t, side| knot(&b, t, station::solve(&b, t).unwrap().uv(), side);
        let below = at(1.0, Approach::Below);
        let above = at(1.0, Approach::Above);
        let jumps = [&below, &above].map(|k| b.rail_jump(k));
        assert!((jumps[0] + jumps[1] - 0.1 * h).abs() < 1e-12, "{jumps:?}");
        assert_eq!(b.rail_jump(&at(0.5, Approach::Above)), 0.0);
        let (lo, hi) = (at(0.9, Approach::Above), at(1.1, Approach::Below));
        for (p, q, jump) in [(&lo, &below, jumps[0]), (&above, &hi, jumps[1])] {
            let bound = b.rail_span(p, q).unwrap().bound();
            assert!(bound.iter().all(|&b| b >= jump * (1.0 - 1e-9)), "{bound:?}");
        }
    }
}

/// A ball of 0.5 in the corner of a cylinder of radius 5 and the plane it stands on. The
/// spine's circle starts an eighth turn round from the cylinder's, so the foot crosses the
/// cylinder's lines where the spine has none.
fn boss() -> Blend {
    let x = Vec3::new(1.0, 0.0, 0.0);
    let wall = Cylinder::new(
        Frame::new(Point3::ORIGIN, UP, x).unwrap(),
        mm(5.0),
        Sense::Forward,
    )
    .unwrap();
    let turned = Frame::new(Point3::new(0.0, 0.0, 0.5), UP, Vec3::new(1.0, 1.0, 0.0)).unwrap();
    let spine = Curve::Circle(Circle::new(turned, mm(5.5), Sense::Forward).unwrap());
    blend(
        [plane(Point3::ORIGIN, UP, x), Surface::Cylinder(wall)],
        spine,
        0.5,
    )
}

/// Truth row (`PF791`): a span that runs past the line where a cylinder's parameter changes
/// formula is within its bounds. The parameter is only `C1` there, and the foot's own path is
/// smooth in the first arc's formula.
#[test]
fn a_bound_holds_past_a_quarter_turns_line() {
    let b = boss();
    let line = b
        .formula_line_between([0.0, 0.0, 5.0, 0.5], [0.0, 0.0, 9.0, 0.5], 1e-9)
        .unwrap();
    assert_eq!(line.0, 2);
    // the station on the line
    let quarter = core::f64::consts::FRAC_PI_4;
    let feet = |t: f64| {
        let a = t + quarter;
        let (s, c) = (scx_num::fmath::sin(a), scx_num::fmath::cos(a));
        [Point2::new(5.5 * c, 5.5 * s), Point2::new(5.0 * a, 0.5)]
    };
    let (mut ta, mut tb) = (0.2, 1.4);
    for _ in 0..60 {
        let t = 0.5 * (ta + tb);
        let u = b.station_from(t, feet(t)).unwrap().uv()[1].x;
        if u < line.1 { ta = t } else { tb = t }
    }
    let on = 0.5 * (ta + tb);
    let mut worst = 0.0_f64;
    for back in [0.0, 1e-6, 1e-3, 0.02] {
        for (from, to) in [(on - 0.03, on + back), (on - back, on + 0.03)] {
            let [p, q] = [(from, Approach::Above), (to, Approach::Below)]
                .map(|(t, side)| knot(&b, t, feet(t), side));
            let s = b.rail_span(&p, &q).unwrap();
            let (dev, gap, off) = seen(&b, &p, &s);
            assert!(dev <= 1.0 && gap <= 1.0, "{dev} {gap} {back}");
            worst = worst.max(off);
        }
    }
    // the last of them is well off a cubic, so the bound is tested and not only met
    assert!(worst > 1e-6, "{worst}");
}

/// A round of `R` between a B-spline wall with an interior knot line at `u = 0` and a plane,
/// along a spine of a knot of multiplicity 2 at `t`, with the line and the feet's seed.
fn wall_round(t: f64) -> (Blend, KnotLine, [Point2; 2]) {
    let points = [(-2.0, 0.04), (-1.0, 0.0), (1.0, 0.0), (2.0, -0.04)]
        .into_iter()
        .flat_map(|(x, z)| [-1.0, 4.0].map(|y| [x, y, z]))
        .collect();
    let ku = KnotVector::new(2, vec![-2.0, -2.0, -2.0, 0.0, 2.0, 2.0, 2.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let wall = NurbsSurface::new(ku, kv, Net::new(4, 2, points).unwrap(), None).unwrap();
    let b = blend(
        [
            Surface::Nurbs(Arc::new(wall)),
            plane(
                Point3::ORIGIN,
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            ),
        ],
        knotted(2, t),
        1.0,
    );
    let line = KnotLine {
        support: 0,
        axis: ParamAxis::U,
        knot: 0.0,
    };
    (b, line, [Point2::new(0.0, 0.4), Point2::new(0.0, -1.0)])
}

/// The spine knot [`wall_round`]'s crossing lands at: the knot moves the curve, and so the
/// crossing; the steps close in on where they meet. The joint there.
fn joint_at_its_knot() -> (f64, RailJoint) {
    let joint = |t: f64| {
        let (b, line, seed) = wall_round(t);
        b.rail_joint(line, t, seed, 1.0).unwrap()
    };
    let (mut t, mut j) = (1.0, joint(1.0));
    for _ in 0..200 {
        if j.t == t {
            break;
        }
        t = j.t;
        j = joint(t);
    }
    (t, j)
}

/// Truth row (`PF791`): where a spine's knot lies within the parameters a support's line is
/// known to be crossed at (or a sliver beside them, row PF2746), the joint is at the knot,
/// and neither side's span holds it.
#[test]
fn a_joint_beside_a_spines_knot_is_at_it() {
    let (t, j) = joint_at_its_knot();
    assert!(j.net.ts.lo <= t && t <= j.net.ts.hi, "{t} {:?}", j.net.ts);
    assert_eq!((j.t, j.near_knot.t(), j.far_knot.t()), (t, t, t));
    let sides = [j.near_knot.side(), j.far_knot.side()];
    assert_eq!(sides, [Approach::Below, Approach::Above]);
    let near = knot(&j.near, t - 0.02, j.near_knot.ahead(-0.02), Approach::Above);
    let far = knot(&j.far, t + 0.02, j.far_knot.ahead(0.02), Approach::Below);
    for (b, s, p) in [
        (
            &j.near,
            j.near.rail_span_at(&near, &j.near_knot, &j.near_end),
            &near,
        ),
        (
            &j.far,
            j.far.rail_span_at(&j.far_knot, &far, &j.far_end),
            &j.far_knot,
        ),
    ] {
        let (dev, gap, _) = seen(b, p, &s.unwrap());
        assert!(dev <= 1.0 && gap <= 1.0, "{dev} {gap}");
    }
}

/// Row `PF1718`: the crossing's secant reaches the line where the distance is continuous,
/// and gives nothing (the caller's typed `KnotLine`, kind Unsupported) where it is not, in
/// the pin's 60 rounds, or where a solve fails.
#[test]
fn a_crossing_secant_that_does_not_reach_the_line_gives_nothing() {
    let reach = 1.0e-12;
    let smooth = |t: f64| Ok::<_, RailError>(((), t * t * t + t - 0.3));
    let (t, ()) = secant(&smooth, [0.0, 1.0], [-0.3, 1.7], reach).unwrap();
    assert!((t * t * t + t - 0.3).abs() <= reach);
    // a jump across the bracket's root: the bracket closes on it, the distance never comes
    // within the reach
    let jump = |t: f64| Ok::<_, RailError>(((), if t < 0.4 { -1.0 } else { 1.0 }));
    assert!(secant(&jump, [0.0, 1.0], [-1.0, 1.0], reach).is_none());
    let fails = |_: f64| Err::<((), f64), _>(RailError::KnotLine { t: [0.0, 1.0] });
    assert!(secant(&fails, [0.0, 1.0], [-1.0, 1.0], reach).is_none());
    let refused = RailError::KnotLine { t: [0.0, 1.0] };
    assert_eq!(refused.kind(), scx_num::error::ErrorKind::Unsupported);
}

/// Row SD3: [`Blend::station_knot_from`] gives the station and the knot that
/// [`Blend::station_from`] then [`Blend::rail_knot`] give, bit for bit and refusal for
/// refusal, from either side: at a spine's knot of each multiplicity and where its tangent
/// turns (the two sides read the spine differently there), across a cylinder's quarter-turn
/// line, and on a B-spline wall whose interior knot line the feet sit on (a box the proof
/// reads there meets the line).
#[test]
fn a_knot_read_from_its_stations_proof_is_the_knot_proved_again() {
    let turned = || {
        let points = vec![[-2.0, 1.1, 1.0], [0.0, 1.1, 1.0], [2.0, 1.5, 1.0]];
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        corner(Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, points, None).unwrap(),
        )))
    };
    let points = [(-2.0, 0.04), (-1.0, 0.0), (1.0, 0.0), (2.0, -0.04)]
        .into_iter()
        .flat_map(|(x, z)| [-1.0, 4.0].map(|y| [x, y, z]))
        .collect();
    let ku = KnotVector::new(2, vec![-2.0, -2.0, -2.0, 0.0, 2.0, 2.0, 2.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let wall = NurbsSurface::new(ku, kv, Net::new(4, 2, points).unwrap(), None).unwrap();
    let on_wall = blend(
        [
            Surface::Nurbs(Arc::new(wall)),
            plane(
                Point3::ORIGIN,
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            ),
        ],
        Curve::Line(
            scx_curve::Line::new(Point3::new(0.0, 1.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
        ),
        1.0,
    );
    let cases: [(Blend, &[f64]); 5] = [
        (corner(knotted(1, 1.0)), &[0.5, 1.0, 1.0 + 1e-9, 1.7]),
        (corner(knotted(2, 1.0)), &[0.25, 1.0, 1.3]),
        (turned(), &[0.5, 1.0, 1.5]),
        (boss(), &[0.0, 0.7, 2.3, 5.0]),
        (on_wall, &[-0.3, -1e-6, 0.0, 1e-6, 0.4]),
    ];
    let (mut knots, mut refused) = (0, 0);
    for (b, ts) in &cases {
        for &t in *ts {
            let seed = station::solve(b, t)
                .map_or_else(|_| [Point2::new(t, 0.4), Point2::new(t, -1.0)], |s| s.uv());
            for side in [Approach::Below, Approach::Above] {
                let alone = b
                    .station_from(t, seed)
                    .map(|st| (st, b.rail_knot(&st, side)));
                let both = b.station_knot_from(t, seed, side);
                assert_eq!(both, alone, "at {t} from {side:?}");
                match alone {
                    Ok((_, Ok(_))) => knots += 1,
                    Ok((_, Err(_))) => refused += 1,
                    Err(_) => {}
                }
            }
        }
    }
    assert!(knots >= 30, "{knots}");
    assert!(refused >= 1, "{refused}");
}

/// Row PF2746: a spine's knot a sliver beside the parameters a support's line is known to be
/// crossed at (the feet there within the curve check's inner pole zone of the crossing's)
/// holds the joint, the proved box grown to it, so no span of the net between them is a
/// sliver; a knot farther off does not, and the joint stays inside the crossing's box.
#[test]
fn a_joint_a_sliver_from_a_spines_knot_is_at_it() {
    let (t, _) = joint_at_its_knot();
    let joint = |k: f64| {
        let (b, line, seed) = wall_round(k);
        b.rail_joint(line, k, seed, 1.0).unwrap()
    };
    // a knot well off the crossing: the joint is inside the crossing's own box
    let mut width = f64::INFINITY;
    for d in [1e-3, -1e-3] {
        let k = t + d;
        let j = joint(k);
        assert!(
            j.t != k && j.net.ts.lo < j.t && j.t < j.net.ts.hi,
            "{d} {} {:?}",
            j.t,
            j.net.ts
        );
        assert!(!(j.net.ts.lo <= k && k <= j.net.ts.hi), "{d}");
        width = width.min(j.net.ts.hi - j.net.ts.lo);
    }
    // a knot a sliver off: the joint is at it, its box grown past the crossing's to it
    for d in [1e-10, -1e-10] {
        let k = t + d;
        let j = joint(k);
        assert_eq!((j.t, j.near_knot.t(), j.far_knot.t()), (k, k, k), "{d}");
        assert!(j.net.ts.lo <= k && k <= j.net.ts.hi, "{d} {:?}", j.net.ts);
        assert!(
            j.net.ts.hi - j.net.ts.lo > 10.0 * width,
            "{d} {:?} {width}",
            j.net.ts
        );
    }
}
