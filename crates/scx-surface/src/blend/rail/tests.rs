// Written for solidcorex. Apache-2.0.
//! Rail spans beside the places a blend's data may not be proved across ([`super::breaks`]):
//! each span's bounds against stations solved inside it.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::sync::atomic::{AtomicU32, Ordering};
use std::sync::Arc;

use scx_curve::{Circle, Curve, Curve2, Hyperbola, Line, Line2};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::super::{Blend, Law, LawRound, Measure, NetJoint, Rho, Section, Side, Size, Support};
use super::{
    Allowance, KnotLine, RailError, RailJoint, RailKnot, RailSpan, SURFACE_EXTENSION, secant,
    station,
};
use crate::{Cone, Cylinder, Plane, Surface};

/// A knot no other test's line has, and the pieces [`Blend::piece`] was asked for at it: each cuts a
/// whole net.
pub(super) const COUNTED: f64 = 0.0625;
pub(super) static CUTS: AtomicU32 = AtomicU32::new(0);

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
        // sampled knots have the same jump, and a span's bound holds it once at any length: the
        // feet run straight on each piece, so the fit adds nothing (row PF6126)
        let sampled = |t, side| {
            let seed = station::solve(&b, t).unwrap().uv();
            b.rail_knot_sampled_from(t, seed, side).unwrap().unwrap()
        };
        let [below, above] = [Approach::Below, Approach::Above].map(|side| sampled(1.0, side));
        assert_eq!(below.x(), above.x());
        let jumps = [&below, &above].map(|k| b.rail_jump(k));
        assert!((jumps[0] - 0.1 * h).abs() < 1e-12, "{jumps:?}");
        assert_eq!(jumps[1], 0.0);
        for len in [0.1, 1e-3, 1e-6] {
            let (lo, hi) = (
                sampled(1.0 - len, Approach::Above),
                sampled(1.0 + len, Approach::Below),
            );
            for (p, q, jump) in [(&lo, &below, jumps[0]), (&above, &hi, jumps[1])] {
                let bound = b.rail_span_sampled(p, q).unwrap().bound();
                let worst = bound[0].max(bound[1]);
                assert!((worst - jump).abs() < 1e-9, "{len}: {bound:?} for {jump}");
            }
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

/// Row `PF6126` (t2 1287U): where the crossing's bracket closes to neighbouring parameters, the foot
/// is on the line if its jump over it there is one of rounding in mm, whatever the support's
/// parameter: a solve that leaves the foot `3e-11` of `u` off either side of the line `u = 0`, on a
/// wall of 1 mm to a unit of `u` and on one of 1 mm to `1e-8`, where that is 0.003 mm; each also with
/// `u` and its knots a thousand times as long, the same wall and the same feet.
#[test]
fn a_crossing_bracket_closes_on_the_line_by_the_foot_s_jump_in_mm() {
    let met = |mm: f64, scale: f64, tol: f64| {
        // `u` over 1 mm to either side of the line
        let w = scale / mm;
        let ku = KnotVector::new(1, vec![-w, -w, 0.0, w, w]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [-1.0, 0.0, 1.0]
            .into_iter()
            .flat_map(|x| [0.0, 1.0].map(|y| [x, y, 0.0]))
            .collect();
        let wall = NurbsSurface::new(ku, kv, Net::new(3, 2, points).unwrap(), None).unwrap();
        let wall = Surface::Nurbs(Arc::new(wall));
        let foot = |t: f64| {
            let jump = if t < 0.7 { -3e-11 } else { 3e-11 };
            let u = scale * ((t - 0.7) / mm + jump);
            Ok::<_, RailError>((Point2::new(u, 0.5), u))
        };
        let off = |uv: &Point2| super::off_line(&wall, (ParamAxis::U, 0.0), *uv, wall.point(*uv));
        let ends = [0.0, 1.0].map(|t| foot(t).unwrap().1);
        super::secant_until(
            &foot,
            [0.0, 1.0],
            ends,
            |_, g| g.abs() <= 1e-12,
            |a, b| super::jumps_within([off(a), off(b)], tol),
        )
    };
    for scale in [1.0, 1e3] {
        let (t, _) = met(1.0, scale, 1e-5).unwrap();
        assert!((t - 0.7).abs() <= 2.0 * f64::EPSILON, "{scale}: {t}");
        assert!(met(1e8, scale, 1e-5).is_none(), "{scale}");
        // the bracket closed there too: a trace to 0.1 mm takes the same 0.006 mm jump
        let (t, _) = met(1e8, scale, 0.1).unwrap();
        assert!((t - 0.7).abs() <= 2.0 * f64::EPSILON, "{scale}: {t}");
    }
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
        Curve::Line(Line::new(Point3::new(0.0, 1.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()),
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

/// Row PF4411: a sampled knot within two difference steps of a knot of the spine where the
/// feet turn (a double knot of a cubic spine: the feet's derivative takes two values there)
/// reads its derivative on its own piece, and at the knot itself on its side, as the
/// certified knot does from that side. The central difference across the knot mixed both
/// pieces' values (on hell.sc F20 the march crept to a stall about such a knot). Across the
/// knot the sampled knot is read again from the other side.
#[test]
fn a_sampled_knot_by_a_turning_spine_knot_reads_its_own_side() {
    let b = corner(knotted(2, 1.0));
    let d = super::SAMPLED_STEP * (b.spine().unit() + 1.0);
    let mut turned = 0.0_f64;
    for (t, side) in [
        (1.0, Approach::Below),
        (1.0, Approach::Above),
        (1.0 - 0.5 * d, Approach::Above),
        (1.0 + 1.5 * d, Approach::Below),
    ] {
        let s = station::solve(&b, t).unwrap();
        let k = b.rail_knot_sampled(&s, side).unwrap();
        // the certified derivative on the piece `t` is on (at the knot, `side`'s)
        let own = if t < 1.0 {
            Approach::Below
        } else if t > 1.0 {
            Approach::Above
        } else {
            side
        };
        let proved = b.rail_knot(&s, own).unwrap();
        let other = b
            .rail_knot(
                &s,
                if own == Approach::Below {
                    Approach::Above
                } else {
                    Approach::Below
                },
            )
            .unwrap();
        for i in 0..4 {
            let (dx, want) = (k.velocity()[i], proved.velocity()[i]);
            assert!(
                (dx - want).abs() <= 1e-6 * (1.0 + want.abs()),
                "{t} {side:?} {i}: {dx} {want}"
            );
            turned = turned.max((other.velocity()[i] - want).abs());
        }
        assert_eq!(k.side(), side);
    }
    // the feet do turn at the knot, far more than the differences' error
    assert!(turned > 1e-3, "{turned}");
    // across the knot the other side's difference
    let s = station::solve(&b, 1.0).unwrap();
    let below = b.rail_knot_sampled(&s, Approach::Below).unwrap();
    let above = b.rail_knot_sampled(&s, Approach::Above).unwrap();
    assert_eq!(b.rail_knot_across(&below).unwrap(), above);
}

/// Row PF3856: the sampled rail reads its stations as the pin's sampled trace does, Newton's
/// feet with no proof. Where the proofs hold they are the proved stations' values, so the
/// spans' deviations are those read from proved stations; row PF6126: the knots' rates are
/// the station's equations' own (`J x' = -F_t` at the feet), the proved knots' to the
/// rounding of `F_t`'s difference along the spine (`1e-16` over a step of `1e-6`).
#[test]
fn a_sampled_rail_reads_the_proved_stations_values() {
    let b = corner(knotted(1, 1.0));
    let x = |s: &super::Station| super::station_x(s);
    let proved = |t: f64, seed: [f64; 4]| x(&station::solve_from(&b, t, seed).unwrap());
    let ts = [0.2, 0.35, 0.6];
    let mut knots = Vec::new();
    for t in ts {
        let s = station::solve(&b, t).unwrap();
        let k = b.rail_knot_sampled(&s, Approach::Above).unwrap();
        let exact = b.rail_knot(&s, Approach::Above).unwrap();
        for i in 0..4 {
            let gap = (k.dx[i] - exact.dx[i]).abs();
            assert!(gap <= 1e-8 * (1.0 + exact.dx[i].abs()), "{t} {i} {gap:e}");
        }
        knots.push(k);
    }
    for w in knots.windows(2) {
        let [a, z] = w else { continue };
        let span = b.rail_span_sampled(a, z).unwrap();
        let mut deviation = [0.0_f64; 4];
        for f in super::SAMPLED_AT {
            let u = a.t() + f * (z.t() - a.t());
            let fit = super::hermite(a, z, u);
            let at = proved(u, fit);
            for (i, dv) in deviation.iter_mut().enumerate() {
                *dv = dv.max(2.0 * (at[i] - fit[i]).abs());
            }
        }
        assert_eq!(span.deviation(), deviation);
    }
}

/// Row PF5308's ridge ([`a_ridge_joint_is_where_the_near_foot_meets_the_line`]): the sampled
/// joint of a round of radius 1 along `x` between the plane `y = 0` and the wall `z = -s |x|`,
/// marched from `-0.01` to `0.01`.
fn ridge_joint(s: f64) -> RailJoint {
    let (b, line, from) = ridge_round(s);
    b.rail_joint_sampled(line, &from, None, 0.01, None, 1e-5)
        .unwrap()
        .unwrap()
}

/// [`ridge_joint`]'s round, the wall's knot line, and the march's knot at `-0.01`.
fn ridge_round(s: f64) -> (Blend, KnotLine, RailKnot) {
    let points = [(-2.0, -2.0 * s), (0.0, 0.0), (2.0, -2.0 * s)]
        .into_iter()
        .flat_map(|(x, z)| [-1.0, 4.0].map(|y| [x, y, z]))
        .collect();
    let ku = KnotVector::new(1, vec![-2.0, -2.0, 0.0, 2.0, 2.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let wall = NurbsSurface::new(ku, kv, Net::new(3, 2, points).unwrap(), None).unwrap();
    let spine =
        Curve::Line(Line::new(Point3::new(0.0, 1.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let b = blend(
        [
            Surface::Nurbs(Arc::new(wall)),
            plane(
                Point3::ORIGIN,
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            ),
        ],
        spine,
        1.0,
    );
    let line = KnotLine {
        support: 0,
        axis: ParamAxis::U,
        knot: 0.0,
    };
    let t0 = -0.01;
    let from = knot(
        &b,
        t0,
        [Point2::new(t0, 0.4), Point2::new(t0, -1.0)],
        Approach::Above,
    );
    (b, line, from)
}

/// [`ridge_round`] with the wall's parameters exchanged: the ridge is its knot line `v = 0`,
/// a blend's net's section joint, and `u` runs down `y` from 4 to -1. `net_of_blend`: whether
/// the wall is marked as a blend's net.
fn ridge_round_down(s: f64, net_of_blend: bool) -> (Blend, KnotLine, RailKnot) {
    let (b, line, _) = ridge_round(s);
    let points = [4.0, -1.0]
        .into_iter()
        .flat_map(|y| [(-2.0, -2.0 * s), (0.0, 0.0), (2.0, -2.0 * s)].map(|(x, z)| [x, y, z]))
        .collect();
    let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![-2.0, -2.0, 0.0, 2.0, 2.0]).unwrap();
    let net = NurbsSurface::new(ku, kv, Net::new(2, 3, points).unwrap(), None).unwrap();
    let [wall, floor] = b.supports().clone();
    let wall = Support::new(
        Arc::new(Surface::Nurbs(Arc::new(net))),
        Side::Front,
        wall.rail().clone(),
    );
    let wall = if net_of_blend {
        wall.of_blend_net()
    } else {
        wall
    };
    let b = Blend::new(
        [wall, floor],
        b.spine().clone(),
        b.size().clone(),
        b.section(),
    )
    .unwrap();
    let t0 = -0.01;
    let from = knot(
        &b,
        t0,
        [Point2::new(0.6, t0), Point2::new(t0, -1.0)],
        Approach::Above,
    );
    let line = KnotLine {
        axis: ParamAxis::V,
        ..line
    };
    (b, line, from)
}

/// Row PF6129: a wall marked as a blend's own net is still asked whether it turns at a line of
/// constant `u`, where such a net can be folded (its own rail crossed a fold of its wall),
/// however wide the tolerance it is held to: the joint across the ridge is found as on any
/// B-spline wall.
#[test]
fn a_blend_net_folded_along_its_run_is_still_joined_at_the_fold() {
    let s = 1e-3;
    let (b, line, from) = ridge_round(s);
    let [wall, floor] = b.supports().clone();
    let wall = wall.of_blend_net();
    let b = Blend::new(
        [wall, floor],
        b.spine().clone(),
        b.size().clone(),
        b.section(),
    )
    .unwrap();
    let j = b
        .rail_joint_sampled(line, &from, None, 0.01, None, 1.0)
        .unwrap()
        .unwrap();
    assert_eq!(j.t, ridge_joint(s).t);
}

/// Row PF6129 (t2 1222cJ 2): a fold down the section of a blend's net is passed over only
/// where the ball's centre is proved to move by at most half the tolerance across it. The
/// normals turn by `2 atan(s)` there and the ball is of radius 1: `2e-3` at `s = 1e-3`, a
/// joint under a tolerance of `1e-5` as on any B-spline wall, and `2e-6` at `s = 1e-6`, within
/// it, but a joint again under `1e-6`. The step's crease test answers as the joint does: a fold
/// not joined ends the step there, a joined one does not.
#[test]
fn a_blend_net_folded_down_its_section_is_joined_past_the_tolerance() {
    for (s, net, tol, joins) in [
        (1e-3, false, 1e-5, true),
        (1e-3, true, 1e-5, true),
        (1e-6, false, 1e-5, true),
        (1e-6, true, 1e-5, false),
        (1e-6, true, 1e-6, true),
    ] {
        let what = format!("{s} {net} {tol}");
        let (b, line, from) = ridge_round_down(s, net);
        let j = b
            .rail_joint_sampled(line, &from, None, 0.01, None, tol)
            .unwrap();
        assert_eq!(j.is_some(), joins, "{what}");
        if let Some(j) = j {
            assert!((j.t + s).abs() < 1e-9 + s * s, "{what}: {}", j.t);
        }
        let to = [0.6, 0.01, 0.01, -1.0];
        let met = b.crease_between([from.t(), 0.01], from.x(), to, None, tol);
        assert_eq!(met.is_none(), joins, "{what}: {met:?}");
    }
}

/// [`Blend::turns_at_joint`] read to its end.
fn told(b: &Blend, j: &NetJoint, tol: f64) -> bool {
    let Ok(turns) = b.turns_at_joint(j, tol, |_| Ok::<_, core::convert::Infallible>(()));
    turns
}

/// A joint's header on `line` whose box holds the other parameter in `over`, the spine at 0.
fn header(line: KnotLine, over: [f64; 2]) -> NetJoint {
    use scx_num::interval::Ivl;
    let other = Ivl::new(over[0], over[1]);
    let on = Ivl::from(line.knot);
    let [u, v] = match line.axis {
        ParamAxis::U => [on, other],
        ParamAxis::V => [other, on],
    };
    let zero = Ivl::from(0.0);
    NetJoint::new(0.0, line, true, zero, [u, v, zero, zero]).unwrap()
}

/// `b` with its first support's surface `net`, marked as a blend's own net where `marked`.
fn on_net(b: &Blend, net: NurbsSurface<3>, marked: bool) -> Blend {
    let [wall, floor] = b.supports().clone();
    let wall = Support::new(
        Arc::new(Surface::Nurbs(Arc::new(net))),
        Side::Front,
        wall.rail().clone(),
    );
    let wall = if marked { wall.of_blend_net() } else { wall };
    Blend::new(
        [wall, floor],
        b.spine().clone(),
        b.size().clone(),
        b.section(),
    )
    .unwrap()
}

/// A joint beside a knot of the other parameter is told by the span its box's middle is on, the one
/// above at the knot: here the wall turns across `u = 1/2` past `v = 1/2` and is flat before.
#[test]
fn a_joint_beside_a_knot_across_is_told_by_its_own_span() {
    let points = (0..3)
        .flat_map(|i| (0..3).map(move |j| (i, j)))
        .map(|(i, j)| {
            let z = if (i, j) == (2, 2) { 0.2 } else { 0.0 };
            [0.5 * f64::from(i), 0.5 * f64::from(j), z]
        })
        .collect();
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let net = NurbsSurface::new(knots(), knots(), Net::new(3, 3, points).unwrap(), None).unwrap();
    let (b, line, _) = ridge_round(1e-3);
    let b = on_net(&b, net, false);
    let line = KnotLine { knot: 0.5, ..line };
    for (at, turns) in [(0.49, false), (0.5, true), (0.51, true)] {
        for wide in [0.0, 1e-3] {
            let j = header(line, [at - wide, at + wide]);
            assert_eq!(told(&b, &j, 1e-5), turns, "{at} {wide}");
        }
    }
}

/// A line down a blend's net of many spans is asked on the spans the joint's box meets alone, found
/// by halving: past an end on the end span, and along a period on each copy as on the net's own. The
/// net is folded on its last eighth only. A box over all of it is told of in batches, and a stop set
/// on the way ends it within the batch; a span that turns is told with the points of the net's sides.
#[test]
fn a_line_down_a_long_net_is_asked_where_the_joint_is() {
    use super::super::walk::{BATCH, seen};
    use scx_num::budget::Stop;
    let (ridge, line, _) = ridge_round_down(1e-3, true);
    let line = KnotLine { knot: 0.0, ..line };
    let net = |n: usize, closed: bool| long_net(n, closed, |k| 8 * k > 7 * n);
    for closed in [false, true] {
        for n in [256, 4096] {
            let b = on_net(&ridge, net(n, closed), true);
            let read = |over: [f64; 2]| seen::within(None, || told(&b, &header(line, over), 1e-5));
            let step = 1.0 / n as f64;
            let place = |x: f64| [(x - 0.3) * step, (x + 0.3) * step];
            let (flat, folded) = (n as f64 / 3.0, n as f64 * 0.94);
            let laps: &[f64] = if closed { &[0.0, 1.0, -2.0] } else { &[0.0] };
            for &lap in laps {
                for (at, turns) in [(flat, false), (folded, true)] {
                    let [lo, hi] = place(at.floor() + 0.5);
                    let (said, spans) = read([lo + lap, hi + lap]);
                    assert_eq!((said, spans), (turns, 1), "{closed} {n} {lap} {at}");
                }
            }
            if closed {
                // over the cut: the last span folds back to the ring, the first is flat
                let (said, spans) = read([1.0 - 0.5 * step, 1.0 + 0.5 * step]);
                assert_eq!((said, spans), (true, 1), "{n}");
                let (said, spans) = read([1.0 + 0.2 * step, 1.0 + 1.5 * step]);
                assert_eq!((said, spans), (false, 2), "{n}");
                // more than once round
                assert!(read([0.3, 1.6]).0, "{n}");
            } else {
                assert_eq!(read([1.5, 1.6]), (true, 1), "past the end, {n}");
                assert_eq!(read([-0.6, -0.5]), (false, 1), "before the start, {n}");
            }
        }
    }

    let n = 4096;
    let b = on_net(&ridge, net(n, false), true);
    let mut items = 0;
    let folded = b.turns_at_joint(&header(line, [0.95, 0.95]), 1e-5, |k| {
        items += k;
        Ok::<_, ()>(())
    });
    assert_eq!((folded, items), (Ok(true), 1 + 2 * (n + 1 + 3)));
    let all = header(line, [0.0, 0.8]);
    let flat = 4 * n / 5;
    let mut batches = Vec::new();
    let (said, spans) = seen::within(None, || {
        b.turns_at_joint(&all, 1e-5, |k| {
            batches.push(k);
            Ok::<_, ()>(())
        })
    });
    assert_eq!(said, Ok(false));
    assert!((flat..=flat + 1).contains(&spans), "{spans}");
    assert_eq!(batches.iter().sum::<usize>(), spans);
    assert!(batches.iter().all(|&k| k <= BATCH));
    let stop = Arc::new(Stop::new());
    let (said, spans) = seen::within(Some((BATCH + 5, Arc::clone(&stop))), || {
        b.turns_at_joint(&all, 1e-5, |_| stop.check())
    });
    assert!(said.is_err());
    assert_eq!(spans, 2 * BATCH - 1);
}

/// A joint at the cut of a closed blend's net, or with an end of its box there, is on the spans at both
/// sides of it: one fold beside the cut, on either side, is met on the net's own copy as on the
/// others, and none away from it.
#[test]
fn a_joint_at_the_cut_of_a_closed_net_is_told_alike_on_every_copy() {
    let (ridge, line, _) = ridge_round_down(1e-3, true);
    let line = KnotLine { knot: 0.0, ..line };
    for n in [256, 4096] {
        let h = 0.2 / n as f64;
        let last = long_net(n, true, |k| 8 * k > 7 * n);
        let first = long_net(n, true, |k| 8 * k < n);
        let middle = long_net(n, true, |k| 8 * k > 3 * n && 8 * k < 5 * n);
        for (fold, net, turns) in [
            ("last", last, true),
            ("first", first, true),
            ("middle", middle, false),
        ] {
            let b = on_net(&ridge, net, true);
            for lap in [-1.0, 0.0, 1.0, 2.0] {
                for over in [[lap, lap], [lap, lap + h], [lap - h, lap]] {
                    let said = told(&b, &header(line, over), 1e-5);
                    assert_eq!(said, turns, "{n} {fold} {over:?}");
                }
            }
        }
    }
}

/// A blend's net of `n` spans along `u`, a ring where `closed` and a strip where not, its section
/// folded at `v = 0` on the rows `fold` names, the two at the ends apart.
fn long_net(n: usize, closed: bool, fold: impl Fn(usize) -> bool) -> NurbsSurface<3> {
    let points = (0..=n)
        .flat_map(|k| {
            let a = core::f64::consts::TAU * (k % n) as f64 / n as f64;
            let (s, c) = scx_num::fmath::sin_cos(a);
            let fold = if k > 0 && k < n && fold(k) { 0.1 } else { 0.0 };
            [(-1.0, -fold), (0.0, 0.0), (1.0, -fold)].map(|(v, d)| {
                if closed {
                    [(9.0 + d) * c, (9.0 + d) * s, v]
                } else {
                    [v, k as f64 / n as f64, d]
                }
            })
        })
        .collect();
    let mut ku = vec![0.0];
    ku.extend((0..=n).map(|k| k as f64 / n as f64));
    ku.push(1.0);
    let ku = KnotVector::new(1, ku).unwrap();
    let kv = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(ku, kv, Net::new(n + 1, 3, points).unwrap(), None).unwrap();
    if closed {
        s.with_period(ParamAxis::U).unwrap()
    } else {
        s
    }
}

/// Issue 3391: a joint is told to turn where a sampled step to the same tolerance, on one span of the
/// line, stops at it, and not where the step runs on across it: at a fold, and at a certified trace's
/// joint on a smooth line.
#[test]
fn a_joint_turns_where_a_sampled_step_would_stop_at_it() {
    for (s, net) in [(1e-3, false), (1e-3, true), (1e-6, false), (1e-6, true)] {
        let (b, line, from) = ridge_round_down(s, net);
        let joined = |tol: f64| {
            b.rail_joint_sampled(line, &from, None, 0.01, None, tol)
                .unwrap()
        };
        let j = joined(1e-7).unwrap();
        for tol in [1e-3, 1e-5, 1e-6] {
            let stops = joined(tol).is_some();
            assert_eq!(told(&b, &j.net, tol), stops, "{s} {net} {tol}");
        }
    }
    let (b, line, seed) = wall_round(1.0);
    let j = b.rail_joint(line, 1.0, seed, 1.0).unwrap();
    assert!(!told(&b, &j.net, 1e-5));
}

/// Row PF6129 (t2 1222zP): a fold down a blend net's section is passed over only for a size
/// that bounds the centre's offsets over the whole step. Here every size stands the centre 1
/// off the wall at the step's start, and the fold of `2e-6` moves it by less than half of
/// `1e-5` there. A radius of 1 holds it so; a chord width and setbacks do not, their offsets
/// following the angle between the supports (at an angle whose sine is `s`, `d / s` and more),
/// nor does a radius law of 1 at most over its own piece that runs on to 2 at the step's end.
/// All of those are joined, the step's crease test answering as the joint does.
#[test]
fn a_fold_is_passed_over_only_where_the_size_bounds_the_offsets_over_the_step() {
    let (b, line, from) = ridge_round_down(1e-6, true);
    let law = Law::new(
        Measure::Radius,
        LawRound::CrossSection,
        &[0.5, 1.0],
        -0.02,
        100.0,
    )
    .unwrap();
    let width = Law::new(
        Measure::ChordWidth,
        LawRound::CrossSection,
        &[1.0, 1.0],
        -0.02,
        100.0,
    )
    .unwrap();
    let one = mm(1.0);
    for (size, section, reach) in [
        (Size::Constant(one), Section::Circle, 1.0),
        (Size::Offsets([one, mm(0.5)]), Section::Chord, 1.0),
        (
            Size::ChordWidth(mm(2.0_f64.sqrt())),
            Section::Circle,
            f64::INFINITY,
        ),
        (Size::Setbacks([one; 2]), Section::Chord, f64::INFINITY),
        (Size::Law(width), Section::Circle, f64::INFINITY),
        (Size::Law(law), Section::Circle, 2.0),
    ] {
        let sized = Blend::new(
            b.supports().clone(),
            b.spine().clone(),
            size.clone(),
            section,
        )
        .unwrap();
        let got = sized.reach([-0.01, 0.01]);
        assert!(
            got == reach || (got - reach).abs() < 1e-9,
            "{size:?}: {got}"
        );
        let joins = reach > 1.0;
        let to = [0.6, 0.01, 0.01, -1.0];
        let met = sized.crease_between([-0.01, 0.01], from.x(), to, None, 1e-5);
        assert_eq!(met.is_none(), joins, "{size:?}: {met:?}");
        // the steep law's ball is no round to march: its joint is not asked
        if !matches!(size, Size::Law(_)) {
            let from = knot(&sized, -0.01, from.near().uv, Approach::Above);
            let j = sized
                .rail_joint_sampled(line, &from, None, 0.01, None, 1e-5)
                .unwrap();
            assert_eq!(j.is_some(), joins, "{size:?}");
        }
    }
}

/// Row PF6129 (t2 1231F): the reach is the greatest offset by magnitude. A chord's and a conic's
/// offsets may be signed: at -10 off the folding net and 1 off the plane, the point whose feet are
/// the rails moves by `2e-5` across the fold of `2e-6`, four times half of `1e-5`. Both readers
/// join it, the net as either support; at -1/2 and 1 both pass it over.
#[test]
fn a_fold_is_passed_over_by_the_greatest_offset_whatever_its_sign() {
    let (b, line, _) = ridge_round_down(1e-6, true);
    let [net, plane] = b.supports().clone();
    let conic = Section::Conic(Rho::new(0.5).unwrap());
    for (section, swapped, off) in [Section::Chord, conic]
        .into_iter()
        .flat_map(|s| [(s, false), (s, true)])
        .flat_map(|(s, w)| [(s, w, -10.0), (s, w, -0.5)])
    {
        let what = format!("{section:?} {swapped} {off}");
        let turned = |x: [Support; 2]| {
            if swapped {
                [x[1].clone(), x[0].clone()]
            } else {
                x
            }
        };
        let mut offsets = [mm(off), mm(1.0)];
        if swapped {
            offsets.reverse();
        }
        let supports = turned([net.clone(), plane.clone()]);
        let sized =
            Blend::new(supports, b.spine().clone(), Size::Offsets(offsets), section).unwrap();
        let step = [-0.01, 0.01];
        let reach = f64::max(1.0, -off);
        assert!((sized.reach(step) - reach).abs() < 1e-12, "{what}");
        let [from, to] = step.map(|t| {
            let mut feet = [Point2::new(0.6, t), Point2::new(t, -off)];
            if swapped {
                feet.reverse();
            }
            knot(&sized, t, feet, Approach::Above)
        });
        let joins = reach > 1.0;
        let met = sized.crease_between(step, from.x(), to.x(), None, 1e-5);
        assert_eq!(met.is_none(), joins, "{what}: {met:?}");
        let line = KnotLine {
            support: usize::from(swapped),
            ..line
        };
        let j = sized
            .rail_joint_sampled(line, &from, None, 0.01, None, 1e-5)
            .unwrap();
        assert_eq!(j.is_some(), joins, "{what}");
    }
}

/// Row PF6129 (t2 1222zP): a line down a blend net's section is asked on every span between a
/// step's two ends, as it may cross the line past the span it starts in. The net is flat over
/// `u` in `[0, 1/2]` and folds along `v = 0` from there to `u = 1`, where its rows stand `s`
/// down either side. A step from `u = 1/4` predicted to end at `2/5` crosses the line where it
/// is flat, so it is a crease and no turn. Where that step then ends at `3/4` its crossing is
/// unread, and told that end the crease test leaves the line to the joint; so it does for a
/// prediction of `3/4`. A fold within the tolerance, and a net that does not fold, are passed.
#[test]
fn a_blend_nets_line_is_asked_on_every_span_between_the_steps_ends() {
    let (ridge, _, _) = ridge_round_down(1e-6, true);
    let wall = |s: f64| {
        let points = [(0.0, 0.0), (0.5, 0.0), (1.0, s)]
            .into_iter()
            .flat_map(|(y, s)| [(-1.0, -s), (0.0, 0.0), (1.0, -s)].map(|(x, z)| [x, y, z]))
            .collect();
        let ku = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
        let rail = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let net = NurbsSurface::new(ku, kv, Net::new(3, 3, points).unwrap(), None).unwrap();
        Support::new(Arc::new(Surface::Nurbs(Arc::new(net))), Side::Front, rail)
    };
    let turns = |w: &Support, a: f64, b: f64, tol: f64| {
        w.turns_across(ParamAxis::V, 0.0, a, [a.min(b), a.max(b)], 1.0, tol)
    };
    let stored = wall(1e-3);
    assert!(!turns(&stored, 0.25, 0.75, 1e-5), "asked at the foot alone");
    let folded = stored.of_blend_net();
    for (a, b) in [(0.25, 0.75), (0.75, 0.25), (-0.5, 1.5), (1.5, 1.6)] {
        assert!(turns(&folded, a, b, 1e-5), "{a} {b}");
        assert!(!turns(&folded, a, b, 1e-2), "{a} {b}: within the tolerance");
        assert!(
            !turns(&wall(0.0).of_blend_net(), a, b, 1e-5),
            "{a} {b}: flat"
        );
    }
    assert!(!turns(&folded, 0.25, 0.4, 1e-5), "short of the fold");

    let [_, floor] = ridge.supports().clone();
    let b = Blend::new(
        [folded, floor],
        ridge.spine().clone(),
        ridge.size().clone(),
        ridge.section(),
    )
    .unwrap();
    let foot = |u: f64, v: f64| [u, v, 0.0, -1.0];
    let (from, over) = (foot(0.25, -0.1), [-0.01, 0.01]);
    let met = |to: f64, seen: Option<f64>| {
        b.crease_between(over, from, foot(to, 0.1), seen.map(|u| foot(u, 0.1)), 1e-5)
    };
    assert_eq!(met(0.4, None), Some((1, 0.0)));
    assert_eq!(met(0.75, None), None, "predicted past the fold");
    assert_eq!(met(0.4, Some(0.75)), None, "ended past the fold");
    let unread = |u: f64, v: f64| b.unread_turn(over, from, foot(u, v), 1e-5);
    assert!(unread(0.75, 0.1));
    assert!(unread(0.75, 0.0), "ends on the line");
    assert!(!unread(0.4, 0.1), "crossed where it is flat");
    assert!(!unread(0.75, -0.05), "short of the line");
    assert!(
        !b.unread_turn(over, foot(0.25, 0.0), foot(0.75, 0.1), 1e-5),
        "starts on it"
    );
}

/// Row PF6129 (t2 1222zP): the joint reader asks a line down a blend net's section over the end
/// an earlier try of the step reached too. [`ridge_round_down`]'s wall, flat over `u` in
/// `[0, 13/20]`, where the ball's foot stands at `3/5`, and folded from there to `u = 1`: asked
/// over the prediction, which stays at `3/5`, the line does not turn and there is no joint. Told
/// that the step ended at `u = 7/10`, past the fold, the joint is found, where the foot meets
/// the line; told an end at `31/50`, still on the flat, it is not.
#[test]
fn a_joint_is_looked_for_where_the_step_ended_past_the_fold() {
    let (ridge, line, _) = ridge_round_down(1e-3, true);
    let s = 1e-3;
    let points = [(4.0, 0.0), (0.75, 0.0), (-1.0, s)]
        .into_iter()
        .flat_map(|(y, s)| [(-2.0, -2.0 * s), (0.0, 0.0), (2.0, -2.0 * s)].map(|(x, z)| [x, y, z]))
        .collect();
    let ku = KnotVector::new(1, vec![0.0, 0.0, 0.65, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![-2.0, -2.0, 0.0, 2.0, 2.0]).unwrap();
    let net = NurbsSurface::new(ku, kv, Net::new(3, 3, points).unwrap(), None).unwrap();
    let [wall, floor] = ridge.supports().clone();
    let wall = Support::new(
        Arc::new(Surface::Nurbs(Arc::new(net))),
        Side::Front,
        wall.rail().clone(),
    )
    .of_blend_net();
    let b = Blend::new(
        [wall, floor],
        ridge.spine().clone(),
        ridge.size().clone(),
        ridge.section(),
    )
    .unwrap();
    let t0 = -0.01;
    let seed = [Point2::new(0.6, t0), Point2::new(t0, -1.0)];
    let from = knot(&b, t0, seed, Approach::Above);
    assert!((from.x()[0] - 0.6).abs() < 1e-9, "{:?}", from.x());
    let joint = |seen: Option<f64>| {
        b.rail_joint_sampled(
            line,
            &from,
            None,
            0.01,
            seen.map(|u| [u, 0.01, 0.01, -1.0]),
            1e-5,
        )
        .unwrap()
    };
    assert!(joint(None).is_none(), "the prediction stays on the flat");
    assert!(joint(Some(0.62)).is_none(), "ended on the flat");
    let j = joint(Some(0.7)).unwrap();
    assert!(j.t.abs() < 1e-9, "{}", j.t);
}

/// Row PF5308: a round of radius 1 along `x` between the plane `y = 0` and a wall `z = -s |x|`
/// (a degree-1 B-spline in `u = x`, its knot line `u = 0` a ridge to the ball). On the piece
/// `x < 0` the foot stands `s / sqrt(1 + s^2)` ahead of the centre's section, on `x > 0` as far
/// behind it, so the near piece's foot meets the line at `t_n = -s / sqrt(1 + s^2)` and the
/// far piece's only at `-t_n`; between them the true ball pivots on the line. The sampled
/// trace's joint is at `t_n`: the near piece's station there, its foot on the line, and the far
/// piece's at the same `t`, its foot `2 s / sqrt(1 + s^2)` short of the line and its centre
/// `2 s^2 / sqrt(1 + s^2)` below the near one's (each centre `1` from its own piece's plane).
#[test]
fn a_ridge_joint_is_where_the_near_foot_meets_the_line() {
    let s = 1e-3;
    let j = ridge_joint(s);
    let root = (1.0 + s * s).sqrt();
    let t_n = -s / root;
    assert!((j.t - t_n).abs() <= 1e-12, "{} vs {t_n}", j.t);
    let (near, far) = (j.near_knot.near(), j.far_knot.near());
    assert_eq!((near.t, far.t), (j.t, j.t));
    assert!(near.feet[0].x.abs() <= 1e-12, "{:?}", near.feet);
    assert!(
        (far.feet[0].x + 2.0 * s / root).abs() <= 1e-12,
        "{:?}",
        far.feet
    );
    let gap = near.centre.distance(far.centre);
    assert!((gap - 2.0 * s * s / root).abs() <= 1e-12, "{gap}");
}

/// Row PF5338's valley ([`a_valley_joint_is_the_station_where_one_ball_touches_both_pieces`]):
/// the sampled joint of a round of radius 1 along `x` between the plane `y = 0` and the wall
/// `z = s |x|`, marched from `t0 = -s / (2 q)` to `0.01`; and `q = sqrt(1 + s^2)`.
fn valley_joint(s: f64) -> (RailJoint, f64) {
    let root = (1.0 + s * s).sqrt();
    (valley_joint_from(s, -0.5 * s / root, None), root)
}

/// [`valley_joint`]'s round marched from `t0` to `0.01`, its last span from `back`.
fn valley_joint_from(s: f64, t0: f64, back: Option<f64>) -> RailJoint {
    let points = [(-2.0, 2.0 * s), (0.0, 0.0), (2.0, 2.0 * s)]
        .into_iter()
        .flat_map(|(x, z)| [-1.0, 4.0].map(|y| [x, y, z]))
        .collect();
    let ku = KnotVector::new(1, vec![-2.0, -2.0, 0.0, 2.0, 2.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let wall = NurbsSurface::new(ku, kv, Net::new(3, 2, points).unwrap(), None).unwrap();
    let spine =
        Curve::Line(Line::new(Point3::new(0.0, 1.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let b = blend(
        [
            Surface::Nurbs(Arc::new(wall)),
            plane(
                Point3::ORIGIN,
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            ),
        ],
        spine,
        1.0,
    );
    let line = KnotLine {
        support: 0,
        axis: ParamAxis::U,
        knot: 0.0,
    };
    // seeded at the near piece's foot (`s / q` behind the section), on `x < 0`
    let root = (1.0 + s * s).sqrt();
    let at = |t: f64| {
        let u = t - s / root;
        knot(
            &b,
            t,
            [Point2::new(u, 0.4), Point2::new(t, -1.0)],
            Approach::Above,
        )
    };
    let (from, back) = (at(t0), back.map(at));
    b.rail_joint_sampled(line, &from, back.as_ref(), 0.01, None, 1e-5)
        .unwrap()
        .unwrap()
}

/// Row PF5338: a round of radius 1 along `x` between the plane `y = 0` and a wall `z = s |x|`
/// (a degree-1 B-spline in `u = x`, its knot line `u = 0` a valley to the ball). With
/// `q = sqrt(1 + s^2)`, the ball's centre stands at `z = q - s t` on the piece `x < 0` and at
/// `z = q + s t` on `x > 0`, and each foot `s / q` from its centre's section, behind it on
/// `x < 0` and ahead of it on `x > 0`. From `t0` in `(-s / q, 0)` the far piece's foot is
/// past the line already. The two balls are one at `t = 0`, which touches the plane and both
/// pieces: the joint is there, the near foot `s / q` short of the line, the far one as far
/// past it, and the two centres one point.
#[test]
fn a_valley_joint_is_the_station_where_one_ball_touches_both_pieces() {
    let s = 1e-3;
    let (j, root) = valley_joint(s);
    assert!(j.t.abs() <= 1e-12, "{}", j.t);
    let (near, far) = (j.near_knot.near(), j.far_knot.near());
    assert_eq!((near.t, far.t), (j.t, j.t));
    assert!(
        near.centre.distance(far.centre) <= 1e-12,
        "{near:?} {far:?}"
    );
    assert!((near.centre.z - root).abs() <= 1e-12, "{:?}", near.centre);
    assert!(
        (near.feet[0].x + s / root).abs() <= 1e-12,
        "{:?}",
        near.feet
    );
    assert!((far.feet[0].x - s / root).abs() <= 1e-12, "{:?}", far.feet);
}

/// Row PF5338 (s4b): [`valley_joint`]'s round marched from `t0 = s / (2 q)`, past the
/// change-over at `t = 0`: the near foot is still `s / (2 q)` short of the line there and the
/// far one past it, and the balls part along the step. With the last span's start `back =
/// -t0` the joint is the change-over station, behind `t0`, the two centres one point; with
/// no `back` it is `t0`, the two balls `2 s t0` apart.
#[test]
fn a_valley_joint_passed_by_the_march_is_the_change_over_behind_it() {
    let s = 1e-3_f64;
    let root = (1.0 + s * s).sqrt();
    let t0 = 0.5 * s / root;
    let j = valley_joint_from(s, t0, Some(-t0));
    assert!(j.t.abs() <= 1e-12, "{}", j.t);
    let (near, far) = (j.near_knot.near(), j.far_knot.near());
    assert_eq!((near.t, far.t), (j.t, j.t));
    assert!(
        near.centre.distance(far.centre) <= 1e-12,
        "{near:?} {far:?}"
    );
    assert!(
        (near.feet[0].x + s / root).abs() <= 1e-12,
        "{:?}",
        near.feet
    );
    assert!((far.feet[0].x - s / root).abs() <= 1e-12, "{:?}", far.feet);
    let j = valley_joint_from(s, t0, None);
    assert_eq!(j.t, t0);
    let (near, far) = (j.near_knot.near(), j.far_knot.near());
    let gap = near.centre.distance(far.centre);
    assert!((gap - 2.0 * s * t0).abs() <= 1e-12, "{gap}");
}

/// Row PF5338: the valley's lune ([`super::ValleyLune`]), its joint a valley's
/// ([`super::JointContact::Valley`]). At the change-over the ball's centre is `(0, 1, q)`, `q = sqrt(1 + s^2)`: its foot on the plane, the lune's apex, `(0, 0, q)`,
/// and its feet on the pieces `(-+s / q, 1, q - 1 / q)`, so the arcs to them part by the
/// fold's turn `2 atan(s)` about the axis `-y` and the arc from foot to foot lies in the plane
/// `y = 1`. The fold's line (`x = z = 0`) is `q` from the centre: the ball misses it by
/// `q - 1 = sec(theta / 2) - 1` for the turn `theta`, the feet `2 tan(theta / 2) / q` apart.
/// No ball of the round touches the line: the miss is the geometry, not a station's error.
#[test]
fn a_valley_lune_is_the_ball_between_its_feet_and_misses_the_fold_by_the_secant() {
    for s in [1e-3, 3.2e-3, 2e-2] {
        let (j, root) = valley_joint(s);
        // t2 1218zzBI: each foot on its own piece's side of the line
        assert_eq!(j.contact, super::JointContact::Valley, "{s}");
        let lune = super::ValleyLune::of(&j, 1e-9).unwrap();
        assert!(
            lune.centre.distance(Point3::new(0.0, 1.0, root)) <= 1e-12,
            "{lune:?}"
        );
        assert_eq!(lune.radius, 1.0);
        assert!(
            lune.other.distance(Point3::new(0.0, 0.0, root)) <= 1e-12,
            "{lune:?}"
        );
        for (f, x) in lune.feet.iter().zip([-s / root, s / root]) {
            assert!(
                f.distance(Point3::new(x, 1.0, root - 1.0 / root)) <= 1e-12,
                "{lune:?}"
            );
        }
        let turn = lune.turn().unwrap();
        assert!(
            (turn - 2.0 * scx_num::fmath::atan(s)).abs() <= 1e-12,
            "{turn}"
        );
        let n = lune.side_normal().unwrap();
        assert!(
            (n.dot(Vec3::new(0.0, 1.0, 0.0)).abs() - 1.0).abs() <= 1e-12,
            "{n:?}"
        );
        let miss = lune.off(Point3::new(0.0, 1.0, 0.0));
        assert!((miss - (root - 1.0)).abs() <= 1e-12, "{miss}");
        let half = 0.5 * turn;
        assert!(
            (miss - (1.0 / scx_num::fmath::cos(half) - 1.0)).abs() <= 1e-12,
            "{miss}"
        );
        assert!(miss > 0.0);
    }
}

/// Row PF5338: a ridge's joint is two balls, so it has no lune
/// ([`a_ridge_joint_is_where_the_near_foot_meets_the_line`]). t2 1218zzBI: however shallow
/// the ridge and wide the reach: at slope 1e-5 the centres stand `2 s^2 / q` (2e-10) apart
/// and the far foot `2 s / q` (2e-5) short of the line on its piece's continuation, and the
/// slope 1e-3's at 5e-6; each is a ridge carrying both crossings (`-+ s / q`).
#[test]
fn a_ridge_joint_has_no_lune() {
    for s in [1e-3, 1e-5] {
        let j = ridge_joint(s);
        let q = (1.0 + s * s).sqrt();
        let super::JointContact::Ridge { near, far } = j.contact else {
            panic!("{s}: {:?}", j.contact);
        };
        assert!((near + s / q).abs() <= 1e-12, "{s}: {near}");
        assert!((far - s / q).abs() <= 1e-12, "{s}: {far}");
        for reach in [1e-9, 5e-6] {
            assert_eq!(super::ValleyLune::of(&j, reach), None, "{s} {reach}");
        }
    }
}

/// Row PF5642: the pin traces a fillet over each support's domain grown by half its size at
/// each corner (`SetupOffsetExtension`, factor 0.5). A bilinear sheet over `u` in `[2, 6]`,
/// `v` in `[0, 1]`: its extended domain is `u` in `[0, 8]`, `v` in `[-0.5, 1.5]`. The same
/// sheet with its side `u = 2` collapsed to a point (a triangle): there only `v` grows (the
/// pin's corner singular in `v`), so `u = 2` is the domain's end; the far side still grows to
/// 8. A plane's endless directions hold everything.
#[test]
fn a_supports_trace_domain_is_its_own_grown_by_half_its_size() {
    use super::extended;
    let sheet = |collapsed: bool| {
        let lo = if collapsed {
            [[2.0, 0.5, 0.0], [2.0, 0.5, 0.0]]
        } else {
            [[2.0, 0.0, 0.0], [2.0, 1.0, 0.0]]
        };
        let points = vec![lo[0], lo[1], [6.0, 0.0, 0.0], [6.0, 1.0, 0.0]];
        let ku = KnotVector::new(1, vec![2.0, 2.0, 6.0, 6.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(ku, kv, Net::new(2, 2, points).unwrap(), None).unwrap(),
        ))
    };
    assert_eq!(
        extended(&sheet(false), SURFACE_EXTENSION),
        [[0.0, 8.0], [-0.5, 1.5]]
    );
    let tri = sheet(true);
    assert!(tri.collapsed_side(scx_nurbs_surface::Boundary::UMin));
    assert_eq!(extended(&tri, SURFACE_EXTENSION), [[2.0, 8.0], [-0.5, 1.5]]);
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
    ));
    let all = [f64::NEG_INFINITY, f64::INFINITY];
    assert_eq!(extended(&plane, SURFACE_EXTENSION), [all, all]);
}

/// Row PF7341: asked past a support's end, a flat wall has none along either side; one far out
/// whose sides converge, by no more than its corners' rounding, to a line 4 lengths on keeps the
/// one it has when not so asked, both ways round.
#[test]
fn a_support_that_converges_to_a_line_keeps_its_trace_domains_end() {
    let (x, h) = (2_147_483_648.0, 1.0 / 2_097_152.0);
    let wall = |far: f64, transposed: bool| {
        let [a, b, c, d] = [(0.0, 0.0), (32.0, 0.0), (0.0, 1.0), (far, 1.0)]
            .map(|(k, y): (f64, f64)| [x + k * h, y, 0.0]);
        let points = if transposed {
            vec![a, c, b, d]
        } else {
            vec![a, b, c, d]
        };
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap(),
        ))
    };
    let all = [f64::NEG_INFINITY, f64::INFINITY];
    for transposed in [false, true] {
        assert_eq!(
            asked_on(&wall(32.0, transposed), [0.5; 2], [0.5; 2]),
            [all, all]
        );
        let narrow = wall(24.0, transposed);
        assert_eq!(
            asked_on(&narrow, [0.5; 2], [0.5; 2]),
            super::extended(&narrow, SURFACE_EXTENSION)
        );
    }
}

/// A trace's own growth, asked past its supports' ends as `runs_on` says.
fn past(runs_on: Option<f64>) -> super::Past {
    super::Past {
        share: SURFACE_EXTENSION,
        runs_on,
    }
}

/// The trace domain of the net `s` for a step from `at` toward `ahead`, asked past its ends within
/// `1e-6`.
fn asked_on(s: &Surface, at: [f64; 2], ahead: [f64; 2]) -> [[f64; 2]; 2] {
    let Surface::Nurbs(n) = s else {
        panic!("{s:?}")
    };
    super::carried_on(n, super::extended(s, SURFACE_EXTENSION), 1e-6, at, ahead)
}

/// Row PF7341: `S = (u, v, 1e-8 u v)` is an extrusion within `1e-6` for some 90 lengths along either
/// parameter, the other in its own domain, and at `(20, 20)` is 4e-6 off both. So the clip lets a
/// step run on along one, in either order, on either support, and never past the domain
/// grown by half along both: every place it lets a trace come to is within `1e-6` of one of the
/// two extrusions or in the grown domain.
#[test]
fn a_twisted_support_is_run_on_along_one_side_at_a_time() {
    use super::{ExtensionLimit, clip_to_domains};
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 1e-8],
    ];
    let sheet = NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap();
    let (sheet, flat) = (
        Surface::Nurbs(Arc::new(sheet)),
        plane(Point3::ORIGIN, Vec3::Y, Vec3::X),
    );
    for support in [0, 1] {
        let supports = if support == 0 {
            [sheet.clone(), flat.clone()]
        } else {
            [flat.clone(), sheet.clone()]
        };
        let b = blend(supports, knotted(2, 1.0), 1.0);
        for swap in [false, true] {
            // the step of length 1 from one foot toward the next, cut: where it comes to, and
            // the bound's axis
            let step = |p: [f64; 2], q: [f64; 2], on: Option<f64>| {
                let turn = |[x, y]: [f64; 2]| if swap { [y, x] } else { [x, y] };
                let feet = |p| {
                    if support == 0 {
                        [turn(p), [0.0; 2]]
                    } else {
                        [[0.0; 2], turn(p)]
                    }
                };
                let (at, ahead) = (feet(p), feet(q));
                let c = clip_to_domains(
                    b.step_domains(at, ahead, past(on)),
                    at,
                    ahead,
                    1.0,
                    [true, true],
                    |_| false,
                );
                let to = [0, 1].map(|x| p[x] + c.h * (q[x] - p[x]));
                let across = |l: ExtensionLimit| {
                    assert_eq!(l.support, support);
                    (l.axis == 1) != swap
                };
                (to, c.limit.map(across))
            };
            let on = Some(1e-6);
            // along one side alone, for the most of its 90 and more lengths, and no farther
            assert_eq!(step([0.5, 0.5], [90.0, 0.5], on), ([90.0, 0.5], None));
            let (end, cut) = step([0.5, 0.5], [200.0, 0.5], on);
            assert!(end[0] > 90.0 && end[0] <= 100.0, "{end:?}");
            assert_eq!(cut, Some(false));
            // then across: no farther than the sheet's own side, and nothing from there
            let (end, cut) = step([20.0, 0.5], [20.0, 20.0], on);
            assert!(end[0] == 20.0 && (end[1] - 1.0).abs() < 1e-12, "{end:?}");
            assert_eq!(cut, Some(true));
            for aside in [1.0, 1.0 + 1e-9] {
                for to in [[20.0, 20.0], [30.0, 1.4], [19.0, 1.4]] {
                    let p = [20.0, aside];
                    let (end, cut) = step(p, to, on);
                    assert_eq!(end, p, "{to:?}");
                    // off the strip there is nothing along it either, and `u` is cut first
                    let along = aside > 1.0 && to[0] > 20.0 && !swap;
                    assert_eq!(cut, Some(!along), "{to:?}");
                }
            }
            // both at once: the grown domain, as when not asked on
            for q in [[20.0, 20.0], [90.0, 1.5], [1.4, 1.4]] {
                assert_eq!(step([0.5, 0.5], q, on), step([0.5, 0.5], q, None));
            }
            // from its corner too, whose foot stands off it by no more than a prediction's error
            for x in [1.5, 1.5 + 1e-9] {
                for q in [[20.0, 1.3], [1.4, 1.5], [20.0, 0.5]] {
                    assert_eq!(step([x, 1.3], q, on), step([x, 1.3], q, None));
                }
            }
        }
    }
}

/// The bilinear net over `u` and `v`, each `[lo, hi]`, with the corners `at(u, v)`, and the same
/// with its parameters swapped.
fn bilinear([u, v]: [[f64; 2]; 2], at: impl Fn(f64, f64) -> [f64; 3]) -> [NurbsSurface<3>; 2] {
    let k = |[a, b]: [f64; 2]| KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let net = |points| Net::new(2, 2, points).unwrap();
    let (p, q, r, s) = (at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0));
    [
        NurbsSurface::new(k(u), k(v), net(vec![p, q, r, s]), None).unwrap(),
        NurbsSurface::new(k(v), k(u), net(vec![p, r, q, s]), None).unwrap(),
    ]
}

/// Where the step from `p` toward `q` on `n`, asked past its ends within `1e-6`, is cut.
fn run_to(n: &NurbsSurface<3>, p: [f64; 2], q: [f64; 2]) -> [f64; 2] {
    let s = Surface::Nurbs(Arc::new(n.clone()));
    let all = [f64::NEG_INFINITY, f64::INFINITY];
    let c = super::clip_to_domains(
        [asked_on(&s, p, q), [all; 2]],
        [p, [0.0; 2]],
        [q, [0.0; 2]],
        1.0,
        [true, true],
        |_| false,
    );
    [0, 1].map(|x| p[x] + c.h * (q[x] - p[x]))
}

/// Row PF7341 (t2 1243N): a foot off its strip's side, by half a length or by a prediction's
/// error, runs no farther along it, whichever way round the net is and off either end; it may go back
/// in, and runs on again from there. On `(u, 1e-4 v, 1e-8 u v)` the step from `(20, 1.001)` to
/// `(99.99, 1.001)` was let through, 1.0008999e-6 off the extrusion.
#[test]
fn a_foot_off_its_strips_side_runs_no_farther_along_it() {
    let unit = [[0.0, 1.0]; 2];
    for (wide, asides) in [(1.0, [1.5, 1.0 + 1e-9]), (1e-4, [1.001, 1.5])] {
        let nets = bilinear(unit, |u, v| [u, wide * v, 1e-8 * u * v]);
        for (swapped, n) in nets.iter().enumerate() {
            let turn = |[x, y]: [f64; 2]| if swapped == 1 { [y, x] } else { [x, y] };
            // the same place off the other end of each parameter
            for low in [[false, false], [true, false], [false, true], [true, true]] {
                let on = |p: [f64; 2]| turn([0, 1].map(|i| if low[i] { 1.0 - p[i] } else { p[i] }));
                let to = |p, q| run_to(n, on(p), on(q));
                let whole = |p, q| {
                    let (got, want) = (to(p, q), on(q));
                    let near = got.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-12);
                    assert!(near, "{wide} {low:?} {p:?} {q:?}: {got:?}");
                };
                for y in asides {
                    let p = [20.0, y];
                    // along it, and heading in but along it too
                    for q in [[90.0, y], [70.0, y], [70.0, 0.9]] {
                        assert_eq!(to(p, q), on(p), "{wide} {low:?} {p:?} {q:?}");
                    }
                    // nor farther across
                    assert_eq!(to(p, [20.0, 2.0]), on(p), "{wide} {low:?} {p:?}");
                    // back in, and back toward the net
                    for q in [[20.0, 0.5], [15.0, 0.5]] {
                        whole(p, q);
                    }
                }
                whole([20.0, 0.5], [70.0, 0.5]);
            }
        }
    }
}

/// Row PF7341 (t2 1243N): far from 0 the strip's end is no farther than what is proved, though the
/// doubles there are an eighth apart: `(x, v, (1e-6 / 99.96) x v)`, `x` the parameter from `2^49`,
/// is `1e-6` off its extrusion at 99.96, and the end was rounded up to 100. So off its low end.
#[test]
fn a_strips_end_is_not_rounded_past_what_is_proved() {
    let a = 562_949_953_421_312.0;
    let slope = 1e-6 / 99.96;
    for low in [false, true] {
        // `x` is measured from the end the step does not go to
        let u = if low { [-a - 1.0, -a] } else { [a, a + 1.0] };
        let nets = bilinear([u, [0.0, 1.0]], |i, v| {
            let x = if low { i - 1.0 } else { i };
            [x, v, slope * x * v]
        });
        for (swapped, n) in nets.iter().enumerate() {
            let turn = |[x, y]: [f64; 2]| if swapped == 1 { [y, x] } else { [x, y] };
            let sign = if low { -1.0 } else { 1.0 };
            let at = |x: f64, y: f64| turn([sign * (a + x), y]);
            for y in [0.5, 1.0] {
                let s = Surface::Nurbs(Arc::new(n.clone()));
                let [end, _] =
                    turn(asked_on(&s, at(0.5, y), at(200.0, y)).map(
                        |[lo, hi]| {
                            if low { -lo } else { hi }
                        },
                    ));
                let x = end - a;
                assert!(x > 99.0 && x < 99.96, "{low} {swapped} {y}: {x}");
                for q in [100.0, 200.0] {
                    let [to, _] = turn(run_to(n, at(0.5, y), at(q, y)));
                    let x = sign * to - a;
                    assert!(x > 99.0 && x < 99.96, "{low} {swapped} {y} {q}: {x}");
                }
            }
        }
    }
}

/// Row PF5642: the pin's `ClipLine` on one axis of `[0, 8]`. A step whose end stays inside
/// is whole, of either sign; one leading past a bound is cut where the line meets it (from
/// 6 at rate 1, a step of 4 to 2 at the upper bound; backward from 1 at rate 1, a step of -3
/// to -1 at the lower); from on a bound, or past it, a step leading further out is nothing
/// (the boundary hit) and one leading back in is whole while it stays past the bound.
#[test]
fn a_step_is_clipped_where_its_prediction_leaves_the_trace_domain() {
    use super::clip_axis;
    let d = [0.0, 8.0];
    assert_eq!(clip_axis(d, 4.0, 1.0, 3.0), None);
    assert_eq!(clip_axis(d, 4.0, 1.0, -3.0), None);
    assert_eq!(clip_axis(d, 6.0, 1.0, 4.0), Some((2.0, true)));
    assert_eq!(clip_axis(d, 1.0, 1.0, -3.0), Some((-1.0, false)));
    assert_eq!(clip_axis(d, 8.0, 1.0, 1.0), Some((0.0, true)));
    assert_eq!(clip_axis(d, 0.0, 2.0, -1.0), Some((0.0, false)));
    assert_eq!(clip_axis(d, 9.0, 1.0, 1.0), Some((0.0, true)));
    assert_eq!(clip_axis(d, 9.0, 1.0, -0.5), None);
    assert_eq!(clip_axis(d, 4.0, 0.0, 5.0), None);
}

/// Row PF5642, t2 zzDC: the five steps the first port returned wrong, on `[0, 8]`. A
/// stationary axis is left alone, past either bound (`-1` or `9` at rate `0`: the step of 1
/// is whole; the first port read a foot below the lower bound as moving out and cut it to
/// 0). A step leading back in that crosses the whole domain stops at its far side: from 9 at
/// rate -1, a step of 10 ends at -1, cut at 0 to 9; from -1 at rate 1 the same, cut at 8; a
/// reverse march from 9 at rate 1, step -10, cut at 0 to -9. A step back in that stays past
/// its bound keeps its length (from -5 at rate 1, a step of 2 ends at -3).
#[test]
fn a_stationary_axis_is_left_alone_and_a_step_across_the_domain_stops_at_its_far_side() {
    use super::clip_axis;
    let d = [0.0, 8.0];
    assert_eq!(clip_axis(d, -1.0, 0.0, 1.0), None);
    assert_eq!(clip_axis(d, 9.0, 0.0, 1.0), None);
    assert_eq!(clip_axis(d, 9.0, -1.0, 10.0), Some((9.0, false)));
    assert_eq!(clip_axis(d, -1.0, 1.0, 10.0), Some((9.0, true)));
    assert_eq!(clip_axis(d, 9.0, 1.0, -10.0), Some((-9.0, false)));
    assert_eq!(clip_axis(d, -1.0, -1.0, -10.0), Some((-9.0, true)));
    assert_eq!(clip_axis(d, -5.0, 1.0, 2.0), None);
    assert_eq!(clip_axis(d, 13.0, 1.0, -2.0), None);
    // on a bound and stationary: whole
    assert_eq!(clip_axis(d, 8.0, 0.0, 3.0), None);
}

/// Row PF5642, t2 zzDC: each axis cuts the step the one before left, and the clip names the
/// bound that cut it last (the pin's surface index and iso side). Support 0 over
/// `[0, 8] x [0, 8]`, its foot at (6, 4) predicted to (10, 10) over a step of 4: `u` cuts it to
/// 2 at `u = 8`; over that step `v` reaches 7, inside, so `u = 8` limits. Support 1 over
/// `[0, 4] x [0, 4]`, its foot at (1, 1) predicted to (3, 9): its `v` cuts the step of 2 left
/// (to `v` 5) to 1.5 at `v = 4`, the limit. A reverse march over the same rates (step -4)
/// is cut three times: support 0's `v` to -8/3, support 1's `u` to -2, its `v` to -1/2, each
/// at a lower bound. A support left out is not clipped.
#[test]
fn a_step_cut_on_one_axis_is_cut_again_only_where_its_shorter_prediction_leaves_the_other() {
    use super::{ExtensionClip, ExtensionLimit, clip_to_domains};
    let doms = [[[0.0, 8.0], [0.0, 8.0]], [[0.0, 4.0], [0.0, 4.0]]];
    let at = [[6.0, 4.0], [1.0, 1.0]];
    let none = |_: f64| false;
    let lim = |support, axis, upper| {
        Some(ExtensionLimit {
            support,
            axis,
            upper,
        })
    };
    // support 0 alone: u cuts 4 to 2, v (rate 1.5) then reaches 7: inside
    let c = clip_to_domains(
        doms,
        at,
        [[10.0, 10.0], [3.0, 9.0]],
        4.0,
        [true, false],
        none,
    );
    assert_eq!(
        c,
        ExtensionClip {
            h: 2.0,
            limit: lim(0, 0, true)
        }
    );
    // both: support 1's v (rate 2) over the step of 2 left reaches 5: cut to 1.5 at v = 4
    let c = clip_to_domains(
        doms,
        at,
        [[10.0, 10.0], [3.0, 9.0]],
        4.0,
        [true, true],
        none,
    );
    assert_eq!(
        c,
        ExtensionClip {
            h: 1.5,
            limit: lim(1, 1, true)
        }
    );
    // support 1 alone: u (rate 0.5) reaches 3 over 4, inside; v cuts 4 to 1.5
    let c = clip_to_domains(
        doms,
        at,
        [[10.0, 10.0], [3.0, 9.0]],
        4.0,
        [false, true],
        none,
    );
    assert_eq!(
        c,
        ExtensionClip {
            h: 1.5,
            limit: lim(1, 1, true)
        }
    );
    // a reverse march, the same rates over the step -4: support 0's u reaches 2 (inside), its
    // v 4 - 1.5 * 4 = -2: cut to -8/3 at v = 0; support 1's u then reaches 1 - 0.5 * 8/3 =
    // -1/3: cut to -2 at u = 0; its v then 1 - 2 * 2 = -3: cut to -1/2 at v = 0
    let c = clip_to_domains(
        doms,
        at,
        [[2.0, -2.0], [-1.0, -7.0]],
        -4.0,
        [true, true],
        none,
    );
    assert!((c.h + 0.5).abs() < 1e-12, "{c:?}");
    assert_eq!(c.limit, lim(1, 1, false));
    // support 0 alone backward: only its v cuts
    let c = clip_to_domains(
        doms,
        at,
        [[2.0, -2.0], [-1.0, -7.0]],
        -4.0,
        [true, false],
        none,
    );
    assert!((c.h + 8.0 / 3.0).abs() < 1e-12, "{c:?}");
    assert_eq!(c.limit, lim(0, 1, false));
    // no support clipped: whole
    let c = clip_to_domains(
        doms,
        at,
        [[10.0, 10.0], [3.0, 9.0]],
        4.0,
        [false, false],
        none,
    );
    assert_eq!(
        c,
        ExtensionClip {
            h: 4.0,
            limit: None
        }
    );
}

/// Row PF7426: a bound that stands too near is passed over by itself, not with its support.
/// One support, both its upper bounds at 1, from (0, 0) toward (2, 1.25): `u` would cut the step
/// at 0.5, `v` at 0.8. Passing over the cuts short of 0.6 leaves `v`'s, and so does a start
/// already past `u`'s bound, whose own cut is 0. The other support is cut on as before.
#[test]
fn a_bound_passed_over_leaves_the_others_of_its_support() {
    use super::{ExtensionLimit, clip_to_domains};
    let doms = [[[-1.0, 1.0], [-1.0, 1.0]]; 2];
    let far = [[0.0, 0.0], [0.0, 0.0]];
    let near = |h: f64| h.abs() < 0.6;
    let v = |support, upper| {
        Some(ExtensionLimit {
            support,
            axis: 1,
            upper,
        })
    };
    // each support in turn, forward and back
    for (support, which) in [(0, [true, false]), (1, [false, true])] {
        for (dir, upper) in [(1.0, true), (-1.0, false)] {
            let mut ahead = far;
            ahead[support] = [2.0 * dir, 1.25 * dir];
            let c = clip_to_domains(doms, far, ahead, dir, which, |_| false);
            assert_eq!(c.h, 0.5 * dir, "{support} {dir}");
            let c = clip_to_domains(doms, far, ahead, dir, which, near);
            assert!((c.h - 0.8 * dir).abs() < 1e-15, "{support} {dir}: {c:?}");
            assert_eq!(c.limit, v(support, upper), "{support} {dir}");
            // the step before ended past u's bound: its cut is 0, and v's stands 0.7 on
            let mut at = far;
            at[support] = [1.1 * dir, 0.125 * dir];
            ahead[support] = [3.1 * dir, 1.375 * dir];
            let c = clip_to_domains(doms, at, ahead, dir, which, |_| false);
            assert_eq!(c.h, 0.0, "{support} {dir}");
            let c = clip_to_domains(doms, at, ahead, dir, which, near);
            assert!((c.h - 0.7 * dir).abs() < 1e-15, "{support} {dir}: {c:?}");
            assert_eq!(c.limit, v(support, upper), "{support} {dir}");
        }
    }
    // support 0's u passed over, support 1's v cuts
    let c = clip_to_domains(doms, far, [[2.0, 0.0], [0.0, 1.25]], 1.0, [true; 2], near);
    assert!((c.h - 0.8).abs() < 1e-15, "{c:?}");
    assert_eq!(c.limit, v(1, true));
}

/// Row PF5642: the pin grows its base surface's whole natural domain
/// (`SetupOffsetExtension`), not a piece of it. [`wall_round`]'s wall is one NURBS over `u`
/// in `[-2, 2]`, `v` in `[0, 1]`, with a knot at `u = 0`: its trace domain is `u` in
/// `[-4, 4]`, `v` in `[-0.5, 1.5]`. The march's piece of it below that knot
/// ([`Blend::piece`], `u` in `[-2, 0]`) is traced over the same domain, not its own grown by
/// half its size (`u` in `[-3, 1]`); so is the piece above it. The plane's endless directions
/// hold everything.
#[test]
fn a_piece_cut_at_a_knot_line_is_traced_over_its_whole_supports_domain() {
    let (b, line, _) = wall_round(0.3);
    let all = [f64::NEG_INFINITY, f64::INFINITY];
    let whole = [[[-4.0, 4.0], [-0.5, 1.5]], [all, all]];
    assert_eq!(b.trace_domains(SURFACE_EXTENSION), whole);
    let mid = [[0.0, 0.5], [0.0; 2]];
    assert_eq!(b.step_domains(mid, mid, past(None)), whole);
    // row PF7341: asked past the wall's end, `v`, which the wall is extruded along, has none
    assert_eq!(
        b.step_domains(mid, mid, past(Some(1e-6))),
        [[[-4.0, 4.0], all], [all, all]]
    );
    for below in [true, false] {
        let piece = b.piece(line, below).unwrap();
        let Surface::Nurbs(n) = piece.supports()[0].surface() else {
            panic!("the piece is a NURBS surface");
        };
        let d = n.domain();
        assert_eq!(d.min().x, if below { -2.0 } else { 0.0 }, "{d:?}");
        assert_eq!(piece.trace_domains(SURFACE_EXTENSION), whole);
    }
}

/// A round on a net with a period of 3 along u, its end rows `2e-8` apart, and the net.
fn on_a_ring() -> (Blend, NurbsSurface<3>) {
    let ring = [
        [2.0, 0.0],
        [2.0, 3.0],
        [-2.0, 3.0],
        [-2.0, 0.0],
        [2.0 + 2e-8, 0.0],
    ];
    let points = ring
        .iter()
        .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]));
    let n = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(5, 2, points.collect()).unwrap(),
        None,
    )
    .unwrap()
    .with_stated_period(ParamAxis::U)
    .unwrap();
    let (b, _, _) = wall_round(0.3);
    let mut supports = b.supports().clone();
    supports[0] = Support::new(
        Arc::new(Surface::Nurbs(Arc::new(n.clone()))),
        supports[0].side(),
        supports[0].rail().clone(),
    );
    let b = Blend::new(supports, b.spine().clone(), b.size().clone(), b.section()).unwrap();
    (b, n)
}

/// Both pieces at a line are those each is by itself, on any copy of a net with a period, at its
/// seam, across it and after earlier cuts. They are paid by the nets they are cut from: one where
/// the two stand on one copy, and one for each at the seam.
#[test]
fn both_pieces_of_a_periodic_net_are_cut_as_each_by_itself() {
    let (b, _) = on_a_ring();
    let line = |axis: ParamAxis, knot: f64| KnotLine {
        support: 0,
        axis,
        knot,
    };
    let (u, v) = (ParamAxis::U, ParamAxis::V);
    let first = [line(u, 1.0), line(u, 2.5), line(v, 0.25)];
    let cut: Vec<Blend> = (first.iter()).flat_map(|&l| b.pieces(l).unwrap()).collect();
    let twice: Vec<Blend> = (cut.iter())
        .flat_map(|b| b.pieces(line(v, 0.5)).into_iter().flatten())
        .collect();
    assert!(!twice.is_empty());
    let mut both = 0;
    for b in core::iter::once(&b).chain(&cut).chain(&twice) {
        for l in [
            line(u, 1.0),
            line(u, 2.0),
            line(u, 3.0),
            line(u, 4.0),
            line(u, -2.0),
            line(u, 1.7),
            line(v, 0.5),
            line(v, 0.125),
            line(v, 1.0),
        ] {
            let each = [true, false].map(|below| b.piece(l, below));
            let [Some(lower), Some(upper)] = each else {
                assert!(b.pieces(l).is_none(), "{l:?}");
                continue;
            };
            assert_eq!(b.pieces(l).unwrap(), [lower, upper], "{l:?}");
            both += 1;
        }
    }
    assert!(both > 60, "{both}");
    let paid = |l: KnotLine| {
        let mut paid = 0;
        let pay = &mut |n| {
            paid += n;
            Ok::<_, ()>(())
        };
        b.pieces_paid(l, pay).unwrap().unwrap();
        paid
    };
    // three copies of the net's 10 points, laid as 13 rows of 2, and the cut of those
    assert_eq!(paid(line(u, 1.0)), 2 + 30 + 26);
    assert_eq!(paid(line(u, 3.0)), 2 + 2 * (30 + 26));
    assert_eq!(paid(line(v, 0.5)), 2 + 10);
}

/// Row `PF7502`: a piece of a net with a period, cut at a knot line or at the cut on any copy, is
/// the net as points are read on it, up to the cuts either side of it. The net's end rows are
/// `2e-8` apart, so a row put in the other's place would show. A second cut keeps the first.
#[test]
fn a_piece_of_a_periodic_net_is_the_net_up_to_its_cuts() {
    let (b, n) = on_a_ring();
    let line = |knot: f64| KnotLine {
        support: 0,
        axis: ParamAxis::U,
        knot,
    };
    let is_the_net = |piece: &Blend, lo: f64, hi: f64| {
        let Surface::Nurbs(p) = piece.supports()[0].surface() else {
            panic!("the piece is a NURBS surface");
        };
        for k in 0..=64 {
            let at = [lo + (hi - lo) * f64::from(k) / 64.0, 0.5];
            let side = if k == 64 {
                Approach::Below
            } else {
                Approach::Above
            };
            let sides = [side, Approach::Above];
            let (p, q) = (p.point(at, sides).unwrap(), n.point(at, sides).unwrap());
            let off = (0..3).map(|i| (p[i] - q[i]).abs()).fold(0.0, f64::max);
            assert!(off < 1e-14, "{lo}..{hi} at {at:?}: {off:e}");
        }
        p.knot_vector(ParamAxis::U).ends()
    };
    for lap in [-6.0, -3.0, 0.0, 3.0, 6.0] {
        // the cut that starts the copy, then a line inside it, and the cut that ends it
        let start = b.piece(line(lap), false).unwrap();
        assert_eq!(is_the_net(&start, lap, lap + 3.0).0, lap);
        let on = b.piece(line(lap + 1.0), false).unwrap();
        assert_eq!(is_the_net(&on, lap + 1.0, lap + 3.0).0, lap + 1.0);
        let end = b.piece(line(lap + 3.0), true).unwrap();
        assert_eq!(is_the_net(&end, lap, lap + 3.0).1, lap + 3.0);
        // cut again, at the end of the copy from below and across the cut from above
        let both = on.piece(line(lap + 3.0), true).unwrap();
        let ends = is_the_net(&both, lap + 1.0, lap + 3.0);
        assert_eq!(ends, (lap + 1.0, lap + 3.0));
        let next = on.piece(line(lap + 3.0), false).unwrap();
        assert_eq!(is_the_net(&next, lap + 3.0, lap + 6.0).0, lap + 3.0);
        let back = end.piece(line(lap), true).unwrap();
        assert_eq!(is_the_net(&back, lap - 3.0, lap).1, lap);
    }
}

/// t2 1218zzCA: [`valley_joint`]'s round marched from `-0.01`, before the far piece's foot
/// meets the line (at `-s / q`, the near foot then `2 s / q` short of it): the far foot
/// crosses first, so the joint is the valley's change-over at `t = 0`, one ball, each foot
/// `s / q` on its own side, never one station put for both pieces at the far crossing.
#[test]
fn a_valley_marched_from_before_its_far_foot_crosses_is_its_change_over() {
    for s in [1e-3_f64, 1e-5] {
        let root = (1.0 + s * s).sqrt();
        let j = valley_joint_from(s, -0.01, None);
        assert_eq!(j.contact, super::JointContact::Valley, "{s}");
        assert!(j.t.abs() <= 1e-12, "{s}: {}", j.t);
        let (near, far) = (j.near_knot.near(), j.far_knot.near());
        assert_eq!((near.t, far.t), (j.t, j.t));
        assert!(
            near.centre.distance(far.centre) <= 1e-12,
            "{s}: {near:?} {far:?}"
        );
        assert!(
            (near.feet[0].x + s / root).abs() <= 1e-12,
            "{s}: {:?}",
            near.feet
        );
        assert!(
            (far.feet[0].x - s / root).abs() <= 1e-12,
            "{s}: {:?}",
            far.feet
        );
    }
}

/// t2 1218zzCA: [`ridge_joint`]'s ridge `z = -s |x|` on a degree-2 wall whose `u` knots are
/// scaled by `h` (the same geometry for every `h`: on `x < 0` the foot is `x = u / h`, on
/// `x > 0` a quadratic in `u`), marched from `-0.01` to `0.01`. The secant's residual
/// `1e-12` in `u` reads a foot `1e-12 / h` from the line as on it: at `h = 1e-8` that is
/// `1e-4`, and the far crossing was placed `1e-5` early, the near foot's station copied in.
/// Read in model units, each joint is the ridge, its two crossings `-+ s / q`, the near
/// piece's own foot on the line and the far piece's `2 s / q` short of it.
#[test]
fn a_ridge_reads_its_feet_on_the_line_in_model_units_however_its_knots_are_scaled() {
    for (s, h) in [(4e-6_f64, 1.0), (4e-6, 1e-8), (1e-6, 1.0), (1e-6, 1e-8)] {
        let q = (1.0 + s * s).sqrt();
        let j = scaled_ridge_joint(s, h);
        let super::JointContact::Ridge { near, far } = j.contact else {
            panic!("{s} {h}: {:?}", j.contact);
        };
        assert!((near + s / q).abs() <= 1e-12, "{s} {h}: {near}");
        assert!((far - s / q).abs() <= 1e-12, "{s} {h}: {far}");
        assert_eq!(j.t, near, "{s} {h}");
        let (a, b) = (j.near_knot.near(), j.far_knot.near());
        assert!(a.feet[0].x.abs() <= 1e-12, "{s} {h}: {:?}", a.feet);
        assert!(
            (b.feet[0].x + 2.0 * s / q).abs() <= 1e-12,
            "{s} {h}: {:?}",
            b.feet
        );
    }
}

/// [`a_ridge_reads_its_feet_on_the_line_in_model_units_however_its_knots_are_scaled`]'s
/// joint: x control rows `[-2, -1, 0, 1, 1.5]`, `z = -s |x|` on each, `u` knots
/// `h [-2, -2, -2, 0, 0, 2, 2, 2]`, seeded at the near foot `u = h (-0.01 + s / q)`.
fn scaled_ridge_joint(s: f64, h: f64) -> RailJoint {
    let points = [-2.0, -1.0, 0.0, 1.0, 1.5_f64]
        .into_iter()
        .flat_map(|x| [-1.0, 4.0].map(|y| [x, y, -s * x.abs()]))
        .collect();
    let ku = KnotVector::new(
        2,
        [-2.0, -2.0, -2.0, 0.0, 0.0, 2.0, 2.0, 2.0]
            .map(|k| h * k)
            .to_vec(),
    )
    .unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let wall = NurbsSurface::new(ku, kv, Net::new(5, 2, points).unwrap(), None).unwrap();
    let spine =
        Curve::Line(Line::new(Point3::new(0.0, 1.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let b = blend(
        [
            Surface::Nurbs(Arc::new(wall)),
            plane(
                Point3::ORIGIN,
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            ),
        ],
        spine,
        1.0,
    );
    let line = KnotLine {
        support: 0,
        axis: ParamAxis::U,
        knot: 0.0,
    };
    let (t0, q) = (-0.01, (1.0 + s * s).sqrt());
    let from = b
        .rail_knot_sampled_from(
            t0,
            [Point2::new(h * (t0 + s / q), 0.4), Point2::new(t0, -1.0)],
            Approach::Above,
        )
        .unwrap()
        .unwrap();
    b.rail_joint_sampled(line, &from, None, 0.01, None, 1e-5)
        .unwrap()
        .unwrap()
}

/// The floor `z = 0`, `y = v` in `[-1, 2]`, degree one both ways on `u` knots
/// `-1, -1, 0, d, 1, 1` with columns at `x = -2, 0, d, 2 - d` (t2's 1218zzBF reproducer, row
/// PF5616): `u` runs at `1/2` per unit of `x` below `0`, at `1` over `[0, d]` and at `1/2`
/// again above `d`, a crease at each of the two knots though the floor is one plane. Every
/// `u` knot is moved by `shift` (t2 1218zzBQ), the controls not.
fn two_creased_floor(d: f64, shift: f64) -> Surface {
    let mut pts = Vec::new();
    for x in [-2.0, 0.0, d, 2.0 - d] {
        for y in [-1.0, 2.0] {
            pts.push([x, y, 0.0]);
        }
    }
    let u = [-1.0, -1.0, 0.0, d, 1.0, 1.0].map(|k| k + shift);
    let u = KnotVector::new(1, u.to_vec()).unwrap();
    let v = KnotVector::new(1, vec![-1.0, -1.0, 2.0, 2.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(4, 2, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// Each side's derivative at a net's station stays on its own piece whatever the spine's
/// parameter origin (t2 1218zzBF, row PF5616): a round of radius 1 between
/// [`two_creased_floor`] (`d = 2^-10`) and the plane `y = 0`, its spine the line
/// `(t - T, 0, 0)`. The floor's foot has `u = t - T` over `[T, T + d]`, so `du/dt` is
/// exactly `1/2` below `T`, `1` from `T` to `T + d` and `1/2` above. At `T = 1000` the
/// default step, `2^-20 (1 + T)`, put the farther of a side's two samples past the next
/// knot (`du/dt` read `1.2443` above `T`, `0.5768` below `T + d` at `T = 10000`). A side
/// not asked for holds the other's.
#[test]
fn a_stations_sides_read_on_their_own_pieces_at_a_shifted_origin() {
    let d = 1.0 / 1024.0;
    for origin in [0.0, 1000.0, 10_000.0] {
        let spine = Curve::Line(
            Line::new(Point3::new(-origin, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
        );
        let wall = plane(
            Point3::ORIGIN,
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let b = blend([two_creased_floor(d, 0.0), wall], spine, 1.0);
        let seed = [Point2::new(0.0, 1.0), Point2::new(0.0, -1.0)];
        for (t, rates) in [(origin, [0.5, 1.0]), (origin + d, [1.0, 0.5])] {
            let (x, sides) = b.feet_sides(t, seed, [true, true], None).unwrap();
            assert!(
                (x[0] - (t - origin)).abs() < 1e-12,
                "T {origin} t {t}: u {}",
                x[0]
            );
            for (side, want) in sides.iter().zip(rates) {
                // the floor's `u`, `v`; the wall's `u` (along `x`) and `v`
                for (got, want) in side.iter().zip([want, 0.0, 1.0, 0.0]) {
                    assert!((got - want).abs() < 1e-6, "T {origin} t {t}: {side:?}");
                }
            }
            // at the end of a rail's piece only its inward side is read
            let (_, [below, above]) = b.feet_sides(t, seed, [false, true], None).unwrap();
            assert!(
                (below[0] - rates[1]).abs() < 1e-6 && below == above,
                "T {origin}"
            );
        }
    }
}

/// The degree-one floor of [`a_stations_sides_read_on_their_own_pieces_at_a_shifted_origin`]
/// with every `u` knot and the floor's `u` seed moved by `K = 1e6` (t2 1218zzBQ, row PF5616).
/// The pin's on-knot margin there, `1e-9 (1 + K)`, is wider than the span `d = 2^-10`, so
/// both knots were taken as the one the feet stand on and the inward side read past the far
/// one (`du/dt` `1.2443`, not `1`); only the knot the foot is exactly on is passed over.
#[test]
fn a_stations_inward_side_stops_at_the_next_knot_inside_the_on_knot_margin() {
    let (d, origin, shift) = (1.0 / 1024.0, 1000.0, 1.0e6);
    let spine =
        Curve::Line(Line::new(Point3::new(-origin, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let wall = plane(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let b = blend([two_creased_floor(d, shift), wall], spine, 1.0);
    let seed = [Point2::new(shift, 1.0), Point2::new(0.0, -1.0)];
    for (t, read, inward) in [(origin, [false, true], 1), (origin + d, [true, false], 0)] {
        let (x, sides) = b.feet_sides(t, seed, read, None).unwrap();
        assert_eq!(x[0], t - origin + shift, "t {t}");
        let got = sides[inward];
        for (g, want) in got.iter().zip([1.0, 0.0, 1.0, 0.0]) {
            assert!((g - want).abs() < 1e-6, "t {t}: {got:?}");
        }
        // both sides read: the inward one as alone, the outward at `1/2`
        let (_, both) = b.feet_sides(t, seed, [true, true], None).unwrap();
        assert_eq!(both[inward], got, "t {t}");
        assert!((both[1 - inward][0] - 0.5).abs() < 1e-6, "t {t}: {both:?}");
    }
}

/// A station inside the flat span of [`two_creased_floor`] shifted by `K` reads both sides on
/// that span (t2 1218zzCH, 1218zzDE, 1218zzDV, row PF5616): the spine `(t - T, 0, 0)`, the
/// station at `t = T + q d`, the floor's foot exactly `u = K + q d`, so `du/dt` is `1` on both
/// sides. The pin's on-knot margin at `K`, `1e-9 (1 + K)`, holds the nearer knot (`d / 4` or
/// `d / 8` away) but not the farther; that knot is a distinct line in model space (passed
/// over as the one the foot stood on, the side toward it read `0.6918`). t2's 1218zzDE row,
/// `K = 2^19`, `T = 1023`, `d = 2^-10`, `q = 2^-20` or `1 - 2^-20`, puts the foot eight units
/// in the last place of `u` (`2^-30`) inside the nearer knot: two samples a step apart there
/// read `1 +- 0.5` at best, and the side toward the knot was refused. The derivative of the
/// station's equations on the foot's piece reads `1` on both sides. Each side is read alone
/// and with the other.
#[test]
fn a_stations_sides_inside_a_span_read_its_rate_by_a_knot_within_the_on_knot_margin() {
    let cases = [
        (1000.0, 1.0 / 1024.0, 5.0e5, [0.25, 0.75]),
        (2000.0, 1.0 / 256.0, 1.0e6, [0.125, 0.875]),
        (
            1023.0,
            1.0 / 1024.0,
            524_288.0,
            [1.0 / 1_048_576.0, 1.0 - 1.0 / 1_048_576.0],
        ),
    ];
    for (origin, d, shift, qs) in cases {
        let spine = Curve::Line(
            Line::new(Point3::new(-origin, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
        );
        let wall = plane(
            Point3::ORIGIN,
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let b = blend([two_creased_floor(d, shift), wall], spine, 1.0);
        for q in qs {
            let t = origin + q * d;
            let seed = [Point2::new(shift + q * d, 1.0), Point2::new(q * d, -1.0)];
            let (_, both) = b.feet_sides(t, seed, [true, true], None).unwrap();
            for (i, read) in [[true, false], [false, true]].into_iter().enumerate() {
                let (x, [side, _]) = b.feet_sides(t, seed, read, None).unwrap();
                assert_eq!(x[0], shift + q * d, "T {origin} q {q}");
                for (g, want) in side.iter().zip([1.0, 0.0, 1.0, 0.0]) {
                    assert!(
                        (g - want).abs() < 1e-12,
                        "T {origin} q {q} side {i}: {side:?}"
                    );
                }
                assert_eq!(both[i], side, "T {origin} q {q} side {i}");
            }
        }
    }
}

/// The plane `y = 0` as a bilinear NURBS patch whose `u` runs at `L` per unit of `x`:
/// `W(u, v) = (u / L, 0, -v)`, `u` knots `-L, -L, L, L`, `v` knots `-2, -2, 1, 1` (t2
/// 1218zzDV, row PF5616). Its normal is `+y`, as [`plane`]'s wall's.
fn scaled_wall(l: f64) -> Surface {
    let pts = vec![
        [-1.0, 0.0, 2.0],
        [-1.0, 0.0, -1.0],
        [1.0, 0.0, 2.0],
        [1.0, 0.0, -1.0],
    ];
    let u = KnotVector::new(1, vec![-l, -l, l, l]).unwrap();
    let v = KnotVector::new(1, vec![-2.0, -2.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(2, 2, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// A station's sides read the floor's rate whatever the other support's parameter units and
/// however far the floor's are from their origin (t2 1218zzDV, row PF5616): the spine
/// `(t - 1023, 0, 0)`, radius 1, [`two_creased_floor`] (`d = 2^-10`) shifted by
/// `K = 0` (`q = 1/8`), `2^19` (`q = 2^-20`) and `2^36` (`q = 1/8`, `7/8`), the wall
/// [`scaled_wall`] at `L = 1, 16, 256`. The floor's `du/dt` is `1` exactly and the wall's
/// `L`. A unit in the last place of `u` at `2^36` is `2^-16`, an eighth of the way to the
/// nearer knot at `q = 1/8`: samples a bounded step apart read `1.2656` and `1.0045` there,
/// and a guard on the share of the feet's largest rate let the `1.2656` through once the
/// wall's rate was 16.
#[test]
fn a_stations_sides_read_the_floors_rate_whatever_the_walls_units_and_the_floors_origin() {
    let (origin, d) = (1023.0, 1.0 / 1024.0);
    let cases = [
        (0.0, 0.125),
        (524_288.0, 1.0 / 1_048_576.0),
        (68_719_476_736.0, 0.125),
        (68_719_476_736.0, 0.875),
    ];
    for l in [1.0, 16.0, 256.0] {
        for (shift, q) in cases {
            let spine = Curve::Line(
                Line::new(Point3::new(-origin, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
            );
            let b = blend([two_creased_floor(d, shift), scaled_wall(l)], spine, 1.0);
            let t = origin + q * d;
            let seed = [
                Point2::new(shift + q * d, 1.0),
                Point2::new(l * q * d, -1.0),
            ];
            for read in [[true, true], [true, false], [false, true]] {
                let (_, sides) = b.feet_sides(t, seed, read, None).unwrap();
                for side in sides {
                    let want = [1.0, 0.0, l, 0.0];
                    for (g, w) in side.iter().zip(want) {
                        assert!(
                            (g - w).abs() <= 1e-14 * w.abs().max(1.0),
                            "L {l} K {shift} q {q} read {read:?}: {side:?}"
                        );
                    }
                }
            }
        }
    }
}

/// t2's 1218zzBQ floor, nonrational of degree `(2, 1)`: `u` knots `-1, -1, -1, 0, d, 1, 1, 1`,
/// `v` knots `-1, -1, 2, 2`, columns at `x = -1, -1/2, d/2, (1 + d)/2, 1` (the Greville
/// points, so `x = u`) and `z = c y` with `c = -1/2, 0, 0, 0, -(1 - d)^2 / 2`. It is flat over
/// `[0, d]` and `z = -y` times half the squared distance to that interval outside: `C1`
/// across both simple knots, its second partials differing there.
fn quadratic_creased_floor(d: f64) -> Surface {
    quadratic_creased_floor_from(d, 0.0, false)
}

/// [`quadratic_creased_floor`] with every `u` knot moved by `h`, the same points, and with
/// `twice` its knot at `h` put in twice, the same surface.
fn quadratic_creased_floor_from(d: f64, h: f64, twice: bool) -> Surface {
    let mut rows = vec![
        (-1.0, -0.5),
        (-0.5, 0.0),
        (0.5 * d, 0.0),
        (0.5 * (1.0 + d), 0.0),
        (1.0, -0.5 * (1.0 - d) * (1.0 - d)),
    ];
    let mut knots = vec![-1.0, -1.0, -1.0, 0.0, d, 1.0, 1.0, 1.0];
    if twice {
        // the point of the surface on the line
        rows.insert(2, (0.0, 0.0));
        knots.insert(3, 0.0);
    }
    let mut pts = Vec::new();
    for &(x, c) in &rows {
        for y in [-1.0, 2.0] {
            pts.push([x, y, c * y]);
        }
    }
    let u = KnotVector::new(2, knots.iter().map(|k| h + k).collect()).unwrap();
    let v = KnotVector::new(1, vec![-1.0, -1.0, 2.0, 2.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(rows.len(), 2, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// A support only `C1` at a knot still bounds a side's steps (t2 1218zzBQ, row PF5616): the
/// round's centre `S + r n` reads `S`'s second partials, so on [`quadratic_creased_floor`]
/// (`d = 2^-10`) with the wall `y = 0` and the spine `(t - T, 0, 0)` the centre's `x` runs
/// at `1` per unit of `u` over `[0, d]` and at `2` just outside (the normal tilts in `x` at
/// rate `1`, radius `1`): `du/dt` is exactly `1` on the inward side of each knot and `1/2` on
/// the outward. Counting only knots where the first partials differ, the inward side read
/// past the far knot (`1.24425572` at `T = 1000`, `0.57678112` at `T = 10000`). The outward
/// side's `du/dt` bends away from the knot: there `u = K + w` with `w = D/2 + D^3/16 + ...`
/// for the spine's displacement `D` (t2 1218zzCH), `u`'s third derivative `3/8`, so the
/// three-point difference on steps `h` and `2h`, `h = 2^-20 (1 + T)`, is off by `-h^2 / 8`
/// and held to `1e-6 + h^2 / 6`; the other components to `1e-6`.
#[test]
fn a_stations_sides_stop_at_a_quadratic_supports_simple_knots() {
    let d = 1.0 / 1024.0;
    for origin in [0.0, 1000.0, 10_000.0] {
        let spine = Curve::Line(
            Line::new(Point3::new(-origin, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
        );
        let wall = plane(
            Point3::ORIGIN,
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let b = blend([quadratic_creased_floor(d), wall], spine, 1.0);
        let seed = [Point2::new(0.0, 1.0), Point2::new(0.0, -1.0)];
        let h = (1.0 + origin) / 1_048_576.0;
        for (t, inward) in [(origin, 1), (origin + d, 0)] {
            let (x, sides) = b.feet_sides(t, seed, [true, true], None).unwrap();
            assert!(
                (x[0] - (t - origin)).abs() < 1e-12,
                "T {origin} t {t}: {x:?}"
            );
            for (g, want) in sides[inward].iter().zip([1.0, 0.0, 1.0, 0.0]) {
                assert!((g - want).abs() < 1e-6, "T {origin} t {t}: {sides:?}");
            }
            // outward `u` within `h^2 / 6` of its slope error `-h^2 / 8`, the rest to `1e-6`
            for (i, (g, want)) in sides[1 - inward]
                .iter()
                .zip([0.5, 0.0, 1.0, 0.0])
                .enumerate()
            {
                let tol = if i == 0 { 1e-6 + h * h / 6.0 } else { 1e-6 };
                assert!((g - want).abs() < tol, "T {origin} t {t}: {sides:?}");
            }
            // the inward side alone, as at the end of a rail's piece
            let mut read = [false; 2];
            read[inward] = true;
            let (_, alone) = b.feet_sides(t, seed, read, None).unwrap();
            assert_eq!(alone, [sides[inward]; 2], "T {origin} t {t}");
        }
    }
}

/// The line spine `(t, 0, 0)`, radius 1, between `floor` and [`scaled_wall`] at `L = 1`.
fn on_the_x_axis(floor: Surface) -> Blend {
    let spine = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
    blend([floor, scaled_wall(1.0)], spine, 1.0)
}

/// A foot one representable step inside the flat span of [`two_creased_floor`] shifted by `K`
/// is read on that span (t2 1218zzEK (a), row PF5616): its pieces' roots are compared with
/// the knot as offsets from it, the subtraction first. Added back to `K` first, the rounded
/// enclosure held the knot again and the foot was held on it: `u - K` read `0` with rates
/// `0.5, 1` where it is `t` with `1, 1` (at `2^36` a node `1.5e-5` off). At `K = 2^36`,
/// `t = 2^-30` the seed rounds to `K` itself; the offset still tells the foot from the knot,
/// so the rates are the flat span's.
#[test]
fn a_foot_a_step_inside_a_span_by_a_far_knot_is_read_on_that_span() {
    let d = 1.0 / 1024.0;
    let cases = [
        (524_288.0, 1.0 / 8_589_934_592.0, true),
        (68_719_476_736.0, 1.0 / 65_536.0, true),
        (68_719_476_736.0, 1.0 / 1_073_741_824.0, false),
    ];
    for (shift, t, representable) in cases {
        let b = on_the_x_axis(two_creased_floor(d, shift));
        let seed = [Point2::new(shift + t, 1.0), Point2::new(t, -1.0)];
        let (x, sides) = b.feet_sides(t, seed, [true, true], None).unwrap();
        if representable {
            assert_eq!(x[0] - shift, t, "K {shift} t {t}");
        }
        for side in sides {
            for (g, w) in side.iter().zip([1.0, 0.0, 1.0, 0.0]) {
                assert!((g - w).abs() <= 1e-12, "K {shift} t {t}: {sides:?}");
            }
        }
    }
}

/// t2's cubic floor (1218zzEK (a), row PF5616): degree 3 in `u` on knots
/// `K + [-3, -3, -3, -3, 0, 3, 3, 3, 3]`, `x` controls `-3, -2, 0, 2, 3 + 27 a`, so
/// `x = q + a max(q, 0)^3` in `q = u - K`, `C2` across the simple knot `K`, `y = v`, `z = 0`.
fn cubic_floor(shift: f64, a: f64) -> Surface {
    let mut pts = Vec::new();
    for x in [-3.0, -2.0, 0.0, 2.0, 3.0 + 27.0 * a] {
        for y in [-1.0, 2.0] {
            pts.push([x, y, 0.0]);
        }
    }
    let u = [-3.0, -3.0, -3.0, -3.0, 0.0, 3.0, 3.0, 3.0, 3.0].map(|k| k + shift);
    let u = KnotVector::new(3, u.to_vec()).unwrap();
    let v = KnotVector::new(1, vec![-1.0, -1.0, 2.0, 2.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(5, 2, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// A foot within the pin's margin of a smooth knot is read on the span it lies in (t2
/// 1218zzEK (a), row PF5616): [`cubic_floor`] at `t = -0.5`, where the foot is on the linear
/// span below the knot and the rate is exactly `1` whatever `a`. Read on the span above
/// throughout the margin (`1e-9 (1 + 2^30)`, more than `0.5`), it gave `0.99999925` at
/// `a = 1e-6` and refused at `a = 0.25`; the two spans agree only on the line itself.
#[test]
fn a_foot_by_a_smooth_knot_is_read_on_its_own_span() {
    let t = -0.5;
    for shift in [0.0, 1_073_741_824.0] {
        for a in [1.0e-6, 0.25] {
            let b = on_the_x_axis(cubic_floor(shift, a));
            let seed = [Point2::new(shift + t, 1.0), Point2::new(t, -1.0)];
            let (_, sides) = b.feet_sides(t, seed, [true, true], None).unwrap();
            for side in sides {
                for (g, w) in side.iter().zip([1.0, 0.0, 1.0, 0.0]) {
                    assert!((g - w).abs() <= 1e-9, "K {shift} a {a}: {sides:?}");
                }
            }
        }
    }
}

/// A contact names the line, not the node's place on it (t2 1218zzEK (c), row PF5616): on
/// [`two_creased_floor`] shifted by `K = 2^19` at `t = 2^-13`, a contact on the floor's `u`
/// at `K` with window `[-t, t]` (the crossing is at `t = 0`) held the foot on the knot,
/// `1.22e-4` off, with rates `0.5, 1`. The exact foot's enclosure leaves the knot out, so the
/// foot stays at `K + t` with rates `1, 1`.
#[test]
fn a_contact_whose_window_holds_the_node_does_not_move_a_foot_told_from_its_line() {
    let (d, shift, t) = (1.0 / 1024.0, 524_288.0, 1.0 / 8192.0);
    let b = on_the_x_axis(two_creased_floor(d, shift));
    let seed = [Point2::new(shift + t, 1.0), Point2::new(t, -1.0)];
    let contact = super::Contact {
        unknown: 0,
        knot: shift,
        window: [-t, t],
    };
    let (x, sides) = b.feet_sides(t, seed, [true, true], Some(contact)).unwrap();
    assert_eq!(x[0] - shift, t);
    for side in sides {
        for (g, w) in side.iter().zip([1.0, 0.0, 1.0, 0.0]) {
            assert!((g - w).abs() <= 1e-12, "{sides:?}");
        }
    }
}

/// t2's quadratic floor (1218zzEV 1, row PF5616): degree 2 in `u` on knots
/// `K + [-1, -1, -1, 0, 1, 1, 1]`, `x` controls `-1, -0.5, 0.5, 1` (so `x = q`, `q = u - K`),
/// `z` controls `0, 0, 0, a / 2` (so `z = a max(q, 0)^2 / 2`), `y = v`.
fn quadratic_floor(shift: f64, a: f64) -> Surface {
    let mut pts = Vec::new();
    for (x, z) in [(-1.0, 0.0), (-0.5, 0.0), (0.5, 0.0), (1.0, 0.5 * a)] {
        for y in [-1.0, 2.0] {
            pts.push([x, y, z]);
        }
    }
    let u = [-1.0, -1.0, -1.0, 0.0, 1.0, 1.0, 1.0].map(|k| k + shift);
    let u = KnotVector::new(2, u.to_vec()).unwrap();
    let v = KnotVector::new(1, vec![-1.0, -1.0, 2.0, 2.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(4, 2, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// A station never reads one piece's rate at another piece's foot (t2 1218zzEV 1, row
/// PF5616): on [`quadratic_floor`] at `K = 2^30`, `a = 1.01`, Newton's foot `q` stands
/// strictly above the knot, where the upper piece's enclosure fails near the offset's fold
/// (`dt/dq = 1 - a / w^3`, about `-1.94e-8`); the lower piece proves a root `0.0813` away,
/// strictly below. Its rate `+1` was returned at Newton's upper foot with `moved` `0.0813`.
/// No pick reads Newton's piece there, so the station is unresolved.
///
/// At t2's second `q` the upper piece proves its root. The foot is settled there to an ulp,
/// `2.4e-7`, and stands `0.0808` off the line, so it stands on no line (row PF6126: the
/// pin's margin, over `1` at this `K`, had put it on the knot, both pieces' roots were read
/// and the station was unresolved). The upper piece's own rate at that root,
/// `1 / (1 - a / w^3)`, is the answer, not the lower's `+1`.
#[test]
fn a_station_does_not_take_its_rate_from_a_root_across_a_knot_from_newtons_foot() {
    let (shift, a) = (1_073_741_824.0, 1.01);
    let b = on_the_x_axis(quadratic_floor(shift, a));
    let at = |q: f64| {
        let w = (1.0 + a * a * q * q).sqrt();
        let t = q - a * q / w;
        let seed = [
            Point2::new(shift + q, 1.0),
            Point2::new(t, -0.5 * a * q * q - 1.0 / w),
        ];
        b.feet_sides_bounded(t, seed, [true, true], None)
    };
    let got = at(0.080_774_068_832_397_46);
    assert!(
        matches!(got, Err(super::super::StationError::SideOffPiece { .. })),
        "{got:?}"
    );
    let q = 0.080_773_353_576_660_16;
    let got = at(q).unwrap();
    // the foot is Newton's, moved by about its own ulp
    assert!(
        (got.x[0] - (shift + q)).abs() <= f64::EPSILON * shift,
        "{got:?}"
    );
    assert!(got.moved[0] <= 2.0 * f64::EPSILON * shift, "{got:?}");
    let w = (1.0 + a * a * q * q).sqrt();
    let rate = 1.0 / (1.0 - a / (w * w * w));
    for (side, spread) in got.sides.iter().zip(got.spread) {
        assert!(
            side[0] < 0.0 && (side[0] - rate).abs() <= spread[0],
            "{rate}: {got:?}"
        );
    }
}

/// A node rounded onto a knot line is charged at the scale of the piece it is told on (t2
/// 1218zzEV 2, row PF5616): a linear floor at `K = 2^31` on knots `K + [-1, -1, 0, 1, 1]`,
/// `x` controls `-1024, 0, 1`, at `t = -2^-14`: the exact foot `u = K - 2^-24` rounds to `K`,
/// read below with rates `1 / 1024`. Charged with the upper piece's partials the node and
/// its control came to `9.54e-7` mm where the node alone is `6.10e-5` mm off, over six
/// default zones; over every piece the box reaches the charge holds that.
#[test]
fn a_node_rounded_onto_a_knot_is_charged_at_its_own_pieces_scale() {
    let shift = 2_147_483_648.0;
    let mut pts = Vec::new();
    for x in [-1024.0, 0.0, 1.0] {
        for y in [-1.0, 2.0] {
            pts.push([x, y, 0.0]);
        }
    }
    let u = [-1.0, -1.0, 0.0, 1.0, 1.0].map(|k| k + shift);
    let u = KnotVector::new(1, u.to_vec()).unwrap();
    let v = KnotVector::new(1, vec![-1.0, -1.0, 2.0, 2.0]).unwrap();
    let floor = Surface::Nurbs(Arc::new(
        NurbsSurface::new(u, v, Net::new(3, 2, pts).unwrap(), None).unwrap(),
    ));
    let b = on_the_x_axis(floor.clone());
    let t = -1.0 / 16_384.0;
    let seed = [Point2::new(shift, 1.0), Point2::new(t, -1.0)];
    let got = b.feet_sides_bounded(t, seed, [true, true], None).unwrap();
    assert_eq!(got.x[0], shift);
    for side in got.sides {
        assert!((side[0] - 1.0 / 1024.0).abs() <= 1e-12, "{got:?}");
    }
    let node_off = 6.103_52e-5;
    let h = 301.0 / 4096.0;
    for (side, k, s) in [(Approach::Below, -1.0, 0), (Approach::Above, 1.0, 1)] {
        let mut budget = scx_num::budget::Budget::unlimited();
        let node = [got.x[0], got.x[1]];
        let control = [
            got.x[0] + k * h / 3.0 * got.sides[s][0],
            got.x[1] + k * h / 3.0 * got.sides[s][1],
        ];
        let far = super::SpanEnd {
            node: [shift, 1.0],
            control: [shift, 1.0],
            station: None,
        };
        let here = super::SpanEnd {
            node,
            control,
            station: Some((got, side)),
        };
        let e = super::span_lifted(&floor, 0, h, [here, far], &mut budget)
            .unwrap()
            .unwrap();
        assert!(e >= node_off, "{side:?}: {e}");
    }
}

/// t2's mixed corner (1218zzFC, row PF5616): a span's two station ends charged each over
/// its own error box miss the piece neither box reaches. Degree-1 tensor on knots
/// `[-1e-4, -1e-4, 0, 1e-4, 1e-4]` in `u` and `v`, `S = (u, v, 1e8 max(u, 0) max(v, 0))`,
/// height only where both are positive. In units of `1e-6`, `h = 1`: end A (above) stored at
/// `(-8.1, -0.1)`, rate `(24, 0)`, `moved` `(4, 0)`; end B (below) at `(-0.1, -8.1)`, rate
/// `(0, -24)`, `moved` `(0, 4)`; both inner controls `(-0.1, -0.1)`. Moving A and its control
/// by `(4, 0)` and B and its control by `(0, 4)`, within those bounds, moves the span's
/// midpoint from `(-1.1, -1.1)` to `(0.9, 0.9)` and `8.105e-5` in model space; each end's
/// box alone charged `4e-6`. One box, the controls' hull widened by both ends' largest
/// errors `(4, 4)`, reaches the raised quadrant: the bilinear piece's `|S_u|` over
/// `v` in `[-12.1, 3.9]` is `1210`, so the charge is `2 * 1210 * 4e-6 = 9.68e-3`, as t2's
/// replay with `moved` `(4, 4)` at one end gave.
#[test]
fn a_spans_two_station_ends_are_charged_over_one_box() {
    let g: [f64; 3] = [-1e-4, 0.0, 1e-4];
    let mut pts = Vec::new();
    for u in g {
        for v in g {
            pts.push([u, v, 1e8 * u.max(0.0) * v.max(0.0)]);
        }
    }
    let kv = || KnotVector::new(1, vec![-1e-4, -1e-4, 0.0, 1e-4, 1e-4]).unwrap();
    let floor = Surface::Nurbs(Arc::new(
        NurbsSurface::new(kv(), kv(), Net::new(3, 3, pts).unwrap(), None).unwrap(),
    ));
    let m = 1e-6;
    let reading = |x: [f64; 2], rate: [f64; 2], moved: [f64; 2]| super::StationSides {
        x: [x[0], x[1], 0.0, 0.0],
        sides: [[rate[0], rate[1], 0.0, 0.0]; 2],
        moved: [moved[0], moved[1], 0.0, 0.0],
        spread: [[0.0; 4]; 2],
    };
    let end = |st: super::StationSides, side: Approach| {
        let k = if side == Approach::Above { 1.0 } else { -1.0 };
        super::SpanEnd {
            node: [st.x[0], st.x[1]],
            control: [
                st.x[0] + k / 3.0 * st.sides[0][0],
                st.x[1] + k / 3.0 * st.sides[0][1],
            ],
            station: Some((st, side)),
        }
    };
    let s = |u: f64, v: f64| [u, v, 1e8 * u.max(0.0) * v.max(0.0)];
    let (p, q) = (s(-1.1 * m, -1.1 * m), s(0.9 * m, 0.9 * m));
    let shift = p
        .iter()
        .zip(q)
        .map(|(a, b)| (a - b) * (a - b))
        .sum::<f64>()
        .sqrt();
    assert!(shift >= 8.104e-5, "{shift}");
    for (ma, mb) in [([4.0, 0.0], [0.0, 4.0]), ([4.0, 4.0], [0.0, 0.0])] {
        let a = reading([-8.1 * m, -0.1 * m], [24.0 * m, 0.0], ma.map(|x| x * m));
        let b = reading([-0.1 * m, -8.1 * m], [0.0, -24.0 * m], mb.map(|x| x * m));
        let mut budget = scx_num::budget::Budget::unlimited();
        let ends = [end(a, Approach::Above), end(b, Approach::Below)];
        let e = super::span_lifted(&floor, 0, 1.0, ends, &mut budget).unwrap();
        let e = e.unwrap();
        assert!(e >= shift, "{ma:?} {mb:?}: {e}");
        assert!((e - 9.68e-3).abs() <= 1e-7, "{ma:?} {mb:?}: {e}");
    }
}

/// A crease's pieces share one rate (t2 1218zzEK (b)): a running intersection, so
/// `[0, 2]`, `[1, 3]`, `[2.5, 4]`, each pair of neighbours overlapping, share none; `[0, 2]`,
/// `[1, 3]`, `[2, 4]` share `2`.
#[test]
fn a_creases_pieces_share_one_rate_not_a_chain_of_overlaps() {
    let r = |lo: f64, hi: f64| [scx_num::interval::Ivl::new(lo, hi); 4];
    let meet = |rs: &[[scx_num::interval::Ivl; 4]]| {
        rs.iter()
            .skip(1)
            .try_fold(rs[0], |c, &x| super::meet_rates(c, x))
    };
    assert!(meet(&[r(0.0, 2.0), r(1.0, 3.0), r(2.5, 4.0)]).is_none());
    let touch = meet(&[r(0.0, 2.0), r(1.0, 3.0), r(2.0, 4.0)]).unwrap();
    assert!(touch.iter().all(|c| c.lo == 2.0 && c.hi == 2.0));
}

/// Offsets `[lo, hi]` in two near lines' unknowns (`u1`, `u2`) and a tight box about `0` in
/// the others, a pick's enclosure for [`super::choose_picks`].
fn two_line_offsets(u1: [f64; 2], u2: [f64; 2]) -> [scx_num::interval::Ivl; 4] {
    use scx_num::interval::Ivl;
    let tight = Ivl::new(-1e-14, 1e-14);
    [Ivl::new(u1[0], u1[1]), tight, Ivl::new(u2[0], u2[1]), tight]
}

/// Two lines, Newton on `++` (t2 1218zzFC, row PF5616): knots `0` in `u1` and `u2`, Newton's
/// feet `1e-10` above both. The `--` pick proves a root strictly below both lines, and its
/// one-flip neighbours `+-` and `-+` hold, but Newton's own pick `++` fails: the `--` root is
/// not shown to be Newton's foot, so the station is unresolved (a single-flip guard accepted
/// it). With `++` holding a root strictly above both, that pick is read and the others, which
/// read across from Newton with `++` held, must agree: a `--` root strictly below both is a
/// second foot, unresolved.
#[test]
fn a_pick_across_two_lines_counts_only_where_newtons_own_pick_held() {
    let cand = [(0, 0.0), (2, 0.0)];
    let x0 = [1e-10, 0.5, 1e-10, 0.5];
    // bit 0 the `u1` line, bit 1 the `u2` line; a set bit reads the piece below
    let below = two_line_offsets([-2.1e-10, -1.9e-10], [-2.1e-10, -1.9e-10]);
    let straddle = two_line_offsets([-1.2e-10, -0.9e-10], [-1.2e-10, -0.9e-10]);
    let mut read = vec![None, Some(straddle), Some(straddle), Some(below)];
    assert_eq!(super::choose_picks(&cand, x0, &read), None);
    let above = two_line_offsets([-1e-12, 1e-12], [-1e-12, 1e-12]);
    read[0] = Some(above);
    assert!(super::choose_picks(&cand, x0, &[Some(above), None, None, None]).is_some());
    // `--` is admissible now and tells both lines below where `++` tells them above
    assert_eq!(super::choose_picks(&cand, x0, &read), None);
}

/// A conflict on a later line is not hidden by an earlier line's filter (t2 1218zzFC, row
/// PF5616): Newton's feet on both knots; `++` holds a root strictly above both lines, `--`
/// one touching the `u1` line and strictly below the `u2` line. Filtering by the `u1` line
/// first (told above, by `++` alone) dropped `--` before the `u2` line, told both ways, was
/// seen; every line's tellers are collected first, so the station is unresolved. Without
/// the `--` root it reads `++`, told on both lines.
#[test]
fn a_stations_lines_are_all_checked_for_two_feet_before_a_pick_is_dropped() {
    let cand = [(0, 0.0), (2, 0.0)];
    let x0 = [0.0, 0.5, 0.0, 0.5];
    let above = two_line_offsets([1e-12, 2e-12], [1e-12, 2e-12]);
    let below = two_line_offsets([-1e-12, 1e-12], [-2e-12, -1e-12]);
    let read = vec![Some(above), None, None, Some(below)];
    assert_eq!(super::choose_picks(&cand, x0, &read), None);
    let read = vec![Some(above), None, None, None];
    let got = super::choose_picks(&cand, x0, &read).unwrap();
    assert_eq!((got.first, got.inside), (0, vec![true, true]));
}

/// A ball of radius 1/4 on the plane `z = 0` and beside the cylinder of radius 1 lying on it
/// along `x`: it fits on either side, its centre at `y = 1` or `y = -1`, so the station's
/// system has two roots at every `t`.
fn beside_a_log() -> Blend {
    let log = Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0), UP).unwrap();
    blend(
        [
            plane(Point3::ORIGIN, UP, Vec3::new(1.0, 0.0, 0.0)),
            Surface::Cylinder(Cylinder::new(log, mm(1.0), Sense::Forward).unwrap()),
        ],
        Curve::Line(Line::new(Point3::new(0.0, 1.0, 0.25), Vec3::new(1.0, 0.0, 0.0)).unwrap()),
        0.25,
    )
}

/// The feet's parameters at `t` with the ball at `y = side`, the log's `u` to within 1e-2: the
/// angle of its foot, from `+z` toward `-y`, which its chart follows that closely.
fn beside(t: f64, side: f64) -> [f64; 4] {
    let half = scx_num::fmath::acos(-0.6);
    let around = if side > 0.0 {
        core::f64::consts::TAU - half
    } else {
        half
    };
    [t, side, around, t]
}

/// The span over `[0, 1]` stored at [`beside`], the feet's parameters within `deviation` of it.
fn stored(side: f64, deviation: [f64; 4]) -> RailSpan {
    let third = |k: f64| beside(k / 3.0, side);
    let ks = [0.0, 1.0, 2.0, 3.0].map(third);
    let whole = scx_num::extent2d::Extent2d::from_corners(
        Point2::new(-10.0, -10.0),
        Point2::new(10.0, 10.0),
    )
    .unwrap();
    RailSpan {
        t: [0.0, 1.0],
        controls: [
            ks.map(|x| Point2::new(x[0], x[1])),
            ks.map(|x| Point2::new(x[2], x[3])),
        ],
        cells: [whole; 2],
        deviation,
        bound: [1.0; 2],
        fit: [1.0; 2],
    }
}

/// PF6410: a station is the traced branch's only where one root lies in a box holding both.
/// Each side's span gives its own side's station; a span whose feet may be on either side gives
/// none, though Newton finds a root from its cubic all the same.
#[test]
fn a_station_is_given_only_on_the_branch_its_span_was_traced_on() {
    let b = beside_a_log();
    for side in [1.0, -1.0] {
        for t in [0.25, 0.5, 0.8] {
            let st = b.station_on(t, &stored(side, [2e-2; 4])).unwrap();
            // the ball at height 1/4, 5/4 from the log's axis at height 1: feet at (y, z) of
            // (1, 0) on the plane and (4/5, 2/5) on the log, or mirrored
            let want = [Point3::new(t, side, 0.0), Point3::new(t, 0.8 * side, 0.4)];
            for (got, want) in st.feet().into_iter().zip(want) {
                assert!(got.distance(want) < 1e-12, "{side} {t}: {got:?} {want:?}");
            }
            let either = stored(side, [2e-2, 2.1, 2.0, 2e-2]);
            assert!(b.station_on(t, &either).is_none(), "{side} {t}");
            let seed = beside(t, side);
            let seed = [Point2::new(seed[0], seed[1]), Point2::new(seed[2], seed[3])];
            assert!(b.station_from(t, seed).is_ok(), "{side} {t}");
        }
        assert!(b.station_on(1.5, &stored(side, [2e-2; 4])).is_none());
    }
}

/// PF6410 (t2 1221zzYM): controls that cancel. `[-1e9, -1e9, 1e9, 1e9]` over `[0, 1]` is
/// `1e9 (6 s^2 - 4 s^3 - 1)`, which at `s = 1/2 + h` is `1e9 (3 h - 4 h^3)`: `3e9 h` to a
/// rounding for `h = 2^-53`. Summed in `f64` it is 3.5e-8 off; the enclosure holds it, over a
/// shifted range too.
#[test]
fn a_cubic_whose_controls_cancel_is_enclosed() {
    let c = [-1e9, -1e9, 1e9, 1e9].map(|x| Point2::new(x, -x));
    for [lo, hi, scale] in [[0.0, 1.0, 1.0], [2.0, 4.0, 0.5]] {
        let t = f64::midpoint(lo, hi).next_up();
        let h = (t - f64::midpoint(lo, hi)) * scale;
        let want = 3e9 * h;
        let [x, y] = super::cubic_at(c, [lo, hi], t);
        assert!(x.lo < want && want < x.hi, "{x:?} {want}");
        assert!(y.lo < -want && -want < y.hi, "{y:?} {want}");
        // no wider than its operations' roundings on numbers of 1e9
        assert!(x.hi - x.lo < 1e-5, "{x:?}");
    }
}

/// The feet's rate along `t` by five solved feet about `t` a step of `1e-3` apart (fourth
/// order).
fn rate_by_feet(b: &Blend, t: f64, seed: [Point2; 2]) -> [f64; 4] {
    let h = 1e-3;
    let at = |k: f64| {
        let [p, q] = b.feet_from(t + k * h, seed).unwrap().uv;
        [p.x, p.y, q.x, q.y]
    };
    let [a, b, c, d] = [at(-2.0), at(-1.0), at(1.0), at(2.0)];
    core::array::from_fn(|i| (a[i] - 8.0 * b[i] + 8.0 * c[i] - d[i]) / (12.0 * h))
}

/// A chamfer held 0.5 along each face from the edge of a unit round (its axis along `x`, its
/// top at the origin) and a wall leaning 1 rad across it: the edge is an ellipse, and the
/// round's section square to it bends differently at each station. With the feet's seed at
/// `t`, whose top is `pi / 2`.
fn leaning() -> (Blend, impl Fn(f64) -> [Point2; 2]) {
    use core::f64::consts::FRAC_PI_2;
    use scx_num::fmath::{cos, sin};
    let (s, c) = (sin(1.0), cos(1.0));
    let across = Vec3::new(s, c, 0.0);
    let along = Vec3::new(c, -s, 0.0);
    let centre = Point3::new(0.0, 0.0, -1.0);
    let f = Frame::new(centre, Vec3::new(-1.0, 0.0, 0.0), Vec3::new(0.0, -1.0, 0.0)).unwrap();
    let round = Surface::Cylinder(Cylinder::new(f, mm(1.0), Sense::Forward).unwrap());
    let wall = plane(Point3::ORIGIN, across, along);
    let edge = Frame::new(centre, -across, along).unwrap();
    let edge = scx_curve::Ellipse::new(edge, mm(1.0 / s), mm(1.0), Sense::Forward).unwrap();
    let rail = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let b = Blend::new(
        [round, wall].map(|s| Support::new(Arc::new(s), Side::Front, rail.clone())),
        Curve::Ellipse(edge),
        Size::Chords([mm(0.5), mm(0.5)]),
        Section::Chord,
    )
    .unwrap();
    let seed = move |t: f64| {
        let turn = t - FRAC_PI_2;
        let out = -sin(turn) / s;
        [
            Point2::new(FRAC_PI_2 + turn + 0.5 * c, -(out * c + 0.5 * s)),
            Point2::new(out, 1.0 - cos(turn) + 0.5),
        ]
    };
    (b, seed)
}

/// Row PF6732 (t2 1222fE, 1): what is read of a chamfer held along its sections by
/// differences is never given as a bound. Its knots, whoever asks for them, carry the feet's
/// own rate, which the station's series misses; the bounded reading, the certified spans (at
/// a joint too), the cells and the sweep refuse it, and its sampled cells hold its feet.
/// A sampled knot of a round spans nothing certified either.
#[test]
fn a_held_chamfers_sampled_reading_never_stands_for_a_bound() {
    use super::super::StationError;
    let (b, seed) = leaning();
    assert!(b.held_along());
    let ts = [1.8, 2.1];
    // The series' miss on the round (its radius 1), round it and along its axis, derived apart
    // from the kernel: at the foot 0.5 along the section (the ellipse's arc by Simpson's rule),
    // the foot's rate with the chord to it held still, less its rate with the arc held.
    let misses = [
        [-1.598_964_3e-4, 2.466_260_0e-4],
        [-2.702_920_9e-4, 4.731_899_2e-4],
    ];
    let mut misses = misses.into_iter();
    let [a, z] = ts.map(|t| {
        let k = knot(&b, t, seed(t), Approach::Above);
        let (st, both) = b.station_knot_from(t, seed(t), Approach::Above).unwrap();
        assert_eq!(both.unwrap(), k);
        let want = rate_by_feet(&b, t, seed(t));
        let (x, sides) = b.feet_sides(t, seed(t), [true, true], None).unwrap();
        assert_eq!(x, super::station_x(&st));
        for i in 0..4 {
            for got in [k.velocity()[i], sides[0][i], sides[1][i]] {
                assert!((got - want[i]).abs() <= 1e-7, "{t} {i}: {got} {}", want[i]);
            }
        }
        // the series, its lengths held still, is off by the derived miss on the round and by
        // nothing on the wall, whose section is straight
        let over = station::over_met(&b, scx_num::interval::Ivl::from(t), Approach::Above, x);
        let c = super::feet_coefficients(
            &b,
            scx_num::interval::Ivl::from(t),
            x,
            &over.unwrap(),
            Approach::Above,
            2,
        )
        .ok()
        .unwrap();
        let [around, dv] = misses.next().unwrap();
        // lengths on the surface are compared: the round's own `u` is no angle, so its rate
        // is taken against the angle's, on the unit radius
        let round = b.supports()[0].surface();
        let along_u = round.jet::<1>(Point2::new(x[0], x[1]), [Approach::Above; 2]);
        let du = around / along_u.get(1, 0).unwrap().length();
        for (i, miss) in [du, dv, 0.0, 0.0].into_iter().enumerate() {
            let off = c[i][1].mid() - want[i];
            assert!((off - miss).abs() <= 1e-7, "{t} {i}: {off:e} {miss:e}");
        }
        assert!(matches!(
            b.feet_sides_bounded(t, seed(t), [true, true], None),
            Err(StationError::NotEnclosed { support: 0, .. })
        ));
        k
    });
    let none = Err(RailError::NoSeries { t: ts, past: false });
    let end = super::JointEnd {
        t: ts[1],
        index: 0,
        sign: 1.0,
        by: [0.0; 4],
    };
    assert_eq!(b.rail_span(&a, &z), none);
    assert_eq!(b.rail_span_at(&a, &z, &end), none);
    assert!(b.rail_span_sampled(&a, &z).is_ok());
    assert_eq!(b.rail_sweep(&a, &z, ts), None);
    assert_eq!(b.rail_cells(&a, &z, ts), None);
    let (lo, hi) = (1.9, 1.92);
    let sweep = b.rail_sweep_sampled(&a, &z, [lo, hi]).unwrap();
    let want = rate_by_feet(&b, 1.91, seed(1.91));
    for i in 0..4 {
        let got = sweep[i / 2].slope()[i % 2];
        // the interpolated rails' rate stands off the feet's by the span's cube
        assert!(
            got.lo - 2e-3 <= want[i] && want[i] <= got.hi + 2e-3,
            "{i}: {got:?} {}",
            want[i]
        );
    }
    let cells = b.rail_cells_sampled(&a, &z, [lo, hi]).unwrap();
    for k in 0..=8 {
        let t = lo + (hi - lo) * f64::from(k) / 8.0;
        for (cell, uv) in cells.iter().zip(b.feet_from(t, seed(t)).unwrap().uv) {
            // the rails between the knots stand off the feet by the span's deviation
            let (p, q, d) = (cell.min(), cell.max(), 1e-4);
            assert!(uv.x >= p.x - d && uv.x <= q.x + d, "{t}: {uv:?} {cell:?}");
            assert!(uv.y >= p.y - d && uv.y <= q.y + d, "{t}: {uv:?} {cell:?}");
        }
    }
    let round = corner(knotted(1, 1.0));
    let [a, z] = [0.2, 0.3].map(|t| {
        let s = station::solve(&round, t).unwrap();
        round.rail_knot_sampled(&s, Approach::Above).unwrap()
    });
    assert!(matches!(
        round.rail_span(&a, &z),
        Err(RailError::NoSeries { .. })
    ));
}

/// The bend of [`close_turns`]' spine before, between and after its two knots.
const BENDS: [f64; 3] = [-1.0, 3.0, -2.0];

/// A cubic spine over the corner's edge, `x = 2 (t - 1)`, whose second derivative `y''` takes
/// [`BENDS`] in turn, changing at the double knots 1 and `1 + gap`, the edge's tangent along
/// `x` at 1.
fn close_turns(gap: f64) -> Blend {
    let end = 1.0 + gap;
    // y and y' on each piece, from its value and slope at the knot it starts from
    let at = |[y, dy, ddy]: [f64; 3], h: f64| [y + dy * h + 0.5 * ddy * h * h, dy + ddy * h];
    let mid = [3.0, 0.0, BENDS[1]];
    let [y2, dy2] = at(mid, gap);
    let far = [y2, dy2, BENDS[2]];
    let [y0, dy0] = at([3.0, 0.0, BENDS[0]], -1.0);
    let [y3, dy3] = at(far, 1.0);
    let third = |[y, dy]: [f64; 2], h: f64| y + dy * h / 3.0;
    let points = vec![
        [-2.0, y0, 1.0],
        [-4.0 / 3.0, third([y0, dy0], 1.0), 1.0],
        [-2.0 / 3.0, 3.0, 1.0],
        [2.0 * gap / 3.0, 3.0, 1.0],
        [4.0 * gap / 3.0, third([y2, dy2], -gap), 1.0],
        [2.0 * gap + 2.0 / 3.0, third([y2, dy2], 1.0), 1.0],
        [2.0 * gap + 4.0 / 3.0, third([y3, dy3], -1.0), 1.0],
        [2.0 * gap + 2.0, y3, 1.0],
    ];
    let mut k = vec![0.0; 4];
    k.extend([1.0, 1.0, end, end]);
    k.resize(12, end + 1.0);
    corner(Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, k).unwrap(), points, None).unwrap(),
    )))
}

/// Row PF6732 (t2 1222fE, 2): two knots the feet turn at, closer than the difference's step.
/// A held chamfer's sampled knot (row `PF1992`; its rule is read here on a round's feet, which
/// have a closed form) at either, or between them, reads the rate of the piece it is asked for on
/// both sides, whichever way the march runs, never a probe past the other knot; the spans
/// between them have their own length. The ball of radius 1 on the planes stands at
/// `X = x + (y - 1) y' / x'` along the edge, so at the turns, where `y' = 0` within the gap,
/// `X' = 2 + y''`.
#[test]
fn a_sampled_knot_between_two_close_turns_reads_its_own_piece() {
    let gap = 1.0 / 1_048_576.0;
    let b = close_turns(gap);
    let end = 1.0 + gap;
    let at = |t: f64, side: Approach| {
        let s = station::solve(&b, t).unwrap();
        b.rail_knot_sampled_at_end(&s, side).unwrap()
    };
    let (below, above) = (Approach::Below, Approach::Above);
    for (t, side, bend) in [
        (1.0, below, BENDS[0]),
        (1.0, above, BENDS[1]),
        (1.0 + 0.25 * gap, below, BENDS[1]),
        (1.0 + 0.75 * gap, above, BENDS[1]),
        (end, below, BENDS[1]),
        (end, above, BENDS[2]),
    ] {
        let k = at(t, side);
        let x = super::station_x(k.station().unwrap());
        // the rule a held chamfer's knots are read by
        let near = |u: f64| station::feet_from(&b, u, x).map(|f| super::feet_x(&f));
        let rates = b
            .sampled_dx_by_sides(t, x, side, None, near)
            .unwrap()
            .unwrap();
        for i in [0, 2] {
            let got = rates[i];
            assert!((got - (2.0 + bend)).abs() <= 0.02, "{t} {side:?}: {got}");
        }
        let (_, sides) = b.feet_sides_sampled(t, x, [true, true]).unwrap();
        let want = match t {
            1.0 => [BENDS[0], BENDS[1]],
            _ if t == end => [BENDS[1], BENDS[2]],
            _ => [BENDS[1]; 2],
        };
        for (got, want) in sides.iter().zip(want) {
            assert!((got[0] - (2.0 + want)).abs() <= 0.02, "{t}: {got:?} {want}");
        }
    }
    for (from, to) in [(0.75, 1.0), (1.0, end), (end, end + 0.25)] {
        let (a, z) = (at(from, above), at(to, below));
        let span = b.rail_span_sampled(&a, &z).unwrap();
        let [t0, t1] = span.t();
        assert!(t1 - t0 == to - from && t1 > t0, "{from} {to}");
        let [p, .., q] = span.controls()[0];
        assert!(q.x > p.x, "{from} {to}: {p:?} {q:?}");
    }
}

/// Row PF6732 (t2 1222fE, 2): where the feet of a side asked for are not found its rate is not
/// read, and the other side's is not given in its place. Two turns a rounding apart are one (row
/// PF1992): the side asked for is the piece past both, no piece being between them.
#[test]
fn a_sampled_side_with_no_step_of_its_own_is_not_read() {
    let gap = 1.0 / 1_048_576.0;
    let b = close_turns(gap);
    for (side, sign) in [(Approach::Below, -1.0), (Approach::Above, 1.0)] {
        let other_only = |u: f64| {
            if sign * (u - 1.0) > 0.0 {
                Err(u)
            } else {
                Ok([u; 4])
            }
        };
        assert!(
            b.sampled_dx_by_sides(1.0, [1.0; 4], side, None, other_only)
                .is_err()
        );
        let own_only = |u: f64| {
            if sign * (u - 1.0) < 0.0 {
                Err(u)
            } else {
                Ok([u; 4])
            }
        };
        let got = b
            .sampled_dx_by_sides(1.0, [1.0; 4], side, None, own_only)
            .unwrap()
            .unwrap();
        assert!(got.iter().all(|d| (d - 1.0).abs() < 1e-9), "{got:?}");
    }
    let b = close_turns(f64::EPSILON);
    let end = 1.0 + f64::EPSILON;
    let any = |u: f64| Ok::<_, f64>([u; 4]);
    for (t, side) in [(1.0, Approach::Above), (end, Approach::Below)] {
        let got = b
            .sampled_dx_by_sides(t, [t; 4], side, None, any)
            .unwrap()
            .unwrap();
        assert!(got.iter().all(|d| (d - 1.0).abs() < 1e-9), "{got:?}");
        let sign = if side == Approach::Above { 1.0 } else { -1.0 };
        let other_only = |u: f64| {
            if sign * (u - t) > 0.0 {
                Err(u)
            } else {
                Ok([u; 4])
            }
        };
        assert!(
            b.sampled_dx_by_sides(t, [t; 4], side, None, other_only)
                .is_err()
        );
    }
}

/// Row PF7437: a chamfer held from the edge ([`Size::Chords`]) between a cone and the plane
/// through its axis, along one of the cone's lines. The foot on the cone stands 5 along the
/// cone's section by the plane square to the line, so it turns less about the axis the wider the
/// cone is there. The feet's slope along the edge is the slope of the feet themselves, by
/// differences of fourth order a hundredth apart; the station's series holds the length's chord
/// still, and its slope is off by more than a thousandth.
#[test]
fn a_held_chamfers_feet_jet_is_the_slope_of_its_feet() {
    let half = 0.4_f64;
    let (s, c) = (scx_num::fmath::sin(half), scx_num::fmath::cos(half));
    let x = Vec3::new(1.0, 0.0, 0.0);
    let cone = Cone::new(
        Frame::new(Point3::ORIGIN, UP, x).unwrap(),
        mm(5.0),
        half,
        Sense::Forward,
    )
    .unwrap();
    let wall = plane(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), x);
    let rail = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let b = Blend::new(
        [Surface::Cone(cone), wall].map(|s| Support::new(Arc::new(s), Side::Front, rail.clone())),
        Curve::Line(Line::new(Point3::new(5.0, 0.0, 0.0), Vec3::new(s, 0.0, c)).unwrap()),
        Size::Chords([mm(5.0), mm(1.5)]),
        Section::Chord,
    )
    .unwrap();
    assert!(b.held_along());
    let t = 3.0;
    let r = 5.0 + t * s;
    let seed = [
        // a turn of the cone's `u` is 1, and its `v` is the height
        Point2::new(5.0 / (core::f64::consts::TAU * r), t * c),
        Point2::new(r - 1.5 * c, t * c + 1.5 * s),
    ];
    let feet = |t: f64| {
        let f = b.feet_from(t, seed).unwrap();
        let [p, q] = f.uv;
        ([p.x, p.y, q.x, q.y], f.feet)
    };
    // the wall's foot is 1.5 from the edge's point, square to the edge
    let at = Point3::new(r, 0.0, t * c);
    assert!((feet(t).1[1] - (at + Vec3::new(-c, 0.0, s) * 1.5)).length() < 1e-9);
    let h = 0.01;
    let [a, b1, b2, d] = [-2.0, -1.0, 1.0, 2.0].map(|k| feet(t + k * h).0);
    let (x0, slope) = b.feet_jet(t, seed, Approach::Above).unwrap();
    let ov = station::over_met(&b, scx_num::interval::Ivl::from(t), Approach::Above, x0).unwrap();
    let held = super::feet_coefficients(
        &b,
        scx_num::interval::Ivl::from(t),
        x0,
        &ov,
        Approach::Above,
        2,
    )
    .unwrap();
    let mut off = 0.0_f64;
    for i in 0..4 {
        let want = (a[i] - 8.0 * b1[i] + 8.0 * b2[i] - d[i]) / (12.0 * h);
        assert!(
            (slope[i] - want).abs() < 1e-7,
            "unknown {i}: {} against {want}",
            slope[i]
        );
        off = off.max((held[i][1].mid() - want).abs());
    }
    assert!(off > 1e-3, "the held series: {off}");
}

/// t2 1245C's control: a stored span of 1 whose one coordinate runs from 0 to 0.1 at the rate 1 at
/// both ends turns back between them, its rate -0.35 at the middle, and passes 0.05 three times.
/// The range over the span and over a stretch about its middle hold that wherever the span starts,
/// at `t = 2^21` as at 0, and read either way along; over the ends' stretches it keeps its sign.
#[test]
fn a_stored_spans_reversal_is_in_its_rates_wherever_it_starts() {
    let knot = |t: f64, x: f64, dx: f64| RailKnot {
        station: super::KnotAt::Sampled {
            near: crate::blend::FeetNear {
                t,
                uv: [Point2::new(x, 0.0), Point2::new(0.0, 0.0)],
                feet: [Point3::ORIGIN; 2],
                centre: Point3::ORIGIN,
                offsets: [0.0; 2],
                residual: 0.0,
            },
            seed: [Point2::new(x, 0.0), Point2::new(0.0, 0.0)],
        },
        side: Approach::Above,
        dx: [dx, 0.0, 0.0, 0.0],
        xe: [scx_num::interval::Ivl::from(0.0); 4],
        dxe: [scx_num::interval::Ivl::from(0.0); 4],
        fourth: [0.0; 4],
        rate: 0.0,
        row_rate: 0.0,
        probe_met_knot_line: false,
        sampled: true,
        held: station::Held::Read,
        unsettled: [0.0; 4],
    };
    for from in [0.0, 2_097_152.0, -2_097_153.0] {
        for sign in [1.0, -1.0] {
            // rising from 0 to 0.1, or falling back from 0.1 to 0
            let (x0, x1) = if sign > 0.0 { (0.0, 0.1) } else { (0.1, 0.0) };
            let (a, b) = (knot(from, x0, sign), knot(from + 1.0, x1, sign));
            let fit = |s: f64| super::hermite(&a, &b, from + s)[0] - 0.05;
            let (p, q) = (fit(0.125) * sign, fit(0.875) * sign);
            assert!(
                p > 0.0 && q < 0.0,
                "{from} {sign}: it leaves and comes back"
            );
            let over = |lo: f64, hi: f64| super::rates_between(&a, &b, [from + lo, from + hi])[0];
            let middle = scx_num::interval::Ivl::from(-0.35 * sign);
            for r in [over(0.0, 1.0), over(0.375, 0.625), over(0.5, 0.5)] {
                assert!(
                    r.lo <= middle.lo && middle.hi <= r.hi,
                    "{from} {sign}: {r:?}"
                );
            }
            let whole = over(0.0, 1.0);
            assert!(whole.lo < 0.0 && whole.hi > 0.0, "{from} {sign}: {whole:?}");
            for r in [over(0.0, 0.0625), over(0.9375, 1.0)] {
                let (near, far) = (r.lo * sign, r.hi * sign);
                assert!(near > 0.0 && far > 0.0, "{from} {sign}: {r:?}");
            }
        }
    }
}

/// The round of radius 1 along the x axis between [`quadratic_creased_floor`] (`d = 1/4`:
/// creases at `u = 0` and `1/4`) and the plane `y = 0`.
fn over_two_creases() -> Blend {
    over_two_creases_from(0.0, false)
}

/// [`over_two_creases`] on [`quadratic_creased_floor_from`]`(1/4, h, twice)`.
fn over_two_creases_from(h: f64, twice: bool) -> Blend {
    let spine = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let wall = plane(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let floor = quadratic_creased_floor_from(0.25, h, twice);
    blend([floor, wall], spine, 1.0)
}

/// Row PF6126: the crease a sampled step ends at is the first one on its way, in either
/// direction, not one the step starts on, one it does not reach, or a line of a support with
/// none. A foot starts on a line where it stands by it within `1e-9` of the span beside it
/// (here `1/4` wide) or its own uncertainty; the station at `t` here has its foot at `u = t`,
/// so a foot `5e-10` past the line stands off it at `t = 5e-10`, where it is settled, and on it at
/// `t = -1e-9`, where Newton's next step, `1.5e-9`, takes it over the line.
#[test]
fn a_step_meets_the_first_crease_on_its_way() {
    let b = over_two_creases();
    let at = |t: f64, from: f64, to: f64| {
        b.crease_between([t, t], [from, 1.0, t, -1.0], [to, 1.0, t, -1.0], None, 1e-5)
    };
    let run = |from: f64, to: f64| at(from, from, to);
    assert_eq!(run(-0.5, 0.75), Some((0, 0.0)));
    assert_eq!(run(0.75, -0.5), Some((0, 0.25)));
    assert_eq!(run(-0.5, 0.0), Some((0, 0.0)), "ends on it");
    for on in [0.0, 2e-10, -2e-10] {
        assert_eq!(run(on, 0.75), Some((0, 0.25)), "starts on the first: {on}");
        assert_eq!(run(on, -0.5), None, "leaves the first back: {on}");
    }
    assert_eq!(run(5e-10, -0.5), Some((0, 0.0)), "starts past it");
    assert_eq!(
        at(-1e-9, 5e-10, -0.5),
        None,
        "starts on it for all it is settled"
    );
    assert_eq!(run(-5e-9, 0.75), Some((0, 0.0)), "starts short of it");
    assert_eq!(run(0.0625, 0.1875), None, "between the two");
    assert_eq!(run(0.5, 0.5), None, "no way");
    // the floor's other direction and the plane have no crease
    assert_eq!(
        b.crease_between(
            [0.5, 0.5],
            [0.5, -0.5, -3.0, -3.0],
            [0.5, 1.5, 3.0, 3.0],
            None,
            1e-5
        ),
        None
    );
    for (u, on) in [(0.0, true), (0.25, true), (1e-6, false), (0.125, false)] {
        assert_eq!(b.on_crease(u, [u, 1.0, u, -1.0]), on, "{u}");
    }
}

/// Row PF6126: a sampled knot on a support's crease has each side's own rate. The floor's
/// foot runs at `du/dt = 1` over its flat span `[0, 1/4]` and at `1/2` just outside
/// ([`a_stations_sides_stop_at_a_quadratic_supports_simple_knots`]), so at `u = 0` it is
/// `1/2` read from below and `1` from above, and at `u = 1/4` the other way round; the
/// difference across the crease read `3/4` at both. [`Blend::rail_knot_across`] reads the
/// other side.
#[test]
fn a_sampled_knot_on_a_crease_has_a_rate_per_side() {
    let b = over_two_creases();
    for (t, rates) in [(0.0, [0.5, 1.0]), (0.25, [1.0, 0.5])] {
        let seed = [Point2::new(t, 1.0), Point2::new(t, -1.0)];
        for (side, other, [want, across]) in [
            (Approach::Below, Approach::Above, rates),
            (Approach::Above, Approach::Below, [rates[1], rates[0]]),
        ] {
            let k = b.rail_knot_sampled_from(t, seed, side).unwrap().unwrap();
            assert!((k.x()[0] - t).abs() < 1e-12, "{t}: {:?}", k.x());
            let far = b.rail_knot_across(&k).unwrap();
            assert_eq!(far.side(), other, "{t}");
            for (k, want) in [(&k, want), (&far, across)] {
                for (got, want) in k.velocity().iter().zip([want, 0.0, 1.0, 0.0]) {
                    assert!(
                        (got - want).abs() < 1e-8,
                        "{t} {side:?}: {:?}",
                        k.velocity()
                    );
                }
            }
        }
    }
}

/// t2 1221zzXC: the line a foot stands on does not depend on where the parameter starts. With
/// every `u` knot of [`over_two_creases`] and the foot's seed moved by `h`, the pin's margin
/// `1e-9 (1 + |k|)` grows past the flat span (to `1` at `h = 1e9`): a station well inside the
/// span read the rate across the nearer line (`1/2`, not `1`), and no crease was found on a
/// step's way. The rates and the lines are the unmoved support's, in either direction, with
/// the line at `h` a simple knot or put in twice.
#[test]
fn a_foots_line_is_the_same_wherever_its_parameter_starts() {
    use Approach::{Above, Below};
    for h in [0.0, 1.0, 1e6, 1e9, -1e9] {
        for twice in [false, true] {
            let b = over_two_creases_from(h, twice);
            let what = format!("h {h} twice {twice}");
            let rate = |t: f64, side| {
                let seed = [Point2::new(h + t, 1.0), Point2::new(t, -1.0)];
                let k = b.rail_knot_sampled_from(t, seed, side).unwrap().unwrap();
                k.velocity()[0]
            };
            for (t, side, want) in [
                // inside the flat span, by either line
                (0.0625, Below, 1.0),
                (0.0625, Above, 1.0),
                (0.1875, Below, 1.0),
                (0.1875, Above, 1.0),
                // on each line, each side its own piece's
                (0.0, Below, 0.5),
                (0.0, Above, 1.0),
                (0.25, Below, 1.0),
                (0.25, Above, 0.5),
            ] {
                let got = rate(t, side);
                assert!((got - want).abs() < 1e-6, "{what} t {t} {side:?}: {got}");
            }
            let run = |from: f64, to: f64| {
                b.crease_between(
                    [from, to],
                    [h + from, 1.0, from, -1.0],
                    [h + to, 1.0, to, -1.0],
                    None,
                    1e-5,
                )
            };
            for (from, to, want) in [
                (0.125, 0.5, Some(0.25)),
                (0.125, -0.5, Some(0.0)),
                (0.0625, 0.1875, None),
                (0.0, 0.5, Some(0.25)),
                (0.0, -0.5, None),
                (0.25, -0.5, Some(0.0)),
                (0.25, 0.5, None),
                (-0.5, 0.5, Some(0.0)),
            ] {
                let want = want.map(|k| (0, h + k));
                assert_eq!(run(from, to), want, "{what} {from} to {to}");
            }
        }
    }
}

/// Row PF9706 (t2 1322K): a rail along its support's crease, the equator of a ball's net of 10 whose
/// flat cut 3 below is rounded by 3. The rate across the line is a rounding, which falls out of both
/// pieces at some stations. A sampled rail takes it there; held to the terms summed, as where its
/// sign picks the piece a proof is made on, it is no rate. Where both take one the two are one rate
/// to the rounding alone: they may be read on different pieces, the rate across the line then of the
/// other sign, so the wider scale may not stand in for the narrower where that sign is used.
#[test]
fn a_rate_along_a_crease_is_taken_for_a_sampled_rail_alone() {
    let whole = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ball = crate::Sphere::new(Frame::WORLD, mm(10.0), Sense::Forward).map(Surface::from);
    let ball = ball.unwrap().to_nurbs(&whole).unwrap();
    let flat = Point3::new(0.0, 0.0, -3.0);
    let rim = Circle::new(
        Frame::new(flat, UP, Vec3::X).unwrap(),
        mm(91.0_f64.sqrt()),
        Sense::Forward,
    );
    let rail = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let supports = [
        (Surface::Nurbs(Arc::new(ball)), Side::Back),
        (plane(flat, UP, Vec3::X), Side::Front),
    ]
    .map(|(s, side)| Support::new(Arc::new(s), side, rail.clone()));
    let spine = Curve::Circle(rim.unwrap());
    let b = Blend::new(supports, spine, Size::Constant(mm(3.0)), Section::Circle).unwrap();
    let mut refused = 0;
    for i in 1..200 {
        let t = 0.03 * f64::from(i);
        let (c, s) = (7.0 * scx_num::fmath::cos(t), 7.0 * scx_num::fmath::sin(t));
        let near = [
            Point2::new(t / core::f64::consts::TAU, 0.5),
            Point2::new(c, s),
        ];
        let f = b.feet_from(t, near).unwrap().uv;
        let x = [f[0].x, f[0].y, f[1].x, f[1].y];
        let rate = |a| b.sampled_rate(a, t, x, Approach::Above);
        let taken = rate(Allowance::Evaluated).unwrap();
        let off = (taken[2] + s).abs().max((taken[3] - c).abs());
        assert!(taken[1].abs() < 1e-12 && off < 1e-9, "{t}: {taken:?}");
        match rate(Allowance::Summed) {
            Some(r) => assert!(
                r.iter().zip(taken).all(|(r, k)| (r - k).abs() < 1e-12),
                "{t}: {r:?} {taken:?}"
            ),
            None => refused += 1,
        }
    }
    assert!(refused > 0);
}

/// t2 1221zzXC: an end of a support's domain is no line of it: the end span's polynomial runs
/// on past it, so a foot there has the one rate, the incident span's, read from either side,
/// and a step over the end meets no crease there.
#[test]
fn a_foot_at_its_domains_end_has_the_end_spans_rate() {
    let b = over_two_creases();
    let feet = |t: f64, u: f64| {
        let f = b
            .feet_from(t, [Point2::new(u, 1.0), Point2::new(u, -1.0)])
            .unwrap();
        [f.uv[0].x, f.uv[0].y, f.uv[1].x, f.uv[1].y]
    };
    for end in [-1.0, 1.0] {
        // the station whose foot is at the end, by the secant
        let (mut t0, mut t1) = (1.2 * end, 1.4 * end);
        let (mut g0, mut g1) = (feet(t0, end)[0] - end, feet(t1, end)[0] - end);
        for _ in 0..20 {
            if g1 == g0 || g1.abs() < 1e-14 {
                break;
            }
            let t = t1 - g1 * (t1 - t0) / (g1 - g0);
            (t0, g0, t1, g1) = (t1, g1, t, feet(t, end)[0] - end);
        }
        let x = feet(t1, end);
        assert!((x[0] - end).abs() < 1e-12, "{end}: {x:?}");
        let d = 1e-5;
        let (lo, hi) = (feet(t1 - d, end), feet(t1 + d, end));
        let want = (hi[0] - lo[0]) / (2.0 * d);
        let below = b
            .sampled_rate(Allowance::Evaluated, t1, x, Approach::Below)
            .unwrap();
        let above = b
            .sampled_rate(Allowance::Evaluated, t1, x, Approach::Above)
            .unwrap();
        assert_eq!(below, above, "{end}");
        assert!((below[0] - want).abs() < 1e-6, "{end}: {below:?} {want}");
        assert!(!b.on_crease(t1, x), "{end}");
        let on = |u: f64| [u, x[1], x[2], x[3]];
        let out = b.crease_between([t1, t1], on(end), on(1.5 * end), None, 1e-5);
        assert_eq!(out, None, "{end}");
    }
}

/// The feet of [`over_two_creases_from`]`(h, false)`'s station at `t`, both sides read, with a
/// contact naming the line at `h + k` in its window, if any.
fn sides_over_two_creases(
    h: f64,
    t: f64,
    named: Option<f64>,
) -> Result<super::StationSides, super::StationError> {
    let contact = named.map(|k| super::Contact {
        unknown: 0,
        knot: h + k,
        window: [-1.0, 1.0],
    });
    let seed = [Point2::new(h + t, 1.0), Point2::new(t, -1.0)];
    over_two_creases_from(h, false).feet_sides_bounded(t, seed, [true, true], contact)
}

/// Row PF6126 (review 1222aA): a contact names a line for its unknown and no more. With the
/// parameter started at `1e9` the pin's margin about a knot is 1, so both creases, `1/4` apart,
/// are within it wherever the foot stands between or on them; the farther one named in the
/// window, the foot is read on its own piece or refused, never on the named line's.
#[test]
fn a_farther_line_named_in_the_window_is_not_the_foots() {
    for h in [0.0, 1e6, 1e9, -1e9] {
        for (t, named, want) in [
            // in the flat span, by the line that is not named
            (0.0625, 0.25, [1.0, 1.0]),
            (0.1875, 0.0, [1.0, 1.0]),
            // on the line that is not named
            (0.0, 0.25, [0.5, 1.0]),
            (0.25, 0.0, [1.0, 0.5]),
        ] {
            let what = format!("h {h} t {t} named {named}");
            match sides_over_two_creases(h, t, Some(named)) {
                Ok(s) => {
                    assert!((s.x[0] - (h + t)).abs() <= 1e-6, "{what}: {:?}", s.x);
                    for (side, want) in s.sides.iter().zip(want) {
                        assert!((side[0] - want).abs() < 1e-6, "{what}: {:?}", s.sides);
                    }
                }
                Err(e) => {
                    // only where the line the foot stands on is not the one named
                    assert!(t == 0.0 || t == 0.25, "{what}: {e:?}");
                    assert!(
                        matches!(e, super::StationError::SideOffPiece { .. }),
                        "{what}: {e:?}"
                    );
                }
            }
        }
    }
}

/// Row PF6126 (review 1222aA): a foot is held on a line only where its enclosure meets the
/// line, though at `1e9` the pin's margin of 1 holds the line throughout. The foot 0 to 64 units
/// in the last place off the crease, on either side: on it, held; a few units off, held with
/// `moved` covering the distance, read on its own piece on both sides, or refused, as the
/// rounding falls; well off, never held. (Below the crease every odd distance is refused, to 64
/// at least: a refusal the margin causes, not a wrong side.)
#[test]
fn a_foot_whose_enclosure_just_excludes_the_line_is_not_held_on_it() {
    let h = 1e9_f64;
    let ulp = h.next_up() - h;
    let near = |a: f64, b: f64| (a - b).abs() < 1e-5;
    for (sign, own) in [(1.0, 1.0), (-1.0, 0.5)] {
        // per distance: held, own piece, refused, or a wrong answer
        let read: String = (0..=64_u32)
            .map(|n| {
                let t = sign * f64::from(n) * ulp;
                match sides_over_two_creases(h, t, None) {
                    Ok(s) => {
                        let [below, above] = s.sides.map(|x| x[0]);
                        if near(below, own) && near(above, own) {
                            'o'
                        } else if near(below, 0.5) && near(above, 1.0) && s.moved[0] >= t.abs() {
                            'h'
                        } else {
                            'X'
                        }
                    }
                    Err(super::StationError::SideOffPiece { .. }) => 'r',
                    Err(_) => 'X',
                }
            })
            .collect();
        assert!(!read.contains('X'), "{sign}: {read}");
        assert!(read.starts_with('h'), "{sign}: {read}");
        let far: Vec<char> = read.chars().skip(33).collect();
        assert!(!far.contains(&'h'), "{sign}: {read}");
        let told = far.iter().filter(|&&c| c == 'o').count();
        assert!(told >= 16, "{sign}: {read}");
    }
}

/// The ridge `z = -s |x|` on a degree-2 wall, `u` knots scaled by `h`, a round of radius 1
/// to it and the plane `y = 0` along the spine `(t, 1, 1)`; the wall, the plane and the
/// spine all moved by `dy` in `y` (their parameters unchanged), and where `lift` is set the
/// wall closed into a ring of period `8` along `u` (its rows on past `x = 1.5` back under to
/// `x = -2`, the ridge's span unchanged), the line and the seed read `lift` periods on.
struct Ridge {
    s: f64,
    h: f64,
    dy: f64,
    lift: Option<f64>,
    /// In place of the ridge, a wall `z = 0` over `x` in `[-2, 2]` closed into a ring of
    /// period 8 whose seam is at `x = 0` (`u = 0`, `8`, `x = u` on the copy past it), the line
    /// read at `u = 8`: a line the support turns across (multiplicity 3) where the rail runs
    /// on smoothly, as a closed rail's foot meets its support's seam.
    seam: bool,
}

impl Ridge {
    const fn new(s: f64, h: f64) -> Self {
        Self {
            s,
            h,
            dy: 0.0,
            lift: None,
            seam: false,
        }
    }

    /// The sampled joint over `[t0, t1]` across the ridge's line, from the near foot
    /// `u = h (t0 + s / q)` ([`Blend::rail_joint_sampled`]).
    fn joint(&self, t0: f64, t1: f64) -> Result<Option<RailJoint>, super::JointRefused> {
        let Self {
            s,
            h,
            dy,
            lift,
            seam,
        } = *self;
        let z = |x: f64| -s * x.abs();
        let mut rows = vec![
            [-2.0, z(-2.0)],
            [-1.0, z(-1.0)],
            [0.0, 0.0],
            [1.0, z(1.0)],
            [1.5, z(1.5)],
        ];
        let mut knots = vec![-2.0, -2.0, -2.0, 0.0, 0.0, 2.0, 2.0, 2.0];
        if seam {
            rows = vec![
                [0.0, 0.0],
                [1.0, 0.0],
                [2.0, 0.0],
                [2.0, -1.5],
                [0.0, -1.5],
                [-2.0, -1.5],
                [-2.0, 0.0],
                [-1.0, 0.0],
                [0.0, 0.0],
            ];
            knots = vec![0.0, 0.0, 0.0, 2.0, 2.0, 4.0, 4.0, 6.0, 6.0, 8.0, 8.0, 8.0];
        } else if lift.is_some() {
            rows.extend([[1.5, -3.0], [-0.25, -3.0], [-2.0, -3.0], [-2.0, z(-2.0)]]);
            knots = vec![
                -2.0, -2.0, -2.0, 0.0, 0.0, 2.0, 2.0, 4.0, 4.0, 6.0, 6.0, 6.0,
            ];
        }
        let n = rows.len();
        let points = rows
            .into_iter()
            .flat_map(|[x, z]| [-1.0, 4.0].map(|y| [x, y + dy, z]))
            .collect();
        let ku = KnotVector::new(2, knots.into_iter().map(|k| h * k).collect()).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut wall = NurbsSurface::new(ku, kv, Net::new(n, 2, points).unwrap(), None).unwrap();
        if seam || lift.is_some() {
            wall = wall.with_period(ParamAxis::U).unwrap();
        }
        let shift = if seam {
            8.0 * h
        } else {
            lift.map_or(0.0, |k| k * 8.0 * h)
        };
        let spine = Curve::Line(
            Line::new(Point3::new(0.0, 1.0 + dy, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
        );
        let b = blend(
            [
                Surface::Nurbs(Arc::new(wall)),
                plane(
                    Point3::new(0.0, dy, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(1.0, 0.0, 0.0),
                ),
            ],
            spine,
            1.0,
        );
        let line = KnotLine {
            support: 0,
            axis: ParamAxis::U,
            knot: shift,
        };
        let q = (1.0 + s * s).sqrt();
        let from = b
            .rail_knot_sampled_from(
                t0,
                [
                    Point2::new(h * (t0 + s / q) + shift, 0.4),
                    Point2::new(t0, -1.0),
                ],
                Approach::Above,
            )
            .unwrap()
            .unwrap();
        b.rail_joint_sampled(line, &from, None, t1, None, 1e-5)
    }
}

/// t2 1220zzL8 3: a ridge crossing is read on the parameters, wherever the model stands. The
/// ridge `s = 0.0004` stepped from `-0.01` to `0.00045` crosses its line (the far foot about
/// `5e-5` past it); moved `1e5` along `y`, wall, spine and plane together, it is the same
/// ridge, where a margin read in model units (`1e-9 (1 + |p|)` of the far foot's point) put
/// that step on the line and gave no joint.
#[test]
fn a_ridge_crossing_is_the_same_moved_far_from_the_origin() {
    let s = 0.0004_f64;
    let q = (1.0 + s * s).sqrt();
    for dy in [0.0, 1e5] {
        let j = Ridge {
            dy,
            ..Ridge::new(s, 1.0)
        }
        .joint(-0.01, 0.00045)
        .unwrap()
        .unwrap_or_else(|| panic!("{dy}: no joint"));
        let super::JointContact::Ridge { near, far } = j.contact else {
            panic!("{dy}: {:?}", j.contact);
        };
        assert!((near + s / q).abs() <= 1e-9, "{dy}: {near}");
        assert!((far - s / q).abs() <= 1e-9, "{dy}: {far}");
    }
}

/// t2 1220zzL8 2: the ridge's kink on a wall closed into a ring is the same turn on every
/// copy: read on the line a period on or back, with the foot there, it is the same joint as
/// on the net's own chart, its knot's coordinate on that copy (the turn was counted at the
/// lifted knot, which the net's knots do not hold, and no joint was made).
#[test]
fn a_kink_of_a_closed_support_turns_on_every_copy() {
    let s = 0.0004_f64;
    let q = (1.0 + s * s).sqrt();
    for lift in [0.0, 1.0, -1.0] {
        let j = Ridge {
            lift: Some(lift),
            ..Ridge::new(s, 1.0)
        }
        .joint(-0.01, 0.01)
        .unwrap()
        .unwrap_or_else(|| panic!("{lift}: no joint"));
        let super::JointContact::Ridge { near, far } = j.contact else {
            panic!("{lift}: {:?}", j.contact);
        };
        assert!((near + s / q).abs() <= 1e-12, "{lift}: {near}");
        assert!((far - s / q).abs() <= 1e-12, "{lift}: {far}");
        // the march's coordinate stays on the copy it reads
        let foot = j.near_knot.x()[0];
        assert!((foot - 8.0 * lift).abs() <= 1e-12, "{lift}: {foot}");
    }
}

/// #2399: a round of 1.25 between a flat and a cone that lean toward each other. Their edge is a
/// hyperbola with an axis of 98 m, whose parameter runs over 0.0073 along the whole of it. A knot's
/// rate is read over 1/1024 of that parameter, a seventh of the edge, where the cone's normal has no
/// useful enclosure: past the edge's middle it asked for steps that fell to 1e-12. Over a shorter
/// span the test passes, and the step it gives is proved, wherever the cone's seam lies.
#[test]
fn a_rate_is_read_again_over_a_span_its_test_passes_on() {
    let (s, c) = (0.400_793_842_001_741_5, 0.916_168_268_503_926_7);
    let normal = Vec3::new(c, 0.0, s);
    let flat = plane(
        Point3::new(12.124_56, 0.0, 0.0),
        normal,
        Vec3::new(0.0, 1.0, 0.0),
    );
    let axes = Frame::new(
        Point3::new(-39_538.699_349_417, 0.0, 90_408.599_288_900),
        normal,
        Vec3::new(s, 0.0, -c),
    );
    let axis = [98_643.636_816_96, 481.927_781_743_4].map(mm);
    let edge = Hyperbola::new(axes.unwrap(), axis[0], axis[1], Sense::Forward);
    let edge = Curve::Hyperbola(edge.unwrap());
    let rail = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let mut crept = 0;
    for seam in [-0.4_f64, 0.4, 1.4, 2.7298, 0.0] {
        let x = Vec3::new(scx_num::fmath::cos(seam), scx_num::fmath::sin(seam), 0.0);
        let cone = Cone::new(
            Frame::new(Point3::ORIGIN, UP, x).unwrap(),
            mm(18.0),
            scx_num::fmath::atan(-14.0 / 32.0),
            Sense::Forward,
        );
        let supports = [flat.clone(), Surface::Cone(cone.unwrap())]
            .map(|s| Support::new(Arc::new(s), Side::Back, rail.clone()));
        let size = Size::Constant(mm(1.25));
        let b = Blend::new(supports, edge.clone(), size, Section::Circle).unwrap();
        // the feet at 0.00606, where the march stalled
        let turn = (2.7298 - seam) / core::f64::consts::TAU;
        let seed = [Point2::new(1.227, 34.40), Point2::new(turn, 31.518)];
        for t in [0.005_9, 0.006_06, 0.006_2] {
            let k = knot(&b, t, seed, Approach::Above);
            let mut reads = 0_u32;
            let shorter = b.rate_shorter(&k, || {
                reads += 1;
                Ok::<_, u32>(())
            });
            let (over, shorter) = (k.rate(), shorter.unwrap());
            // paid before each read, and ended by the payment that is refused
            let mut left = reads;
            let cut = b.rate_shorter(&k, || {
                left -= 1;
                if left == 0 { Err(reads) } else { Ok(()) }
            });
            assert!(reads == 0 || cut == Err(reads), "{seam} {t}: {cut:?}");
            assert!(shorter <= over, "{seam} {t}: {shorter:e} {over:e}");
            // the march's aim, 0.15 of a contraction
            let step = 0.15 / shorter;
            assert!(step > 1e-6, "{seam} {t}: {step:e} for {:e}", 0.15 / over);
            let next = b.rail_knot(
                &b.station_from(t + step, b.seed_toward(&k, t + step))
                    .unwrap(),
                Approach::Below,
            );
            let span = b.rail_span(&k, &next.unwrap());
            assert!(span.is_ok(), "{seam} {t}: {span:?}");
            crept += u32::from(0.15 / over < 1e-6);
        }
    }
    assert!(crept > 0, "the knots' own rates ask for no such step");
}

/// Issue 2892: a wall `z = -s |x|`, its `u = x` up to the line `x = 0`, whose piece past the line
/// runs on over it only to `x = -a^2 / (4 b)` (`x = a u + b u^2`; `u` less [`COUNTED`]): from `-0.01` that piece has no
/// station. The refusal says so and names half the way to the line from that one failed solve: two
/// pieces are cut, whatever the number of spans across. Nearer than the fold the step is joined,
/// and a step whose far end alone has no station names no shorter one.
#[test]
fn a_far_piece_without_a_station_at_the_start_is_cut_once() {
    let (s, a, b) = (1e-6, 0.01, 1.0);
    for spans in [1_u32, 4, 16, 64] {
        let rows = [-1.0, -0.5, 0.0, 0.5 * a, a + b];
        let points = (rows.iter())
            .flat_map(|x| {
                (0..=spans).map(move |k| {
                    [
                        *x,
                        -1.0 + 5.0 * f64::from(k) / f64::from(spans),
                        -s * x.abs(),
                    ]
                })
            })
            .collect();
        let ku = [-1.0, -1.0, -1.0, 0.0, 0.0, 1.0, 1.0, 1.0].map(|u| u + COUNTED);
        let ku = KnotVector::new(2, ku.to_vec()).unwrap();
        let mut kv: Vec<f64> = (0..=spans).map(f64::from).collect();
        kv.insert(0, 0.0);
        kv.push(f64::from(spans));
        let kv = KnotVector::new(1, kv).unwrap();
        let net = Net::new(5, spans as usize + 1, points).unwrap();
        let wall = NurbsSurface::new(ku, kv, net, None).unwrap();
        let (ridge, line, _) = ridge_round(s);
        let line = KnotLine {
            knot: COUNTED,
            ..line
        };
        let [_, floor] = ridge.supports().clone();
        let wall = Support::new(
            Arc::new(Surface::Nurbs(Arc::new(wall))),
            ridge.supports()[0].side(),
            ridge.supports()[0].rail().clone(),
        );
        let (spine, size) = (ridge.spine().clone(), ridge.size().clone());
        let round = Blend::new([wall, floor], spine, size, ridge.section()).unwrap();
        let v = 0.4 * f64::from(spans);
        let at = |t: f64| {
            let seed = [Point2::new(t + COUNTED, v), Point2::new(t, -1.0)];
            knot(&round, t, seed, Approach::Above)
        };
        let ask = |t0: f64| {
            CUTS.store(0, Ordering::Relaxed);
            let got = round.rail_joint_sampled(line, &at(t0), None, 0.01, None, 1e-5);
            (got, CUTS.load(Ordering::Relaxed))
        };
        let (got, cut) = ask(-0.01);
        let refused = got.unwrap_err();
        let t = [-0.01, 0.01];
        assert_eq!(refused.cause, RailError::KnotLine { t }, "{spans}");
        let nearer = refused.nearer.unwrap();
        assert!((nearer + 0.005).abs() < 2.0 * s, "{spans}: {nearer}");
        assert_eq!(cut, 2, "{spans}");
        let (got, cut) = ask(-10.0 * s);
        assert!(matches!(got, Ok(Some(_))), "{spans}: {got:?}");
        assert_eq!(cut, 2, "{spans}");
    }
}
