// Written for solidcorex. Apache-2.0.
//! Row `PF5548`: the rim two faces meet in has the faces' own direction and curvature between
//! the places it is written at, as measured there.

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

use super::{Rim, RimError, RimOff, rim};
use crate::{Cone, Cylinder, Plane, Surface, Torus};

fn bezier<const D: usize>(points: Vec<[f64; D]>, over: [f64; 2]) -> Arc<NurbsCurve<D>> {
    let p = points.len() - 1;
    let mut knots = vec![over[0]; p + 1];
    knots.extend(vec![over[1]; p + 1]);
    Arc::new(NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points, None).unwrap())
}

fn made(faces: [(&Surface, &Curve2); 2], own: &NurbsCurve<3>, over: [f64; 2], aim: RimOff) -> Rim {
    rim(
        faces,
        own,
        Extent1d::new(over[0], over[1]).unwrap(),
        aim,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn curvature(c: &NurbsCurve<3>, t: f64) -> Vec3 {
    let j = Curve::Nurbs(Arc::new(c.clone())).jet::<2>(t, Approach::Above);
    let [d, dd] = j.d;
    let v2 = d.dot(d);
    (dd - d * (dd.dot(d) / v2)) * (1.0 / v2)
}

/// t2 1222rP: `z = 0` and `y = 64 e u^3 (1 - u)^3`, `u = x / h`. The faces meet in a curve whose
/// point and first two derivatives at both ends are the straight line's, and which bends by
/// `24 e / h^2` at the middle, though the line is within `e` of both faces all along.
#[test]
fn a_bend_the_ends_do_not_show_is_found_between_them() {
    let h = 2.0;
    for e in [1e-6, -1e-6] {
        let floor = Surface::Plane(Plane::new(Frame::WORLD));
        let points: Vec<[f64; 3]> = (0..=6)
            .flat_map(|i| {
                let y = if i == 3 { 64.0 * e / 20.0 } else { 0.0 };
                let x = h * f64::from(i) / 6.0;
                [[x, y, -1.0], [x, y, 1.0]]
            })
            .collect();
        let ku = KnotVector::new(6, [vec![0.0; 7], vec![h; 7]].concat()).unwrap();
        let kv = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
        let wall = Surface::Nurbs(Arc::new(
            NurbsSurface::new(ku, kv, Net::new(7, 2, points).unwrap(), None).unwrap(),
        ));
        let own = bezier(vec![[0.0; 3], [h, 0.0, 0.0]], [0.0, h]);
        let along = Curve2::Nurbs(bezier(vec![[0.0; 2], [h, 0.0]], [0.0, h]));
        let aim = RimOff {
            off: 1e-9,
            turn: 1e-9,
            bend: 1e-9,
        };
        let r = made([(&floor, &along), (&wall, &along)], &own, [0.0, h], aim);
        assert!(r.off.bend <= aim.bend, "{:?}", r.off);
        // the ends alone would leave the line, off by the whole of it
        let want = -24.0 * e / (h * h);
        let k = curvature(&r.curve, 0.5 * h);
        assert!((k.y - want).abs() <= 2.0 * aim.bend, "{} {want}", k.y);
        assert!(want.abs() > 1000.0 * aim.bend);
        assert!(
            r.moved >= 0.99 * e.abs() && r.moved < 2.0 * e.abs(),
            "{}",
            r.moved
        );
    }
}

/// The half turn of the hole over the round.
const HALF: [f64; 2] = [0.5 * core::f64::consts::PI, 1.5 * core::f64::consts::PI];

const AIM: RimOff = RimOff {
    off: 1e-8,
    turn: 1e-8,
    bend: 1e-9,
};

/// The rim of a hole of 5 through a round of 10, tangent to the flat on the hole's axis: on the
/// round it is `z = sqrt(100 - x^2)`, `x = 5 cos a` from the hole's axis, and curves by `1/10`
/// downwards where it leaves the flat (its square there: `x'^2 = 25`, `z'' = -5 / 2`).
/// The hole's axis is at `x = off`, and the round's axis starts at `y = -along`. The edge's knot
/// at the hole's quarter turn, the middle, is `past` it.
fn hole_through_a_round(off: f64, along: f64, past: f64, aim: RimOff) -> (NurbsCurve<3>, Rim) {
    hole_through_a_round_over(off, along, past, aim, HALF)
}

/// [`hole_through_a_round`], its rim written over a part of the half turn.
fn hole_through_a_round_over(
    off: f64,
    along: f64,
    past: f64,
    aim: RimOff,
    over: [f64; 2],
) -> (NurbsCurve<3>, Rim) {
    let mm = Length::from_mm;
    let z = Vec3::new(0.0, 0.0, 1.0);
    let up = Frame::new(Point3::new(off, 0.0, 0.0), z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let hole = Surface::Cylinder(Cylinder::new(up, mm(5.0), Sense::Forward).unwrap());
    let axis = Frame::new(Point3::new(off, -along, 0.0), Vec3::new(0.0, 1.0, 0.0), z).unwrap();
    let round = Surface::Cylinder(Cylinder::new(axis, mm(10.0), Sense::Forward).unwrap());
    let [from, to] = HALF;
    let n = 24;
    let ts: Vec<f64> = (0..=n)
        .map(|k| {
            let t = from + (to - from) * f64::from(k) / f64::from(n);
            if 2 * k == n { t + past } else { t }
        })
        .collect();
    let points: Vec<[f64; 3]> = ts
        .iter()
        .map(|&a| {
            let (s, c) = (fmath::sin(a), fmath::cos(a));
            [off + 5.0 * c, 5.0 * s, (100.0 - 25.0 * c * c).sqrt()]
        })
        .collect();
    let ends = End::Point;
    let own = interpolate(&points, &ts, 3, &ends, &ends)
        .unwrap()
        .into_curve()
        .unwrap();
    let on = |s: &Surface| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut near: Option<Point2> = None;
        let uv: Vec<[f64; 2]> = points
            .iter()
            .map(|&[x, y, z]| {
                let at = s
                    .invert(Point3::new(x, y, z), near, None, &mut budget, &stop)
                    .unwrap()
                    .foot()
                    .at;
                // the period's turn nearest the last
                let turn = core::f64::consts::TAU;
                let u = near.map_or(at.x, |n| at.x - ((at.x - n.x) / turn).round() * turn);
                near = Some(Point2::new(u, at.y));
                [u, at.y]
            })
            .collect();
        let c = interpolate(&uv, &ts, 3, &End::Point, &End::Point).unwrap();
        Curve2::Nurbs(Arc::new(c.into_curve().unwrap()))
    };
    let (a, b) = (on(&hole), on(&round));
    let r = made([(&hole, &a), (&round, &b)], &own, over, aim);
    (own, r)
}

#[test]
fn the_foot_on_a_hole_s_wall_stops_at_the_round_s_own_radius_and_turns_back_past_it() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let ([from, to], aim) = (HALF, AIM);
    let (own, r) = hole_through_a_round(0.0, 0.0, 0.0, AIM);
    // the fitted curve's own bend is far off at the end
    assert!((curvature(&own, from).z + 0.1).abs() > 1e-4);
    let bend = |t: f64| {
        // in the plane of the foot, down the hole's wall
        let c = Curve::Nurbs(Arc::clone(&r.curve));
        let [d, _] = c.jet::<2>(t, Approach::Above).d;
        let d = d * (1.0 / d.length());
        let down = z - d * d.z;
        -curvature(&r.curve, t).dot(down * (1.0 / down.length()))
    };
    // at both ends 1/10, so the foot at 10 stands still there and at 10.0001 it goes back, by
    // more than all the bound allows
    for t in [from, to] {
        assert!((bend(t) - 0.1).abs() <= 2.0 * aim.bend, "{t}: {}", bend(t));
        assert!(1.0 - 10.0001 * bend(t) + 10.0001 * r.off.bend < 0.0);
        assert!(1.0 - 9.9999 * bend(t) - 9.9999 * r.off.bend > 0.0);
    }
    // between them less, so the foot at 10 goes forward
    for k in 1..400 {
        let t = from + (to - from) * f64::from(k) / 400.0;
        let c = fmath::cos(t);
        assert!(bend(t) < 0.1 + 2.0 * aim.bend, "{t}: {}", bend(t));
        if c < -0.05 {
            assert!(1.0 - 10.0 * (bend(t) + r.off.bend) > 0.0, "{t}");
        }
    }
}

/// The same rim 100 m from the origin, and with the round's own origin 100 m down its axis, where
/// a point or a parameter is stored to 1.5e-11 and what that comes to in a span's second
/// derivative is over the aim: read in a frame near it, it is written on the same places within
/// the same aim, at the same points moved.
#[test]
fn a_rim_far_from_the_origin_is_the_one_near_it() {
    let near = hole_through_a_round(0.0, 0.0, 0.0, AIM).1;
    for (off, along) in [(1e5, 0.0), (0.0, 1e5), (1e5, 1e5)] {
        let far = hole_through_a_round(off, along, 0.0, AIM).1;
        let b = far.off;
        assert!(
            b.off <= AIM.off + 1e-9 && b.turn <= AIM.turn && b.bend <= AIM.bend,
            "{b:?}"
        );
        let (p, q) = (near.curve.points(), far.curve.points());
        assert_eq!(p.len(), q.len(), "{off} {along}");
        for k in 0..=200 {
            let t = HALF[0] + (HALF[1] - HALF[0]) * f64::from(k) / 200.0;
            let [x, y, z] = near.curve.point(t, Approach::Above).unwrap();
            let [u, v, w] = far.curve.point(t, Approach::Above).unwrap();
            let d = Vec3::new(u - off - x, v - y, w - z).length();
            assert!(d <= near.off.off + b.off + 1e-10, "{off} {along} {t}: {d}");
        }
    }
}

/// A hole about the z axis: its face, the turn of its first parameter (a cylinder's is a length),
/// the part of its second a NURBS twin is taken over, and its radius at a height, by its own
/// formula.
struct Hole {
    name: &'static str,
    face: Surface,
    turn: f64,
    along: [f64; 2],
    radius: fn(f64) -> f64,
}

/// A straight hole, a tapered one, and one through a torus's middle, above its waist at 8.
fn holes() -> [Hole; 3] {
    let mm = Length::from_mm;
    let up = |z: f64| {
        let z_axis = Vec3::new(0.0, 0.0, 1.0);
        Frame::new(Point3::new(0.0, 0.0, z), z_axis, Vec3::new(1.0, 0.0, 0.0)).unwrap()
    };
    let straight = Cylinder::new(up(0.0), mm(5.0), Sense::Forward).unwrap();
    let tapered = Cone::new(up(0.0), mm(5.0), 0.1, Sense::Forward).unwrap();
    let waisted = Torus::new(up(8.0), mm(10.0), mm(5.0), Sense::Forward).unwrap();
    [
        Hole {
            name: "cylinder",
            face: Surface::Cylinder(straight),
            turn: 5.0 * core::f64::consts::TAU,
            along: [0.0, 12.0],
            radius: |_| 5.0,
        },
        Hole {
            name: "cone",
            face: Surface::Cone(tapered),
            turn: 1.0,
            along: [0.0, 12.0],
            radius: |z| 5.0 + fmath::tan(0.1) * z,
        },
        Hole {
            name: "torus",
            face: Surface::Torus(waisted),
            turn: 1.0,
            along: [0.0, 1.0],
            radius: |z| 10.0 - (25.0 - (z - 8.0) * (z - 8.0)).sqrt(),
        },
    ]
}

/// The point at the angle `a` where `hole` meets the round, `x^2 + z^2 = 100`, its height found by
/// halving: inside the round at 8 and outside at 11.
fn met(hole: &Hole, a: f64) -> Vec3 {
    let (s, c) = (fmath::sin(a), fmath::cos(a));
    let at = |z: f64| {
        let r = (hole.radius)(z);
        Vec3::new(r * c, r * s, z)
    };
    let (mut inside, mut outside) = (8.0, 11.0);
    for _ in 0..80 {
        let mid = 0.5 * (inside + outside);
        let p = at(mid);
        if p.x * p.x + p.z * p.z < 100.0 {
            inside = mid;
        } else {
            outside = mid;
        }
    }
    at(0.5 * (inside + outside))
}

/// The curvature of [`met`]'s curve at its point nearest `p`, by differences.
fn met_curvature(hole: &Hole, mut a: f64, p: Vec3) -> Vec3 {
    let h = 5e-3;
    let read = |a: f64| {
        let [l2, l1, m, r1, r2] = [-2.0, -1.0, 0.0, 1.0, 2.0].map(|k| met(hole, a + k * h));
        let d = ((r1 - l1) * 8.0 - (r2 - l2)) * (1.0 / (12.0 * h));
        let dd = ((r1 + l1) * 16.0 - (r2 + l2) - m * 30.0) * (1.0 / (12.0 * h * h));
        (m, d, dd)
    };
    for _ in 0..4 {
        let (m, d, _) = read(a);
        a += (p - m).dot(d) / d.dot(d);
    }
    let (_, d, dd) = read(a);
    let v2 = d.dot(d);
    (dd - d * (dd.dot(d) / v2)) * (1.0 / v2)
}

/// The rim of `hole` over the round, on an edge fitted through its points at `ts`: the edge's
/// knots are among these. The faces are the analytic ones, or their NURBS twins.
fn rim_of(hole: &Hole, twins: bool, ts: &[f64], aim: RimOff) -> Result<Rim, RimError> {
    let y = Vec3::new(0.0, 1.0, 0.0);
    let axis = Frame::new(Point3::ORIGIN, y, Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let round = Cylinder::new(axis, Length::from_mm(10.0), Sense::Forward).unwrap();
    let round_turn = 10.0 * core::f64::consts::TAU;
    let over = |u: [f64; 2], v: [f64; 2]| {
        let of = |[a, b]: [f64; 2]| Extent1d::new(a.min(b), a.max(b)).unwrap();
        Extent2d::from_intervals(of(u), of(v))
    };
    let as_asked = |s: Surface, over: Extent2d| {
        if twins {
            Surface::Nurbs(Arc::new(s.to_nurbs(&over).unwrap()))
        } else {
            s
        }
    };
    let faces = [
        as_asked(hole.face.clone(), over([0.0, hole.turn], hole.along)),
        as_asked(Surface::Cylinder(round), over([-10.0, 10.0], [-8.0, 8.0])),
    ];
    let points: Vec<Vec3> = ts.iter().map(|&a| met(hole, a)).collect();
    let xyz: Vec<[f64; 3]> = points.iter().map(|p| [p.x, p.y, p.z]).collect();
    let own = interpolate(&xyz, ts, 3, &End::Point, &End::Point).unwrap();
    let own = own.into_curve().unwrap();
    let on = |s: &Surface, turn: f64| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut near: Option<Point2> = None;
        let uv: Vec<[f64; 2]> = points
            .iter()
            .map(|&p| {
                let p = Point3::ORIGIN + p;
                let inv = s.invert(p, near, None, &mut budget, &stop).unwrap();
                let at = inv.foot().at;
                assert!((s.point(at) - p).length() < 1e-9, "{at:?} is not at {p:?}");
                let u = if twins {
                    at.x
                } else {
                    near.map_or(at.x, |n| at.x - ((at.x - n.x) / turn).round() * turn)
                };
                near = Some(Point2::new(u, at.y));
                [u, at.y]
            })
            .collect();
        let c = interpolate(&uv, ts, 3, &End::Point, &End::Point).unwrap();
        Curve2::Nurbs(Arc::new(c.into_curve().unwrap()))
    };
    let [a, b] = &faces;
    let (on_a, on_b) = (on(a, hole.turn), on(b, round_turn));
    let (first, last) = (ts[0], *ts.last().unwrap());
    rim(
        [(a, &on_a), (b, &on_b)],
        &own,
        Extent1d::new(first, last).unwrap(),
        aim,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// `n` steps from `a` to `b`.
fn even([a, b]: [f64; 2], n: u32) -> Vec<f64> {
    (0..=n)
        .map(|k| a + (b - a) * f64::from(k) / f64::from(n))
        .collect()
}

/// An edge whose knot, or whose end, is a hair before or past the hole's quarter turn, as edges
/// fitted under `Proofs::Sample` and the mouths of holes across a cylinder's seam have: 1e-14,
/// 2e-10, 1.3e-8 and 6e-8 off it, on a cylinder, a cone and a torus and on their NURBS twins, whose
/// knot line is there. The rim is written within the aim, with the edge's own ends, and bends as
/// the two faces' meeting does beside the turn, by differences of its points. (Two places joined
/// and parted again for ever at 1.3e-8, and most of the rest were refused.)
#[test]
fn a_place_a_hair_from_a_quarter_turn_leaves_the_rim_its_bend() {
    let aim = RimOff { bend: 4e-9, ..AIM };
    let turn = core::f64::consts::PI;
    let [from, to] = HALF;
    for hole in holes() {
        let name = hole.name;
        for twins in [false, true] {
            for hair in [1e-14, 2e-10, 1.3e-8, 6e-8] {
                for off in [hair, -hair] {
                    let near = turn + off;
                    let mut inside = even([from, turn], 12);
                    inside.pop();
                    inside.extend(even([near, to], 12));
                    // the last with a short span beside the end, 0.0125 mm
                    let mut short = vec![near];
                    short.extend(even([near + 0.0025, to], 12));
                    let runs = [inside, even([near, to], 12), even([from, near], 12), short];
                    for ts in runs {
                        let what = format!("{name} twins {twins} off {off} from {}", ts[0]);
                        let r = rim_of(&hole, twins, &ts, aim)
                            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                        assert!(!r.missed && r.off.within(aim), "{what}: {:?}", r.off);
                        let knots = r.curve.knots();
                        let ends = [knots[0], *knots.last().unwrap()];
                        assert_eq!(ends, [ts[0], *ts.last().unwrap()], "{what}");
                        for t in [turn - 0.05, turn - 0.001, turn, turn + 0.001, turn + 0.05] {
                            if t < ends[0] || t > ends[1] {
                                continue;
                            }
                            let p = r.curve.point(t, Approach::Above).unwrap();
                            let want = met_curvature(&hole, t, Vec3::new(p[0], p[1], p[2]));
                            let got = curvature(&r.curve, t);
                            assert!(
                                (got - want).length() <= 4.0 * aim.bend,
                                "{what} at {t}: {got:?} {want:?}"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// An aim under what rounding leaves is not met and not refused: the rim ends, says so, and is
/// as near as an aim that can be met leaves it.
#[test]
fn an_aim_under_rounding_is_stated_as_missed() {
    let [hole, ..] = holes();
    let ts = even(HALF, 24);
    let aim = RimOff { bend: 1e-15, ..AIM };
    let r = rim_of(&hole, false, &ts, aim).unwrap();
    assert!(r.missed && r.off.bend > aim.bend, "{:?}", r.off);
    assert!(r.off.off <= 1e-11 && r.off.bend < 1e-7, "{:?}", r.off);
}

/// Two parallel planes, which have no point in common, are refused by name.
#[test]
fn faces_with_no_point_in_common_are_refused() {
    let floor = Surface::Plane(Plane::new(Frame::WORLD));
    let lid = Frame::new(
        Point3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let lid = Surface::Plane(Plane::new(lid.unwrap()));
    let own = bezier(vec![[0.0; 3], [2.0, 0.0, 0.0]], [0.0, 2.0]);
    let along = Curve2::Nurbs(bezier(vec![[0.0; 2], [2.0, 0.0]], [0.0, 2.0]));
    let r = rim(
        [(&floor, &along), (&lid, &along)],
        &own,
        Extent1d::new(0.0, 2.0).unwrap(),
        AIM,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(matches!(r, Err(RimError::Unsolved { .. })), "{r:?}");
}
