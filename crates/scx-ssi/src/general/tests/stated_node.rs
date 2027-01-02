// Written for solidcorex. Apache-2.0.
//! A node a caller states, against saddles on their tangent plane (row PF7109): the patch
//! `z = (x - 3)(y - y0)` over the ground `z = 0` touches it, crossing, at `(3, y0)` alone.

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cylinder, Plane, Surface};

use crate::error::SsiError;
use crate::general::{Branch, End, Ends, Rim, RimCrossing, Traced, intersect_crossing_under};

use super::super::by_arms;
use super::super::loops::{
    Critical, CriticalKind, Judged, Loops, Plan, Seed, Seeding, Side, Site, Survey,
};
use super::super::march::{
    ArmSight, Going, Marched, Rule, Unmet, arms_of, by_each_arm, march, search,
};
use super::super::pieces::{Candidates, PiecePair};
use super::super::touch_end::{AtRim, Strip, TouchEnd, owing, stated_node, touch_end};

const RES: f64 = 1e-6;

fn ground() -> (Surface, Extent2d) {
    let e = Extent2d::from_bounds(-5.0, -5.0, 5.0, 5.0).unwrap_or_else(|| panic!("extent"));
    (Surface::Plane(Plane::new(Frame::WORLD)), e)
}

/// The saddle about `(3, y0)` over `x` and `y`, `up` over the ground, bilinear, so exact.
fn saddle(y0: f64, up: f64, x: [f64; 2], y: [f64; 2]) -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e:?}"));
    let points = x
        .into_iter()
        .flat_map(|x| y.map(|y| [x, y, (x - 3.0) * (y - y0) + up]))
        .collect();
    let net = Net::new(2, 2, points).unwrap_or_else(|e| panic!("{e:?}"));
    let net = NurbsSurface::new(k(), k(), net, None).unwrap_or_else(|e| panic!("{e:?}"));
    Surface::Nurbs(Arc::new(net))
}

/// The node stated at `at` for the ground and the saddle about `(3, y0)`, `up` over it.
fn stated(y0: f64, up: f64, at: Point3) -> Option<TouchEnd> {
    let (a, ae) = ground();
    let b = saddle(y0, up, [2.0, 4.0], [1.0, 3.0]);
    let be = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap_or_else(|| panic!("extent"));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    stated_node([&a, &b], [&ae, &be], at, RES, &mut budget, &stop)
        .unwrap_or_else(|e| panic!("{e:?}"))
}

/// The surfaces touch 5e-6 from the point stated, five times the resolution, and between the two
/// they part by 1.25e-11: the end is the point, and reaches the touch.
#[test]
fn a_touch_beside_the_stated_point_ends_at_the_point() {
    let at = Point3::new(3.0, 2.0, 0.0);
    let t = stated(2.0 - 5e-6, 0.0, at).unwrap_or_else(|| panic!("no node"));
    assert_eq!(t.point, at);
    // the points' rounding, 1024 eps of 3, is a gap that a curve passes 1.2e-6 by
    assert!((5e-6 - 1e-12..6.3e-6).contains(&t.by), "{t:?}");
    // within the resolution of the point, the touch itself is the end
    let t = stated(2.0 - 5e-7, 0.0, at).unwrap_or_else(|| panic!("no node"));
    assert!((t.point.y - (2.0 - 5e-7)).abs() < 1e-9, "{t:?}");
}

/// Two tenths of the resolution over the ground, the saddle meets it along `x y = -2e-7` about the
/// point, a hyperbola `sqrt(2 g)` from it: that is the end's accuracy, and its reach stays the resolution.
#[test]
fn an_end_reaches_the_curve_that_passes_it_by() {
    let t = stated(2.0, 2e-7, Point3::new(3.0, 2.0, 0.0)).unwrap_or_else(|| panic!("no node"));
    let by = 4e-7_f64.sqrt();
    assert!(
        (by..1.01 * by).contains(&t.by) && t.err <= RES,
        "{by} {t:?}"
    );
}

/// Three resolutions over the ground there is no touch, and nothing is stated: the curve would pass
/// 2.4e-3 by.
#[test]
fn nets_three_resolutions_apart_have_no_end() {
    assert_eq!(stated(2.0, 3e-6, Point3::new(3.0, 2.0, 0.0)), None);
}

/// 1.6e-3 from the touch the surfaces may part by 1.28e-6, past the resolution, though a touch may
/// reach that far (1.7e-3 here): another point. So is one 2e-6 off both.
#[test]
fn a_stated_point_that_is_not_the_touch_is_none() {
    assert_eq!(stated(2.0 - 1.6e-3, 0.0, Point3::new(3.0, 2.0, 0.0)), None);
    assert_eq!(stated(2.0 - 5e-6, 0.0, Point3::new(3.0, 2.0, 2e-6)), None);
}

/// A patch 200 long in `u` and 0.1 in `v` touches the ground 1e-7 past its extent's side in `v`, a
/// tenth of the resolution. Stated, the touch is read on the side; three resolutions past it there
/// is none. A touch not stated is read with the slack of the longer parameter, 5e-10 along `v`:
/// there is none at 1e-7, so an undecided square beside the side does not make a node of its own
/// size.
#[test]
fn a_touch_just_past_a_short_parameter_s_side_is_read_on_it_where_it_is_stated() {
    let (a, ae) = ground();
    let be = Extent2d::from_bounds(0.0, 0.5, 1.0, 1.0).unwrap_or_else(|| panic!("extent"));
    let at = Point3::new(3.0, 2.0, 0.0);
    let net = |past: f64| saddle(2.0 - past, 0.0, [-97.0, 103.0], [1.95, 2.05]);
    let found = |past: f64| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        stated_node([&a, &net(past)], [&ae, &be], at, RES, &mut budget, &stop)
            .unwrap_or_else(|e| panic!("{e:?}"))
    };
    let Some(t) = found(1e-7) else {
        panic!("no node")
    };
    let [_, uv] = t.uv;
    assert!(uv.y.to_bits() == 0.5_f64.to_bits(), "{t:?}");
    assert_eq!(found(3e-6), None);
    for size in [0.0, 1e-4] {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let b = net(1e-7);
        let t = touch_end([&a, &b], [&ae, &be], at, size, RES, &mut budget, &stop)
            .unwrap_or_else(|e| panic!("{e:?}"));
        assert_eq!(t, None, "{size}");
    }
}

/// The ground and the saddle over it, `up` above it, with the parts of both over `half` either way of
/// `at`, `at` from the touch: their uv boxes and their boxes in space.
fn part(a: &Surface, b: &Surface, at: [f64; 2], half: f64) -> ([Extent2d; 2], [Extent3d; 2]) {
    let [x, y] = at;
    let over = |x: f64, y: f64, r: f64| {
        Extent2d::from_bounds(x - r, y - r, x + r, y + r).unwrap_or_else(|| panic!("extent"))
    };
    let uv = [
        over(x, y, half),
        over(0.5 * (1.0 + x), 0.5 * (1.0 + y), 0.5 * half),
    ];
    let space = [(a, uv[0]), (b, uv[1])]
        .map(|(s, e)| s.box_over(e).unwrap_or_else(|| panic!("no box of {e:?}")));
    (uv, space)
}

/// A square inside a stated node's disc is the node's, however far past the node's own reach, where
/// all of the pair it was found in is; a pair that holds more is halved. One that lies partly outside
/// the disc is not, nor is any where a side of the ground crosses the disc past the touch: a curve
/// may enter and leave between the two sides.
#[test]
fn a_square_in_a_stated_node_s_disc_is_the_node_s_once_its_pair_is() {
    let b = saddle(2.0, 2e-7, [2.0, 4.0], [1.0, 3.0]);
    let be = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap_or_else(|| panic!("extent"));
    let node = |lo: f64| {
        let (a, ae) = turned_ground(0.0, lo);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let at = Point3::new(3.0, 2.0, 0.0);
        let t = stated_node([&a, &b], [&ae, &be], at, RES, &mut budget, &stop)
            .unwrap_or_else(|e| panic!("{e:?}"))
            .unwrap_or_else(|| panic!("no node"));
        assert!(t.held > 100.0 * t.err, "{t:?}");
        (a, t)
    };
    let (a, t) = node(-5.0);
    let r = t.held;
    let judged = |t: &TouchEnd, off: f64, half: f64, size: f64| {
        let (uv, space) = part(&a, &b, [off, 0.0], half);
        t.takes([&a, &b], uv, space, t.point + Vec3::X * off, size)
    };
    assert_eq!(judged(&t, 0.8 * r, 0.05 * r, 0.05 * r), Judged::Node);
    assert_eq!(judged(&t, 0.8 * r, 0.5 * r, 0.05 * r), Judged::Halve);
    assert_eq!(judged(&t, 0.8 * r, 0.05 * r, 0.3 * r), Judged::Refused);
    let (_, cut) = node(-0.8 * r);
    assert_eq!(judged(&cut, 0.8 * r, 0.05 * r, 0.05 * r), Judged::Refused);
}

/// A net over the plane `z = 1` whose `u` slows down tenfold: from `(from, from)` its point goes along
/// `x`, towards `dir`, by `u` for `u < 0`, then at a speed that falls from 1 to 0.1 over
/// `u = 0..4e-4` by a smoothstep, and at 0.1 on; `y` runs the same way by `v`. Raised by a ridge
/// `bump` high across `u = 4e-3`, none of it before 3e-3 or past 5e-3.
fn squeezed(from: f64, dir: f64, bump: f64) -> Surface {
    const H: f64 = 4e-4;
    let knots = [
        [-1.0; 5].as_slice(),
        &[0.0, 0.0, H, H, 3e-3, 3.4e-3, 3.8e-3, 4.2e-3, 4.6e-3, 5e-3],
        &[5.0; 5],
    ]
    .concat();
    let sum = |a: &[f64], k: usize| -> f64 {
        // the elementary symmetric sum of the arguments, `k` at a time
        (0_u32..16)
            .filter(|m| m.count_ones() as usize == k)
            .map(|m| {
                (a.iter().enumerate())
                    .filter(|(i, _)| m & (1 << i) != 0)
                    .map(|(_, x)| x)
                    .product::<f64>()
            })
            .sum()
    };
    // x(u) by its blossom, on the piece that starts at `lo`
    let along = |lo: f64, a: &[f64]| {
        let mean = sum(a, 1) / 4.0;
        if lo < 0.0 {
            mean
        } else if lo < H {
            mean - 0.9 * (sum(a, 3) / 4.0 / (H * H) - 0.5 * sum(a, 4) / (H * H * H))
        } else {
            0.55 * H + 0.1 * (mean - H)
        }
    };
    let mut points = Vec::new();
    for (i, w) in knots.windows(6).enumerate() {
        let Some(k) = w.windows(2).find(|k| k[0] < k[1]) else {
            panic!("an empty support")
        };
        // the one function over 3e-3..5e-3, 115/192 high at its middle
        let ridge = w[0] == 3e-3 && w[5] == 5e-3;
        let z = 1.0 + if ridge { bump * 192.0 / 115.0 } else { 0.0 };
        let x = from + dir * along(k[0], &knots[i + 1..i + 5]);
        points.extend([-1.0, 1.0].map(|v| [x, from + dir * v, z]));
    }
    let ku = KnotVector::new(4, knots).unwrap_or_else(|e| panic!("{e:?}"));
    let kv = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e:?}"));
    let net = Net::new(points.len() / 2, 2, points).unwrap_or_else(|e| panic!("{e:?}"));
    let net = NurbsSurface::new(ku, kv, net, None).unwrap_or_else(|e| panic!("{e:?}"));
    Surface::Nurbs(Arc::new(net))
}

/// `z = 1 + gap + x^2 - y^2`, `x` and `y` over `-1..1`, exact.
fn round_saddle(gap: f64) -> Surface {
    let k = || {
        KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0])
            .unwrap_or_else(|e| panic!("{e:?}"))
    };
    let ends = [-1.0, 0.0, 1.0];
    let square = [1.0, -1.0, 1.0];
    let points = (0..9)
        .map(|k| {
            let (i, j) = (k / 3, k % 3);
            [ends[i], ends[j], 1.0 + gap + square[i] - square[j]]
        })
        .collect();
    let net = Net::new(3, 3, points).unwrap_or_else(|e| panic!("{e:?}"));
    let net = NurbsSurface::new(k(), k(), net, None).unwrap_or_else(|e| panic!("{e:?}"));
    Surface::Nurbs(Arc::new(net))
}

/// The node stated at `(0, 0, 1)` for a [`squeezed`] net and that saddle, at a resolution of 1e-5.
fn stated_on(a: &Surface, b: &Surface) -> Option<TouchEnd> {
    let ae = Extent2d::from_bounds(-1.0, -1.0, 5.0, 1.0).unwrap_or_else(|| panic!("extent"));
    let be = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap_or_else(|| panic!("extent"));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let at = Point3::new(0.0, 0.0, 1.0);
    stated_node([a, b], [&ae, &be], at, 1e-5, &mut budget, &stop)
        .unwrap_or_else(|e| panic!("{e:?}"))
}

/// The net's `u` slows down beside the touch, so that the disc about it, 1.25e-3 wide, takes `u` to
/// 1e-2, four times as far as the speed at the touch says. Raised by twice the resolution inside the
/// disc and past that guess, the net is out of the saddle's reach there and meets it twice more: no
/// disc is proved. Flat all the way, it has the disc.
#[test]
fn a_disc_is_proved_over_all_the_parameters_it_takes() {
    let b = round_saddle(1e-6);
    let ridge = squeezed(0.0, 1.0, 2e-5).point(Point2::new(4e-3, 0.0));
    assert!(
        (ridge - Point3::new(5.8e-4, 0.0, 1.0 + 2e-5)).length() < 1e-12,
        "{ridge:?}"
    );
    let t = stated_on(&squeezed(0.0, 1.0, 0.0), &b).unwrap_or_else(|| panic!("no node"));
    assert!((1.2e-3..1.3e-3).contains(&t.held), "{t:?}");
    // where the net is `held` along x
    let u = 4e-4 + (t.held - 2.2e-4) / 0.1;
    let Some([chart, _]) = t.chart else {
        panic!("{t:?}")
    };
    assert!(u > 1e-2 && chart.x_max() >= u, "{u} {t:?}");
    assert_eq!(stated_on(&squeezed(0.0, 1.0, 2e-5), &b), None);
}

/// The same of the way into the disc proved for that saddle, along the curve of one 1e-7 over the
/// net, which runs by the touch 3e-5 off `x = y`: from 1.6e-3 up it, the ridge, over
/// `x` from 0.89e-3 to 1.09e-3, lies across it outside the disc.
#[test]
fn a_strip_is_proved_over_all_the_parameters_it_takes() {
    const GAP: f64 = 1e-7;
    let t = stated_on(&squeezed(0.0, 1.0, 0.0), &round_saddle(1e-6))
        .unwrap_or_else(|| panic!("no node"));
    let b = round_saddle(GAP);
    let on = |y: f64| Point3::new((y * y - GAP).sqrt(), y, 1.0);
    let from = on(1.6e-3);
    assert!((on(1.12e-3) - t.point).length() > t.held, "{t:?}");
    let strip = |bump: f64| {
        let a = squeezed(from.x, -1.0, bump);
        let uv = [
            Point2::new(0.0, from.x - from.y),
            Point2::new(from.x, from.y),
        ];
        Strip::into_disc([&a, &b], &t, uv, on(0.8e-3))
    };
    assert!(strip(0.0).is_some(), "{t:?}");
    assert!(strip(2e-5).is_none());
}

/// The ground with the touch `(3, 2)` for its origin and its `x` turned `turn` degrees, over `x`
/// from `lo` and `y` from 0.
fn turned_ground(turn: f64, lo: f64) -> (Surface, Extent2d) {
    let (s, c) = scx_num::fmath::sin_cos(turn.to_radians());
    let f = Frame::new(Point3::new(3.0, 2.0, 0.0), Vec3::Z, Vec3::new(c, s, 0.0))
        .unwrap_or_else(|| panic!("frame"));
    let e = Extent2d::from_bounds(lo, 0.0, 5.0, 5.0).unwrap_or_else(|| panic!("extent"));
    (Surface::Plane(Plane::new(f)), e)
}

/// Where the saddle `up` over that ground meets it, the touch stated as a node.
fn met(turn: f64, lo: f64, up: f64, proofs: Proofs) -> Result<Traced, SsiError> {
    met_by(&saddle(2.0, up, [2.0, 4.0], [1.0, 3.0]), turn, lo, proofs)
}

/// [`met`], the pair and its node moved `along`.
fn met_at(along: Vec3, turn: f64, lo: f64, up: f64, proofs: Proofs) -> Result<Traced, SsiError> {
    let b = saddle(2.0, up, [2.0, 4.0], [1.0, 3.0]);
    met_moved(&b, along, turn, lo, proofs)
}

/// Where `b`, over its whole patch, meets that ground, the touch stated as a node.
fn met_by(b: &Surface, turn: f64, lo: f64, proofs: Proofs) -> Result<Traced, SsiError> {
    met_moved(b, Vec3::ZERO, turn, lo, proofs)
}

/// [`met_by`], `b`, the ground and the node moved `along`.
fn met_moved(
    b: &Surface,
    along: Vec3,
    turn: f64,
    lo: f64,
    proofs: Proofs,
) -> Result<Traced, SsiError> {
    let (a, ae) = turned_ground(turn, lo);
    let moved = |s: &Surface| {
        let (s, _) = s
            .transformed(&Affine::translation(along))
            .unwrap_or_else(|e| panic!("{e:?}"));
        s
    };
    let (a, b) = (moved(&a), moved(b));
    let be = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap_or_else(|| panic!("extent"));
    let at = Point3::new(3.0, 2.0, 0.0) + along;
    met_pair([&a, &b], [&ae, &be], at, 2.0 * RES, proofs)
}

/// Where two surfaces meet at the resolution `res`, a touch of theirs stated as a node at `at`.
fn met_pair(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    at: Point3,
    res: f64,
    proofs: Proofs,
) -> Result<Traced, SsiError> {
    let res = Resolution::new(Length::from_mm(res)).unwrap_or_else(|| panic!("resolution"));
    intersect_crossing_under(
        a,
        ae,
        b,
        be,
        [Accuracy::ZERO; 2],
        [Length::ZERO; 2],
        &[RimCrossing::Node { at }],
        res,
        res.approx(),
        false,
        proofs,
        super::super::SideReach::Half,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|d| d.settle_with(|_| ()).0)
    .map_err(|r| r.error)
}

/// Whether `p` is the end at the touch of a saddle `up` over the ground: between the feet of the two
/// surfaces, so half of `up` over the ground.
fn by_touch(p: Point3, up: f64) -> bool {
    (p - Point3::new(3.0, 2.0, 0.5 * up)).length() < 1e-9
}

/// The directions, from the touch, of the far ends of the branches that end at it, each branch
/// within the resolution of both surfaces by its own record, not the node's accuracy.
fn arms(t: &Traced, up: f64) -> Vec<Vec3> {
    let touch = Point3::new(3.0, 2.0, 0.0);
    let mut out = Vec::new();
    for b in &t.branches {
        let (Some(p), Some(q)) = (b.curve.points().first(), b.curve.points().last()) else {
            panic!("no points");
        };
        let [p, q] = [p, q].map(|&[x, y, z]| Point3::new(x, y, z));
        let far = if by_touch(p, up) { q } else { p };
        assert!(by_touch(p, up) != by_touch(q, up), "{p:?} {q:?}");
        let (to, _) = b.certificate.judged(Length::from_mm(2.0 * RES));
        assert!(to.mm() <= 2.0 * RES, "{to:?}");
        out.push(far - touch);
    }
    out
}

/// The ground from 30 to 120 degrees about the touch holds one arm of the saddle, the one along
/// `y`. Two tenths of the resolution over it the curve `x y = -2e-7` leaves the ground across its
/// 120 degree side, 6.8e-4 from the touch; under it, across the other side. Both ways the branch
/// ends at the touch.
#[test]
fn a_curve_that_passes_a_stated_end_by_ends_at_it() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for up in [2e-7, -2e-7] {
            let t = met(30.0, 0.0, up, proofs).unwrap_or_else(|e| panic!("{up} {proofs:?}: {e}"));
            let arms = arms(&t, up);
            let [d] = arms.as_slice() else {
                panic!("{up} {proofs:?}: {arms:?}");
            };
            assert!(d.y > 0.99 && d.x.abs() < 1e-5, "{up} {proofs:?}: {d:?}");
        }
    }
}

/// The half of the ground from 30 to 210 degrees holds two arms, along `y` and against `x`. Under
/// it the curves along them are two, each across the side by the touch: each ends there by its own
/// arm. Over it they are one curve, which passes the touch inside the ground and crosses no side.
#[test]
fn two_curves_by_a_stated_end_end_there_by_an_arm_each() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let t = met(30.0, -5.0, -2e-7, proofs).unwrap_or_else(|e| panic!("{proofs:?}: {e}"));
        let mut arms = arms(&t, -2e-7);
        arms.sort_by(|p, q| p.y.total_cmp(&q.y));
        let [p, q] = arms.as_slice() else {
            panic!("{proofs:?}: {arms:?}");
        };
        assert!(p.x < -0.99 && p.y.abs() < 1e-5, "{proofs:?}: {p:?}");
        assert!(q.y > 0.99 && q.x.abs() < 1e-5, "{proofs:?}: {q:?}");
    }
}

/// Wherever the pair stands: 2000 and 16384 along `x` the surfaces are read in a frame of their own
/// near the origin, and the node stated in the world is read there with them. (It was read against
/// the moved surfaces at its place in the world, 2000 off them, and so never taken.) The same curve
/// ends at the node, and a refusal names it where it is.
#[test]
fn a_node_is_stated_wherever_the_pair_stands() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let near = met(30.0, 0.0, 2e-7, proofs).unwrap_or_else(|e| panic!("{proofs:?}: {e}"));
        for x in [2000.0, 16384.0] {
            let along = Vec3::X * x;
            let far = met_at(along, 30.0, 0.0, 2e-7, proofs)
                .unwrap_or_else(|e| panic!("{x} {proofs:?}: {e}"));
            let ([b], [f]) = (near.branches.as_slice(), far.branches.as_slice()) else {
                panic!("{x} {proofs:?}: {far:?}");
            };
            let (ps, qs) = (b.curve.points(), f.curve.points());
            assert_eq!(ps.len(), qs.len(), "{x} {proofs:?}");
            for (&[px, py, pz], &[qx, qy, qz]) in ps.iter().zip(qs) {
                let off = Point3::new(qx, qy, qz) - (Point3::new(px, py, pz) + along);
                assert!(off.length() < 1e-9, "{x} {proofs:?}: {off:?}");
            }
            let refused = met_at(along, 30.0, -7.5e-4, -2e-7, proofs);
            let Err(SsiError::NodeArms { at }) = refused else {
                panic!("{x} {proofs:?}: {refused:?}");
            };
            assert!(by_touch(at - along, -2e-7), "{x} {proofs:?}: {at:?}");
        }
    }
}

/// A curve whose crossing the touch's proof does not cover is not tied to it: from 10 to 100
/// degrees the curve crosses the ground's side 1.08e-3 from the touch, and the proof reaches
/// 7.9e-4. Nor is one where the touch stands 1e-4 inside the ground, so that all four arms leave
/// it into the ground and one crossing is by it: that is refused by name.
#[test]
fn a_curve_across_a_side_by_a_stated_end_is_not_tied_where_it_may_be_another() {
    let far = met(10.0, 0.0, 2e-7, Proofs::Prove);
    if let Ok(t) = &far {
        let touch = Point3::new(3.0, 2.0, 0.0);
        for b in &t.branches {
            for p in [b.curve.points().first(), b.curve.points().last()] {
                let Some(&[x, y, z]) = p else {
                    panic!("no points");
                };
                assert!((Point3::new(x, y, z) - touch).length() > 1e-3, "{t:?}");
            }
        }
    }
    let inside = met(30.0, -1e-4, 2e-7, Proofs::Prove);
    assert!(
        matches!(inside, Err(SsiError::NodeArms { .. })),
        "{inside:?}"
    );
}

/// Under the half of the ground cut off 7.5e-4 from the touch, a second curve crosses the side the
/// touch is on 6.8e-4 from it and leaves over the cut 7.6e-4 from it, all inside the disc the
/// proof reaches (7.9e-4). Three crossings there are by the touch and two arms: which of the
/// second's ends is the touch is not decided, and the pair is refused by name.
#[test]
fn a_second_curve_s_crossing_inside_the_disc_is_not_tied() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let two = met(30.0, -7.5e-4, -2e-7, proofs);
        assert!(
            matches!(two, Err(SsiError::NodeArms { .. })),
            "{proofs:?}: {two:?}"
        );
    }
}

/// How far a second curve runs beside the first in [`two_curves`].
const BESIDE: f64 = 4e-2;

/// `z = x y (1 - x / BESIDE) + up`, `x` and `y` from the touch: at the touch the saddle, and level
/// with the ground, but for `up`, along `x = BESIDE` too.
fn two_curves(up: f64) -> Surface {
    let (lo, hi) = (-0.1, 0.2);
    let ku =
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e:?}"));
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e:?}"));
    // the height over `y`, a quadratic of `x`, by its blossom
    let blossom = |p: f64, q: f64| 0.5 * (p + q) - p * q / BESIDE;
    let points = [[lo, lo], [lo, hi], [hi, hi]]
        .into_iter()
        .flat_map(|[p, q]| {
            let (x, h) = (3.0 + 0.5 * (p + q), blossom(p, q));
            [-1.0, 1.0].map(|y| [x, 2.0 + y, y * h + up])
        })
        .collect();
    let net = Net::new(3, 2, points).unwrap_or_else(|e| panic!("{e:?}"));
    let net = NurbsSurface::new(ku, kv, net, None).unwrap_or_else(|e| panic!("{e:?}"));
    Surface::Nurbs(Arc::new(net))
}

/// Two curves run up the ground side by side, 0.04 apart. The one through the touch ends there and
/// is itself at its other end; the other, whose crossing of the ground's side is 0.046 from the
/// touch, keeps that end.
#[test]
fn of_two_curves_side_by_side_the_one_by_the_stated_end_ends_there() {
    let touch = Point3::new(3.0, 2.0, 0.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let t = met_by(&two_curves(2e-7), 30.0, 0.0, proofs)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e}"));
        let mut ends: Vec<[Vec3; 2]> = (t.branches.iter())
            .map(|b| {
                let ps = b.curve.points();
                let (Some(&[x, y, z]), Some(&[p, q, r])) = (ps.first(), ps.last()) else {
                    panic!("no points");
                };
                let mut ends = [Point3::new(x, y, z) - touch, Point3::new(p, q, r) - touch];
                ends.sort_by(|p, q| p.length().total_cmp(&q.length()));
                ends
            })
            .collect();
        ends.sort_by(|p, q| p[0].length().total_cmp(&q[0].length()));
        let [[from, to], [other, far]] = ends.as_slice() else {
            panic!("{proofs:?}: {ends:?}");
        };
        assert!(by_touch(touch + *from, 2e-7), "{proofs:?}: {from:?}");
        assert!(
            to.x.abs() < 1e-5 && (to.y - 1.0).abs() < 1e-5,
            "{proofs:?}: {to:?}"
        );
        assert!(other.length() > BESIDE, "{proofs:?}: {other:?}");
        assert!((far.x - BESIDE).abs() < 1e-5, "{proofs:?}: {far:?}");
    }
}

/// From a point of the first of those curves 1.1e-3 up, it is proved alone on its way into the
/// disc, and a cubic straight to the touch is with it, but not one that swings over to the other.
/// From 0.03 up the forms are read over both curves, and none is proved alone.
#[test]
fn a_curve_is_followed_into_the_disc_only_where_it_is_alone() {
    const UP: f64 = 2e-7;
    let (a, ae) = turned_ground(0.0, -5.0);
    let b = two_curves(UP);
    let be = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap_or_else(|| panic!("extent"));
    let touch = Point3::new(3.0, 2.0, 0.0);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let t = stated_node([&a, &b], [&ae, &be], touch, RES, &mut budget, &stop)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .unwrap_or_else(|| panic!("no node"));
    assert!((6.3e-4..1e-3).contains(&t.held), "{t:?}");
    // the curve's point at `y`, where `x (1 - x / BESIDE) = -UP / y`, and its tangent down it
    let strip = |y: f64| {
        let x = 0.5 * (BESIDE - (BESIDE * BESIDE + 4.0 * BESIDE * UP / y).sqrt());
        let slope = UP / (y * y) / (1.0 - 2.0 * x / BESIDE);
        let along = Vec3::new(-slope, -1.0, 0.0) / (1.0 + slope * slope).sqrt();
        // where the curve is 7e-4 up, in the disc
        let inside = touch + Vec3::new(-UP / 7e-4, 7e-4, 0.0);
        let uv = [
            Point2::new(x, y),
            Point2::new((x + 0.1) / 0.3, 0.5 * (y + 1.0)),
        ];
        (
            touch + Vec3::new(x, y, 0.0),
            along,
            Strip::into_disc([&a, &b], &t, uv, inside),
        )
    };
    let (from, along, near) = strip(1.1e-3);
    let near = near.unwrap_or_else(|| panic!("not proved alone at 1.1e-3"));
    let third = Vec3::Y * 3.7e-4;
    let c = [from, from + along * 3.7e-4, touch + third, touch];
    assert!(near.covers(&t, c));
    let swung = [from, from + Vec3::X * BESIDE, touch + third, touch];
    assert!(!near.covers(&t, swung));
    assert!(strip(3e-2).2.is_none());
}

/// A curve that runs nearly straight at the end, 2e-9 over the ground, into the disc proved for a
/// saddle 2e-7 over it: the strip is then 3e-8 to 1e-6 wide and reaches into the disc by as little,
/// less than the resolution. The join is over the two wherever outside the disc it starts, not only
/// where a halving of it falls in what they share.
#[test]
fn a_join_is_read_across_the_rim_of_the_disc_however_little_the_strip_enters_it() {
    const UP: f64 = 2e-9;
    let touch = Point3::new(3.0, 2.0, 0.0);
    let t = stated(2.0, 2e-7, touch).unwrap_or_else(|| panic!("no node"));
    let (a, _) = turned_ground(0.0, -5.0);
    let b = saddle(2.0, UP, [2.0, 4.0], [1.0, 3.0]);
    let (mut proved, mut thin) = (0, 0);
    for i in 1..=40 {
        // the curve's point at `y`, where `x y = -UP`, its tangent, and a point in the disc
        let y = t.held * (1.0 + 0.01 * f64::from(i));
        let at = |y: f64| touch + Vec3::new(-UP / y, y, 0.0);
        let along = Vec3::new(-UP / (y * y), -1.0, 0.0);
        let uv = [
            Point2::new(-UP / y, y),
            Point2::new(0.5 * (1.0 - UP / y), 0.5 * (1.0 + y)),
        ];
        let Some(strip) = Strip::into_disc([&a, &b], &t, uv, at(0.9 * t.held)) else {
            continue;
        };
        let third = y / 3.0;
        let c = [at(y), at(y) + along * third, touch + Vec3::Y * third, touch];
        assert!(strip.covers(&t, c), "{y}: {strip:?}");
        proved += 1;
        thin += u32::from(strip.wide < RES);
    }
    assert!(proved > 30 && thin > 10, "{proved} proved, {thin} thin");
}

/// The half of the ground from 30 to 210 degrees about the touch, the saddle on it `up`, and the touch
/// stated: two arms lead into it, along `y` and against `x`.
fn half_ground(up: f64) -> ([Surface; 2], [Extent2d; 2], TouchEnd) {
    let (a, ae) = turned_ground(30.0, -5.0);
    let b = saddle(2.0, up, [2.0, 4.0], [1.0, 3.0]);
    let be = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap_or_else(|| panic!("extent"));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let at = Point3::new(3.0, 2.0, 0.0);
    let t = stated_node([&a, &b], [&ae, &be], at, RES, &mut budget, &stop)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .unwrap_or_else(|| panic!("no node"));
    ([a, b], [ae, be], t)
}

/// Straight from each of `points` to the next, with `ends`; `like` for the rest of it.
fn line(points: Vec<[f64; 3]>, ends: [End; 2], like: &Branch) -> Branch {
    let last = points.len() - 1;
    let mut knots = vec![0.0];
    knots.extend((0_u32..).take(last + 1).map(f64::from));
    knots.push(knots[last + 1]);
    let knots = KnotVector::new(1, knots).unwrap_or_else(|e| panic!("{e:?}"));
    let curve = NurbsCurve::new(knots, points, None).unwrap_or_else(|e| panic!("{e:?}"));
    let [start, end] = ends;
    Branch {
        curve: Arc::new(curve),
        ends: Ends::Open { start, end },
        ..like.clone()
    }
}

/// `b` with its points' own parameters on the two surfaces, whatever it had.
fn placed(b: Branch, surfaces: [&Surface; 2]) -> Branch {
    let pcurves = surfaces.map(|s| {
        let foot = |p: &[f64; 3]| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            s.invert(Point3::from(*p), None, None, &mut budget, &stop)
                .unwrap_or_else(|e| panic!("{e:?}"))
                .into_foot()
                .at
                .to_array()
        };
        let feet = b.curve.points().iter().map(foot).collect();
        let c = NurbsCurve::new(b.curve.knot_vector().clone(), feet, None);
        Curve2::Nurbs(Arc::new(c.unwrap_or_else(|e| panic!("{e:?}"))))
    });
    Branch { pcurves, ..b }
}

const ON_SIDE: End = End::Rim(Rim::A);

/// Read after the march refused the arms of a stated node, an answer stands where its curves leave
/// the node's disc once by each arm, each to its own end on the side. The same answer with either
/// curve left out, or one of them twice, does not: the refusal does. Nor does the march's own, its
/// curves carried on to the node: read here, nothing says which end on the side each stands for.
#[test]
fn an_answer_that_misses_an_arm_does_not_take_the_place_of_the_refusal() {
    let up = -2e-7;
    let ([a, b], [ae, be], end) = half_ground(up);
    let whole = met(30.0, -5.0, up, Proofs::Sample).unwrap_or_else(|e| panic!("{e}"));
    let node = [RimCrossing::Node {
        at: Point3::new(3.0, 2.0, 0.0),
    }];
    let res = Resolution::new(Length::from_mm(2.0 * RES)).unwrap_or_else(|| panic!("resolution"));
    let read = |t: &Traced| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (s, e) = ([&a, &b], [&ae, &be]);
        by_arms(t, end.point, &node, s, e, res, &mut budget, &stop)
    };
    let [like, _] = whole.branches.as_slice() else {
        panic!("{whole:?}")
    };
    assert_eq!(end.crossed, 2, "{end:?}");
    assert_eq!(read(&whole), Err(SsiError::NodeArms { at: end.point }));
    // `x y = -up` from the side, which is 30 degrees up from `x`, to where the saddle ends
    let tan = 3.0_f64.sqrt().recip();
    let from = (-up / tan).sqrt();
    let curve = |sign: f64| {
        let points = (0..=400).map(|k| {
            // the way from the side to 1, in equal ratios
            let to = if sign > 0.0 { from * tan } else { from };
            let far = to * scx_num::fmath::powf(to.recip(), f64::from(k) / 400.0);
            let near = -up / far;
            let (x, y) = if sign > 0.0 {
                (near, far)
            } else {
                (-far, -near)
            };
            [3.0 + x, 2.0 + y, 0.0]
        });
        placed(line(points.collect(), [ON_SIDE; 2], like), [&a, &b])
    };
    let (p, q) = (curve(1.0), curve(-1.0));
    let sided = Traced {
        branches: vec![p.clone(), q.clone()],
        ..whole.clone()
    };
    assert_eq!(read(&sided), Ok(()));
    for branches in [
        vec![p.clone()],
        vec![q.clone()],
        vec![],
        vec![p.clone(), p.clone()],
        vec![p.clone(), q, p],
    ] {
        let n = branches.len();
        let t = Traced {
            branches,
            ..whole.clone()
        };
        assert_eq!(read(&t), Err(SsiError::NodeArms { at: end.point }), "{n}");
    }
}

/// The saddle on the ground itself: both curves run straight into the touch, with no crossing of a side
/// beside it. Where the survey left squares to the end, a march seeded on one of them only is
/// refused; seeded on both, it has both.
#[test]
fn a_node_that_squares_were_left_to_is_met_by_every_arm() {
    let ([a, b], [ae, be], t) = half_ground(0.0);
    assert!(t.held > 0.0 && t.chart.is_some(), "{t:?}");
    let (sin, cos) = scx_num::fmath::sin_cos(30_f64.to_radians());
    let seed = |x: f64, y: f64, side: Side| {
        let uv = [
            Point2::new(cos * x + sin * y, cos * y - sin * x),
            Point2::new(0.5 * (1.0 + x), 0.5 * (1.0 + y)),
        ];
        Seed::found(
            Point3::new(3.0 + x, 2.0 + y, 0.0),
            uv,
            Site::Edge { surface: 1, side },
        )
    };
    let marched = |seeds: &[Seed], owes: bool| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (s, e) = ([&a, &b], [&ae, &be]);
        // the two are 5e-9 apart at 1e-4, so the disc may be that wide, the sheets with it
        let end = [TouchEnd {
            owes,
            held: 1e-4,
            sheets: None,
            ..t
        }];
        let (rule, aim) = (Rule::CERTIFIED, Some(Length::from_mm(RES)));
        march(
            s,
            e,
            seeds,
            &[],
            &[],
            &end,
            RES,
            RES,
            aim,
            None,
            false,
            rule,
            &mut budget,
            &stop,
        )
        .map(|m| m.branches.len())
    };
    let (up, back) = (seed(0.0, 1.0, Side::VHigh), seed(-1.0, 0.0, Side::ULow));
    assert_eq!(marched(&[up, back], true), Ok(2));
    assert_eq!(marched(&[up], false), Ok(1));
    for one in [up, back] {
        let refused = marched(&[one], true);
        assert_eq!(refused, Err(SsiError::NodeArms { at: t.point }));
    }

    // Gone on with, with nothing more or with a start in the disc, the end keeps its two arms and
    // is not asked for them again.
    let go = |seeds: &[Seed], from: Option<Going<'_>>| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let end = [TouchEnd {
            owes: true,
            held: 1e-4,
            sheets: None,
            ..t
        }];
        let (rule, aim) = (Rule::CERTIFIED, Some(Length::from_mm(RES)));
        let (s, e) = ([&a, &b], [&ae, &be]);
        search(
            s,
            e,
            seeds,
            &[],
            &[],
            &end,
            RES,
            RES,
            aim,
            None,
            false,
            rule,
            from,
            &[],
            true,
            &mut budget,
            &stop,
        )
        .unwrap_or_else(|e| panic!("{e:?}"))
    };
    for more in [&[][..], &[seed(0.0, 5e-5, Side::VHigh)][..]] {
        let (marched, walked) = go(&[up, back], None);
        assert_eq!(marched.by_each, [t.point]);
        let from = Going {
            marched,
            walked: walked.unwrap_or_default(),
            held: &[],
            within: &[],
            lost: &[],
        };
        let (on, _) = go(more, Some(from));
        assert_eq!((on.branches.len(), on.by_each), (2, vec![t.point]));
    }

    // Matched at the disc's rim, an arm is still held as far as it was read outside: a branch that
    // ends short of a place beyond the disc lacks it, and an answer finished so is refused.
    let end = TouchEnd {
        owes: true,
        held: 1e-4,
        sheets: None,
        ..t
    };
    let (s, e) = ([&a, &b], [&ae, &be]);
    let arms = arms_of(s, e, &end, RES).unwrap_or_else(|| panic!("no arms"));
    let lacks = |m: &Marched| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let rims: Option<Vec<Vec<AtRim>>> = (m.branches.iter())
            .map(|b| b.crosses(end.point, end.held))
            .collect();
        let rims = rims.unwrap_or_else(|| panic!("no crossings")).concat();
        let one_each = by_each_arm(s, e, &end, &rims, RES, &mut budget, &stop)
            .unwrap_or_else(|e| panic!("{e:?}"));
        assert!(one_each && m.by_each == [end.point]);
        m.unmet(s, &end, &arms, RES, None, &mut budget, &stop)
            .unwrap_or_else(|e| panic!("{e:?}"))
    };
    let (mut m, _) = go(&[up, back], None);
    let whole = lacks(&m);
    assert_eq!(whole, Unmet::default());
    assert_eq!(m.settle_arms(&[(end, whole)], Rule::CERTIFIED), Ok(()));
    let node = (m.nodes.iter())
        .position(|n| (n.point - end.point).length() <= RES)
        .unwrap_or_else(|| panic!("no node"));
    let along_y = (m.branches.iter())
        .position(|b| b.curve.points().iter().all(|p| (p[0] - 3.0).abs() < 1e-5))
        .unwrap_or_else(|| panic!("no arm along y"));
    // The places are 8e-6 out and each twice as far as the last.
    for (short, missed) in [(0.002, 0.002_048), (0.005, 0.008_192)] {
        let to = vec![[3.0, 2.0, 0.0], [3.0, 2.0 + short, 0.0]];
        m.branches[along_y] = line(to, [End::Node(node), ON_SIDE], &m.branches[along_y]);
        let state = lacks(&m);
        let [(at, _)] = state.lost[..] else {
            panic!("{short}: {state:?}");
        };
        let off = (at - Point3::new(3.0, 2.0 + missed, 0.0)).length();
        assert!(off < 1e-9, "{short}: {at:?}");
        let refused = SsiError::Unresolved {
            at: end.point,
            size: Length::from_mm(end.err),
        };
        assert_eq!(
            m.settle_arms(&[(end, state)], Rule::CERTIFIED),
            Err(refused)
        );
    }
}

/// The saddle on the ground over windows so narrow, `w` either way, that no step fits between the disc
/// and their sides: a march seeded on one of the four arms finds no point on the others. The end is no
/// side's and no square was left to it, and the march is refused all the same, not answered with the
/// arms it has. Over a wider one, seeded on all four, it has them. Where its budget or the stop ends the
/// walk, it says that.
#[test]
fn a_crossing_whose_second_curve_has_no_seed_is_refused() {
    let ((a, _), b) = (ground(), saddle(2.0, 0.0, [2.0, 4.0], [1.0, 3.0]));
    let at = Point3::new(3.0, 2.0, 0.0);
    for (w, wide) in [(1e-5, false), (1.3e-5, false), (1e-2, true)] {
        let about = |x: f64, y: f64, by: f64| {
            Extent2d::from_bounds(x - by, y - by, x + by, y + by)
                .unwrap_or_else(|| panic!("extent"))
        };
        let (ae, be) = (about(3.0, 2.0, w), about(0.5, 0.5, 0.5 * w));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let t = stated_node([&a, &b], [&ae, &be], at, RES, &mut budget, &stop)
            .unwrap_or_else(|e| panic!("{e:?}"))
            .unwrap_or_else(|| panic!("no node"));
        assert!(t.held > RES && 4.0 * t.held < w && !t.owes, "{t:?}");
        let seed = |x: f64, y: f64, side: Side| {
            let uv = [
                Point2::new(3.0 + x, 2.0 + y),
                Point2::new(0.5 + 0.5 * x, 0.5 + 0.5 * y),
            ];
            Seed::found(
                Point3::new(3.0 + x, 2.0 + y, 0.0),
                uv,
                Site::Edge { surface: 1, side },
            )
        };
        let marched = |seeds: &[Seed], owes: bool, budget: &mut Budget, stop: &Stop| {
            march(
                [&a, &b],
                [&ae, &be],
                seeds,
                &[],
                &[],
                &[TouchEnd { owes, ..t }],
                RES,
                RES,
                Some(Length::from_mm(RES)),
                None,
                false,
                Rule::CERTIFIED,
                budget,
                stop,
            )
            .map(|m| (m.branches.len(), m.by_each))
        };
        let all = [
            seed(0.0, w, Side::VHigh),
            seed(w, 0.0, Side::UHigh),
            seed(0.0, -w, Side::VLow),
            seed(-w, 0.0, Side::ULow),
        ];
        if wide {
            let got = marched(&all, false, &mut Budget::unlimited(), &stop);
            let whole = matches!(&got, Ok((4, each)) if *each == [t.point]);
            assert!(whole, "{w}: {got:?}");
        } else {
            for (n, owes) in [(1, false), (1, true), (2, false)] {
                let got = marched(&all[..n], owes, &mut Budget::unlimited(), &stop);
                let refused = Err(SsiError::NodeArms { at: t.point });
                assert_eq!(got, refused, "{w} {owes} {n}");
            }
        }
        let spent = marched(&all, false, &mut Budget::new(1), &stop);
        assert!(matches!(spent, Err(SsiError::Budget(_))), "{w}: {spent:?}");
        let halt = Stop::new();
        halt.set();
        let halted = marched(&all, false, &mut Budget::unlimited(), &halt);
        assert_eq!(halted, Err(SsiError::Stopped), "{w}");
    }
}

/// Two whole lines crossing at a touch the caller only tells of ([`RimCrossing::Touch`]): both come
/// with it told, two tenths of the resolution apart or not, and the same with a point told that is
/// none. A budget that runs out anywhere on the way is said as that, and so is a stop: neither is
/// taken for a pair that has no answer.
#[test]
fn a_touch_told_of_is_answered_or_said_to_be_cut_short() {
    let at = Point3::new(3.0, 2.0, 0.0);
    for up in [0.0, 2e-7] {
        let ((a, ae), b) = (ground(), saddle(2.0, up, [2.0, 4.0], [1.0, 3.0]));
        let be = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap_or_else(|| panic!("extent"));
        let met = |told: &[Point3], budget: &mut Budget, stop: &Stop| {
            let told: Vec<_> = (told.iter()).map(|&at| RimCrossing::Touch { at }).collect();
            let res =
                Resolution::new(Length::from_mm(2.0 * RES)).unwrap_or_else(|| panic!("resolution"));
            intersect_crossing_under(
                &a,
                &ae,
                &b,
                &be,
                [Accuracy::ZERO; 2],
                [Length::ZERO; 2],
                &told,
                res,
                res.approx(),
                false,
                Proofs::Prove,
                super::super::SideReach::Half,
                budget,
                stop,
            )
            .map(|d| d.settle_with(|_| ()).0)
            .map_err(|r| r.error)
        };
        let free = |told: &[Point3]| met(told, &mut Budget::unlimited(), &Stop::new());
        let whole = free(&[at]).unwrap_or_else(|e| panic!("{up}: {e:?}"));
        let reach: f64 = (whole.branches.iter())
            .flat_map(|b| b.curve.points().windows(2))
            .map(|w| (Point3::from(w[1]) - Point3::from(w[0])).length())
            .sum();
        assert!((reach - 4.0).abs() < 1e-2, "{up}: {reach}");
        let none = at + Vec3::new(0.3, 0.2, 0.0);
        assert_eq!(format!("{:?}", free(&[none])), format!("{:?}", free(&[])));
        let (mut cut, mut done) = (0, 0);
        for k in 0..40 {
            match met(&[at], &mut Budget::new(1 << k), &Stop::new()) {
                Ok(t) => {
                    assert_eq!(t.branches.len(), whole.branches.len(), "{up} {k}");
                    done += 1;
                }
                Err(e) => {
                    assert!(matches!(e, SsiError::Budget(_)), "{up} {k}: {e:?}");
                    cut += 1;
                }
            }
        }
        assert!(cut > 0 && done > 0, "{up}: {cut} {done}");
        let halt = Stop::new();
        halt.set();
        let halted = met(&[at], &mut Budget::unlimited(), &halt);
        assert!(matches!(halted, Err(SsiError::Stopped)), "{up}: {halted:?}");
    }
}

/// The plane `z = 2 (x - 3) + (y - 2)`, which meets the ground on a line through the touch, neither of
/// the saddle's two.
fn plane(x: f64, y: f64) -> [f64; 3] {
    [x, y, 2.0 * (x - 3.0) + (y - 2.0)]
}

/// A second saddle that touches the ground where the first does, its two lines 27 degrees from the first's.
fn second(x: f64, y: f64) -> [f64; 3] {
    [
        x - 0.5 * (y - 2.0),
        y + 0.5 * (x - 3.0),
        (x - 3.0) * (y - 2.0),
    ]
}

/// A net of two sheets, `u` along both: the saddle on the ground over `u` from 0 to 1, on from its far
/// side, then back over the saddle as `over`, a function of the saddle's own `x` and `y`, `u` from 2
/// to 3.
fn folded(over: fn(f64, f64) -> [f64; 3]) -> Surface {
    two_sheets(|x, y| [x, y, (x - 3.0) * (y - 2.0)], over)
}

/// That net with `first` in the saddle's place.
fn two_sheets(first: fn(f64, f64) -> [f64; 3], over: fn(f64, f64) -> [f64; 3]) -> Surface {
    let us = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]);
    let vs = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]);
    let points = vec![
        first(2.0, 1.0),
        first(2.0, 3.0),
        first(4.0, 1.0),
        first(4.0, 3.0),
        over(4.0, 1.0),
        over(4.0, 3.0),
        over(2.0, 1.0),
        over(2.0, 3.0),
    ];
    let net = Net::new(4, 2, points).unwrap_or_else(|e| panic!("{e:?}"));
    let knots = |k: Result<KnotVector, _>| k.unwrap_or_else(|e| panic!("{e:?}"));
    let net = NurbsSurface::new(knots(us), knots(vs), net, None);
    Surface::Nurbs(Arc::new(net.unwrap_or_else(|e| panic!("{e:?}"))))
}

/// A start at a stated touch is the end's own on the end's sheets alone. On the sheet of a folded net
/// that comes back through the touch the same point starts a curve of its own: the first walk walks
/// it, an answer without that curve is said to lack it, and going on walks it too. On the end's own
/// sheets it is the end's, each time. No march answers with the saddle's two curves alone.
#[test]
fn a_start_on_a_sheet_that_comes_back_through_the_touch_is_walked() {
    let (a, b) = (ground().0, folded(plane));
    let extent = |x0: f64, y0: f64, x1: f64, y1: f64| {
        Extent2d::from_bounds(x0, y0, x1, y1).unwrap_or_else(|| panic!("extent"))
    };
    // the way from the one sheet to the other lies past the ground's sides
    let (ae, be) = (extent(2.5, 1.5, 3.5, 2.5), extent(0.0, 0.0, 3.0, 1.0));
    let at = Point3::new(3.0, 2.0, 0.0);
    let stop = Stop::new();
    let t = stated_node(
        [&a, &b],
        [&ae, &extent(0.0, 0.0, 1.0, 1.0)],
        at,
        RES,
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .unwrap_or_else(|| panic!("no node"));
    assert!(t.held > RES && t.chart.is_some(), "{t:?}");
    let on = [Point2::new(3.0, 2.0), Point2::new(0.5, 0.5)];
    let other = [on[0], Point2::new(2.5, 0.5)];
    assert_eq!(b.point(other[1]), t.point);
    assert!(t.holds([&a, &b], on, at) && !t.is_beside([&a, &b], on, at));
    assert!(!t.holds([&a, &b], other, at) && t.is_beside([&a, &b], other, at));

    let arm = |x: f64, y: f64, side: Side| {
        let uv = [
            Point2::new(3.0 + x, 2.0 + y),
            Point2::new(0.5 * (1.0 + x), 0.5 * (1.0 + y)),
        ];
        let site = Site::Edge { surface: 0, side };
        Seed::found(Point3::new(3.0 + x, 2.0 + y, 0.0), uv, site)
    };
    let arms = [
        arm(0.0, 0.5, Side::VHigh),
        arm(0.5, 0.0, Side::UHigh),
        arm(0.0, -0.5, Side::VLow),
        arm(-0.5, 0.0, Side::ULow),
    ];
    let start = |uv: [Point2; 2]| Seed::found(at, uv, Site::Interior);
    let walk = |seeds: &[Seed], from: Option<Going<'_>>| {
        search(
            [&a, &b],
            [&ae, &be],
            seeds,
            &[],
            &[],
            &[t],
            RES,
            RES,
            Some(Length::from_mm(RES)),
            None,
            false,
            Rule::CERTIFIED,
            from,
            &[],
            true,
            &mut Budget::unlimited(),
            &stop,
        )
    };
    // The start's own line leaves by the ground's sides, where no crossing is seeded: walked, it is
    // refused there. Passed over, it would leave the saddle's two curves as the answer.
    let walked = |got: Result<usize, SsiError>| match got {
        Err(SsiError::Stalled { at: end, .. }) => {
            let d = end - at;
            assert!(
                (2.0 * d.x + d.y).abs() < 1e-3 && d.length() > 0.4,
                "{end:?}"
            );
        }
        got => panic!("{got:?}"),
    };
    let count = |r: Result<(Marched, _), SsiError>| r.map(|(m, _)| m.branches.len());
    let with = |uv: [Point2; 2]| [&arms[..], &[start(uv)]].concat();
    assert_eq!(count(walk(&with(on), None)), Ok(4));
    walked(count(walk(&with(other), None)));

    let candidates = Candidates::new(
        &a,
        &ae,
        &b,
        &be,
        [Accuracy::ZERO; 2],
        Resolution::new(Length::from_mm(2.0 * RES)).unwrap_or_else(|| panic!("resolution")),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let piece = (candidates.piece_of_a(ae)).zip(candidates.piece_of_b(extent(2.0, 0.0, 3.0, 1.0)));
    let (pa, pb) = piece.unwrap_or_else(|| panic!("no piece"));
    let plan = Plan {
        pair: PiecePair::new(pa, pb),
        loops: Loops::Monotone { along: Vec3::X },
        seeds: vec![start(on), start(other)],
        about: true,
    };
    let (mut m, _) = walk(&arms, None).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(m.branches.len(), 4);
    let lacks = m.lacks(
        [&a, &b],
        std::slice::from_ref(&plan),
        &[],
        &[t],
        &[at],
        RES,
        &mut Budget::unlimited(),
        &stop,
    );
    let lacks = lacks.unwrap_or_else(|e| panic!("{e:?}"));
    let uvs = |seeds: &[Seed]| seeds.iter().map(|s| s.uv).collect::<Vec<_>>();
    assert_eq!(
        (uvs(&lacks.held), uvs(&lacks.seeds)),
        (vec![on], vec![other])
    );
    assert!(lacks.beside.is_empty() && lacks.within.is_empty());
    let on_with = |seeds: &[Seed]| {
        let (marched, first) = walk(&arms, None).unwrap_or_else(|e| panic!("{e:?}"));
        let from = Going {
            marched,
            walked: first.unwrap_or_default(),
            held: &lacks.held,
            within: &[],
            lost: &[],
        };
        count(walk(seeds, Some(from)))
    };
    assert_eq!(on_with(&[start(on)]), Ok(4));
    walked(on_with(&lacks.seeds));

    // The whole pair: with the third line where the touch is told; stated, with it or refused.
    for told in [RimCrossing::Touch { at }, RimCrossing::Node { at }] {
        let got = intersect_crossing_under(
            &a,
            &ae,
            &b,
            &be,
            [Accuracy::ZERO; 2],
            [Length::ZERO; 2],
            &[told],
            Resolution::new(Length::from_mm(2.0 * RES)).unwrap_or_else(|| panic!("resolution")),
            Length::from_mm(2.0 * RES),
            false,
            Proofs::Prove,
            super::super::SideReach::Half,
            &mut Budget::unlimited(),
            &stop,
        )
        .map(|d| d.settle_with(|_| ()).0)
        .map_err(|r| r.error);
        if matches!(told, RimCrossing::Touch { .. }) {
            assert!(got.is_ok(), "{got:?}");
        }
        if let Ok(got) = got {
            let long: f64 = (got.branches.iter())
                .flat_map(|b| b.curve.points().windows(2))
                .map(|w| (Point3::from(w[1]) - Point3::from(w[0])).length())
                .sum();
            assert!((long - 2.0 - 1.25_f64.sqrt()).abs() < 1e-2, "{long}");
        }
    }
}

/// The saddle on the ground over `u` from 0 to 1, on from its far side, then back over `u` from 2 to 3
/// as the bowl `0.01 (|p - c|^2 - 0.01)`: it meets the ground in the circle of radius 0.1 about `c`,
/// 0.002 steep. The bowl lies `low` under that. Of second degree both ways, so exact.
fn bowl_over_saddle([cx, cy]: [f64; 2], low: f64) -> Surface {
    let square = |lo: f64, c: f64| {
        let (p, q) = (lo - c, lo + 2.0 - c);
        [p * p, p * q, q * q]
    };
    let (sx, sy) = (square(2.0, cx), square(1.0, cy));
    let (xs, ys) = ([2.0, 3.0, 4.0], [1.0, 2.0, 3.0]);
    let bowl = |i: usize| [0, 1, 2].map(|j| [xs[i], ys[j], 0.01 * (sx[i] + sy[j] - 0.01) - low]);
    let rows = [
        xs.map(|x| ys.map(|y| [x, y, (x - 3.0) * (y - 2.0)]))
            .to_vec(),
        vec![ys.map(|y| [6.0, y, 1.0])],
        [2, 1, 0].map(bowl).to_vec(),
    ];
    let points = rows.concat().concat();
    let us = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0]);
    let vs = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let knots = |k: Result<KnotVector, _>| k.unwrap_or_else(|e| panic!("{e:?}"));
    let net = Net::new(7, 3, points).unwrap_or_else(|e| panic!("{e:?}"));
    let net = NurbsSurface::new(knots(us), knots(vs), net, None);
    Surface::Nurbs(Arc::new(net.unwrap_or_else(|e| panic!("{e:?}"))))
}

/// A small closed curve through a stated touch, on another sheet than the touch is on. Its one start is on
/// the ray from its common normal (row PF9787), and lies at the touch itself: beside the end, on the other
/// sheet, so none of the end's (row PF9740). With the four arms' starts it gives the loop its
/// own walk; taken for the end's, the arms alone would be the answer.
#[test]
fn a_loop_s_start_at_the_touch_on_another_sheet_is_walked() {
    let extent = |x0: f64, y0: f64, x1: f64, y1: f64| {
        Extent2d::from_bounds(x0, y0, x1, y1).unwrap_or_else(|| panic!("extent"))
    };
    let a = ground().0;
    // The touch's foot on the net is one of its two: the end on the saddle is proved on a net whose
    // bowl is 1 lower, the saddle the same.
    let [b, far] = [0.0, 1.0].map(|low| bowl_over_saddle([2.9, 2.0], low));
    let (ae, be) = (extent(2.5, 1.5, 3.5, 2.5), extent(0.0, 0.0, 3.0, 1.0));
    let (at, stop) = (Point3::new(3.0, 2.0, 0.0), Stop::new());
    let first = extent(0.0, 0.0, 1.0, 1.0);
    let budget = &mut Budget::unlimited();
    let t = stated_node([&a, &far], [&ae, &first], at, RES, budget, &stop)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .unwrap_or_else(|| panic!("no node"));
    let res = Resolution::new(Length::from_mm(2.0 * RES)).unwrap_or_else(|| panic!("resolution"));
    let survey = Survey::new(&a, &ae, &b, &be, [Accuracy::ZERO; 2], res, budget, &stop)
        .unwrap_or_else(|e| panic!("{e:?}"));
    let found = survey.candidates();
    let sheet = extent(2.0, 0.0, 3.0, 1.0);
    let (pa, pb) = (found.piece_of_a(ae))
        .zip(found.piece_of_b(sheet))
        .unwrap_or_else(|| panic!("no piece"));
    let starts = survey
        .loop_starts(&PiecePair::new(pa, pb), budget, &stop)
        .unwrap_or_else(|e| panic!("{e:?}"));
    let [start] = starts[..] else {
        panic!("{starts:?}");
    };
    assert!((start.point - at).length() < 1e-9, "{start:?}");
    assert!(t.is_beside([&a, &b], start.uv, start.point));
    assert!(!t.holds([&a, &b], start.uv, start.point));

    let arm = |x: f64, y: f64, side: Side| {
        let on = [
            Point2::new(3.0 + x, 2.0 + y),
            Point2::new(0.5 * (1.0 + x), 0.5 * (1.0 + y)),
        ];
        let site = Site::Edge { surface: 0, side };
        Seed::found(Point3::new(3.0 + x, 2.0 + y, 0.0), on, site)
    };
    let mut seeds = vec![
        arm(0.0, 0.5, Side::VHigh),
        arm(0.5, 0.0, Side::UHigh),
        arm(0.0, -0.5, Side::VLow),
        arm(-0.5, 0.0, Side::ULow),
    ];
    let mut walk = |seeds: &[Seed]| {
        let (m, _) = search(
            [&a, &b],
            [&ae, &be],
            seeds,
            &[],
            &[],
            &[t],
            RES,
            RES,
            Some(Length::from_mm(RES)),
            None,
            false,
            Rule::CERTIFIED,
            None,
            &[],
            true,
            budget,
            &stop,
        )
        .unwrap_or_else(|e| panic!("{e:?}"));
        let closed = |b: &&Branch| matches!(b.ends, Ends::Closed);
        (m.branches.len(), m.branches.iter().filter(closed).count())
    };
    assert_eq!(walk(&seeds), (4, 0));
    seeds.push(start);
    assert_eq!(walk(&seeds), (5, 1));
}

/// Two saddles that touch the ground at one place, on two sheets of one net: the crossing on the other
/// sheet than the end is stated on is not the end's. An answer with the end's four arms lacks it, the
/// survey keeps it beside the first one, and a march given it leaves the pair open. On the sheet the
/// end is stated on it is the end, each time, whichever of the two that is.
#[test]
fn a_second_crossing_at_the_touch_on_another_sheet_is_not_the_end_s() {
    let (a, b) = (ground().0, folded(second));
    let extent = |x0: f64, y0: f64, x1: f64, y1: f64| {
        Extent2d::from_bounds(x0, y0, x1, y1).unwrap_or_else(|| panic!("extent"))
    };
    let (ae, be) = (extent(2.5, 1.5, 3.5, 2.5), extent(0.0, 0.0, 3.0, 1.0));
    let (at, stop) = (Point3::new(3.0, 2.0, 0.0), Stop::new());
    let res = Resolution::new(Length::from_mm(2.0 * RES)).unwrap_or_else(|| panic!("resolution"));
    let survey = Survey::new(
        &a,
        &ae,
        &b,
        &be,
        [Accuracy::ZERO; 2],
        res,
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let found = survey.candidates();
    let sheets = [0.5, 2.5];
    // The touch's foot on the net is one of its two: the end on the second sheet is proved on a net
    // whose first one is 1 higher, the second the same.
    let far = two_sheets(|x, y| [x, y, (x - 3.0) * (y - 2.0) + 1.0], second);
    let sheet = [extent(0.0, 0.0, 1.0, 1.0), extent(2.0, 0.0, 3.0, 1.0)];
    let ends = [(&b, sheet[0]), (&far, sheet[1])].map(|(net, sheet)| {
        let mut budget = Budget::unlimited();
        stated_node([&a, net], [&ae, &sheet], at, RES, &mut budget, &stop)
            .unwrap_or_else(|e| panic!("{e:?}"))
            .unwrap_or_else(|| panic!("no node"))
    });
    // The same pair with no halving of a piece at the touch, so that the survey proves both crossings.
    let off_middle = (
        extent(2.53, 1.46, 3.48, 2.51),
        extent(0.07, 0.06, 2.96, 1.0),
    );
    let askew = Survey::new(
        &a,
        &off_middle.0,
        &b,
        &off_middle.1,
        [Accuracy::ZERO; 2],
        res,
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    // The crossing the critical solve proves on each sheet, no ray from it.
    let plans = sheets.map(|u| {
        let piece = found.piece_of_a(extent(2.6, 1.6, 3.4, 2.4));
        let piece = piece.zip(found.piece_of_b(extent(u - 0.1, 0.4, u + 0.1, 0.6)));
        let (pa, pb) = piece.unwrap_or_else(|| panic!("no piece"));
        let plans = survey.examine(PiecePair::new(pa, pb), &mut Budget::unlimited(), &stop);
        let mut plans = plans.unwrap_or_else(|e| panic!("{e:?}"));
        assert_eq!(plans.len(), 1);
        let plan = Plan {
            about: true,
            ..plans.remove(0)
        };
        let [node] = nodes_of(&plan)[..] else {
            panic!("{plan:?}")
        };
        assert!((node.point - at).length() < 1e-9 && (node.uv[1].x - u).abs() < 1e-9);
        assert!(node.ray.is_empty());
        plan
    });

    // the four arms of either saddle, at the ground's sides
    let arm = |u: f64, x: f64, y: f64, side: Side| {
        let v = Point2::new(u + 0.5 * x * (1.5 - u).signum(), 0.5 + 0.5 * y);
        let p = b.point(v);
        assert!(p.z.abs() < 1e-12, "{p:?}");
        let site = Site::Edge { surface: 0, side };
        Seed::found(p, [Point2::new(p.x, p.y), v], site)
    };
    let arms = sheets.map(|u| {
        let sides = [Side::VHigh, Side::UHigh, Side::VLow, Side::ULow];
        let ways = [(0.0, 0.5), (0.5, 0.0), (0.0, -0.5), (-0.5, 0.0)];
        std::array::from_fn::<_, 4, _>(|k| arm(u, ways[k].0, ways[k].1, sides[k]))
    });
    let walk = |t: TouchEnd, seeds: &[Seed], nodes: &[&Critical]| {
        march(
            [&a, &b],
            [&ae, &be],
            seeds,
            nodes,
            &[],
            &[t],
            RES,
            RES,
            Some(Length::from_mm(RES)),
            None,
            false,
            Rule::CERTIFIED,
            &mut Budget::unlimited(),
            &stop,
        )
    };
    for (own, other) in [(0, 1), (1, 0)] {
        let t = ends[own];
        let mut m = walk(t, &arms[own], &[]).unwrap_or_else(|e| panic!("{own}: {e:?}"));
        assert_eq!((m.branches.len(), m.arms_at([&a, &b], &t)), (4, 4));
        for (sheet, outstanding) in [(own, 0), (other, 1)] {
            let lacks = m.lacks(
                [&a, &b],
                std::slice::from_ref(&plans[sheet]),
                &[],
                &[t],
                &[at],
                RES,
                &mut Budget::unlimited(),
                &stop,
            );
            let lacks = lacks.unwrap_or_else(|e| panic!("{e:?}"));
            assert_eq!(lacks.points.len(), outstanding, "{own} {sheet}");
        }
        // The arms of the one saddle do not stand for the other's.
        assert_eq!(m.arms_at([&a, &b], &ends[other]), 0);
        assert!(!m.reaches([&a, &b], &ends[other]) && m.reaches([&a, &b], &t));
        let given = walk(t, &arms[own], &nodes_of(&plans[own]));
        assert_eq!(given.map(|m| m.branches.len()), Ok(4));
        let given = walk(t, &arms[own], &nodes_of(&plans[other]));
        let given = given.map(|m| m.branches.len());
        assert!(
            matches!(given, Err(SsiError::Unresolved { .. })),
            "{given:?}"
        );
        // Nor does the survey take the two for one, as it does where no end is stated.
        let surveyed = |stated: &[TouchEnd]| {
            let judge = &mut |_: &PiecePair, _: Point3, _: f64, _: &mut Budget| Judged::Refused;
            let (mut budget, how) = (Budget::unlimited(), Seeding::Proved);
            let (plans, _) = askew
                .plans_with(judge, stated, how, &mut budget, &stop)
                .unwrap_or_else(|e| panic!("{e:?}"));
            plans.iter().flat_map(nodes_of).count()
        };
        assert_eq!((surveyed(&[]), surveyed(&[t])), (1, 2));
    }

    // The whole pair is refused, never answered with one saddle's lines.
    for (told, (ae, be)) in [RimCrossing::Touch { at }, RimCrossing::Node { at }]
        .into_iter()
        .flat_map(|t| [(t, (ae, be)), (t, off_middle)])
    {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = intersect_crossing_under(
                &a,
                &ae,
                &b,
                &be,
                [Accuracy::ZERO; 2],
                [Length::ZERO; 2],
                &[told],
                res,
                res.approx(),
                false,
                proofs,
                super::super::SideReach::Half,
                &mut Budget::unlimited(),
                &stop,
            )
            .map(|d| d.settle_with(|_| ()).0.branches.len())
            .map_err(|r| r.error);
            // A touch told is asked for its arms, and refused as owing them.
            let refused = matches!(
                (told, &got),
                (RimCrossing::Touch { .. }, Err(SsiError::NodeArms { .. }))
                    | (_, Err(SsiError::Unresolved { .. }))
            );
            assert!(refused, "{told:?} {proofs:?}: {got:?}");
        }
    }
}

/// The crossings a plan's critical solve proved.
fn nodes_of(plan: &Plan) -> Vec<&Critical> {
    let Loops::Critical { points, .. } = &plan.loops else {
        return Vec::new();
    };
    let node = |c: &&Critical| c.kind == CriticalKind::Node;
    points.iter().filter(node).collect()
}

/// The saddle a fifth of the resolution past the ground: each curve leaves the ground beside the touch,
/// 7e-4 from it, and is carried on to it from a vertex outside the disc. A place between the two lies
/// off that span and over the strip proved for it, and is the span's; not where the branch ends short
/// of the strip's start.
#[test]
fn a_place_on_the_way_into_the_disc_is_the_carried_span_s() {
    let up: f64 = -2e-7;
    let ([a, b], [ae, be], t) = half_ground(up);
    let end = TouchEnd { owes: true, ..t };
    assert!(t.held > 0.0 && t.crossed == 2, "{t:?}");
    let (sin, cos) = scx_num::fmath::sin_cos(30_f64.to_radians());
    let seed = |x: f64, y: f64, site: Site| {
        let uv = [
            Point2::new(cos * x + sin * y, cos * y - sin * x),
            Point2::new(0.5 * (1.0 + x), 0.5 * (1.0 + y)),
        ];
        Seed::found(Point3::new(3.0 + x, 2.0 + y, 0.0), uv, site)
    };
    let on = |surface: usize, side: Side| Site::Edge { surface, side };
    let r = (-up / (sin * cos)).sqrt();
    let seeds = [
        seed(-up, 1.0, on(1, Side::VHigh)),
        seed(-1.0, up, on(1, Side::ULow)),
        seed(r * cos, r * sin, on(0, Side::VLow)),
        seed(-r * cos, -r * sin, on(0, Side::VLow)),
    ];
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (s, e) = ([&a, &b], [&ae, &be]);
    let (rule, aim) = (Rule::CERTIFIED, Some(Length::from_mm(RES)));
    let ends = [end];
    let mut m = march(
        s,
        e,
        &seeds,
        &[],
        &[],
        &ends,
        RES,
        RES,
        aim,
        None,
        false,
        rule,
        &mut budget,
        &stop,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!((m.branches.len(), m.ways.len()), (2, 2));
    let arms = arms_of(s, e, &end, RES).unwrap_or_else(|| panic!("no arms"));
    let mut of = |m: &Marched, arms: &[ArmSight]| {
        m.unmet(s, &end, arms, RES, None, &mut budget, &stop)
            .unwrap_or_else(|e| panic!("{e:?}"))
    };
    assert_eq!(of(&m, &arms), Unmet::default());
    // Without its strips the answer would lack a place: they are what settles it.
    let ways = core::mem::take(&mut m.ways);
    let without = of(&m, &arms).lost;
    m.ways = ways;
    let over = without.first().unwrap_or_else(|| panic!("none lost")).0;
    // Another sheet of either surface that comes back over the strip or the disc, with a meeting
    // there on no branch: it has the same place across, and other parameters.
    let own = (arms.iter().flat_map(|a| &a.places))
        .find(|p| p.point == over)
        .unwrap_or_else(|| panic!("no place at {over:?}"));
    let rise = 0.1 * (over - end.point).length();
    for (point, uv) in [
        (over + Vec3::Z * rise, own.uv),
        (end.point + Vec3::Z * (0.5 * t.held), end.uv),
    ] {
        let mut meets = |uv: [Point2; 2]| {
            let mut other = arms.clone();
            let place = (other.iter_mut().flat_map(|a| &mut a.places))
                .find(|p| p.point == over)
                .unwrap_or_else(|| panic!("no place at {over:?}"));
            (place.point, place.uv) = (point, uv);
            of(&m, &other)
        };
        assert_eq!(meets(uv), Unmet::default(), "on the proved sheets");
        for k in 0..2 {
            let mut far = uv;
            far[k] += Vec2::new(0.4, 0.0);
            assert_eq!(meets(far).lost, [(point, far)], "{k}");
        }
    }
    let mut lacks = |m: &Marched| of(m, &arms);
    let node = (m.nodes.iter())
        .position(|n| (n.point - end.point).length() <= RES)
        .unwrap_or_else(|| panic!("no node"));
    let along_y = (m.branches.iter())
        .position(|b| b.curve.points().iter().any(|p| p[1] > 2.5))
        .unwrap_or_else(|| panic!("no arm along y"));
    let to = vec![[3.0, 2.0, 0.0], [3.0, 2.0 + 1.05 * t.held, 0.0]];
    m.branches[along_y] = line(to, [End::Node(node), ON_SIDE], &m.branches[along_y]);
    let state = lacks(&m);
    assert_eq!(state.lost.len(), 1, "{state:?}");
    let (at, _) = state.lost[0];
    assert!((at - end.point).length() > t.held && at.y > 2.0, "{at:?}");
}

/// Where squares were left to the end, a march whose curve then has no certificate still owes the end its
/// arms, and says so. Two cylinders of radii 1 and 1 - 1e-6 cross square to each other, one curve of
/// theirs passing the stated touch 1.4e-3 by inside the first one's extent. The second, asked for over
/// more than a turn, has no form to prove a span on. Where no square was left to the end the refusal is
/// the span's. A budget that runs out is said as that.
#[test]
fn a_march_that_fails_before_its_arms_are_told_owes_them() {
    const LESS: f64 = 1.0 - 1e-6;
    let cylinder = |along: Vec3, radius: f64| {
        let frame = Frame::new(Point3::ORIGIN, along, Vec3::Z).unwrap_or_else(|| panic!("frame"));
        let c = Cylinder::new(frame, Length::from_mm(radius), Sense::Forward);
        Surface::Cylinder(c.unwrap_or_else(|e| panic!("{e:?}")))
    };
    let (a, b) = (cylinder(Vec3::X, 1.0), cylinder(Vec3::Y, LESS));
    let extent = |u: [f64; 2]| {
        Extent2d::from_bounds(u[0], -0.8, u[1], 0.8).unwrap_or_else(|| panic!("extent"))
    };
    // the angle by arc length
    let top = 0.4;
    let (ae, be, past) = (extent([0.0, top]), extent([-1.0, 1.0]), extent([-3.5, 3.5]));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let t = stated_node([&a, &b], [&ae, &be], TOUCH, 1e-5, &mut budget, &stop)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .unwrap_or_else(|| panic!("no node"));
    assert!(
        t.held > 1.5e-3 && t.chart.is_some() && t.crossed == 0,
        "{t:?}"
    );
    let seeds = [1.0, -1.0].map(|way| {
        let c = a.point(Point2::new(top, 0.0));
        let p = Point3::new(way * (LESS * LESS - c.z * c.z).sqrt(), c.y, c.z);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let foot = (b.invert(p, None, Some(&be), &mut budget, &stop))
            .unwrap_or_else(|e| panic!("{e:?}"))
            .into_foot()
            .at;
        assert!((b.point(foot) - p).length() < 1e-12, "{foot:?}");
        let site = Site::Edge {
            surface: 0,
            side: Side::UHigh,
        };
        Seed::found(p, [Point2::new(top, p.x), foot], site)
    });
    let marched = |owes: bool, on: &Extent2d, budget: &mut Budget| {
        march(
            [&a, &b],
            [&ae, on],
            &seeds,
            &[],
            &[],
            &[TouchEnd { owes, ..t }],
            1e-5,
            1e-5,
            Some(Length::from_mm(1e-5)),
            None,
            false,
            Rule::CERTIFIED,
            budget,
            &Stop::new(),
        )
        .map(|m| m.branches.len())
    };
    let free = marched(false, &past, &mut Budget::unlimited());
    assert!(
        matches!(free, Err(SsiError::Uncertified { .. })),
        "{free:?}"
    );
    let owed = marched(true, &past, &mut Budget::unlimited());
    assert_eq!(owed, Err(SsiError::NodeArms { at: t.point }));
    let mut cut = 0;
    for k in 0..40 {
        match marched(true, &be, &mut Budget::new(1 << k)) {
            Ok(n) => assert_eq!(n, 1),
            Err(e) => {
                assert!(matches!(e, SsiError::Budget(_)), "{k}: {e:?}");
                cut += 1;
            }
        }
    }
    assert!((1..40).contains(&cut), "{cut}");
}

/// Any refusal of a pair that owes an end its arms names the end, but for the budget and the stop; with
/// no end owed each is what it was.
#[test]
fn a_refusal_that_owes_an_end_names_it() {
    let (_, _, t) = half_ground(0.0);
    let at = Point3::new(7.0, 8.0, 9.0);
    let node = SsiError::NodeArms { at: t.point };
    for e in [
        SsiError::Uncertified { at },
        SsiError::Untraced { at },
        SsiError::Unresolved {
            at,
            size: Length::from_mm(RES),
        },
    ] {
        assert_eq!(owing(e, [&t]), node);
        assert_eq!(owing(e, []), e);
    }
    assert_eq!(owing(SsiError::Stopped, [&t]), SsiError::Stopped);
    let other = SsiError::NodeArms { at };
    assert_eq!(owing(other, [&t]), other);
}

/// The plane `z = 1` as the net `(u, v + q(u), 1)` over `-1..1` each way, `q` a bump of `dip` over
/// `u` from 1e-4 to 5e-4, `dip * 64 t^3 (1 - t)^3`, twice continuous with the 0 it is elsewhere: of its
/// middle piece's control points of degree 6 the middle one alone is off 0, by `3.2 dip`.
fn dipped(dip: f64) -> Surface {
    let ends = [-1.0, 1e-4, 5e-4, 1.0];
    let mut knots = vec![ends[0]; 7];
    knots.extend([ends[1]; 6]);
    knots.extend([ends[2]; 6]);
    knots.extend([ends[3]; 7]);
    let mut points = Vec::new();
    for i in 0..19_u32 {
        let k = (i / 6).min(2);
        let (lo, hi) = (ends[k as usize], ends[k as usize + 1]);
        let u = lo + (hi - lo) * (f64::from(i - 6 * k) / 6.0);
        let y = if i == 9 { 3.2 * dip } else { 0.0 };
        points.extend([-1.0, 1.0].map(|v| [u, v + y, 1.0]));
    }
    let ku = KnotVector::new(6, knots).unwrap_or_else(|e| panic!("{e:?}"));
    let kv = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e:?}"));
    let net = Net::new(19, 2, points).unwrap_or_else(|e| panic!("{e:?}"));
    let net = NurbsSurface::new(ku, kv, net, None).unwrap_or_else(|e| panic!("{e:?}"));
    Surface::Nurbs(Arc::new(net))
}

/// A net over `z = 1` from `v = low` up, and the saddle `gap` over it, touching but for that at
/// `(0, 0, 1)`: their curves are `y = sqrt(gap + x^2)` and its mirror image.
fn over_a_side(dip: f64, low: f64, gap: f64) -> ([Surface; 2], [Extent2d; 2]) {
    let up = Extent2d::from_bounds(-1.0, low, 1.0, 1.0).unwrap_or_else(|| panic!("extent"));
    let all = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap_or_else(|| panic!("extent"));
    ([dipped(dip), round_saddle(gap)], [up, all])
}

const TOUCH: Point3 = Point3::new(0.0, 0.0, 1.0);

fn node_over_a_side(dip: f64, low: f64, gap: f64) -> TouchEnd {
    let ([a, b], [ae, be]) = over_a_side(dip, low, gap);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    stated_node([&a, &b], [&ae, &be], TOUCH, 1e-5, &mut budget, &stop)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .unwrap_or_else(|| panic!("no node"))
}

/// The two shapes of a side that cut a piece of the lower curve out inside the disc, with both its ends
/// on the side, where the upper curve alone crosses the rim: one that dips past the lower curve
/// beside the touch and comes back, and a straight one 3.5e-5 under the touch, the lower curve's top
/// 3.2e-5 under it.
const CUT_OUT: [(f64, f64, f64); 2] = [(-1.4e-3, 0.0, 1e-6), (0.0, -3.5e-5, 3.2e-5 * 3.2e-5)];
/// The same without: the side straight through the touch, and one over the lower curve's top.
const CLEAR: [(f64, f64, f64); 2] = [(0.0, 0.0, 1e-6), (0.0, -2.5e-5, 3.2e-5 * 3.2e-5)];

/// A stated end counts the ends that the curves have on the sides inside its disc.
#[test]
fn an_end_counts_the_curves_ends_on_the_sides_in_its_disc() {
    for (dip, low, gap) in CUT_OUT {
        let t = node_over_a_side(dip, low, gap);
        assert!(t.chart.is_some() && t.crossed == 2, "{dip} {low}: {t:?}");
    }
    for (dip, low, gap) in CLEAR {
        let t = node_over_a_side(dip, low, gap);
        assert!(t.chart.is_some() && t.crossed == 0, "{dip} {low}: {t:?}");
    }
    // a side the lower curve's top is on: whether it crosses it is not decided
    let gap = 1e-6;
    let t = node_over_a_side(0.0, -1e-3, gap);
    assert!(t.held > 1e-3 && t.chart.is_none(), "{t:?}");
}

/// Of a flat net over the saddle the upper curve alone is in the extents, and crosses the rim by each arm
/// that leads there. Where the survey left squares to the end, it is all there is only if the curves have
/// no end on the sides in the disc: with two counted there, the same march is refused.
#[test]
fn a_piece_between_two_ends_on_a_side_is_not_passed_over() {
    let (dip, low, gap) = CLEAR[0];
    let ([a, b], [ae, be]) = over_a_side(dip, low, gap);
    let marched = |t: TouchEnd| {
        let end = [TouchEnd { owes: true, ..t }];
        let x = (1.0 - gap).sqrt();
        let seed = |x: f64| {
            let uv = [Point2::new(x, 1.0), Point2::new(x, 1.0)];
            let side = Side::VHigh;
            Seed::found(
                Point3::new(x, 1.0, 1.0),
                uv,
                Site::Edge { surface: 1, side },
            )
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (rule, aim) = (Rule::CERTIFIED, Some(Length::from_mm(1e-5)));
        march(
            [&a, &b],
            [&ae, &be],
            &[seed(x), seed(-x)],
            &[],
            &[],
            &end,
            1e-5,
            1e-5,
            aim,
            None,
            false,
            rule,
            &mut budget,
            &stop,
        )
        .map(|m| m.branches.len())
    };
    let t = node_over_a_side(dip, low, gap);
    assert_eq!(marched(t), Ok(1));
    let two = marched(TouchEnd { crossed: 2, ..t });
    assert_eq!(two, Err(SsiError::NodeArms { at: t.point }));
}

/// Neither pair is answered without the piece its side cuts out: both are refused.
#[test]
fn a_pair_whose_side_cuts_a_piece_out_in_the_disc_is_refused() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (dip, low, gap) in CUT_OUT {
            let ([a, b], [ae, be]) = over_a_side(dip, low, gap);
            let found = met_pair([&a, &b], [&ae, &be], TOUCH, 2e-5, proofs);
            assert!(found.is_err(), "{proofs:?} {dip} {low}: {found:?}");
        }
    }
}

/// Read in place of a refusal, the upper curve alone answers for the pair where that is all there is, and
/// not where a side cuts a piece out of the lower one: only with that piece, from end to end, does it.
#[test]
fn an_answer_that_misses_a_piece_between_two_ends_on_a_side_is_not_taken() {
    let whole = met(30.0, -5.0, -2e-7, Proofs::Sample).unwrap_or_else(|e| panic!("{e}"));
    let [first, ..] = whole.branches.as_slice() else {
        panic!("{whole:?}")
    };
    let line = |points: Vec<[f64; 3]>| line(points, [ON_SIDE; 2], first);
    let read_at = |res: f64, (dip, low, gap): (f64, f64, f64), branches: Vec<Branch>| {
        let res = Resolution::new(Length::from_mm(res)).unwrap_or_else(|| panic!("resolution"));
        let ([a, b], [ae, be]) = over_a_side(dip, low, gap);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let node = [RimCrossing::Node { at: TOUCH }];
        let t = Traced {
            branches: (branches.into_iter())
                .map(|c| placed(c, [&a, &b]))
                .collect(),
            ..whole.clone()
        };
        let at = node_over_a_side(dip, low, gap).point;
        by_arms(&t, at, &node, [&a, &b], [&ae, &be], res, &mut budget, &stop)
    };
    let read = |case: (f64, f64, f64), branches: Vec<Branch>| read_at(1e-5, case, branches);
    // points far closer beside the touch than away from it
    let upper = |gap: f64| {
        let x = |k: i32| scx_num::fmath::powi(f64::from(k) / 200.0, 3);
        line(
            (-200..=200)
                .map(|k| [x(k), (gap + x(k) * x(k)).sqrt(), 1.0])
                .collect(),
        )
    };
    // its two halves from 8e-4 out, each on to the node but for the last 1e-7
    let to_node = |gap: f64| {
        [-1.0, 1.0].map(|way| {
            let out = |x: f64| [way * x, (gap + x * x).sqrt()];
            let [x, y] = out(8e-4);
            let part = 1e-7 / scx_num::fmath::hypot(x, y);
            let mut points: Vec<[f64; 3]> = (0..=200)
                .rev()
                .map(|k| out(8e-4 + (1.0 - 8e-4) * scx_num::fmath::powi(f64::from(k) / 200.0, 3)))
                .map(|[x, y]| [x, y, 1.0])
                .collect();
            points.push([part * x, part * y, 1.0]);
            self::line(points, [ON_SIDE, End::Node(0)], first)
        })
    };
    let lower = |gap: f64, [from, to]: [f64; 2], n: u32| {
        let x = |k: u32| from + (to - from) * (f64::from(k) / f64::from(n));
        line(
            (0..=n)
                .map(|k| [x(k), -(gap + x(k) * x(k)).sqrt(), 1.0])
                .collect(),
        )
    };
    // where each side cuts the lower curve
    let dips = |x: f64| {
        let s = (x - 1e-4) / 4e-4;
        CUT_OUT[0].0 * 64.0 * scx_num::fmath::powi(s * (1.0 - s), 3) + (CUT_OUT[0].2 + x * x).sqrt()
    };
    let root = |mut over: f64, mut under: f64| {
        for _ in 0..60 {
            let m = 0.5 * (over + under);
            if dips(m) > 0.0 { over = m } else { under = m }
        }
        0.5 * (over + under)
    };
    let straight = (CUT_OUT[1].1 * CUT_OUT[1].1 - CUT_OUT[1].2).sqrt();
    let cuts = [[root(1e-4, 3e-4), root(5e-4, 3e-4)], [-straight, straight]];
    for (case, cut) in CUT_OUT.into_iter().zip(cuts) {
        let gap = case.2;
        assert!(read(case, vec![upper(gap)]).is_err(), "{case:?}");
        let both = vec![upper(gap), lower(gap, cut, 32)];
        assert_eq!(read(case, both), Ok(()), "{case:?}");
        // cut in two that end at the node, the upper curve does not pay for the piece's two ends
        assert!(read(case, to_node(gap).to_vec()).is_err(), "{case:?}");
        let whole = to_node(gap).into_iter().chain([lower(gap, cut, 32)]);
        assert!(read(case, whole.collect()).is_err(), "{case:?}");
        // twice the same piece has its ends at one place each
        let twice = vec![upper(gap), lower(gap, cut, 32), lower(gap, cut, 32)];
        assert!(read(case, twice).is_err(), "{case:?}");
    }
    // the straight side's two ends are 2.84e-5 apart: at a resolution of 2e-5 they may be one place
    let (case, cut) = (CUT_OUT[1], cuts[1]);
    let both = vec![upper(case.2), lower(case.2, cut, 32)];
    assert!(read_at(2e-5, case, both).is_err());
    for case in CLEAR {
        assert_eq!(read(case, vec![upper(case.2)]), Ok(()), "{case:?}");
        // no side cuts a curve there: its two halves on to the node are all of it, one is not
        assert_eq!(read(case, to_node(case.2).to_vec()), Ok(()), "{case:?}");
        let [half, _] = to_node(case.2);
        assert!(read(case, vec![half]).is_err(), "{case:?}");
    }
}

/// A crossing of the rim is an arm's where all of what it was found within is nearer that arm than any
/// other: beside the line halfway between two it is neither's. An arc may stand off its chord: what it was
/// found within holds its control points.
#[test]
fn a_crossing_beside_the_line_between_two_arms_is_neither_s() {
    let dirs = [Vec3::X, -Vec3::X, Vec3::Y, -Vec3::Y];
    let at = |x: f64, y: f64, half: f64| {
        let (p, d) = (Vec3::new(x, y, 0.0), Vec3::new(half, -half, 0.0));
        let ends = [p - d, p + d].map(|v| [v.x, v.y, v.z].map(Ivl::from));
        AtRim::within(&ends).and_then(|r| r.arm(&dirs))
    };
    assert_eq!(at(0.72, 0.69, 1e-3), Some(Vec3::X));
    assert_eq!(at(0.69, 0.72, 1e-3), Some(Vec3::Y));
    assert_eq!(at(0.72, 0.69, 1.6e-2), None);
    assert_eq!(at(0.7, 0.7, 1e-6), None);
    // an arc between the same two points that swings out by more than its chord is held whole
    let swung = [[0.719, 0.691], [0.7, 0.8], [0.721, 0.689]];
    let ball = AtRim::within(&swung.map(|[x, y]| [x, y, 0.0].map(Ivl::from)));
    assert!(ball.is_some_and(|b| b.arm(&dirs).is_none()));
}

/// A curve that enters the disc and leaves it again between a knot and the middle of its piece is
/// seen to: its points there are all outside.
#[test]
fn a_curve_that_enters_and_leaves_between_two_of_its_points_crosses_twice() {
    let whole = met(30.0, -5.0, -2e-7, Proofs::Sample).unwrap_or_else(|e| panic!("{e}"));
    let [first, ..] = whole.branches.as_slice() else {
        panic!("{whole:?}")
    };
    // y = 16 (x - 1/4)^2 + 0.05 over 0..1: 1.05 at the ends' first, 1.05 at the middle
    let y = |a: f64, b: f64| 16.0 * (a * b - 0.25 * (a + b) + 0.0625) + 0.05;
    let points = vec![
        [0.0, y(0.0, 0.0), 0.0],
        [0.5, y(0.0, 1.0), 0.0],
        [1.0, y(1.0, 1.0), 0.0],
    ];
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let knots = knots.unwrap_or_else(|e| panic!("{e:?}"));
    let curve = NurbsCurve::new(knots, points, None).unwrap_or_else(|e| panic!("{e:?}"));
    let b = Branch {
        curve: Arc::new(curve),
        ..first.clone()
    };
    let at = Point3::new(0.25, 0.0, 0.0);
    let crossed = |r: f64| b.crosses(at, r).map(|c| c.len());
    assert_eq!(crossed(0.1), Some(2));
    assert_eq!(crossed(0.04), Some(0));
    // on the sphere itself neither is proved
    assert_eq!(crossed(0.05), None);
}

/// A point outside the sphere by less than its distance's rounding is on neither side as far as is told.
/// A curve that ends, starts or turns there has no answer, where read by its rounded distance the first
/// crossed nothing and the second once. One that goes on there crosses once, the knot of its two spans
/// at that point or not; and one that comes there from outside and goes on in, once too.
#[test]
fn a_crossing_is_told_by_the_enclosed_distance() {
    let whole = met(30.0, -5.0, -2e-7, Proofs::Sample).unwrap_or_else(|e| panic!("{e}"));
    let [first, ..] = whole.branches.as_slice() else {
        panic!("{whole:?}")
    };
    let r = scx_num::fmath::powi(2.0, -10);
    let y = r * scx_num::fmath::powi(2.0, -30);
    let (near, on, far) = ([0.5 * r, y, 0.0], [r, y, 0.0], [2.0 * r, y, 0.0]);
    assert!((Point3::new(r, y, 0.0) - Point3::ORIGIN).length() <= r);
    let crossed = |points: &[[f64; 3]]| {
        line(points.to_vec(), [ON_SIDE; 2], first)
            .crosses(Point3::ORIGIN, r)
            .map(|c| c.len())
    };
    for points in [
        vec![near, on],
        vec![on, far],
        vec![on, near],
        vec![far, on],
        vec![near, on, near],
        vec![far, on, far],
    ] {
        assert_eq!(crossed(&points), None, "{points:?}");
    }
    for points in [
        vec![near, far],
        vec![near, on, far],
        vec![far, on, near],
        vec![near, [r - y, y, 0.0], on, [r + y, y, 0.0], far],
    ] {
        assert_eq!(crossed(&points), Some(1), "{points:?}");
    }
    assert_eq!(crossed(&[far, on, near, on, far]), Some(2));
    // the crossing is by the point, and an arm's
    let rim = line(vec![near, on, far], [ON_SIDE; 2], first).crosses(Point3::ORIGIN, r);
    let dirs = [Vec3::X, -Vec3::X, Vec3::Y, -Vec3::Y];
    let arms: Option<Vec<_>> = rim.map(|c| c.iter().map(|c| c.arm(&dirs)).collect());
    assert_eq!(arms, Some(vec![Some(Vec3::X)]));
}
