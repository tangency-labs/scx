// Written for solidcorex. Apache-2.0.
//! A crossing node on a window's edge, or beside it (row PF7767). The torus `R 7, r 2` and its
//! tangent plane `y = 5` at the inner equator meet in a figure eight whose node is
//! `N = (0, 5, 0)`. A window with an edge at or about `N` holds two of the four arms leaving it,
//! or all four. The survey passed over whole every pair of pieces the node lies in, the seeds of
//! an arm on their edges with it, and the answer held one arm of the two, certified.
//!
//! The truth is the section's own equation: with `rho = hypot(x, 5)`,
//! `z^2 = 4 - (rho - 7)^2`, two heights `+-z(x)` over every `x` but 0.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Plane, Surface, Torus};

use crate::SsiError;
use crate::general::{Traced, intersect, intersect_sampled};

/// The window's half width about the node, and how far from the node the arms are asked for.
const HALF: f64 = 0.4;
const CLEAR: f64 = 1e-3;

/// The turn and the shift of a rigid move, columns first.
type Move = ([Vec3; 3], Vec3);

fn at_home() -> Move {
    let e = |x, y, z| Vec3::new(x, y, z);
    (
        [e(1.0, 0.0, 0.0), e(0.0, 1.0, 0.0), e(0.0, 0.0, 1.0)],
        e(0.0, 0.0, 0.0),
    )
}

/// The turn whose columns are `(2, 2, -1)`, `(-1, 2, 2)`, `(2, -1, 2)` over 3, and a shift.
fn turned() -> Move {
    let e = |x: f64, y: f64, z: f64| Vec3::new(x, y, z) * (1.0 / 3.0);
    (
        [e(2.0, 2.0, -1.0), e(-1.0, 2.0, 2.0), e(2.0, -1.0, 2.0)],
        Vec3::new(3.1, -2.7, 11.3),
    )
}

fn far_out() -> Move {
    (at_home().0, Vec3::new(2000.0, 0.0, 0.0))
}

fn moved((m, by): &Move, p: [f64; 3]) -> Point3 {
    Point3::new(0.0, 0.0, 0.0) + m[0] * p[0] + m[1] * p[1] + m[2] * p[2] + *by
}

/// The plane over `window` (its `u` along `x`, its `v` along `z`) and the torus over the half
/// turn and half tube about the node.
fn pair(m: &Move, window: [f64; 4]) -> [(Surface, Extent2d); 2] {
    let [x, y, z] = m.0;
    let l = Length::from_mm;
    let ex = |[a, b, c, d]: [f64; 4]| Extent2d::from_bounds(a, b, c, d).unwrap();
    // Normal `-y`: the frame's own second axis is then `z`.
    let plane = Plane::new(Frame::new(moved(m, [0.0, 5.0, 0.0]), -y, x).unwrap());
    let ring = Frame::new(moved(m, [0.0; 3]), z, x).unwrap();
    let torus = Torus::new(ring, l(7.0), l(2.0), Sense::Forward).unwrap();
    [
        (Surface::Plane(plane), ex(window)),
        (Surface::Torus(torus), ex([0.0, -0.75, 0.5, -0.25])),
    ]
}

/// The window with edge `k` (left, bottom, right, top) moved to `d` past the node, away from
/// the window's middle for `d < 0`.
fn window(k: usize, d: f64) -> [f64; 4] {
    let mut w = [-HALF, -HALF, HALF, HALF];
    w[k] = if k < 2 { d } else { -d };
    w
}

/// Points of the section inside `w`, off the node and the window's sides by more than [`CLEAR`].
fn truth(w: [f64; 4]) -> Vec<[f64; 3]> {
    let mut out = Vec::new();
    for i in -40_i32..=40 {
        let x = f64::from(i) * 0.0095;
        let r = scx_num::fmath::hypot(x, 5.0) - 7.0;
        let h = 4.0 - r * r;
        for z in [h.max(0.0).sqrt(), -h.max(0.0).sqrt()] {
            let inside =
                x > w[0] + CLEAR && x < w[2] - CLEAR && z > w[1] + CLEAR && z < w[3] - CLEAR;
            if i != 0 && inside {
                out.push([x, 5.0, z]);
            }
        }
    }
    out
}

/// How far `p` lies from the branches of `t`, by their chords.
fn away(t: &Traced, p: Point3) -> f64 {
    const N: u32 = 512;
    let mut best = f64::INFINITY;
    for b in &t.branches {
        let d = b.curve.domain();
        let pts: Vec<Point3> = (0..=N)
            .map(|i| {
                let s = d.min() + (d.max() - d.min()) * f64::from(i) / f64::from(N);
                b.curve
                    .point(s.min(d.max()), Approach::Below)
                    .unwrap()
                    .into()
            })
            .collect();
        for w in pts.windows(2) {
            let (e, r) = (w[1] - w[0], p - w[0]);
            let s = (e.dot(r) / e.dot(e)).clamp(0.0, 1.0);
            best = best.min((r - e * s).length());
        }
    }
    best
}

fn ask([(a, ae), (b, be)]: &[(Surface, Extent2d); 2], sampled: bool) -> Result<Traced, SsiError> {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let zone = Length::from_mm(1e-6);
    let (acc, mut budget, stop) = ([Accuracy::ZERO; 2], Budget::new(1 << 26), Stop::new());
    if sampled {
        intersect_sampled(a, ae, b, be, acc, res, zone, &mut budget, &stop).map(|t| t.0)
    } else {
        intersect(a, ae, b, be, acc, res, zone, &mut budget, &stop)
    }
}

/// Every arm the window holds is in the answer, in either order of the operands.
fn holds_every_arm(what: &str, m: &Move, w: [f64; 4], nets: usize, sampled: bool) {
    let mut p = pair(m, w);
    for (s, e) in p.iter_mut().rev().take(nets) {
        *s = Surface::from(s.to_nurbs(e).unwrap());
    }
    let truth = truth(w);
    assert!(truth.len() > 40);
    for order in 0..2 {
        let t = ask(&p, sampled).unwrap_or_else(|e| panic!("{what}, order {order}: {e:?}"));
        if !sampled {
            let debts: Vec<_> = t.debts().collect();
            assert_eq!(debts, [], "{what}, order {order}");
        }
        for &q in &truth {
            let off = away(&t, moved(m, q));
            assert!(
                off < 1e-5,
                "{what}, order {order}: {q:?} is {off:e} from every branch"
            );
        }
        p.swap(0, 1);
    }
}

/// The offsets of the edge from the node, both sides of it.
const OFF: [f64; 12] = [
    0.0, 1e-9, -1e-9, 1e-8, -1e-8, 1e-7, -1e-7, 1e-6, -1e-6, 3e-6, -3e-6, -1e-5,
];

#[test]
fn a_node_on_or_beside_a_windows_edge_keeps_both_its_branches() {
    for d in OFF {
        for k in 0..4 {
            holds_every_arm(
                &format!("edge {k} at {d:e}"),
                &at_home(),
                window(k, d),
                0,
                false,
            );
        }
    }
}

#[test]
fn a_node_at_a_windows_edge_keeps_its_branches_sampled_turned_far_out_and_as_nets() {
    for d in [0.0, 1e-6, -1e-6] {
        for k in 0..4 {
            let w = window(k, d);
            let name = |s: &str| format!("{s}, edge {k} at {d:e}");
            holds_every_arm(&name("sampled"), &at_home(), w, 0, true);
            holds_every_arm(&name("turned"), &turned(), w, 0, false);
            holds_every_arm(&name("far out"), &far_out(), w, 0, false);
            holds_every_arm(&name("torus a net"), &at_home(), w, 1, false);
            holds_every_arm(&name("both nets"), &at_home(), w, 2, false);
        }
    }
}

/// The node a whole resolution outside the window: the two arms enter it about a resolution
/// apart, and the answer may be a refusal at the node, never one of the arms.
#[test]
fn a_node_a_resolution_outside_the_window_is_refused_or_answered_whole() {
    let m = at_home();
    for k in 0..4 {
        let w = window(k, 1e-5);
        match ask(&pair(&m, w), false) {
            Ok(t) => assert!(
                truth(w).iter().all(|&q| away(&t, moved(&m, q)) < 1e-5),
                "edge {k}"
            ),
            Err(SsiError::Unresolved { at, .. }) => {
                assert!(
                    (at - moved(&m, [0.0, 5.0, 0.0])).length() < 1e-4,
                    "edge {k}: {at:?}"
                );
            }
            Err(e) => panic!("edge {k}: {e:?}"),
        }
    }
}

/// The same pair 2000 times as large, the edge 2e-6 mm past the node. A start 2.5e-3 mm off the node, in a
/// part beside the one the node was proved on, was planned and stalled the walk (rows PF7255 and
/// PF7767, joined).
#[test]
fn a_large_node_beside_an_edge_keeps_its_two_arms() {
    const BY: f64 = 2000.0;
    let l = Length::from_mm;
    let w = window(1, 1e-9);
    let e = |x, y, z| Vec3::new(x, y, z);
    let at = Point3::new(0.0, 5.0 * BY, 0.0);
    let plane = Plane::new(Frame::new(at, e(0.0, -1.0, 0.0), e(1.0, 0.0, 0.0)).unwrap());
    let ring = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        e(0.0, 0.0, 1.0),
        e(1.0, 0.0, 0.0),
    );
    let torus = Torus::new(ring.unwrap(), l(7.0 * BY), l(2.0 * BY), Sense::Forward).unwrap();
    let [x0, y0, x1, y1] = w.map(|x| x * BY);
    let mut p = [
        (
            Surface::Plane(plane),
            Extent2d::from_bounds(x0, y0, x1, y1).unwrap(),
        ),
        (
            Surface::Torus(torus),
            Extent2d::from_bounds(0.0, -0.75, 0.5, -0.25).unwrap(),
        ),
    ];
    for order in 0..2 {
        let t = ask(&p, false).unwrap_or_else(|e| panic!("order {order}: {e:?}"));
        for q in truth(w) {
            let off = away(&t, Point3::from(q.map(|x| x * BY)));
            assert!(
                off < 1e-3,
                "order {order}: {q:?} is {off:e} from every branch"
            );
        }
        p.swap(0, 1);
    }
}

/// Two tori of one tube radius and one height, their axes parallel, tangent along the top where
/// their circles cross: a crossing node at the corner of a window 4e-4 of a turn deep. With
/// `w = rho - major` of each, they meet where `w_a = w_b` or `w_a = -w_b`; both windows hold
/// `w >= 0` alone, so one arm runs in. The strip is narrower than a node's reach, and the answer
/// was a curve 2.2e-3 mm off that arm, near both surfaces.
#[test]
fn a_node_in_a_thin_window_answers_the_arm_that_runs_in() {
    let (major_a, major_b, apart) = (25.916_079_783_099_615, 24.0, 18.0);
    let ring = |x: f64, major: f64| {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let f = Frame::new(Point3::new(x, 0.0, 1.0), z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let [major, minor] = [major, 2.0].map(Length::from_mm);
        Surface::from(Torus::new(f, major, minor, Sense::Forward).unwrap())
    };
    let (a, b) = (ring(0.0, major_a), ring(apart, major_b));
    let ea = Extent2d::from_bounds(
        0.173_503_920_797_394_43,
        0.249_599_378_920_544_15,
        0.173_668_937_955_237_25,
        0.249_999_999_932_450_84,
    )
    .unwrap();
    let eb = Extent2d::from_bounds(
        0.290_070_030_070_2,
        6.455_490_183_480_881e-11,
        0.430_690_243_174_944_86,
        0.249_999_999_935_445_7,
    )
    .unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    for swap in [false, true] {
        let [(x, xe), (y, ye)] = if swap {
            [(&b, &eb), (&a, &ea)]
        } else {
            [(&a, &ea), (&b, &eb)]
        };
        let within = Length::from_mm(6.25e-7);
        let (mut budget, stop) = (Budget::new(60_000_000), Stop::new());
        let accs = [Accuracy::ZERO; 2];
        let t = intersect(x, xe, y, ye, accs, res, within, &mut budget, &stop).unwrap();
        let [arm] = t.branches.as_slice() else {
            panic!("swap {swap}: {} branches", t.branches.len());
        };
        let (lo, hi) = arm.curve.knot_vector().ends();
        let mut deepest = 0.0_f64;
        for i in 0..=100 {
            let at = lo + (hi - lo) * f64::from(i) / 100.0;
            let [px, py, _] = arm.curve.point(at, Approach::Below).unwrap();
            let (ra, rb) = (Point2::new(px, py), Point2::new(px - apart, py));
            let (wa, wb) = (
                (ra - Point2::ORIGIN).length() - major_a,
                (rb - Point2::ORIGIN).length() - major_b,
            );
            assert!((wa - wb).abs() < 1e-7, "swap {swap}: {wa} {wb}");
            deepest = deepest.max(wa);
        }
        // To the window's far side in `u`.
        assert!(deepest > 4.5e-3, "swap {swap}: {deepest}");
    }
}
