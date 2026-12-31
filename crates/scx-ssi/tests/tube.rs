// Written for solidcorex. Apache-2.0.
//! Row `BL15s` (research 80): a ring torus and a cylinder on parallel axes, against the
//! closed form `w = +- sqrt(r^2 - (rho(t) - R)^2)`: every branch's points lie within its
//! claim of both surfaces, every closed-form point inside the extents lies within the branch's claim, a
//! tangent node splits the branches, a single touch is a touch, and the coaxial tangent
//! circle stays the closed forms' circle.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

mod common;

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use common::{Side, TURN, cylinder, frame, p, torus, v, world};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{acos, atan2, cos, hypot, sin};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::{Contact, Intersection};
use scx_ssi::general::{
    Branch, CurveBound, End, Ends, NodeKind, OnSurface, Rim, Traced, intersect_within_under,
};
use scx_ssi::{Answer, SsiError, intersect};
use scx_surface::Surface;

const TOL: f64 = 1e-6;
const BIG: f64 = 10.0;
const SMALL: f64 = 2.0;
/// The resolution of the node case: at `1e-6` the node's place, `sqrt` of the rounding of
/// the torus's equation, is past a quarter of the bar (80 BL15s as built, Open).
const NODE_TOL: f64 = 1e-4;
/// How far a curve may stand from either wall in the near-tangent pairs, half their resolution
/// (row PF7795).
const NEAR: f64 = 1e-5;

fn root(p: &mut [usize], mut i: usize) -> usize {
    while p[i] != i {
        i = p[i];
    }
    i
}

/// The closed curves the branches make, joined where their ends meet (at a seam node, or on
/// a rim along a periodic seam); every node is a seam's.
fn curves(t: &Traced) -> usize {
    assert!(
        t.nodes.iter().all(|n| n.kind == NodeKind::Seam),
        "{:?}",
        t.nodes
    );
    let mut ends: Vec<Point3> = Vec::new();
    let mut parent: Vec<usize> = Vec::new();
    let mut closed = 0;
    for br in &t.branches {
        if br.ends == Ends::Closed {
            closed += 1;
            continue;
        }
        let pts = br.curve.points();
        let (f, l) = (pts.first().unwrap(), pts.last().unwrap());
        let mut ix = [0, 0];
        for (k, q) in [p(f[0], f[1], f[2]), p(l[0], l[1], l[2])]
            .into_iter()
            .enumerate()
        {
            ix[k] = ends
                .iter()
                .position(|e| (*e - q).length() <= 1e-6)
                .unwrap_or_else(|| {
                    ends.push(q);
                    parent.push(parent.len());
                    ends.len() - 1
                });
        }
        let (ra, rb) = (root(&mut parent, ix[0]), root(&mut parent, ix[1]));
        parent[ra] = rb;
    }
    let roots = (0..ends.len())
        .filter(|&i| root(&mut parent, i) == i)
        .count();
    closed + roots
}

fn ask(a: &Side, b: &Side, tol: f64) -> Answer {
    let acc = Accuracy::new(Length::from_mm(tol)).unwrap();
    let res = Resolution::new(Length::from_mm(tol)).unwrap();
    intersect(
        &a.surface,
        &a.extent,
        &b.surface,
        &b.extent,
        [acc, acc],
        res,
        res.approx(),
        &mut Budget::new(2_000_000),
        &Stop::new(),
    )
    .unwrap()
}

fn ring() -> Side {
    torus(world(), BIG, SMALL, Sense::Forward, [0.0, TAU], [0.0, TAU])
}

/// A cylinder parallel to the torus's axis, its axis through `(cx, cy)`, from `z = -5` to 5.
fn post(cx: f64, cy: f64, rk: f64, sense: Sense) -> Side {
    let f = frame(p(cx, cy, -5.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let w = if sense == Sense::Forward {
        [0.0, 10.0]
    } else {
        [-10.0, 0.0]
    };
    cylinder(f, rk, sense, [0.0, TAU], w)
}

fn on_torus(q: Point3) -> f64 {
    (hypot(hypot(q.x, q.y) - BIG, q.z) - SMALL).abs()
}

/// The closed form's points of the cylinder through `(cx, cy)`, radius `rk`.
fn truth(cx: f64, cy: f64, rk: f64) -> Vec<Point3> {
    let mut out = Vec::new();
    for i in 0..720 {
        let t = TAU * f64::from(i) / 720.0;
        let (x, y) = (cx + rk * cos(t), cy + rk * sin(t));
        let rho = hypot(x, y);
        let q = SMALL * SMALL - (rho - BIG) * (rho - BIG);
        if q >= 0.0 {
            out.push(p(x, y, q.sqrt()));
            out.push(p(x, y, -q.sqrt()));
        }
    }
    out
}

fn seg_dist(q: Point3, a: Point3, b: Point3) -> f64 {
    let d = b - a;
    let l = d.dot(d);
    let s = if l == 0.0 {
        0.0
    } else {
        ((q - a).dot(d) / l).clamp(0.0, 1.0)
    };
    (a + d * s - q).length()
}

/// Checks the answer's branches against the closed form and hands back the traced answer.
fn check(name: &str, a: &Side, b: &Side, cx: f64, cy: f64, rk: f64, tol: f64) -> Traced {
    let ans = ask(a, b, tol);
    let again = ask(a, b, tol);
    assert_eq!(
        format!("{ans:?}"),
        format!("{again:?}"),
        "{name}: not deterministic"
    );
    let Answer::Traced(t) = ans else {
        panic!("{name}: {ans:?}")
    };
    let polys: Vec<(Vec<Point3>, f64)> = t
        .branches
        .iter()
        .map(|br| {
            let claim = br.certificate.curve.to_surfaces().mm();
            assert!(claim <= tol, "{name}: claim {claim}");
            // The curve itself, 128 points a span (a cubic's control points are no
            // points of it).
            let mut ks = br.curve.knots().to_vec();
            ks.dedup();
            let mut pts: Vec<Point3> = Vec::new();
            for w in ks.windows(2) {
                for i in 0..128 {
                    let t = w[0] + (w[1] - w[0]) * f64::from(i) / 128.0;
                    let q = br.curve.point(t, Approach::Above).unwrap();
                    pts.push(p(q[0], q[1], q[2]));
                }
            }
            if let Some(&t) = ks.last() {
                let q = br.curve.point(t, Approach::Below).unwrap();
                pts.push(p(q[0], q[1], q[2]));
            }
            for q in &pts {
                assert!(
                    on_torus(*q) <= claim.max(1e-9),
                    "{name}: off the torus {}",
                    on_torus(*q)
                );
                let ck = (hypot(q.x - cx, q.y - cy) - rk).abs();
                assert!(ck <= claim.max(1e-9), "{name}: off the cylinder {ck}");
            }
            (pts, claim)
        })
        .collect();
    for q in truth(cx, cy, rk) {
        let near = polys
            .iter()
            .map(|(pts, claim)| {
                pts.windows(2)
                    .map(|w| seg_dist(q, w[0], w[1]))
                    .fold(f64::INFINITY, f64::min)
                    - claim
            })
            .fold(f64::INFINITY, f64::min);
        assert!(
            near <= 1e-9,
            "{name}: truth point {q:?} {near} past every claim"
        );
    }
    t
}

/// Inside the annulus all round: two closed loops, above and below the torus's plane. With no
/// tangency the general method answers (80 BL15s-perf as built), checked against the closed
/// form all the same.
#[test]
fn generic_crossing_two_loops() {
    let (a, b) = (ring(), post(0.0, 10.0, 1.0, Sense::Forward));
    let t = check("loops", &a, &b, 0.0, 10.0, 1.0, TOL);
    assert_eq!(curves(&t), 2);
    assert!(t.touches.is_empty());
    // swapped operands answer the same curves
    let Answer::Traced(s) = ask(&b, &a, TOL) else {
        panic!("swapped")
    };
    assert_eq!(curves(&s), 2);
}

/// Crossing the outer equator: one loop through both turning points.
#[test]
fn generic_crossing_one_loop() {
    let (a, b) = (ring(), post(8.0, 8.0, 1.5, Sense::Reversed));
    let t = check("arc", &a, &b, 8.0, 8.0, 1.5, TOL);
    assert_eq!(curves(&t), 1);
}

/// Tangent to the inner equator from the annulus: a node splits the curve into two branches,
/// each from the node back to it.
#[test]
fn tangent_node_splits() {
    let (a, b) = (ring(), post(0.0, 9.0, 1.0, Sense::Forward));
    let t = check("node", &a, &b, 0.0, 9.0, 1.0, NODE_TOL);
    let crossing: Vec<usize> = (0..t.nodes.len())
        .filter(|&i| t.nodes[i].kind == NodeKind::Crossing)
        .collect();
    assert_eq!(crossing.len(), 1, "{:?}", t.nodes);
    let k = crossing[0];
    let n = &t.nodes[k];
    assert!(
        (n.point - p(0.0, 8.0, 0.0)).length() <= 1e-12,
        "{:?}",
        n.point
    );
    // four branch ends meet at the node (two curves cross there); the rest are seams'
    let mut at_node = 0;
    for br in &t.branches {
        let Ends::Open { start, end } = br.ends else {
            panic!("a closed branch through the node")
        };
        for e in [start, end] {
            match e {
                End::Node(i) if i == k => at_node += 1,
                End::Node(i) => assert_eq!(t.nodes[i].kind, NodeKind::Seam),
                other @ End::Rim(_) => panic!("{other:?}"),
            }
        }
    }
    assert_eq!(at_node, 4);
}

/// #2385: the cylinder touches the outside equator and cuts back through the
/// inside one. Every extra span on the four arms is a knot for the check and
/// for integration, even far from the node. Count spans, not elapsed time.
#[test]
fn the_arms_at_an_outer_node_use_their_span_allowance() {
    let ring = torus(world(), 12.0, 2.0, Sense::Forward, [0.0, TAU], [0.0, TAU]);
    let tol = Resolution::DEFAULT.zone().mm();
    let bar = Resolution::DEFAULT.approx().mm();
    for x in [-5.0, 5.0] {
        let wall = post(x, 0.0, 9.0, Sense::Forward);
        let Answer::Traced(t) = ask(&ring, &wall, tol) else {
            panic!("expected a crossing node at offset {x}");
        };
        assert!(t.owed.is_none() && t.touches.is_empty());
        let mut nodes = t.nodes.iter().filter(|n| n.kind == NodeKind::Crossing);
        let node = nodes.next().unwrap();
        assert!(nodes.next().is_none());
        assert!((node.point - p(x.signum() * 14.0, 0.0, 0.0)).length() <= 1e-12);
        let mut arms = 0;
        let mut spans = 0;
        let mut reaches = [[false; 2]; 2];
        for b in &t.branches {
            let Ends::Open { start, end } = b.ends else {
                panic!("unexpected closed branch at offset {x}");
            };
            for e in [start, end] {
                if let End::Node(i) = e {
                    arms += usize::from(t.nodes[i].kind == NodeKind::Crossing);
                }
            }
            let CurveBound::ToIntersection(bound) = b.certificate.curve else {
                panic!("missing intersection bound at offset {x}");
            };
            assert!(bound.mm() <= bar);
            let edge = Curve::Nurbs(b.curve.clone());
            for w in b.curve.knots().windows(2).filter(|w| w[0] < w[1]) {
                spans += 1;
                let mid = 0.5 * (w[0] + w[1]);
                let q = edge.point(mid);
                let rho = hypot(q.x, q.y);
                // All four arms have to reach the inside of the tube.
                if rho < 11.0 {
                    reaches[usize::from(q.y > 0.0)][usize::from(q.z > 0.0)] = true;
                }
                assert!((hypot(rho - 12.0, q.z) - 2.0).abs() <= bound.mm());
                assert!((hypot(q.x - x, q.y) - 9.0).abs() <= bound.mm());
                for (i, side) in [&ring, &wall].into_iter().enumerate() {
                    let OnSurface::Within(limit) = b.certificate.on_surface[i] else {
                        panic!("expected a bounded spline trim");
                    };
                    assert!(limit.mm() <= bar);
                    let uv = b.pcurves[i].point(mid);
                    assert!((side.surface.point(uv) - q).length() <= limit.mm());
                }
            }
        }
        assert_eq!(arms, 4);
        assert_eq!(reaches, [[true; 2]; 2]);
        assert!(spans <= 9_000, "{spans} spans at offset {x}");
    }
}

/// The rod whose circle reaches the ring's outside equator, so that the closed form walks the
/// pair, asked within windows of `width` mm about a place of the curve: strips along each of the
/// four coordinates, and a corner a quarter of `width` off. The walk's own spans are some 0.01 mm
/// long: a window between two of its vertices still holds the crossing.
#[test]
fn a_window_narrower_than_a_span_holds_its_crossing() {
    let (big, small, rk) = (12.0, 2.0, 4.7);
    let d = big + small - rk;
    let rod = |u: [f64; 2], w: [f64; 2]| {
        let f = frame(p(d, 0.0, -5.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        cylinder(f, rk, Sense::Forward, u, w)
    };
    let ring = |u, w| torus(world(), big, small, Sense::Forward, u, w);
    let zone = Resolution::DEFAULT.zone().mm();
    let mut lost = Vec::new();
    for i in 0..6 {
        let t = 0.4 + 0.13 * f64::from(i);
        let (x, y) = (d + rk * cos(t), rk * sin(t));
        let rho = hypot(x, y);
        let z = ((small - rho + big) * (small + rho - big)).sqrt();
        let (u, w) = (atan2(y, x), atan2(z, rho - big));
        for width in [1e-4, 1e-3, 5e-3] {
            let strip = |c: f64, r: f64| [c - 0.5 * width / r, c + 0.5 * width / r];
            let corner = |c: f64, r: f64| [c - 0.25 * width / r, c + 0.5];
            for (kind, a, b) in [
                ("along", ring(strip(u, rho), TURN), rod(TURN, [0.0, 10.0])),
                (
                    "around",
                    ring(TURN, strip(w, small)),
                    rod(TURN, [0.0, 10.0]),
                ),
                ("angle", ring(TURN, TURN), rod(strip(t, rk), [0.0, 10.0])),
                ("height", ring(TURN, TURN), rod(TURN, strip(z + 5.0, 1.0))),
                (
                    "corner",
                    ring(corner(u, rho), corner(w, small)),
                    rod(TURN, [0.0, 10.0]),
                ),
            ] {
                let Answer::Traced(got) = ask(&a, &b, zone) else {
                    panic!("{kind} {width:e} at {t}: not traced");
                };
                let near = got.branches.iter().any(|br| {
                    let c = Curve::Nurbs(br.curve.clone());
                    br.curve.knots().windows(2).any(|k| {
                        let [e, f] = [k[0], k[1]].map(|k| c.point(k));
                        seg_dist(p(x, y, z), e, f) <= zone
                    })
                });
                if !near {
                    lost.push(format!("{kind} {width:e} at {t:.2}"));
                }
            }
        }
    }
    assert!(lost.is_empty(), "{} lost: {lost:?}", lost.len());
}

/// The other way round: the ring's turn is all but closed, and the curve passes the gap it
/// leaves, narrower than a span, between two rims.
#[test]
fn a_gap_narrower_than_a_span_parts_the_curve() {
    let (big, small, rk) = (12.0, 2.0, 4.7);
    let rod = post(big + small - rk, 0.0, rk, Sense::Forward);
    let zone = Resolution::DEFAULT.zone().mm();
    for i in 0..6 {
        let t = 0.4 + 0.13 * f64::from(i);
        let u = atan2(rk * sin(t), big + small - rk + rk * cos(t));
        for width in [1e-3, 5e-3] {
            let half = 0.5 * width / big;
            let ring = torus(
                world(),
                big,
                small,
                Sense::Forward,
                [u + half, u - half + TAU],
                [0.0, TAU],
            );
            let Answer::Traced(got) = ask(&ring, &rod, zone) else {
                panic!("not traced");
            };
            // over and under the ring, at each side of the gap (the rod's far side is in its hole)
            let ends = got
                .branches
                .iter()
                .filter_map(|b| match b.ends {
                    Ends::Open { start, end } => Some([start, end]),
                    Ends::Closed => None,
                })
                .flatten()
                .filter(|e| matches!(e, End::Rim(_)))
                .count();
            assert_eq!(ends, 4, "gap {width:e} at {t:.2}");
        }
    }
}

/// The rims the branch of `t` over the ring's top near `q` ends on, in the order of `along`; the
/// branch keeps its bounds to the bar.
fn rims_near(t: &Traced, q: Point3, along: Vec3) -> [Rim; 2] {
    let bar = Resolution::DEFAULT.approx().mm();
    let near = |b: &&Branch| {
        let c = Curve::Nurbs(b.curve.clone());
        let k = b.curve.knots();
        let ends = [k[0], k[k.len() - 1]].map(|k| c.point(k));
        seg_dist(q, ends[0], ends[1]) <= 1e-3
    };
    let found: Vec<&Branch> = t.branches.iter().filter(near).collect();
    assert_eq!(found.len(), 1, "{:?}", t.branches.len());
    let b = found[0];
    let CurveBound::ToIntersection(to) = b.certificate.curve else {
        panic!("{:?}", b.certificate);
    };
    assert!(to.mm() <= bar, "{to:?}");
    for on in b.certificate.on_surface {
        assert!(
            matches!(on, OnSurface::Within(w) if w.mm() <= bar),
            "{on:?}"
        );
    }
    let Ends::Open {
        start: End::Rim(start),
        end: End::Rim(end),
    } = b.ends
    else {
        panic!("{:?}", b.ends);
    };
    let pts = b.curve.points();
    let (f, l) = (pts[0], pts[pts.len() - 1]);
    if (p(l[0], l[1], l[2]) - p(f[0], f[1], f[2])).dot(along) > 0.0 {
        [start, end]
    } else {
        [end, start]
    }
}

/// Two windows inside one span, one on each wall: each end of the stretch they hold is on the
/// rim of the window it leaves, and on both only where their sides meet (review of #2389: the
/// rim was read where the span ended, out of both).
#[test]
fn a_stretch_inside_two_windows_ends_on_the_rim_it_leaves() {
    let (big, small, rk) = (12.0, 2.0, 4.7);
    let d = big + small - rk;
    let zone = Resolution::DEFAULT.zone().mm();
    let u = |t: f64| atan2(rk * sin(t), d + rk * cos(t));
    // the windows' sides, in the rod's angle from the place: the ring's and the rod's
    let (near, far) = (1e-4, 1.5e-4);
    let cases = [
        ([-near, near], [-far, far], [Rim::A; 2]),
        ([-far, far], [-near, near], [Rim::B; 2]),
        ([-near, far], [-far, near], [Rim::A, Rim::B]),
        ([-far, near], [-near, far], [Rim::B, Rim::A]),
        ([-near, near], [-near, far], [Rim::Both, Rim::A]),
        ([-far, near], [-near, near], [Rim::B, Rim::Both]),
    ];
    for i in 0..9 {
        let t = 0.6 + 0.051 * f64::from(i);
        let (x, y) = (d + rk * cos(t), rk * sin(t));
        let rho = hypot(x, y);
        let q = p(x, y, ((small - rho + big) * (small + rho - big)).sqrt());
        // the walk's angle runs this way
        let along = v(-sin(t), cos(t), 0.0);
        for (of_ring, of_rod, want) in cases {
            let ring = torus(
                world(),
                big,
                small,
                Sense::Forward,
                of_ring.map(|x| u(t + x)),
                TURN,
            );
            let f = frame(p(d, 0.0, -5.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
            let rod = cylinder(f, rk, Sense::Forward, of_rod.map(|x| t + x), [0.0, 10.0]);
            for turned in [false, true] {
                let (a, b) = if turned { (&rod, &ring) } else { (&ring, &rod) };
                let Answer::Traced(got) = ask(a, b, zone) else {
                    panic!("not traced");
                };
                let want = want.map(|r| match r {
                    Rim::A if turned => Rim::B,
                    Rim::B if turned => Rim::A,
                    r => r,
                });
                assert_eq!(
                    rims_near(&got, q, along),
                    want,
                    "ring {of_ring:?} rod {of_rod:?} at {t:.3}, turned {turned}"
                );
            }
        }
    }
}

/// A curve that turns back just past a side: it comes in and goes out through the same side
/// between two vertices, both outside, and their chord passes no side.
#[test]
fn a_curve_that_turns_inside_a_side_shows_its_stretch() {
    let (big, small) = (12.0, 2.0);
    let zone = Resolution::DEFAULT.zone().mm();
    for i in 0..8 {
        // the rod's azimuth is most where its wall runs along a meridian, `rho` from the axis
        let rho = 12.4 + 0.013 * f64::from(i);
        let rk = ((big + small) * (big + small) - rho * rho) / (2.0 * (big + small));
        let d = big + small - rk;
        let most = atan2(rk, rho);
        let (x, y) = (rho * cos(most), rho * sin(most));
        let q = p(x, y, ((small - rho + big) * (small + rho - big)).sqrt());
        for deep in [2e-7, 5e-7, 3e-6] {
            let ring = torus(
                world(),
                big,
                small,
                Sense::Forward,
                [most - deep / rho, most + 0.5],
                TURN,
            );
            let rod = post(d, 0.0, rk, Sense::Forward);
            let Answer::Traced(got) = ask(&ring, &rod, zone) else {
                panic!("not traced");
            };
            assert_eq!(
                rims_near(&got, q, v(x, y, 0.0)),
                [Rim::A; 2],
                "{deep:e} deep at rho {rho}"
            );
        }
    }
}

/// Outside the torus, touching the outer equator: one touch, no curve, in closed form (PF5039).
#[test]
fn single_tangent_point() {
    let (a, b) = (ring(), post(13.0, 0.0, 1.0, Sense::Forward));
    let Answer::Closed(Intersection::Pieces { curves, points }) = ask(&a, &b, TOL) else {
        panic!("touch")
    };
    assert!(curves.is_empty());
    assert_eq!(points.len(), 1);
    assert_eq!(points[0].contact, Contact::Tangent);
    assert!((points[0].point - p(12.0, 0.0, 0.0)).length() <= 1e-12);
    // The general route, asked by itself, finds the same.
    let t = traced([&a, &b], Proofs::Prove);
    assert!(t.branches.is_empty());
    assert_eq!(t.touches.len(), 1);
    assert!((t.touches[0].point - p(12.0, 0.0, 0.0)).length() <= 1e-12);
}

/// Coaxial, on the inner equator: tangent along the whole circle, which is one closed-form
/// circle, never a cloud of nodes.
#[test]
fn tangent_along_a_circle() {
    let (a, b) = (ring(), post(0.0, 0.0, BIG - SMALL, Sense::Forward));
    match ask(&a, &b, TOL) {
        Answer::Closed(_) => {}
        other @ Answer::Traced(_) => panic!("coaxial: {other:?}"),
    }
}

/// The bend of SolidCraft's pipe through points rounded to 1e-3 (PF5102): the torus's centre and
/// radius as the arc through them gives them, 1.8e-14 from touching the next line's tube.
const BEND: [f64; 3] = [99.9988423466924, 50.00115765330759, 50.001157666708885];

/// The same bend through unrounded points, an exact quarter: the tubes touch.
const QUARTER: [f64; 3] = [100.0, 50.0, 50.0];

/// The tube of `bend` and the next line's, both of radius `r`, moved by `place`.
fn bend_and_line([cx, cz, big]: [f64; 3], r: f64, place: impl Fn(Vec3) -> Vec3) -> [Side; 2] {
    let at = |x: f64, y: f64, z: f64| Point3::ORIGIN + place(v(x, y, z));
    let axis = place(v(0.0, -1.0, 0.0));
    let ft = frame(at(cx, 0.0, cz), axis, place(v(0.0, 0.0, -1.0)));
    let fk = frame(at(150.0, -r - 3.0, 50.0), -axis, place(v(1.0, 0.0, 0.0)));
    [
        torus(ft, big, r, Sense::Forward, [0.0, TAU], [0.0, TAU]),
        cylinder(fk, r, Sense::Forward, [0.0, TAU], [0.0, 2.0 * r + 6.0]),
    ]
}

/// The most any leg of `b`'s control polygon within 0.01 of a node it ends at turns from the
/// first of them: the curves there turn by less than their curvature, under `2 / r`, over that
/// length, 1e-3 rad for a radius of 20 and more (PF6806: 0.1 and more in the last 2e-6).
fn turn_beside_its_nodes(b: &Branch) -> f64 {
    let Ends::Open { start, end } = b.ends else {
        return 0.0;
    };
    let mut pts: Vec<Point3> = b
        .curve
        .points()
        .iter()
        .map(|q| p(q[0], q[1], q[2]))
        .collect();
    let mut most = 0.0_f64;
    for e in [start, end] {
        if let (End::Node(_), Some(&n)) = (e, pts.first()) {
            let legs: Vec<Vec3> = pts
                .windows(2)
                .take_while(|w| (w[1] - n).length() <= 0.01)
                .map(|w| w[1] - w[0])
                .collect();
            for w in &legs {
                let cross = w.cross(legs[0]).length() / (w.length() * legs[0].length());
                most = most.max(cross);
            }
        }
        pts.reverse();
    }
    most
}

/// Two tubes of one radius whose centre lines meet touch at the two points `r` from there
/// along the lines' common normal, whatever the radius: SolidCraft's fifteen pipe sizes and
/// others about where a node was lost to the rounding of `d + r` (55 to 64 and 80 refused,
/// 54 and 56.1 not); in either order, and turned in space.
#[test]
fn a_bend_s_tube_meets_the_next_line_s_in_two_nodes_at_every_radius() {
    let (sn, cs) = (sin(0.7), cos(0.7));
    let still = |q: Vec3| q;
    let turned = |q: Vec3| {
        let q = v(cs * q.x - sn * q.y, sn * q.x + cs * q.y, q.z);
        v(q.x, cs * q.y - sn * q.z, sn * q.y + cs * q.z)
    };
    let places: [(&str, &dyn Fn(Vec3) -> Vec3); 2] = [("still", &still), ("turned", &turned)];
    let sizes = [
        40.0, 44.0, 46.0, 48.0, 50.0, 51.0, 52.0, 54.0, 55.0, 55.9, 56.0, 56.1, 57.0, 58.0, 60.0,
        62.0, 64.0, 70.0, 80.0, 90.0,
    ];
    let bent = sizes.map(|d| (BEND, d));
    let exact = [40.0, 58.0, 80.0].map(|d| (QUARTER, d));
    for (bend, d) in bent.into_iter().chain(exact) {
        let r = 0.5 * d;
        for (how, place) in places {
            let [tube, line] = bend_and_line(bend, r, place);
            // the lines meet at (150, 0, 50); their common normal, in the bend's plane
            let [cx, cz, big] = bend;
            let n = v(150.0 - cx, 0.0, 50.0 - cz);
            let n = n / n.length();
            let nodes = [r, -r].map(|k| Point3::ORIGIN + place(v(150.0, 0.0, 50.0) + n * k));
            for swapped in [false, true] {
                let what = format!("bend {big} d {d} {how} swapped {swapped}");
                let answer = if swapped {
                    ask(&line, &tube, 1e-5)
                } else {
                    ask(&tube, &line, 1e-5)
                };
                let Answer::Traced(t) = answer else {
                    panic!("{what}: {answer:?}")
                };
                assert!(t.owed.is_none() && t.touches.is_empty(), "{what}");
                let found: Vec<Point3> = t
                    .nodes
                    .iter()
                    .filter(|n| n.kind == NodeKind::Crossing)
                    .map(|n| n.point)
                    .collect();
                assert_eq!(found.len(), 2, "{what}: {:?}", t.nodes);
                for want in nodes {
                    assert!(
                        found.iter().any(|q| (*q - want).length() <= 1e-9),
                        "{what}: {found:?}, not {want:?}"
                    );
                }
                // four pieces leave each node, two curves crossing there
                let mut leaving = vec![0; t.nodes.len()];
                for b in &t.branches {
                    if let Ends::Open { start, end } = b.ends {
                        for e in [start, end] {
                            if let End::Node(i) = e {
                                leaving[i] += 1;
                            }
                        }
                    }
                }
                for (n, ends) in t.nodes.iter().zip(&leaving) {
                    if n.kind == NodeKind::Crossing {
                        assert_eq!(*ends, 4, "{what}: {n:?}");
                    }
                }
                for b in &t.branches {
                    let turn = turn_beside_its_nodes(b);
                    assert!(turn <= 1e-3, "{what}: {turn} rad beside a node");
                }
                let axis = place(v(0.0, 1.0, 0.0));
                let from = |x: f64, z: f64| Point3::ORIGIN + place(v(x, 0.0, z));
                for b in &t.branches {
                    for q in b.curve.points() {
                        let q = p(q[0], q[1], q[2]);
                        let radial = |o: Point3| {
                            let w = q - o;
                            let h = w.dot(axis);
                            ((w - axis * h).length(), h)
                        };
                        let (rho, h) = radial(from(cx, cz));
                        let torus = (hypot(rho - big, h) - r).abs();
                        let line = (radial(from(150.0, 50.0)).0 - r).abs();
                        assert!(
                            torus <= 5e-6 && line <= 5e-6,
                            "{what}: {q:?} {torus} {line}"
                        );
                    }
                }
            }
        }
    }
}

/// How far `q` stands from the nearest common point of the torus `big`, `small` about `z` at
/// the origin and the cylinder of radius `rk` whose axis stands at `(d, 0)`: the least over the
/// cylinder's angles that hold one, taken at `q`'s own and at steps from it that grow by a
/// hundredth from 1e-10 to 1e-3: at most a hundredth over.
fn from_section(q: Point3, [big, small]: [f64; 2], d: f64, rk: f64) -> f64 {
    let own = atan2(q.y, q.x - d);
    let steps = core::iter::successors(Some(1e-10), |s| (*s < 1e-3).then_some(s * 1.01));
    let turns = steps.flat_map(|s| [s, -s]).chain([0.0]);
    let least = turns.filter_map(|step| {
        let t = own + step;
        // `rho - big` from `rho^2 = (d + rk)^2 - 4 d rk sin^2(t / 2)`, `rho` next to `d + rk`
        let (hi, s) = (d + rk, sin(0.5 * t));
        let fall = 4.0 * d * rk * s * s;
        let rho = (hi * hi - fall).sqrt();
        let past = (d - big) + (rk - small) - fall / (rho + hi);
        let height = -past * (2.0 * small + past);
        (height >= 0.0).then(|| {
            let across = hypot(q.x - d - rk * cos(t), q.y - rk * sin(t));
            hypot(across, q.z.abs() - height.sqrt())
        })
    });
    least.fold(f64::INFINITY, f64::min)
}

/// t2's controls (PF5102): a post nearly about the torus's axis whose farthest line stands
/// 5e-12 past the torus's equator. Its two branches part there by the travel round the post,
/// `sqrt(rk (h^2 - L^2) / d)` (`h = d + rk`, `L = R + r`), not by the gap's height: 3.5e-4 at
/// `d` 0.01 and 4.8e-5 at 0.5, past the bar. As far short of the equator they part by the
/// height alone. Each branch's points stand within its claim of a common point.
#[test]
fn a_post_past_the_equator_claims_no_curve_where_there_is_none() {
    let size = [10.0, 1.0];
    let tube = torus(
        world(),
        size[0],
        size[1],
        Sense::Forward,
        [0.0, TAU],
        [0.0, TAU],
    );
    let mut wrong = Vec::new();
    for (d, rk) in [
        (0.01, 10.99 + 5e-12),
        (0.5, 10.5 + 5e-12),
        (0.01, 10.99 - 5e-12),
        // the review's 1222xL: the section under the ideal curve by more than half `e / H`
        (0.125, 10.875 + f64::EPSILON * 64.0),
        // the inner side: the nearest line past the torus's inner equator
        (0.5, 9.5 + 5e-12),
        (0.5, 9.5 - 5e-12),
    ] {
        let line = post(d, 0.0, rk, Sense::Forward);
        for (how, a, b) in [("tube first", &tube, &line), ("post first", &line, &tube)] {
            let what = format!("d {d} rk {rk} {how}");
            let Answer::Traced(t) = ask(a, b, 2e-5) else {
                panic!("{what}: not traced")
            };
            for b in &t.branches {
                let CurveBound::ToIntersection(claim) = b.certificate.curve else {
                    continue;
                };
                let ks = b.curve.knots();
                for w in ks.windows(2).filter(|w| w[0] < w[1]) {
                    for i in 0..=2 {
                        let k = w[0] + (w[1] - w[0]) * f64::from(i) * 0.5;
                        let side = if i == 2 {
                            Approach::Below
                        } else {
                            Approach::Above
                        };
                        let q = b.curve.point(k, side).unwrap();
                        let q = p(q[0], q[1], q[2]);
                        // the node stands at `y` 0: past a hundredth from it no angle is
                        // without a common point
                        if q.y.abs() > 1e-2 {
                            continue;
                        }
                        let off = from_section(q, size, d, rk);
                        if off > 1.01 * claim.mm() + 1e-9 {
                            wrong.push(format!("{what}: {q:?} {off}, claimed {claim:?}"));
                        }
                    }
                }
            }
        }
    }
    wrong.truncate(8);
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A round of 0.6 on an arc of 10 that ends `4e-8` off tangent of a cylinder of 42 (row PF7795,
/// `scx-blend`'s `round_end_near_tangent`): the pair and its extents, moved by `off` in each
/// parameter. The inner equator (radius 10) passes the cylinder by `miss`, over it (positive)
/// or short of it.
fn near(miss: f64, off: f64, turned: bool) -> [Side; 2] {
    let d = 52.0 - miss;
    let ring = torus(
        world(),
        10.6,
        0.6,
        Sense::Forward,
        [PI - 0.4 + off, PI + 0.6 + off],
        [PI - 0.4 + off, PI + 1.9 + off],
    );
    let f = if turned {
        frame(p(-d, 0.0, 3.0), v(0.0, 0.0, -1.0), v(0.0, 1.0, 0.0))
    } else {
        frame(p(-d, 0.0, -3.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0))
    };
    let at = if turned { 0.5 * PI } else { 0.0 };
    let wall = cylinder(f, 42.0, Sense::Forward, [at - 0.3, at + 0.3], [0.0, 6.0]);
    [ring, wall]
}

fn traced([a, b]: [&Side; 2], proofs: Proofs) -> Traced {
    let res = Resolution::new(Length::from_mm(2.0 * NEAR)).unwrap();
    intersect_within_under(
        &a.surface,
        &a.extent,
        &b.surface,
        &b.extent,
        [Accuracy::ZERO; 2],
        res,
        res.approx(),
        proofs,
        &mut Budget::new(20_000_000),
        &Stop::new(),
    )
    .unwrap()
    .settle_with(|_| ())
}

/// How far `q` stands from the surfaces of [`near`]: the torus, then the cylinder.
fn off_both(miss: f64, q: Point3) -> [f64; 2] {
    [
        (hypot(hypot(q.x, q.y) - 10.6, q.z) - 0.6).abs(),
        (hypot(q.x + 52.0 - miss, q.y) - 42.0).abs(),
    ]
}

/// Row PF7795: where the circle of the cylinder comes within the resolution of the torus's inner
/// equator the crossing turns in a knee, and which curves are given does not depend on the last
/// digits of the extents, on the order of the two or on how the cylinder's frame stands. Every
/// curve states its distance from both walls over its whole length, within the resolution, and
/// holds it between its knots too. Both sides of tangency, both modes.
#[test]
fn a_near_tangent_pair_is_cut_alike_whatever_its_box_s_last_digits() {
    for miss in [4e-8, -4e-8, 0.9 * NEAR, -0.9 * NEAR] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let mut first: Option<Vec<usize>> = None;
            for off in [0.0, 4e-10, -4e-10] {
                for turned in [false, true] {
                    let [a, b] = near(miss, off, turned);
                    for (k, pair) in [[&a, &b], [&b, &a]].into_iter().enumerate() {
                        let what = format!("{miss:e} {proofs:?} {off:e} {turned} {k}");
                        let t = traced(pair, proofs);
                        let mut sizes: Vec<usize> = Vec::new();
                        for br in &t.branches {
                            sizes.push(br.curve.knots().len());
                            let mut claim = [0.0; 2];
                            for (c, s) in claim.iter_mut().zip(br.certificate.on_surface) {
                                if let OnSurface::Within(w) = s {
                                    *c = w.mm();
                                }
                                assert!(*c <= NEAR, "{what}: {c:e}");
                            }
                            if k == 1 {
                                claim.swap(0, 1);
                            }
                            let curve = Curve::Nurbs(Arc::clone(&br.curve));
                            for w in br.curve.knots().windows(2) {
                                for i in 0..=8 {
                                    let s = w[0] + (w[1] - w[0]) * f64::from(i) / 8.0;
                                    let q = curve.point(s);
                                    for (d, c) in off_both(miss, q).into_iter().zip(claim) {
                                        assert!(d <= c + 1e-12, "{what} at {s}: {d:e} of {c:e}");
                                    }
                                }
                            }
                        }
                        assert!(!sizes.is_empty(), "{what}");
                        sizes.sort_unstable();
                        println!("NEAR {what}: {sizes:?} nodes {}", t.nodes.len());
                        let want = first.get_or_insert_with(|| sizes.clone());
                        assert_eq!(*want, sizes, "{what}");
                    }
                }
            }
        }
    }
}

/// Just past the resolution of tangency, on each side, the pair is the general method's as
/// before; just within it is the closed form's.
#[test]
fn a_pair_past_the_resolution_of_tangency_is_still_traced() {
    for miss in [1.1 * NEAR, -1.1 * NEAR] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let [a, b] = near(miss, 0.0, false);
            let t = traced([&a, &b], proofs);
            println!("PAST {miss:e} {proofs:?}: {} branches", t.branches.len());
            assert!(!t.branches.is_empty(), "{miss:e} {proofs:?}");
            for br in &t.branches {
                let curve = Curve::Nurbs(Arc::clone(&br.curve));
                for i in 0..=200 {
                    let ks = br.curve.knots();
                    let (lo, hi) = (ks[0], ks[ks.len() - 1]);
                    let q = curve.point(lo + (hi - lo) * f64::from(i) / 200.0);
                    for d in off_both(miss, q) {
                        assert!(d <= NEAR, "{miss:e} {proofs:?}: {d:e}");
                    }
                }
            }
        }
    }
}

/// The same pairs with the cylinder a net, which has no closed form: the general method's, whose
/// curves stand within the resolution of both walls, or refused; never a curve off a wall.
#[test]
fn a_near_tangent_net_twin_stands_on_both_walls() {
    for miss in [
        4e-8,
        -4e-8,
        0.9 * NEAR,
        -0.9 * NEAR,
        1.1 * NEAR,
        -1.1 * NEAR,
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let [a, b] = near(miss, 0.0, false);
            let net = Surface::Nurbs(Arc::new(b.surface.to_nurbs(&b.extent).unwrap()));
            let res = Resolution::new(Length::from_mm(2.0 * NEAR)).unwrap();
            let got = intersect_within_under(
                &a.surface,
                &a.extent,
                &net,
                &b.extent,
                [Accuracy::ZERO; 2],
                res,
                res.approx(),
                proofs,
                &mut Budget::new(20_000_000),
                &Stop::new(),
            );
            let t = match got {
                Ok(t) => t.settle_with(|_| ()),
                Err(e) => {
                    println!("NET {miss:e} {proofs:?}: {:?}", e.error);
                    continue;
                }
            };
            println!("NET {miss:e} {proofs:?}: {} branches", t.branches.len());
            for br in &t.branches {
                let curve = Curve::Nurbs(Arc::clone(&br.curve));
                for w in br.curve.knots().windows(2) {
                    for i in 0..=8 {
                        let q = curve.point(w[0] + (w[1] - w[0]) * f64::from(i) / 8.0);
                        for d in off_both(miss, q) {
                            assert!(d <= NEAR, "{miss:e} {proofs:?}: {d:e}");
                        }
                    }
                }
            }
        }
    }
}

/// Whether the pair is answered in closed form over its extents at a resolution of 1e-5.
fn in_form(a: &Side, b: &Side) -> bool {
    in_form_at(a, b, 1e-5)
}

/// [`in_form`] at the resolution `bar`.
fn in_form_at(a: &Side, b: &Side, bar: f64) -> bool {
    let res = Resolution::new(Length::from_mm(bar)).unwrap();
    scx_ssi::general::in_closed_form(
        &a.surface,
        &a.extent,
        &b.surface,
        &b.extent,
        res,
        res.approx(),
    )
}

/// Whether `b` ends at a node of `t` where branches cross.
fn at_a_node(t: &Traced, b: &Branch) -> bool {
    let crossing = |e: End| matches!(e, End::Node(k) if t.nodes[k].kind == NodeKind::Crossing);
    matches!(b.ends, Ends::Open { start, end } if crossing(start) || crossing(end))
}

/// A bend of radius 1046 and tube `r` about `z` at `(7000, 100, -9000)`, and a line of the same
/// tube that leaves its centre circle at 43 degrees and out of its plane by `tilt`, passing the
/// circle `high` above it, 80 before that crossing and 80 after.
fn shallow_bend_and_line(r: f64, high: f64, tilt: f64) -> ([Side; 2], Point3) {
    let big = 1046.0;
    let centre = p(7000.0, 100.0, -9000.0);
    let out = 765.0_f64;
    let cross = centre + v(((big - out) * (big + out)).sqrt(), out, 0.0);
    let ft = frame(centre, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let start = cross + v(-80.0, 0.0, high - 80.0 * tilt);
    let fk = frame(start, v(1.0, 0.0, tilt), v(0.0, 1.0, 0.0));
    let sides = [
        torus(ft, big, r, Sense::Forward, [0.0, TAU], [0.0, TAU]),
        cylinder(fk, r, Sense::Forward, [0.0, TAU], [0.0, 160.0]),
    ];
    (sides, cross)
}

/// PF7390: a line that meets a shallow bend's centre circle to the rounding of their numbers
/// touches its tube there, though its tilt takes it many times that rounding off over the bend's
/// radius, and at a tube of 31 as at one of 20. Each curve crosses, is within its claim of both
/// tubes, and leaves its node along itself; beside its node it claims the tubes alone, as far
/// as the tilt over the normals' sine passes a quarter of the bar, and past that their
/// intersection. A line that passes the circle a nanometre off, or leans past the bar over the
/// bend's reach, is told from it and is not this form's.
#[test]
fn a_line_that_meets_a_shallow_bend_s_centre_touches_its_tube_far_out() {
    let closed = |[a, b]: &[Side; 2]| in_form(a, b);
    for (r, tilt) in [(20.0, 3e-13), (20.0, -3e-13), (20.0, 1e-10), (31.0, 3e-13)] {
        let (sides, cross) = shallow_bend_and_line(r, 0.0, tilt);
        assert!(closed(&sides), "{r} {tilt}");
        let [bend, line] = &sides;
        for (how, a, b) in [("bend first", bend, line), ("line first", line, bend)] {
            let what = format!("{r} {tilt} {how}");
            let Answer::Traced(t) = ask(a, b, 1e-5) else {
                panic!("{what}: not traced")
            };
            // the others are the seams'
            let touched = t.nodes.iter().filter(|n| n.kind == NodeKind::Crossing);
            assert_eq!(touched.count(), 2, "{what}: {:?}", t.nodes);
            // the tilt moves the line's top by `r tilt`
            let near = 1e-9 + 2.0 * r * tilt.abs();
            for z in [r, -r] {
                let q = cross + v(0.0, 0.0, z);
                assert!(
                    t.nodes.iter().any(|n| (n.point - q).length() <= near),
                    "{what}: {:?}",
                    t.nodes
                );
            }
            let (centre, start) = (p(7000.0, 100.0, -9000.0), cross - v(80.0, 0.0, 80.0 * tilt));
            for br in &t.branches {
                assert_eq!(br.contact(), Contact::Transversal, "{what}");
                let claim = br.certificate.curve.to_surfaces();
                let far = br.curve.points().iter().fold(0.0_f64, |m, q| {
                    let q = p(q[0], q[1], q[2]);
                    let off = |z: f64| (q - cross - v(0.0, 0.0, z)).length();
                    m.max(off(r).min(off(-r)))
                });
                match br.certificate.curve {
                    CurveBound::ToSurfaces(_) => {
                        // the tilt acts over under 2000 mm and the sine is over a fiftieth of the
                        // distance: 4000 tilt / (far / 50) within a quarter of 5e-6. A span `l` long
                        // proves a crossing where the sine is over twice what the tubes turn by
                        // over it, `2 l (1 / r + 1 / r)`: up to 0.062 long beside the node (`|p''|`
                        // 23.6 and `|p'|` 54.6 there), so from 0.62 on, and the span it begins in
                        let most = 0.7 + 1.6e11 * tilt.abs();
                        assert!(far <= most, "{what}: {far}");
                    }
                    CurveBound::ToIntersection(_) => {
                        assert!(
                            !at_a_node(&t, br),
                            "{what}: a crossing the numbers do not tell"
                        );
                    }
                }
                assert!(claim.mm() <= 1e-5, "{what}: {claim:?}");
                // in the line's angle `|p''| <= 234` and `|p'| >= 20` (`square_curvature`; 463 and
                // 31 for the wider tube): under 0.59 rad a mm, over the 0.01 the helper reads
                let turn = turn_beside_its_nodes(br);
                assert!(turn <= 5.9e-3, "{what}: leaves its node {turn} rad off");
                for w in br.curve.knots().windows(2) {
                    for k in [w[0], 0.5 * (w[0] + w[1])] {
                        let q = br.curve.point(k, Approach::Above).unwrap();
                        let q = p(q[0], q[1], q[2]);
                        let (c, l) = (q - centre, q - start);
                        let on_bend = (hypot(hypot(c.x, c.y) - 1046.0, c.z) - r).abs();
                        let on_line = (hypot(l.y, l.z - tilt * l.x) - r).abs();
                        // the far numbers' rounding beside the claim
                        let off = on_bend.max(on_line);
                        assert!(off <= claim.mm() + 1e-11, "{what}: {q:?} {off} {claim:?}");
                    }
                }
            }
        }
    }
    for (high, tilt) in [(1e-9, 0.0), (0.0, 1e-7)] {
        let (sides, _) = shallow_bend_and_line(20.0, high, tilt);
        assert!(!closed(&sides), "{high} {tilt}");
    }
}

/// The torus of 10 and 1 about `z`, over its turns `u`, and a cylinder of radius 1 through
/// `(-side, c, 0)` along `(1, 0, tilt)`, over its angles `at` and its lengths `v` from there.
fn ring_and_rod(
    [side, c, tilt]: [f64; 3],
    u: [f64; 2],
    at: [f64; 2],
    v_range: [f64; 2],
) -> [Side; 2] {
    let ft = frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let fk = frame(p(-side, c, 0.0), v(1.0, 0.0, tilt), v(0.0, 1.0, 0.0));
    [
        torus(ft, 10.0, 1.0, Sense::Forward, u, [0.0, TAU]),
        cylinder(fk, 1.0, Sense::Forward, at, v_range),
    ]
}

/// The review's 1248J: a rod meets the ring's centre circle at `(-10, 0, 0)` and passes it 2e-8
/// over at `(10, 0, 0)`, far past its numbers' rounding. The closed form takes the pair about the
/// first alone: over a window about the other, or about both, the rod's numbers tell the tubes
/// miss there, and the form's crossing nodes are not claimed; in either order.
#[test]
fn a_rod_is_read_at_the_crossing_its_window_holds() {
    let pair = |at: [f64; 2]| ring_and_rod([10.0, 0.0, 1e-9], [0.0, TAU], [0.0, TAU], at);
    for (at, form) in [
        ([-3.0, 3.0], true),
        ([17.0, 23.0], false),
        ([-3.0, 23.0], false),
    ] {
        let [ring, rod] = &pair(at);
        for (a, b) in [(ring, rod), (rod, ring)] {
            assert_eq!(in_form(a, b), form, "{at:?}");
        }
        if !form {
            continue;
        }
        for (a, b) in [(ring, rod), (rod, ring)] {
            let Answer::Traced(t) = ask(a, b, 1e-5) else {
                panic!("{at:?}: not traced")
            };
            let nodes = t.nodes.iter().filter(|n| n.kind == NodeKind::Crossing);
            assert_eq!(nodes.count(), 2, "{at:?}: {:?}", t.nodes);
        }
    }
    // the ring's own turns keep the far side out as the rod's length does
    let [ring, rod] = &ring_and_rod(
        [10.0, 0.0, 1e-9],
        [0.75 * PI, 1.25 * PI],
        [0.0, TAU],
        [-3.0, 23.0],
    );
    assert!(in_form(ring, rod) && in_form(rod, ring));
}

/// The review's 1253E: a ring whose hole is closed to 4e-15, and a rod that meets its centre circle
/// on one side and passes it 5e-10 off on the other. The curves about the two come within 2e-8 of
/// the plane between them, under the bar, so the ring's turn tells neither from the other: a window
/// about the side that is told is not the form's, whichever side that is. The rod's length still
/// tells them.
#[test]
fn a_rod_through_a_closed_hole_is_told_by_its_length_alone() {
    let (small, big) = (0.125, 0.25 + 8.0 * f64::EPSILON);
    let ft = frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let pair = |met: f64, turn: f64, long: [f64; 2]| {
        let fk = frame(p(met * big, 0.0, 0.0), v(1.0, 0.0, 1e-9), v(0.0, 1.0, 0.0));
        let u = [turn - 0.2, turn + 0.2];
        [
            torus(ft, big, small, Sense::Forward, u, [0.0, TAU]),
            cylinder(fk, small, Sense::Forward, [0.0, TAU], long),
        ]
    };
    // where the rod meets the circle, the turn of the other side, and the lengths about the first
    for (met, other) in [(-1.0, 0.0), (1.0, PI)] {
        let [ring, rod] = &pair(met, other, [-1.0, 1.0]);
        for (a, b) in [(ring, rod), (rod, ring)] {
            assert!(!in_form_at(a, b, 1e-6), "{met}");
        }
        let [ring, rod] = &pair(met, PI - other, [-0.2, 0.2]);
        for (a, b) in [(ring, rod), (rod, ring)] {
            assert!(in_form_at(a, b, 1e-6), "{met}: by its length");
        }
    }
}

/// The same of a rod inside the ring's centre circle by half its tube (the secant form), whose two
/// crossings are on one loop: read so only where its numbers leave both open. A tilt that takes one
/// 9e-9 off is told, over any window; one of 3e-15 is within the numbers' rounding at both.
#[test]
fn a_secant_rod_is_read_only_where_both_its_crossings_are_open() {
    let side = 19.0_f64.sqrt();
    let pair =
        |tilt: f64, at: [f64; 2]| ring_and_rod([side, 9.0, tilt], [0.0, TAU], [0.0, TAU], at);
    for at in [[-3.0, 1.0], [2.0 * side - 1.0, 12.0], [-3.0, 12.0]] {
        for (tilt, form) in [(1e-9, false), (3e-15, true)] {
            let [ring, rod] = &pair(tilt, at);
            for (a, b) in [(ring, rod), (rod, ring)] {
                assert_eq!(in_form(a, b), form, "{tilt} {at:?}");
            }
        }
    }
    let [ring, rod] = &pair(3e-15, [-3.0, 12.0]);
    let Answer::Traced(t) = ask(ring, rod, 1e-5) else {
        panic!("not traced")
    };
    let (mut crossing, mut beside) = (0, 0);
    for b in &t.branches {
        assert_eq!(b.contact(), Contact::Transversal);
        match b.certificate.curve {
            CurveBound::ToIntersection(_) => {
                crossing += 1;
                assert!(!at_a_node(&t, b));
            }
            CurveBound::ToSurfaces(_) => beside += 1,
        }
    }
    // the near loops' two halves each and the crossing loop's four, each crossing between its
    // nodes, with a piece at each end but at the seams
    assert!(crossing >= 8 && beside >= 16, "{crossing} {beside}");
}

/// The same rod about `(-+sqrt(120), 1, 0)`, where the tubes' normals meet at `acos(1 / 11)`: a
/// crossing, whatever the rod's numbers say of the nodes a tenth of the ring away, and claimed as
/// one, on the side the closed form answers and on the other.
#[test]
fn a_crossing_away_from_the_nodes_is_no_contact() {
    let x = 120.0_f64.sqrt();
    for sign in [-1.0, 1.0] {
        // the rod's angle is from `y`
        let turn = atan2(1.0, sign * x);
        let [ring, rod] = &ring_and_rod(
            [10.0, 0.0, 1e-9],
            [turn - 0.05, turn + 0.05],
            [-0.2, 0.2],
            [10.0 + sign * x - 0.3, 10.0 + sign * x + 0.3],
        );
        assert_eq!(in_form(ring, rod), sign < 0.0);
        for (a, b) in [(ring, rod), (rod, ring)] {
            let Answer::Traced(t) = ask(a, b, 1e-5) else {
                panic!("{sign}: not traced")
            };
            // the curve crosses the ring's seam, on its outer equator, and nothing else
            assert!(
                t.nodes.iter().all(|n| n.kind == NodeKind::Seam) && t.nodes.len() <= 1,
                "{sign}: {:?}",
                t.nodes
            );
            assert!(!t.branches.is_empty(), "{sign}");
            for br in &t.branches {
                assert_eq!(br.contact(), Contact::Transversal, "{sign}");
                assert!(
                    matches!(br.certificate.curve, CurveBound::ToIntersection(d) if d.mm() <= 1e-5),
                    "{sign}: {:?}",
                    br.certificate.curve
                );
            }
        }
    }
}

/// A rod that touches the ring in its hole and is wide enough to come out through its outside: the
/// curve turns back at the outside equator, where the angle's rounding moves its height most. A
/// window there does not hold that place, and all but a hair of it is off the curve; the hair is
/// shown, on either side of the place.
#[test]
fn a_hair_of_a_corner_shows_on_a_rod_out_through_the_ring() {
    let zone = Resolution::DEFAULT.zone().mm();
    let mut lost = Vec::new();
    for (big, small, rk) in [
        (12.0, 2.0, 3.6),
        (100.0, 20.0, 34.9),
        (1000.0, 100.0, 525.0),
    ] {
        let d = big - small + rk;
        let ring = torus(world(), big, small, Sense::Forward, TURN, TURN);
        for part in [-0.5, 0.2, 0.7] {
            let rho = big + small * part;
            let t = TAU - acos((rho * rho - d * d - rk * rk) / (2.0 * d * rk));
            let high = small * (1.0 - part * part).sqrt();
            let q = p(d + rk * cos(t), rk * sin(t), -high);
            for width in [3e-5, 1e-4, 1e-3] {
                let h = 0.25 * width;
                for u in [[t - 0.6, t + h / rk], [t - h / rk, t + 0.6]] {
                    let f = frame(p(d, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
                    let rod = cylinder(f, rk, Sense::Forward, u, [-high - big, -high + h]);
                    let Answer::Traced(got) = ask(&ring, &rod, zone) else {
                        panic!("not traced");
                    };
                    let shown = got.branches.iter().any(|b| {
                        let c = Curve::Nurbs(b.curve.clone());
                        b.curve.knots().windows(2).any(|k| {
                            let [e, f] = [k[0], k[1]].map(|k| c.point(k));
                            seg_dist(q, e, f) <= zone
                        })
                    });
                    if !shown {
                        lost.push(format!("{width:e} at {part} of {big}, angles {u:?}"));
                    }
                }
            }
        }
    }
    assert!(lost.is_empty(), "{} lost: {lost:?}", lost.len());
}

/// The curve cuts a corner of the rod's window by a hair, on a ring of a metre that the rod
/// touches from inside: it comes in over the side of the window's azimuth and goes out over its
/// top. (With the axes `7e-8` off the touch the general method answers, and at `3e-5` loses it.)
#[test]
fn a_hair_of_a_corner_shows_on_a_ring_of_a_metre() {
    let (big, small, rk) = (1000.0, 100.0, 972.728_000_446_268_5);
    let d = rk - (big - small);
    let zone = Resolution::DEFAULT.zone().mm();
    let at = |t: f64| {
        let (x, y) = (d + rk * cos(t), rk * sin(t));
        let rho = hypot(x, y);
        p(x, y, ((small - rho + big) * (small + rho - big)).sqrt())
    };
    let ring = torus(world(), big, small, Sense::Forward, TURN, TURN);
    let mut lost = Vec::new();
    for i in 0..9 {
        let t = 3.7 + 0.084_214 * f64::from(i);
        for width in [3e-5, 1e-4, 1e-3] {
            let half = 0.5 * width / rk;
            let top = at(t + half).z;
            let f = frame(p(d, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
            let u = [t - half, t + 0.6];
            let rod = cylinder(f, rk, Sense::Forward, u, [top - 1000.0, top]);
            let Answer::Traced(got) = ask(&ring, &rod, zone) else {
                panic!("not traced");
            };
            let q = at(t);
            let near = |b: &&Branch| {
                let c = Curve::Nurbs(b.curve.clone());
                let k = b.curve.knots();
                (c.point(k[0]) - q)
                    .length()
                    .min((c.point(k[k.len() - 1]) - q).length())
                    <= width
            };
            if got.branches.iter().filter(near).count() != 1 {
                lost.push((t, width));
            }
        }
    }
    assert!(lost.is_empty(), "{} lost: {lost:?}", lost.len());
}

/// The budget is the caller's whichever method answers: a grant too small is a refusal, also where
/// the general method missed and the closed form has only what was kept for it, and no answer costs
/// more than was granted.
#[test]
fn a_small_grant_is_refused_by_either_method() {
    let ring = ring();
    let res = Resolution::new(Length::from_mm(1e-4)).unwrap();
    let acc = [Accuracy::new(Length::from_mm(1e-4)).unwrap(); 2];
    for cx in [10.0, 9.5, 9.0] {
        let post = post(cx, 0.0, 4.7, Sense::Forward);
        let ask = |grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let got = intersect(
                &ring.surface,
                &ring.extent,
                &post.surface,
                &post.extent,
                acc,
                res,
                res.approx(),
                &mut budget,
                stop,
            );
            (got, budget.used())
        };
        let (got, used) = ask(2_000_000, &Stop::new());
        let Ok(Answer::Traced(got)) = got else {
            panic!("{cx}: {got:?}");
        };
        assert_eq!(got.branches.len(), 2, "{cx}");
        assert!(used > 1_000, "{cx}: {used}");
        for grant in [0, 1, 100, 1_000] {
            let got = ask(grant, &Stop::new()).0;
            let Err(SsiError::Budget(e)) = got else {
                panic!("{cx}, {grant}: {got:?}");
            };
            assert_eq!(e.limit, grant, "{cx}");
        }
        let mut answered = 0;
        for grant in (1..=64).map(|i| i * used / 32) {
            match ask(grant, &Stop::new()) {
                (Ok(Answer::Traced(t)), spent) => {
                    assert_eq!(t.branches.len(), 2, "{cx}, {grant}");
                    assert!(spent <= grant, "{cx}, {grant}: {spent}");
                    answered += 1;
                }
                (Err(SsiError::Budget(e)), _) => assert_eq!(e.limit, grant, "{cx}"),
                (got, _) => panic!("{cx}, {grant}: {got:?}"),
            }
        }
        assert!((1..64).contains(&answered), "{cx}: {answered} of 64");
        // a grant of just the work pays for it, at the same work, and one unit less does not
        let (got, again) = ask(used, &Stop::new());
        assert!(matches!(got, Ok(Answer::Traced(_))), "{cx}: {got:?}");
        assert_eq!(again, used, "{cx}");
        let short = ask(used - 1, &Stop::new()).0;
        assert!(matches!(short, Err(SsiError::Budget(_))), "{cx}: {short:?}");
        let set = Stop::new();
        set.set();
        assert!(matches!(ask(2_000_000, &set).0, Err(SsiError::Stopped)));
    }
}

/// Two equal rings side by side, both whole: neither window has a side, and what the closed form's
/// walk takes is still paid for. A grant of nothing, or of one unit, is refused; what the pair takes
/// pays, and a unit less does not.
#[test]
fn a_full_pair_of_rings_pays_for_its_walk() {
    let res = Resolution::new(Length::from_mm(1e-4)).unwrap();
    let acc = [Accuracy::new(Length::from_mm(1e-4)).unwrap(); 2];
    let first = ring();
    for (shift, branches) in [(2.0, 12), (6.0, 14)] {
        let at = frame(p(shift, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        let second = torus(at, BIG, SMALL, Sense::Forward, [0.0, TAU], [0.0, TAU]);
        let ask = |grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let got = intersect(
                &first.surface,
                &first.extent,
                &second.surface,
                &second.extent,
                acc,
                res,
                res.approx(),
                &mut budget,
                stop,
            );
            (got, budget.used())
        };
        let (got, used) = ask(2_000_000, &Stop::new());
        let Ok(Answer::Traced(got)) = got else {
            panic!("{shift}: {got:?}");
        };
        assert_eq!(got.branches.len(), branches, "{shift}");
        // the walk's step to each vertex, and the passes after
        let spans: usize = got
            .branches
            .iter()
            .map(|b| b.pcurves.iter().map(knots).max().unwrap_or(0))
            .sum();
        assert!(used >= 2 * spans as u64, "{shift}: {used}, {spans} spans");
        for grant in [0, 1, used / 3, used - 1] {
            let got = ask(grant, &Stop::new()).0;
            let Err(SsiError::Budget(e)) = got else {
                panic!("{shift}, {grant}: {got:?}");
            };
            assert_eq!(e.limit, grant, "{shift}");
        }
        let (got, again) = ask(used, &Stop::new());
        assert!(matches!(got, Ok(Answer::Traced(_))), "{shift}: {got:?}");
        assert_eq!(again, used, "{shift}");
        let set = Stop::new();
        set.set();
        assert!(matches!(ask(2_000_000, &set).0, Err(SsiError::Stopped)));
    }
}

/// How many spans a pcurve has.
fn knots(c: &Curve2) -> usize {
    match c {
        Curve2::Nurbs(n) => n.knots().windows(2).filter(|k| k[0] < k[1]).count(),
        _ => 0,
    }
}

/// A pipe's leg meets its bend along the ends of both windows: a curve that runs along a side is
/// told in a few halvings a span, not without end.
#[test]
fn a_curve_along_a_side_costs_little() {
    for past in [0.0, 1e-9, 1e-7] {
        let bend = torus(world(), 10.0, 1.0, Sense::Forward, [0.0, 1.5 * PI], TURN);
        let f = frame(p(10.0, -20.0, 0.0), v(0.0, 1.0, 0.0), v(1.0, 0.0, 0.0));
        let leg = cylinder(f, 1.0, Sense::Forward, TURN, [0.0, 20.0 + past]);
        let r = Resolution::DEFAULT;
        let mut budget = Budget::new(2_000_000);
        let got = intersect(
            &bend.surface,
            &bend.extent,
            &leg.surface,
            &leg.extent,
            [Accuracy::ZERO; 2],
            r,
            r.approx(),
            &mut budget,
            &Stop::new(),
        );
        assert!(matches!(got, Ok(Answer::Traced(_))), "{past:e}: {got:?}");
        assert!(budget.used() <= 100_000, "{past:e}: {}", budget.used());
    }
}

/// A rod of the tube's radius to a rounding, its axis a rounding off the ring's plane, as a blend's numbers
/// come: the curves leave their nodes with the bend of the curve itself, 4.7 a mm at most (PF12570: 1e5, the
/// nodes on one curve and the points beside them on another, in spans of 2e-7).
#[test]
fn a_rod_a_rounding_off_a_rings_plane_leaves_its_nodes_without_a_bend_of_their_own() {
    for (small, up) in [
        (0.5, 2.5e-14),
        (0.499_999_999_999_999_8, 0.0),
        (0.499_999_999_999_999_8, 2.5e-14),
    ] {
        let ring = torus(world(), 2.0, small, Sense::Forward, TURN, TURN);
        let along = frame(p(-17.0, 0.5, up), v(1.0, 0.0, 0.0), v(0.0, 0.0, 1.0));
        let rod = cylinder(along, 0.5, Sense::Forward, TURN, [0.0, 40.0]);
        let Answer::Traced(t) = ask(&ring, &rod, 1e-5) else {
            panic!("not traced")
        };
        assert!(t.branches.iter().any(|b| at_a_node(&t, b)));
        for b in &t.branches {
            let pts: Vec<Point3> = (b.curve.points().iter())
                .map(|q| p(q[0], q[1], q[2]))
                .collect();
            for w in pts.windows(3) {
                let (a, c) = (w[1] - w[0], w[2] - w[1]);
                let turn = a.cross(c).length() / (a.length() * c.length());
                let bend = turn / a.length().max(c.length());
                assert!(
                    bend <= 10.0,
                    "{small} {up:e}: bends by {bend} a mm at {:?}",
                    w[1]
                );
            }
        }
    }
}

/// A cylinder's frame far down its line from the ring, as an extruded edge's may be: the crossing is where it is for a
/// frame beside the ring, and near the neck, 1e-3 from `X = 0`, the rounding of a sum of 1e8 is magnified (PF12570's
/// review). By projection alone, in `W = (x + y) / sqrt 2` along the axis and `Y = (y - x) / sqrt 2`:
/// - square axes, tube and rod of radius `r`: `|Y| <= c + r` and `W^2 + Y^2 >= (R - r)^2` at every crossing;
/// - a secant (`R - r < c < R`): on the near loops, where `rho - R` has the sign of `Y - c`,
///   `W^2 = (R - c)(R + c + 2 (Y - c)) >= (R - c)(R + c - 2 r)`;
/// - parallel axes, a rod of `k < r` just short of the ring's outside: `rho <= c + k`, so
///   `W^2 >= r^2 - (c + k - R)^2`.
#[test]
fn a_rod_whose_frame_is_far_down_its_line_is_crossed_where_it_is() {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let diagonal = v(1.0, 1.0, 0.0);
    let up = v(0.0, 0.0, 1.0);
    let cases = [
        ("square", 1e8, -99_999_998.585_787_56, 0.5, 1e-5),
        ("square", 1e7, -9_999_998.585_786_508, 0.5, 1e-6),
        ("secant", 1e8, -1e8 + (2.0 - 8e-7) / half, 0.5, 1e-5),
        ("parallel", 1e8, -1e8 + (2.3 - 8e-7) / half, 0.2, 1e-5),
        ("parallel", 1e7, -1e7 + (2.3 - 8e-8) / half, 0.2, 1e-6),
    ];
    for (name, far, y, k, tol) in cases {
        let c = (y + far) * half;
        let least = match name {
            "square" => (1.5 - c - k) * (1.5 + c + k),
            "secant" => (2.0 - c) * (2.0 + c - 2.0 * k),
            _ => (2.5 - c - k) * (c + k - 1.5),
        }
        .sqrt();
        let axis = if name == "parallel" { diagonal } else { up };
        let across = if name == "parallel" { up } else { diagonal };
        let place = frame(p(0.0, 0.0, 0.0), axis, across);
        let ring = torus(place, 2.0, 0.5, Sense::Forward, TURN, TURN);
        let along = far * 2.0_f64.sqrt();
        let rod = cylinder(
            frame(p(-far, y, 0.0), diagonal, up),
            k,
            Sense::Forward,
            TURN,
            [along - 6.0, along + 6.0],
        );
        let Answer::Traced(t) = ask(&ring, &rod, tol) else {
            panic!("{name} {far:e}: not traced")
        };
        let (mut told, mut lowest) = (0, f64::INFINITY);
        for b in &t.branches {
            let CurveBound::ToIntersection(claim) = b.certificate.curve else {
                panic!("{name} {far:e}: no crossing claimed")
            };
            let knots = b.curve.knots();
            for &s in &knots[b.curve.degree()..knots.len() - b.curve.degree()] {
                let q = b.curve.point(s, Approach::Above).unwrap();
                let (w, y) = ((q[0] + q[1]) * half, (q[1] - q[0]) * half);
                if name == "secant" && (hypot(w, y) - 2.0) * (y - c) < 1e-3 {
                    continue;
                }
                told += 1;
                lowest = lowest.min(w.abs());
                let miss = least - w.abs();
                assert!(
                    miss <= claim.mm(),
                    "{name} {far:e}: {miss:e} for {claim:?} at {q:?}"
                );
            }
        }
        // the neck itself is reached
        assert!(
            told > 0 && lowest < 1.01 * least + tol,
            "{name} {far:e}: {lowest:e}"
        );
    }
}
