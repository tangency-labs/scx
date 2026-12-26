// Written for solidcorex. Apache-2.0.
//! A drill that touches a drum's wall from inside, under a rim round that leaves the wall flat
//! (row PF8568): the drum r 20, its rim round 6 of curvature-continuous section, the drill r 3 at
//! `(0, 17)`. The round leaves the wall at `z = 14` as `20 - r = c h^4`, so in the wall's tangent
//! plane the drill stands off it by `17/120 x^2 - c h^4`: the two curves of the pair leave the one
//! point `(0, 20, 14)` along the wall's line, on the round's rim, tangent to each other.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cylinder, Surface};

use super::super::touch_end::{TouchEnd, both_part};
use super::super::{
    Branch, End, Ends, Node, NodeKind, Rim, SideReach, Traced, intersect_crossing_under,
};
use crate::SsiError;

/// The product of two Bernstein polynomials.
fn times(a: &[f64], b: &[f64]) -> Vec<f64> {
    let choose = |n: usize, k: usize| (1..=k).fold(1.0, |c, m| c * (n - k + m) as f64 / m as f64);
    let (p, q) = (a.len() - 1, b.len() - 1);
    let mut r = vec![0.0; p + q + 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            r[i + j] += choose(p, i) * choose(q, j) / choose(p + q, i + j) * x * y;
        }
    }
    r
}

/// The round's section `(r, z)`, its weights: from the wall at `(20, 14)` to the top at `(14, 20)`
/// about the corner `(20, 20)`, `((1-t)^3 q^2 (p^2 F0 - t p F0') + t^3 p^2 (q^2 F1 + (t-1) q F1')) / W`
/// with `p = 1 - w + w t`, `q = 1 - w t`, `W = ((1-t)^3 + t^3) p^2 q^2`; `w` takes the ball's area.
fn section() -> Vec<[f64; 3]> {
    let w = -0.525_212_404_587_504_4;
    let (p, q) = ([1.0 - w, 1.0], [1.0, 1.0 - w]);
    let (a, b) = ([1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 1.0]);
    let (pp, qq) = (times(&p, &p), times(&q, &q));
    let (aq, bp) = (times(&a, &qq), times(&b, &pp));
    let first = times(&aq, &pp);
    let first_bent = times(&aq, &times(&[0.0, -1.0], &p));
    let last = times(&bp, &qq);
    let last_bent = times(&bp, &times(&[-1.0, 0.0], &q));
    (0..8)
        .map(|j| {
            let r = 20.0 * first[j] + 14.0 * last[j] - 6.0 * last_bent[j];
            let z = 14.0 * first[j] - 6.0 * first_bent[j] + 20.0 * last[j];
            [r, z, first[j] + last[j]]
        })
        .collect()
}

/// The round over the half turn about `+y`: two quarter arcs along `u`, the section along `v`.
fn round() -> Surface {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let around = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, h),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, h),
        (-1.0, 0.0, 1.0),
    ];
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for (x, y, c) in around {
        for [r, z, w] in section() {
            points.push([x * r / w, y * r / w, z / w]);
            weights.push(c * w);
        }
    }
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(7, [[0.0; 8], [1.0; 8]].concat()).unwrap();
    let net = Net::new(5, 8, points).unwrap();
    let weights = Net::new(5, 8, weights).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(ku, kv, net, Some(weights)).unwrap(),
    ))
}

fn met(y: f64, sampled: bool) -> Result<Traced, SsiError> {
    let frame = Frame::new(
        Point3::new(0.0, y, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let drill = Cylinder::new(frame.unwrap(), Length::from_mm(3.0), Sense::Forward).unwrap();
    let ae = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let be = Extent2d::from_bounds(0.0, -20.0, 6.0 * std::f64::consts::PI, 17.0).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (a, b) = (round(), Surface::Cylinder(drill));
    let (acc, within) = ([Accuracy::ZERO; 2], Length::from_mm(5e-6));
    let proofs = if sampled {
        Proofs::Sample
    } else {
        Proofs::Prove
    };
    // The Boolean's own ask.
    intersect_crossing_under(
        &a,
        &ae,
        &b,
        &be,
        acc,
        [Length::from_mm(0.0); 2],
        &[],
        res,
        within,
        true,
        proofs,
        SideReach::Half,
        &mut budget,
        &stop,
    )
    .map(|d| d.settle_with(|_| ()).0)
    .map_err(|r| r.error)
}

/// The ends of `t`'s curves that are at a node, as the node's index.
fn at_nodes(t: &Traced) -> Vec<usize> {
    (t.branches.iter())
        .flat_map(|b| match b.ends {
            Ends::Open { start, end } => vec![start, end],
            Ends::Closed => Vec::new(),
        })
        .filter_map(|e| match e {
            End::Node(i) => Some(i),
            End::Rim(_) => None,
        })
        .collect()
}

/// How far `p` is off the drill at `(0, y)`, and off the round by its section's radius at `z`.
fn off(p: &[f64; 3], y: f64) -> [f64; 2] {
    let [px, py, pz] = *p;
    let points = section();
    let at = |t: f64| {
        let [r, z, w] = points.iter().enumerate().fold([0.0; 3], |a, (j, c)| {
            let choose = (1..=j).fold(1.0, |k, m| k * (7 - j + m) as f64 / m as f64);
            let b = choose * fmath::powi(t, j as i32) * fmath::powi(1.0 - t, 7 - j as i32);
            [a[0] + b * c[0], a[1] + b * c[1], a[2] + b * c[2]]
        });
        [r / w, z / w]
    };
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..200 {
        let t = 0.5 * (lo + hi);
        if at(t)[1] < pz { lo = t } else { hi = t }
    }
    [
        (fmath::hypot(px, py - y) - 3.0).abs(),
        (fmath::hypot(px, py) - at(0.5 * (lo + hi))[0]).abs(),
    ]
}

/// The drill touches the wall along its whole ruling: two curves leave the ruling's end on the
/// round's rim, each from there to the drill's top, and nothing else is found. Read, so owed.
#[test]
fn two_curves_leave_the_touch_on_the_rim() {
    let t = met(17.0, true).unwrap();
    assert_eq!(t.branches.len(), 2);
    let ends = at_nodes(&t);
    assert_eq!(ends.len(), 2, "each curve has one end at the touch");
    for i in ends {
        assert_eq!(t.nodes[i].kind, NodeKind::Crossing);
        let d = t.nodes[i].point - Point3::new(0.0, 20.0, 14.0);
        assert!(d.length() < 1e-9, "{:?}", t.nodes[i].point);
    }
    assert!(t.debts().any(|o| o == Owed::RimParting));
    let mut sides = Vec::new();
    for b in &t.branches {
        let points = b.curve.points();
        let d = b.curve.domain();
        for k in 0..=64 {
            let u = d.min() + (d.max() - d.min()) * f64::from(k) / 64.0;
            let p = b.curve.point(u, Approach::Above).unwrap();
            for x in off(&p, 17.0) {
                assert!(x < 5e-6, "{x:e} off at {p:?}");
            }
        }
        let mid = &points[points.len() / 2];
        sides.push(mid[0].signum());
    }
    sides.sort_by(f64::total_cmp);
    assert_eq!(sides, [-1.0, 1.0], "one curve on each side of the ruling");
}

/// The proof of the touch is owed, so where every span is proved the pair is refused by name.
#[test]
fn the_touch_on_the_rim_is_refused_under_prove() {
    let e = met(17.0, false).unwrap_err();
    assert!(matches!(e, SsiError::Unresolved { .. }), "{e}");
}

/// A near miss is not the touch, on either side of it: a drill a hair past the wall has two curves
/// that cross the rim apart, one a hair inside it a single curve that turns back over the rim.
#[test]
fn a_near_miss_is_no_touch() {
    for (y, curves) in [(17.0001, 2), (17.000001, 2), (16.999999, 1), (16.999, 1)] {
        let t = met(y, true).unwrap();
        assert_eq!(t.branches.len(), curves, "at {y}");
        assert!(at_nodes(&t).is_empty(), "at {y}");
        assert!(t.debts().all(|o| o != Owed::RimParting), "at {y}");
    }
    // Too near to tell the curves apart, and off by more than the points' rounding: refused as
    // before, not taken for the touch.
    for y in [17.0 + 1e-11, 17.0 - 1e-11, 17.0 - 1e-9] {
        for sampled in [false, true] {
            assert!(met(y, sampled).is_err(), "at {y}, sampled {sampled}");
        }
    }
}

/// The parting's two curves are counted at its node alone, however far along their line its reach
/// goes: ends that only lie within the reach are not taken for them.
#[test]
fn only_ends_at_the_parting_node_are_counted() {
    const TOL: f64 = 1e-5;
    let found = met(17.0, true).unwrap();
    let node = found.nodes[at_nodes(&found)[0]];
    let end = TouchEnd {
        point: node.point,
        uv: node.uv,
        err: 40.0 * TOL,
        by: 40.0 * TOL,
        held: 0.0,
        chart: None,
        crossed: 0,
        owes: false,
        bend: None,
        along: Some(Vec3::new(0.0, 0.0, 1.0)),
    };
    assert!(both_part(&found, &end, TOL), "the two curves themselves");

    let on = |h: f64| node.point + Vec3::new(0.0, 0.0, h);
    let at = |h: f64, kind: NodeKind| Node {
        point: on(h),
        kind,
        ..node
    };
    let piece = |from: (f64, End), to: (f64, End)| {
        let points = [from.0, to.0].map(|h| {
            let p = on(h);
            [p.x, p.y, p.z]
        });
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        Branch {
            curve: Arc::new(NurbsCurve::new(knots, points.to_vec(), None).unwrap()),
            ends: Ends::Open {
                start: from.1,
                end: to.1,
            },
            ..found.branches[0].clone()
        }
    };
    let with = |nodes: Vec<Node>, branches: Vec<Branch>| Traced {
        branches,
        nodes,
        ..found.clone()
    };
    let (far, half) = (100.0 * TOL, 20.0 * TOL);
    let (rim, n0, n1) = (End::Rim(Rim::A), End::Node(0), End::Node(1));
    let x = NodeKind::Crossing;

    // The same made by hand, so that the refusals below are for what they change.
    let two = with(
        vec![at(0.0, x)],
        vec![piece((0.0, n0), (far, rim)), piece((far, rim), (0.0, n0))],
    );
    assert!(both_part(&two, &end, TOL), "two curves by hand");

    // One curve through the reach, split halfway along it: with no node at the parting, and with
    // one no curve comes to.
    for kind in [NodeKind::Seam, x] {
        let split = |k: End| vec![piece((-far, rim), (half, k)), piece((half, k), (far, rim))];
        let t = with(vec![at(half, kind)], split(n0));
        assert!(!both_part(&t, &end, TOL), "one curve split at a {kind:?}");
        let t = with(vec![at(0.0, x), at(half, kind)], split(n1));
        assert!(!both_part(&t, &end, TOL), "split beside the node: {kind:?}");
    }
    // Two curves that end at two nodes: apart within the reach, and too near to say which is meant.
    for h in [half, 2.0 * TOL] {
        let t = with(
            vec![at(0.0, x), at(h, x)],
            vec![piece((0.0, n0), (far, rim)), piece((h, n1), (far, rim))],
        );
        assert!(!both_part(&t, &end, TOL), "two nodes {h:e} apart");
    }
    // Both curves at the node, and a third end within the reach.
    let mut t = two;
    t.branches.push(piece((half, rim), (far, rim)));
    assert!(!both_part(&t, &end, TOL), "a third end");
}
