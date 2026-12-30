// Written for solidcorex. Apache-2.0.
//! PF2205, PF8279: a ring torus and its translate square to its axis (a sweep's copies), against
//! the closed form (`general::ring_pair`): every branch's points lie within its claim of
//! both tori, every closed-form point inside the extents lies within a branch's claim, and
//! the four tangent nodes each join four branch ends.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

mod common;

use core::f64::consts::TAU;

use common::{Side, frame, p, torus, v};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, hypot, sin};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_ssi::general::{CurveBound, End, Ends, NodeKind};
use scx_ssi::{Answer, intersect};

const TOL: f64 = 1e-6;
const BIG: f64 = 10.0;
const SMALL: f64 = 2.0;

fn ask(a: &Side, b: &Side) -> Answer {
    let acc = Accuracy::new(Length::from_mm(TOL)).unwrap();
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    intersect(
        &a.surface,
        &a.extent,
        &b.surface,
        &b.extent,
        [acc, acc],
        res,
        res.approx(),
        // a pair of rings of 600 mm takes over two million steps and passes
        &mut Budget::new(8_000_000),
        &Stop::new(),
    )
    .unwrap()
}

fn ring_at(x: f64, sense: Sense) -> Side {
    let f = frame(p(x, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    torus(f, BIG, SMALL, sense, [0.0, TAU], [0.0, TAU])
}

fn on_ring(q: Point3, x: f64) -> f64 {
    (hypot(hypot(q.x - x, q.y) - BIG, q.z) - SMALL).abs()
}

/// The closed form's points, both families and both sides, for centres `0` and `2 c`.
fn truth(c: f64) -> Vec<Point3> {
    let mut out = Vec::new();
    let mut families = vec![0.0];
    if c > SMALL {
        families.push(BIG * SMALL / c);
    } else {
        // nearer than the tube is thick: the ellipse about both centres, over and under
        for i in 0..720 {
            let t = TAU * f64::from(i) / 720.0;
            let y = ((BIG - c) * (BIG + c)).sqrt() * sin(t);
            let z = ((SMALL - c * cos(t)) * (SMALL + c * cos(t))).sqrt();
            out.extend([z, -z].map(|z| p(c + BIG * cos(t), y, z)));
        }
    }
    for k in families {
        for i in 0..720 {
            let t = TAU * f64::from(i) / 720.0;
            let x = k * cos(t);
            let rho = BIG + SMALL * cos(t);
            let yy = (rho - x - c) * (rho + x + c);
            assert!(yy > 0.0);
            for s in [1.0, -1.0] {
                out.push(p(c + x, s * yy.sqrt(), SMALL * sin(t)));
            }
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

fn check(name: &str, h: f64, sense: Sense) {
    let (a, b) = (ring_at(0.0, Sense::Forward), ring_at(h, sense));
    let ans = ask(&a, &b);
    assert_eq!(
        format!("{ans:?}"),
        format!("{:?}", ask(&a, &b)),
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
            assert!(claim <= TOL, "{name}: claim {claim}");
            let pts: Vec<Point3> = br
                .curve
                .points()
                .iter()
                .map(|q| p(q[0], q[1], q[2]))
                .collect();
            for q in &pts {
                for (x, side) in [(0.0, "first"), (h, "second")] {
                    let d = on_ring(*q, x);
                    assert!(d <= claim.max(1e-9), "{name}: off the {side} torus {d}");
                }
            }
            (pts, claim)
        })
        .collect();
    for q in truth(0.5 * h) {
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
    // the four tangent nodes, each where four branch ends meet
    let c = 0.5 * h;
    let y = ((BIG - c) * (BIG + c)).sqrt();
    let crossing: Vec<usize> = (0..t.nodes.len())
        .filter(|&i| t.nodes[i].kind == NodeKind::Crossing)
        .collect();
    assert_eq!(crossing.len(), 4, "{name}: {:?}", t.nodes);
    for &k in &crossing {
        let n = t.nodes[k].point;
        let near = [y, -y]
            .iter()
            .flat_map(|&yy| [SMALL, -SMALL].map(|z| (n - p(c, yy, z)).length()))
            .fold(f64::INFINITY, f64::min);
        assert!(near <= 1e-12, "{name}: node {n:?}");
        let ends = t
            .branches
            .iter()
            .flat_map(|br| match br.ends {
                Ends::Open { start, end } => vec![start, end],
                Ends::Closed => vec![],
            })
            .filter(|e| *e == End::Node(k))
            .count();
        assert_eq!(ends, 4, "{name}: node {k}");
    }
}

/// Copies `h = 5` apart (`c = 2.5`, between `r` and `R - r`): two loops on the bisector
/// plane and two through the tubes' far sides, meeting in four tangent nodes.
#[test]
fn a_torus_and_its_translate() {
    check("h5", 5.0, Sense::Forward);
}

/// The second copy reversed, and further apart: the same curves.
#[test]
fn reversed_and_further() {
    check("h11 reversed", 11.0, Sense::Reversed);
}

/// PF8279: copies nearer than the tube is thick, down to a five-hundredth of the ring's size,
/// and either sense: the bisector plane's two loops, and one loop over the top circles and one
/// under the bottom ones, meeting in the same four nodes.
#[test]
fn a_torus_and_a_copy_moved_less_than_its_tube() {
    for h in [3.9, 0.5, 0.02] {
        for sense in [Sense::Forward, Sense::Reversed] {
            check(&format!("h{h} {sense:?}"), h, sense);
        }
    }
}

/// PF8279: a slide square to a leaning axis, or along a direction worked out from its angle, is
/// level only to rounding, and a filled ring's radii are the ring's only to rounding. The curves
/// are the level pair's, near ones and far ones; each branch that claims a crossing keeps off the
/// nodes, and what beside them claims the surfaces alone is one short span at each end.
#[test]
fn a_slide_level_to_rounding() {
    let mut rounded = 0;
    for (k, h) in (0..8_u32).flat_map(|k| [0.0359, 5.0].map(|h| (k, h))) {
        let a = 0.1 + 0.53 * f64::from(k);
        let z = v(1.0, 0.3 * sin(3.0 * a), 0.7 * cos(a))
            .normalized()
            .unwrap()
            .as_vec();
        let across = z
            .cross(v(0.2, cos(a), sin(a)))
            .normalized()
            .unwrap()
            .as_vec();
        let what = format!("way {k} by {h}");
        let at = p(3.0, -4.0, 0.5 * f64::from(k));
        let ring = |o: Point3, big: f64, small: f64| {
            let f = frame(o, z, across);
            torus(f, big, small, Sense::Forward, [0.0, TAU], [0.0, TAU])
        };
        // every other second ring has its radii a last bit off, as a section's arc gives them
        let bits = k % 2 == 1;
        let (big, small) = if bits {
            (BIG.next_down(), SMALL.next_up())
        } else {
            (BIG, SMALL)
        };
        // and its centre a few last bits of the ring's size along the axis
        let up = z * if bits { 1e-15 } else { 0.0 };
        let (one, two) = (ring(at, BIG, SMALL), ring(at + across * h + up, big, small));
        let rise = |s: &Side| match &s.surface {
            scx_surface::Surface::Torus(t) => (t.frame().origin() - at).dot(*t.frame().z()),
            _ => panic!("no torus"),
        };
        rounded += u32::from(rise(&two) != 0.0);
        let centre = match &two.surface {
            scx_surface::Surface::Torus(t) => t.frame().origin(),
            _ => panic!("no torus"),
        };
        let Answer::Traced(t) = ask(&one, &two) else {
            panic!("{what}: not traced")
        };
        let crossing =
            |e: &End| matches!(e, End::Node(n) if t.nodes[*n].kind == NodeKind::Crossing);
        let nodes = t.nodes.iter().filter(|n| n.kind == NodeKind::Crossing);
        assert_eq!(nodes.count(), 4, "{what}");
        let ends = t.branches.iter().flat_map(|br| match br.ends {
            Ends::Open { start, end } => vec![start, end],
            Ends::Closed => vec![],
        });
        assert_eq!(ends.filter(crossing).count(), 16, "{what}");
        for br in &t.branches {
            let claim = br.certificate.curve.to_surfaces().mm();
            assert!(claim <= TOL, "{what}: {claim}");
            let Ends::Open { start, end } = br.ends else {
                panic!("{what}: a closed branch")
            };
            let mut knots = br.curve.knots().to_vec();
            knots.dedup();
            let through = matches!(br.certificate.curve, CurveBound::ToSurfaces(_));
            assert_eq!(through, crossing(&start) || crossing(&end), "{what}");
            assert!(
                !through || knots.len() <= 4,
                "{what}: {} knots",
                knots.len()
            );
            for w in knots.windows(2) {
                for s in [0.0, 0.3, 0.5, 0.8] {
                    let q = br
                        .curve
                        .point(w[0] + s * (w[1] - w[0]), Approach::Above)
                        .unwrap();
                    let q = p(q[0], q[1], q[2]);
                    let rho = |o: Point3| {
                        let l = q - o;
                        let up = l.dot(z);
                        ((l - z * up).length(), up)
                    };
                    let ((ra, up), (rb, high)) = (rho(at), rho(centre));
                    // the second torus as stored, its own centre and radii
                    for (r, h, big, small) in [(ra, up, BIG, SMALL), (rb, high, big, small)] {
                        let off = (hypot(r - big, h) - small).abs();
                        assert!(off <= claim + 1e-13, "{what}: {q:?} {off}");
                    }
                    // the plane between the two, or the ellipse about both
                    let mid = (q - (at + across * (0.5 * h))).dot(across).abs();
                    let round = 0.5 * (ra + rb - 2.0 * BIG).abs();
                    assert!(
                        mid.min(round) <= claim + 1e-13,
                        "{what}: {q:?} {mid} {round}"
                    );
                }
            }
        }
    }
    assert!(rounded >= 8, "{rounded} of 16 off level in their last bits");
}

/// Two tori of one size as they are given and turned round: the four nodes are found, no branch
/// that reaches one claims a crossing, and every other does.
fn claims_no_crossing_at_a_node(one: &Side, two: &Side) {
    for (a, b, what) in [(one, two, "as given"), (two, one, "turned round")] {
        let Answer::Traced(t) = ask(a, b) else {
            panic!("{what}: not traced")
        };
        let at_node = |e: &End| matches!(e, End::Node(n) if t.nodes[*n].kind == NodeKind::Crossing);
        let nodes: Vec<Point3> = t
            .nodes
            .iter()
            .filter(|n| n.kind == NodeKind::Crossing)
            .map(|n| n.point)
            .collect();
        assert_eq!(nodes.len(), 4, "{what}");
        let mut crossings = 0;
        for br in &t.branches {
            let Ends::Open { start, end } = br.ends else {
                panic!("{what}: a closed branch")
            };
            let reaches = at_node(&start) || at_node(&end);
            if matches!(br.certificate.curve, CurveBound::ToSurfaces(_)) {
                assert!(
                    reaches,
                    "{what}: a crossing left unclaimed away from the nodes"
                );
                continue;
            }
            crossings += 1;
            assert!(!reaches, "{what}: a crossing claimed at a node");
            let claim = br.certificate.curve.to_surfaces().mm();
            for q in br.curve.points() {
                let q = p(q[0], q[1], q[2]);
                let near = nodes
                    .iter()
                    .fold(f64::INFINITY, |m, n| m.min((*n - q).length()));
                assert!(near > claim, "{what}: {near} from a node");
            }
        }
        assert!(
            crossings >= 8,
            "{what}: {crossings}, each family's four pieces"
        );
    }
}

/// PF8279 (review 1267B): centres off level by 8e-15 in the numbers as stored, where the product
/// with the axis rounds to nought. At a node the two miss each other.
#[test]
fn a_slide_whose_rise_rounds_to_nought_claims_no_crossing_at_a_node() {
    let (big, small, s) = (600.0, 250.0, 1.0 / 3.0_f64.sqrt());
    let (z, x) = (v(s, s, s), v(1.0, -1.0, 0.0) * 0.5_f64.sqrt());
    let tiny = scx_num::fmath::exp2(-46.0);
    let ring = |o: Point3| {
        let f = frame(o, z, x);
        torus(f, big, small, Sense::Forward, [0.0, TAU], [0.0, TAU])
    };
    let (one, two) = (ring(p(0.0, 0.0, 0.0)), ring(p(256.0, tiny, -256.0)));
    let stored = |s: &Side| match &s.surface {
        scx_surface::Surface::Torus(t) => (t.frame().origin(), *t.frame().z()),
        _ => panic!("no torus"),
    };
    let ((oa, axis), (ob, _)) = (stored(&one), stored(&two));
    assert_eq!((ob - oa).dot(axis), 0.0, "the rounded rise");
    assert!(tiny * axis.y > 8e-15);
    claims_no_crossing_at_a_node(&one, &two);
}

/// PF8279 (review 1268R): one stored basis, its `x` leaning on `z` by four epsilons. The centres
/// have no height along `z`, but the tori as stored stand 2e-13 apart at a node.
#[test]
fn a_slide_in_a_basis_out_of_square_claims_no_crossing_at_a_node() {
    let x = v(1.0, 0.0, scx_num::fmath::exp2(-50.0));
    let ring = |o: Point3| {
        let f = scx_num::frame::Frame::from_axes(o, x, v(0.0, 0.0, 1.0)).unwrap();
        torus(f, 600.0, 250.0, Sense::Forward, [0.0, TAU], [0.0, TAU])
    };
    let (one, two) = (ring(p(0.0, 0.0, 0.0)), ring(p(256.0, 0.0, 0.0)));
    claims_no_crossing_at_a_node(&one, &two);
}
