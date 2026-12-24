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

use core::f64::consts::TAU;

use common::{Side, cylinder, frame, p, torus, v, world};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan2, cos, hypot, sin};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general::{Branch, CurveBound, End, Ends, NodeKind, Traced};
use scx_ssi::{Answer, intersect};

const TOL: f64 = 1e-6;
const BIG: f64 = 10.0;
const SMALL: f64 = 2.0;
/// The resolution of the node case: at `1e-6` the node's place, `sqrt` of the rounding of
/// the torus's equation, is past a quarter of the bar (80 BL15s as built, Open).
const NODE_TOL: f64 = 1e-4;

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

/// Outside the torus, touching the outer equator: one touch, no curve.
#[test]
fn single_tangent_point() {
    let (a, b) = (ring(), post(13.0, 0.0, 1.0, Sense::Forward));
    let Answer::Traced(t) = ask(&a, &b, TOL) else {
        panic!("touch")
    };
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
