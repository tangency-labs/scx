// Written for solidcorex. Apache-2.0.
//! PF12532: two ring tori that share a tube circle (two bends of one rod from one circle), against
//! the closed form (`general::ring_joint`). Truth is read off the two rings alone: the shared
//! circle, and the places where a walk over the first ring changes sides of the second, found by
//! bisection. Every one lies within a branch's claim, every branch within its claim of both rings,
//! and four branch ends meet in each of the two nodes.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use common::{Side, frame, p, torus, v};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{self, atan2, cos, hypot, sin};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::Contact;
use scx_ssi::general::{CurveBound, End, Ends, NodeKind, share_a_circle};
use scx_ssi::{Answer, SsiError, intersect};
use scx_surface::Surface;

const TOL: f64 = 1e-5;

fn ask(a: &Side, b: &Side) -> Result<Answer, SsiError> {
    ask_within(a, b, 2_000_000)
}

fn ask_within(a: &Side, b: &Side, budget: u64) -> Result<Answer, SsiError> {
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
        &mut Budget::new(budget),
        &Stop::new(),
    )
}

/// How the pair's own axes stand in the world: `x` out from the first axis, `y` along the rod.
#[derive(Clone, Copy)]
struct Stand {
    o: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
}

impl Stand {
    fn plain() -> Self {
        Self {
            o: p(0.0, 0.0, 0.0),
            x: v(1.0, 0.0, 0.0),
            y: v(0.0, 1.0, 0.0),
            z: v(0.0, 0.0, 1.0),
        }
    }

    fn turned() -> Self {
        let z = v(0.3, -0.5, 0.8).normalized().unwrap().as_vec();
        let x = z.cross(v(0.2, 0.9, 0.4)).normalized().unwrap().as_vec();
        Self {
            o: p(31.0, -47.0, 12.5),
            x,
            y: z.cross(x),
            z,
        }
    }
}

/// A bend of `big` whose rod passes the origin along `y`, its axis `deg` round `y` from `-x`, over
/// the angles `u` about its axis from the shared circle, `off` out of place along `x`.
fn bend(s: &Stand, big: f64, small: f64, deg: f64, off: f64, sense: Sense, u: [f64; 2]) -> Side {
    let (sn, cs) = match deg {
        0.0 => (0.0, 1.0),
        180.0 => (0.0, -1.0),
        d => (sin(d * PI / 180.0), cos(d * PI / 180.0)),
    };
    // out from the axis, and along it
    let out = s.x * cs - s.z * sn;
    let along = out.cross(s.y);
    let f = frame(s.o - out * big + s.x * off, along, out);
    torus(f, big, small, sense, u, [0.0, TAU])
}

fn off_ring(side: &Side, q: Point3) -> f64 {
    let Surface::Torus(t) = &side.surface else {
        panic!("no torus")
    };
    let l = q - t.frame().origin();
    let h = l.dot(*t.frame().z());
    let rho = (l - *t.frame().z() * h).length();
    hypot(rho - t.major().mm(), h) - t.minor().mm()
}

/// Points of the first ring over the angles `u` that are on the second: where a walk round its tube
/// or along it changes sides, by bisection.
fn truth(one: &Side, two: &Side, u: [f64; 2]) -> Vec<Point3> {
    const N: u32 = 90;
    let Surface::Torus(t) = &one.surface else {
        panic!("no torus")
    };
    let (f, big, small) = (t.frame(), t.major().mm(), t.minor().mm());
    let at = |u: f64, w: f64| {
        let out = *f.x() * cos(u) + *f.y() * sin(u);
        f.origin() + out * (big + small * cos(w)) + *f.z() * (small * sin(w))
    };
    let Surface::Torus(other) = &two.surface else {
        panic!("no torus")
    };
    let g = other.frame();
    let mut found = Vec::new();
    let mut line = |from: [f64; 2], to: [f64; 2]| {
        let on = |s: f64| {
            at(
                from[0] + s * (to[0] - from[0]),
                from[1] + s * (to[1] - from[1]),
            )
        };
        let side = |s: f64| off_ring(two, on(s)) > 0.0;
        if side(0.0) == side(1.0) {
            return;
        }
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if side(mid) == side(0.0) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let q = on(lo);
        // on the second ring's own part of its turn
        let l = q - g.origin();
        let turn = atan2(l.dot(*g.y()), l.dot(*g.x()));
        let turn = if turn < u[0] - 1e-9 { turn + TAU } else { turn };
        if turn <= u[1] {
            found.push(q);
        }
    };
    // off the circle itself, along which the rings touch and rounding alone picks a side
    let us: Vec<f64> = (0..=N)
        .map(|i| u[0] + (u[1] - u[0]) * (f64::from(i) + 0.31) / (f64::from(N) + 1.0))
        .filter(|u| sin(0.5 * u).abs() > 1e-3)
        .collect();
    for w in us.windows(2) {
        for j in 0..N {
            let (v0, v1) = (
                TAU * (f64::from(j) + 0.17) / f64::from(N),
                TAU * (f64::from(j) + 1.17) / f64::from(N),
            );
            line([w[0], v0], [w[0], v1]);
            if w[0].signum() == w[1].signum() {
                line([w[0], v0], [w[1], v0]);
            }
        }
    }
    found
}

/// The two bends' answer against the truth over the angles `u` of both (from the circle).
fn check(name: &str, one: &Side, two: &Side, centre: Point3, u: [f64; 2]) {
    let ans = ask(one, two).unwrap_or_else(|e| panic!("{name}: {e}"));
    let Answer::Traced(t) = ans else {
        panic!("{name}: not traced")
    };
    let Surface::Torus(ring) = &one.surface else {
        panic!("no torus")
    };
    let small = ring.minor().mm();
    // each branch within its claim of both rings, all along it
    let mut polys = Vec::new();
    let mut circle = 0.0;
    for br in &t.branches {
        let claim = br.certificate.curve.to_surfaces().mm();
        assert!(claim <= TOL, "{name}: claim {claim}");
        let mut knots = br.curve.knots().to_vec();
        knots.dedup();
        let mut pts = Vec::new();
        for w in knots.windows(2) {
            for s in [0.0, 0.25, 0.5, 0.75, 1.0] {
                let q = br
                    .curve
                    .point(w[0] + s * (w[1] - w[0]), Approach::Above)
                    .unwrap();
                let q = p(q[0], q[1], q[2]);
                for side in [one, two] {
                    let d = off_ring(side, q).abs();
                    assert!(d <= claim + 1e-12, "{name}: {q:?} off a ring by {d}");
                }
                pts.push(q);
            }
        }
        if br.contact() == Contact::Tangent {
            assert!(
                matches!(br.certificate.curve, CurveBound::ToSurfaces(_)),
                "{name}"
            );
            circle += pts.windows(2).map(|w| (w[1] - w[0]).length()).sum::<f64>();
            for q in &pts {
                let r = (*q - centre).length();
                assert!((r - small).abs() <= 2.0 * TOL, "{name}: off the circle");
            }
        }
        polys.push((pts, claim));
    }
    // the whole circle, once
    assert!(
        (circle - TAU * small).abs() <= 1e-3 * small,
        "{name}: circle {circle}"
    );
    let found = truth(one, two, u);
    assert!(found.len() > 20, "{name}: {} points", found.len());
    for q in found {
        let near = polys
            .iter()
            .map(|(pts, claim)| {
                pts.windows(2)
                    .map(|w| {
                        let d = w[1] - w[0];
                        let l = d.dot(d);
                        let s = if l > 0.0 {
                            ((q - w[0]).dot(d) / l).clamp(0.0, 1.0)
                        } else {
                            0.0
                        };
                        (w[0] + d * s - q).length()
                    })
                    .fold(f64::INFINITY, f64::min)
                    - claim
            })
            .fold(f64::INFINITY, f64::min);
        assert!(near <= TOL, "{name}: {q:?} is {near} past every claim");
    }
    let nodes: Vec<usize> = (0..t.nodes.len())
        .filter(|&i| t.nodes[i].kind == NodeKind::Crossing)
        .collect();
    assert_eq!(nodes.len(), 2, "{name}: {:?}", t.nodes);
    let across = t.nodes[nodes[0]].point - t.nodes[nodes[1]].point;
    assert!((across.length() - 2.0 * small).abs() <= 1e-9, "{name}");
    // both ways off the circle where the extents hold both
    let want = if u[0] < 0.0 { 4 } else { 3 };
    for k in nodes {
        let ends = t
            .branches
            .iter()
            // a node on an extent's side leaves a stub no longer than the side's rounding
            .filter(|br| {
                let p = br.curve.points();
                let (Some(a), Some(b)) = (p.first(), p.last()) else {
                    return false;
                };
                p.len() > 4 || hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]) > 1e-9
            })
            .flat_map(|br| match br.ends {
                Ends::Open { start, end } => vec![start, end],
                Ends::Closed => vec![],
            })
            .filter(|e| *e == End::Node(k))
            .count();
        assert_eq!(ends, want, "{name}: node {k}");
    }
}

fn both(what: &str, stand: &Stand, [big, wide, small]: [f64; 3], deg: f64, u: [f64; 2]) {
    let one = bend(stand, big, small, 0.0, 0.0, Sense::Forward, u);
    for sense in [Sense::Forward, Sense::Reversed] {
        let two = bend(stand, wide, small, deg, 0.0, sense, u);
        let name = format!("{what} {big}/{wide} r {small} at {deg} {sense:?}");
        check(&name, &one, &two, stand.o, u);
        check(&format!("{name}, swapped"), &two, &one, stand.o, u);
    }
}

/// The rods of the public issue #3202: bends away from each other, from the circle on.
#[test]
fn bends_away_from_each_other() {
    for sizes in [[75.0, 75.0, 1.5], [75.0, 60.0, 1.5], [20.0, 20.0, 3.0]] {
        both("plain", &Stand::plain(), sizes, 180.0, [0.0, 3.0]);
        both("through", &Stand::plain(), sizes, 180.0, [-1.0, 1.0]);
    }
}

/// The second bend's axis turned about the rod by any angle.
#[test]
fn the_second_bend_turned_about_the_rod() {
    for deg in [1.0, 10.0, 45.0, 90.0, 135.0, 179.0] {
        both(
            "plain",
            &Stand::plain(),
            [40.0, 40.0, 3.0],
            deg,
            [-1.2, 1.2],
        );
        both(
            "turned",
            &Stand::turned(),
            [40.0, 25.0, 3.0],
            deg,
            [0.0, 1.4],
        );
    }
}

/// Bends to one side: one loop, or two loops round the ring where the radii differ by less than
/// the tube's.
#[test]
fn bends_to_one_side() {
    for wide in [39.0, 38.0, 30.0, 12.0, 4.5] {
        both(
            "plain",
            &Stand::plain(),
            [40.0, wide, 3.0],
            0.0,
            [-1.5, 1.5],
        );
        both(
            "turned",
            &Stand::turned(),
            [40.0, wide, 3.0],
            0.0,
            [0.0, 2.9],
        );
    }
}

/// A circle shared to the numbers' rounding is shared; one a hair apart is not read so.
#[test]
fn a_hair_off_the_circle_is_not_the_form() {
    let u = [-FRAC_PI_2, FRAC_PI_2];
    let stand = Stand::plain();
    let one = bend(&stand, 75.0, 1.5, 0.0, 0.0, Sense::Forward, u);
    let same = bend(&stand, 60.0, 1.5, 180.0, 1e-15, Sense::Forward, u);
    check("a rounding off", &one, &same, stand.o, u);
    for off in [1e-6, -1e-6] {
        let two = bend(&stand, 60.0, 1.5, 180.0, off, Sense::Forward, u);
        if let Ok(Answer::Traced(t)) = ask(&one, &two) {
            assert!(
                t.branches
                    .iter()
                    .all(|b| b.contact() == Contact::Transversal),
                "{off}: read as one circle"
            );
        }
    }
}

/// What the two bends give in one order: whether they are read as sharing the circle, and how many
/// of the branches cross and touch, or that they are refused.
fn answer(one: &Side, two: &Side) -> (bool, Option<[usize; 2]>) {
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    let shared = share_a_circle([&one.surface, &two.surface], res);
    // a pair not read as the form's is refused by the general method, which is not waited for
    let budget = if shared { 200_000 } else { 20_000 };
    let found = match ask_within(one, two, budget) {
        Ok(Answer::Traced(t)) => {
            let of = |c| t.branches.iter().filter(|b| b.contact() == c).count();
            Some([of(Contact::Transversal), of(Contact::Tangent)])
        }
        Ok(_) => panic!("not traced"),
        Err(_) => None,
    };
    (shared, found)
}

/// Where the bends' centres stand as far apart as the tube's radius, the one loop becomes two.
/// The two bends give one answer in both orders, however near that is: the form's on both sides of
/// it, and at it neither order is read as the form's.
#[test]
fn one_loop_becomes_two_alike_in_both_orders() {
    let u = [0.0, 0.01];
    // the bends' radii, and the tube's at the change: how far the centres stand apart
    let pairs = [
        (Stand::plain(), [3.0, 4.0]),
        (Stand::plain(), [75.0, 76.0]),
        (Stand::turned(), [7.0, 5.0]),
    ];
    for (stand, [big, wide]) in pairs {
        let at = f64::abs(big - wide);
        for off in [0.0, 1e-14, 4.6e-12, 1.3224e-9, 1e-5, 1e-2] {
            for small in [at - off, at + off] {
                let one = bend(&stand, big, small, 0.0, 0.0, Sense::Forward, u);
                let two = bend(&stand, wide, small, 0.0, 0.0, Sense::Forward, u);
                let name = format!("{big}/{wide} r {small:?}");
                let (there, back) = (answer(&one, &two), answer(&two, &one));
                assert_eq!(there, back, "{name}");
                if off == 0.0 {
                    assert!(!there.0, "{name}: read at the change itself");
                }
                // read as the form's from close by, and answered from where a walk that must
                // be the finer the nearer the change is ends within its budget
                assert!(there.0 || off < 1e-9, "{name}: not read");
                assert!(there.1.is_some() || off < 1e-5, "{name}: refused");
            }
        }
    }
}

/// The same between two bends of one radius, the second turned until the centres stand as far apart
/// as the tube's radius: nothing but their places tells the two apart.
#[test]
fn bends_of_one_radius_are_alike_in_both_orders() {
    let (big, small) = (20.0, 3.0);
    let change = 2.0 * fmath::asin(small / (2.0 * big)) * 180.0 / PI;
    for stand in [Stand::plain(), Stand::turned()] {
        for off in [0.0, 1e-13, 1e-11, 1e-8, 1e-5, 1.0] {
            for deg in [change - off, change + off] {
                let one = bend(&stand, big, small, 0.0, 0.0, Sense::Forward, [0.0, 0.01]);
                let two = bend(&stand, big, small, deg, 0.0, Sense::Forward, [0.0, 0.01]);
                let (there, back) = (answer(&one, &two), answer(&two, &one));
                assert_eq!(there, back, "{deg:?}");
                assert!(there.0 || off < 1e-5, "{deg:?}: not read");
            }
        }
    }
}

/// Just past the change on either side the whole curves are right, in both orders.
#[test]
fn the_curves_beside_the_change() {
    for small in [2.0 - 1e-3, 2.0 + 1e-3] {
        both(
            "beside",
            &Stand::turned(),
            [7.0, 5.0, small],
            0.0,
            [-1.5, 1.5],
        );
    }
}
