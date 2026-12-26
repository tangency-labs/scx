// Written for solidcorex. Apache-2.0.
//! Rows PF6719 and PF6453: two equal ring tori about crossing axes, the rounds a ball of radius `s` leaves
//! on two of a cube's faces cut round by a larger ball. Their tubes touch where their centre
//! circles meet, and two branches of the intersection cross there. Windows that end at that
//! node leave short branches that run from one side of the windows to another.
//!
//! The truth is closed form. With the tubes' centre circles `m` about `z` at height `h` and
//! about `y` at `h`, `k = h^2 + m^2 - s^2` and `rho = |p|^2`, the difference of the tori's
//! quartics is `(y - z) (h (rho + k) - (h^2 + m^2)(y + z)) = 0`: the plane `y = z` or a sphere.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use core::f64::consts::TAU;

use common::{Side, frame, p, torus, v};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath::{atan2, cos, hypot, sin};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, NurbsCurve};
use scx_ssi::SsiError;
use scx_ssi::general::{self, End, Ends, NodeKind, Traced};

const TOL: f64 = 1e-5;

/// The rounds of `s` on the cube of half side 10 cut by the ball of radius `r`.
struct Pair {
    h: f64,
    m: f64,
    s: f64,
}

impl Pair {
    fn new(r: f64, s: f64) -> Self {
        let h = 10.0 - s;
        Self {
            h,
            m: ((r - s) * (r - s) - h * h).sqrt(),
            s,
        }
    }

    /// The node's angle round either tube: along the ball's radius there.
    fn node_angle(&self) -> f64 {
        atan2(self.h, self.m)
    }

    /// The two nodes.
    fn nodes(&self) -> [Point3; 2] {
        let x = ((self.m - self.h) * (self.m + self.h)).sqrt();
        let out = 1.0 + self.s / hypot(self.h, self.m);
        [1.0, -1.0].map(|i| p(i * x * out, self.h * out, self.h * out))
    }

    /// The tori about `z` and `y`, each from its angle in `from` to the tube's top.
    fn sides(&self, from: [f64; 2]) -> [Side; 2] {
        let tube = |f, from| {
            let top = [from, 0.25 * TAU];
            torus(f, self.m, self.s, Sense::Forward, [0.0, TAU], top)
        };
        let (x, y, z) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
        [
            tube(frame(p(0.0, 0.0, self.h), z, x), from[0]),
            tube(frame(p(0.0, self.h, 0.0), y, x), from[1]),
        ]
    }

    /// The tube's angle of `q` about the axis `z` (`y` with `about_y`), and its distance from
    /// that torus.
    fn read(&self, q: Point3, about_y: bool) -> (f64, f64) {
        let (y, z) = if about_y { (q.z, q.y) } else { (q.y, q.z) };
        let (out, up) = (hypot(q.x, y) - self.m, z - self.h);
        (atan2(up, out), (hypot(out, up) - self.s).abs())
    }

    /// The closed form's points inside the windows, `skin` (in angle) off their ends: closer
    /// together towards the first window's start, where the shortest branches are.
    fn truth(&self, from: [f64; 2], skin: f64) -> Vec<Point3> {
        let (h, m, s) = (self.h, self.m, self.s);
        let mut out = Vec::new();
        for i in 0..=300 {
            let part = f64::from(i) / 300.0;
            let a = from[0] + (0.25 * TAU - from[0]) * (part * part * part);
            let (r, z) = (m + s * cos(a), h + s * sin(a));
            let k = h * h + m * m - s * s;
            let sphere = h * (r * r + z * z + k) / (h * h + m * m) - z;
            for y in [z, sphere] {
                if y.abs() >= r {
                    continue;
                }
                let x = ((r - y) * (r + y)).sqrt();
                for q in [p(x, y, z), p(-x, y, z)] {
                    let (b, off) = self.read(q, true);
                    assert!(off < 1e-12, "the closed form is off by {off}");
                    if a > from[0] + skin && b > from[1] + skin && b < 0.25 * TAU - skin {
                        out.push(q);
                    }
                }
            }
        }
        assert!(out.len() > 100);
        out
    }
}

fn trace(name: &str, sides: &[Side; 2], proofs: Proofs) -> (Traced, Option<Owed>) {
    asked(sides, proofs).unwrap_or_else(|e| panic!("{name}: {e:?}"))
}

fn asked([a, b]: &[Side; 2], proofs: Proofs) -> Result<(Traced, Option<Owed>), SsiError> {
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    general::intersect_crossing_under(
        &a.surface,
        &a.extent,
        &b.surface,
        &b.extent,
        [Accuracy::ZERO; 2],
        [Length::ZERO; 2],
        &[],
        res,
        res.approx(),
        proofs != Proofs::Prove,
        proofs,
        general::SideReach::Half,
        &mut Budget::new(20_000_000),
        &Stop::new(),
    )
    .map_err(|r| r.error)
    .map(|t| t.settle_with(|_| ()))
}

/// The curve's samples, at equal steps of its parameter.
fn samples(c: &NurbsCurve<3>) -> Vec<(f64, Point3)> {
    let d = c.domain();
    (0..=2000)
        .map(|i| {
            let t = (d.min() + (d.max() - d.min()) * f64::from(i) / 2000.0).min(d.max());
            (t, at(c, t))
        })
        .collect()
}

fn at(c: &NurbsCurve<3>, t: f64) -> Point3 {
    let q = c.point(t, Approach::Above).unwrap();
    p(q[0], q[1], q[2])
}

/// The distance from `q` to the curve: from its nearest sample's two spans, thirds dropped.
fn dist(c: &NurbsCurve<3>, pts: &[(f64, Point3)], q: Point3) -> f64 {
    let off = |t| (at(c, t) - q).length();
    let (k, _) = pts
        .iter()
        .enumerate()
        .map(|(k, (_, x))| (k, (*x - q).length()))
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap();
    let (mut a, mut b) = (
        pts[k.saturating_sub(1)].0,
        pts[(k + 1).min(pts.len() - 1)].0,
    );
    for _ in 0..60 {
        let (x, y) = (a + (b - a) / 3.0, b - (b - a) / 3.0);
        if off(x) < off(y) {
            b = y;
        } else {
            a = x;
        }
    }
    off(0.5 * (a + b))
}

/// Every point of every branch lies on both tori within the branch's claim, and every point
/// of the closed form inside the windows lies on a branch within the resolution, or within the
/// claims where a sampled start beside a node, the tori near tangent there, states more: at
/// most four resolutions, the side of the pin's box about a crossing.
fn check(name: &str, pair: &Pair, from: [f64; 2], t: &Traced) {
    check_to(name, pair, from, t, 4.0 * TOL);
}

/// As [`check`], the branches' claims at most `most`. Whatever they claim, no point of the
/// closed form is farther from every branch than four resolutions.
fn check_to(name: &str, pair: &Pair, from: [f64; 2], t: &Traced, most: f64) {
    let mut curves = Vec::new();
    let mut within = TOL;
    for br in &t.branches {
        let claim = br.certificate.curve.to_surfaces().mm();
        assert!(claim <= most, "{name}: claim {claim}");
        within = within.max(claim.min(4.0 * TOL));
        let pts = samples(&br.curve);
        for (_, q) in &pts {
            for about_y in [false, true] {
                let (_, off) = pair.read(*q, about_y);
                assert!(
                    off <= claim + 1e-12,
                    "{name}: {q:?} is off by {off}, claimed {claim}"
                );
            }
        }
        curves.push((&br.curve, pts));
    }
    for q in pair.truth(from, TOL / pair.s) {
        let near = curves
            .iter()
            .map(|(c, pts)| dist(c, pts, q))
            .fold(f64::INFINITY, f64::min);
        assert!(near <= within, "{name}: {q:?} is {near} from every branch");
    }
}

/// The rounds whose curves the sampled search answered with nothing at all.
const SMALL: [f64; 2] = [0.05, 0.1];

/// Both windows start at the nodes, to under the resolution: the certified trace refuses, no
/// middle of a pair of pieces solves onto a curve, and the curves are found from the windows'
/// own sides, whichever torus comes first: two, as the pin finds.
#[test]
fn short_curves_between_the_windows_sides_are_found() {
    for s in SMALL {
        let pair = Pair::new(14.2, s);
        for gap in [-3.1e-6, 0.0, 3.1e-6] {
            let from = [pair.node_angle() + gap / s; 2];
            for (order, swap) in [("a b", false), ("b a", true)] {
                let mut sides = pair.sides(from);
                if swap {
                    sides.reverse();
                }
                let name = format!("s {s} gap {gap} {order}");
                let (t, _) = trace(&name, &sides, Proofs::Sample);
                assert_eq!(t.branches.len(), 2, "{name}");
                check(&name, &pair, from, &t);
            }
        }
    }
}

/// The windows start `8.7e-5` past the nodes: two short curves, proved or sampled.
#[test]
fn short_curves_past_the_nodes_are_two() {
    for s in SMALL {
        let pair = Pair::new(14.2, s);
        let from = [pair.node_angle() + 8.7e-5 / s; 2];
        for (order, swap) in [("a b", false), ("b a", true)] {
            let mut sides = pair.sides(from);
            if swap {
                sides.reverse();
            }
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let name = format!("s {s} {order} {proofs:?}");
                let (t, _) = trace(&name, &sides, proofs);
                check(&name, &pair, from, &t);
                assert_eq!((t.branches.len(), t.nodes.len()), (2, 0), "{name}");
            }
        }
    }
}

/// In the ball of radius 14 the centre circles do not reach each other (their radius 9.778 is
/// under the height 9.95), so rounds of 0.05 clear each other by `sqrt 2 * 0.172 - 0.1`: no
/// curve, and nothing owed for saying so.
#[test]
fn rounds_that_do_not_meet_answer_nothing_and_owe_nothing() {
    let pair = Pair::new(14.0, 0.05);
    assert!(f64::sqrt(2.0) * (pair.h - pair.m) > 2.0 * pair.s);
    for (order, swap) in [("a b", false), ("b a", true)] {
        let mut sides = pair.sides([pair.node_angle(); 2]);
        if swap {
            sides.reverse();
        }
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let name = format!("{order} {proofs:?}");
            let (t, owed) = trace(&name, &sides, proofs);
            assert_eq!(
                (t.branches.len(), t.nodes.len(), t.touches.len()),
                (0, 0, 0),
                "{name}"
            );
            assert_eq!((owed, t.owed), (None, None), "{name}");
        }
    }
}

/// The balls and sizes of the ring cuts of `scx-blend`'s `ring_regions`.
const SIZES: [(f64, f64); 9] = [
    (14.2, 0.05),
    (14.2, 0.2),
    (14.2, 0.3),
    (14.2, 0.5),
    (14.2, 0.75),
    (14.2, 1.5),
    (14.0, 0.35),
    (14.0, 0.6),
    (14.0, 1.0),
];

/// The second window starts `gap` past the nodes: at each node two branches reach its rim side by
/// side. No node, and an open branch each side of the nodes: two in the middle at 0.05, where the
/// two tubes clear each other between the nodes. Under Prove the pair is this or refused.
#[test]
fn a_window_that_ends_just_past_the_nodes_keeps_its_branches_apart() {
    for (r, s) in SIZES {
        let pair = Pair::new(r, s);
        for gap in [1e-3, 2e-4, 8.7e-5, 4e-5] {
            let node = pair.node_angle();
            let from = [node - 0.1, node + gap / s];
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let name = format!("R {r} s {s} gap {gap} {proofs:?}");
                let t = match asked(&pair.sides(from), proofs) {
                    Ok((t, _)) => t,
                    Err(SsiError::Unresolved { .. }) if proofs == Proofs::Prove => continue,
                    Err(e) => panic!("{name}: {e:?}"),
                };
                check(&name, &pair, from, &t);
                let want = if s < 0.1 { 4 } else { 3 };
                assert_eq!((t.branches.len(), t.nodes.len()), (want, 0), "{name}");
                assert!(t.touches.is_empty(), "{name}");
            }
        }
    }
}

/// Both nodes well inside both windows: at each, at the truth, four branch ends meet, and the
/// branches hold every point of the closed form.
#[test]
fn both_nodes_inside_the_windows_are_crossings() {
    for (r, s) in SIZES {
        let pair = Pair::new(r, s);
        let from = [pair.node_angle() - 0.1; 2];
        let name = format!("R {r} s {s} inside");
        let (t, owed) = trace(&name, &pair.sides(from), Proofs::Sample);
        assert_eq!(owed, None, "{name}");
        check(&name, &pair, from, &t);
        assert_eq!(t.nodes.len(), 2, "{name}: {:?}", t.nodes);
        for (k, n) in t.nodes.iter().enumerate() {
            assert_eq!(n.kind, NodeKind::Crossing, "{name}");
            let near = pair.nodes().iter().any(|q| (n.point - *q).length() <= TOL);
            assert!(near, "{name}: {n:?}");
            let ends = t
                .branches
                .iter()
                .flat_map(|b| match b.ends {
                    Ends::Open { start, end } => vec![start, end],
                    Ends::Closed => vec![],
                })
                .filter(|e| *e == End::Node(k))
                .count();
            assert_eq!(ends, 4, "{name}: node {k}");
        }
    }
}

/// One window starts at the nodes and the other before them (row PF7767): at each node one branch
/// runs up from it and one along the first window's start, down to the other's. An answer without
/// the second one was certified, owing nothing. The shortest here is 0.005 mm long, all of it in the
/// ball the survey leaves to the node.
#[test]
fn a_window_that_starts_at_the_nodes_keeps_both_branches_of_each() {
    for (r, s) in [(14.2, 0.5), (14.2, 1.5), (14.2, 6.0), (14.0, 1.0)] {
        let pair = Pair::new(r, s);
        let node = pair.node_angle();
        for before in [0.01, 0.04, 0.1] {
            for from in [[node - before, node], [node, node - before]] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let name = format!("R {r} s {s} from {from:?} {proofs:?}");
                    let (t, owed) = trace(&name, &pair.sides(from), proofs);
                    // Under Prove a span at a node claims no more than the node's reach, the square
                    // root of the resolution times the size, for a curve on the truth (PF8099).
                    let size = pair.nodes()[0].max_dimension();
                    check_to(&name, &pair, from, &t, (TOL * size).sqrt());
                    assert_eq!((t.branches.len(), t.nodes.len()), (3, 2), "{name}");
                    assert_eq!(owed, None, "{name}");
                    if proofs == Proofs::Prove {
                        assert_eq!(t.debts().count(), 0, "{name}");
                    }
                }
            }
        }
    }
}

/// Both windows start at the nodes, 3.1e-6 inside them, on them or past them: the branches run
/// from there, and no point of them is lost.
#[test]
fn windows_that_end_at_the_nodes_are_traced() {
    for (r, s) in SIZES {
        let pair = Pair::new(r, s);
        for gap in [-3.1e-6, 0.0, 3.1e-6] {
            // Still refused.
            if s == 1.5 && gap > 0.0 {
                continue;
            }
            let from = [pair.node_angle() + gap / s; 2];
            let name = format!("R {r} s {s} rail {gap}");
            let (t, _) = trace(&name, &pair.sides(from), Proofs::Sample);
            let want = if s < 0.1 { 2 } else { 1 };
            assert!(t.branches.len() >= want, "{name}");
            check(&name, &pair, from, &t);
        }
    }
}
