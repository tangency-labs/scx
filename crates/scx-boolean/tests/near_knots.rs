// Written for solidcorex. Apache-2.0.
//! A block whose spline wall runs on smoothly over two inner knots, each as often as the degree, that
//! lie 3e-6 mm apart on the wall and a different speed of the net between them (public issue 3204).
//!
//! A cut that ended between the two was refused ("the imprint's walk lost its way"): the short span
//! was read as a strip of the wall in the cutting plane, whose two ends gave a ruling each. And where
//! the crossing with a second such wall passed the knots, the edge's image on the net, which turns
//! a corner on each knot line, was one smooth span over both (the check's `TrimShape` `Sharp`).
//!
//! Volumes are integrals of the wall's own polynomial pieces, exact to rounding.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]
// The integrals the tests check against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;
use scx_testkit::bodies::spline_block;

/// The wall's height and the flat side behind it.
const HIGH: f64 = 9.0;
const BACK: f64 = 24.0;

/// A wall from `x = 0` to 38, two cubics and a straight stretch of `long` along x between them from
/// `x = 18` on, all of one slope where they meet: its knots, the inner ones at 0.5 and `apart` past
/// it, and its points.
struct Wall {
    knots: Vec<f64>,
    points: Vec<[f64; 2]>,
}

impl Wall {
    fn new(long: f64, apart: f64) -> Self {
        // the slope at the join is -0.1
        let (x, y) = (18.0, 3.0);
        let on = |s: f64| [x + s * long, y - 0.1 * s * long];
        let [end, _] = on(1.0);
        let past = |dx: f64, dy: f64| [end + dx, on(1.0)[1] + dy];
        let mut knots = vec![0.0; 4];
        knots.extend([0.5; 3]);
        knots.extend([0.5 + apart; 3]);
        knots.extend([1.0; 4]);
        let points = vec![
            [0.0, 2.0],
            [6.0, -4.0],
            [12.0, 3.6],
            [x, y],
            on(1.0 / 3.0),
            on(2.0 / 3.0),
            on(1.0),
            past(6.0, -0.6),
            past(13.0, 5.0),
            [38.0, 1.0],
        ];
        Self { knots, points }
    }

    fn block(&self) -> Brep {
        let doc = Document::default();
        let made = spline_block((3, &self.knots), &self.points, BACK, [0.0, HIGH], &doc).unwrap();
        made.draft.finish(&doc).unwrap().0
    }

    /// The integral over `x` in `[from, to]` of `f` of the wall's `x` and `y` there: Gauss's five
    /// points a piece, exact for a polynomial of the pieces' points up to degree 9 in the parameter.
    fn over(&self, [from, to]: [f64; 2], f: impl Fn(f64) -> f64) -> f64 {
        let nodes = [
            (0.0, 128.0 / 225.0),
            (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
            (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
            (0.906_179_845_938_664, 0.236_926_885_056_189_1),
            (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
        ];
        let mut sum = 0.0;
        for i in 0..3 {
            let p: Vec<[f64; 2]> = self.points[3 * i..=3 * i + 3].to_vec();
            let at = |t: f64| {
                let s = 1.0 - t;
                let b = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
                [0, 1].map(|k| (0..4).map(|j| b[j] * p[j][k]).sum::<f64>())
            };
            let slope = |t: f64| {
                let s = 1.0 - t;
                let b = [s * s, 2.0 * s * t, t * t];
                (0..3)
                    .map(|j| 3.0 * b[j] * (p[j + 1][0] - p[j][0]))
                    .sum::<f64>()
            };
            // where the piece is at `x`: it runs on along x
            let place = |x: f64| {
                let (mut a, mut b) = (0.0, 1.0);
                for _ in 0..80 {
                    let m = 0.5 * (a + b);
                    if at(m)[0] < x { a = m } else { b = m }
                }
                0.5 * (a + b)
            };
            let (a, b) = (from.max(p[0][0]), to.min(p[3][0]));
            if a >= b {
                continue;
            }
            let (a, b) = (place(a), place(b));
            for (z, w) in nodes {
                let t = 0.5 * (a + b) + 0.5 * (b - a) * z;
                sum += 0.5 * (b - a) * w * slope(t) * f(at(t)[1]);
            }
        }
        sum
    }
}

fn volume(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    scx_mass::volume(b, accuracy, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// `a op b` with a clean full check: how far its volume is from `want`, or what is wrong.
fn off(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs, want: f64) -> Result<f64, String> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx).map_err(|e| e.to_string())?.body;
    let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    if !found.is_clean() {
        return Err(format!("{:?} {:?}", found.list, found.undecided));
    }
    Ok(volume(&body) - want)
}

/// Every operation of `a` and `b` whose common part is `both`, in both orders and modes.
fn all(a: &Brep, b: &Brep, (both, most): (f64, f64), at: &str, wrong: &mut Vec<String>) {
    let [va, vb] = [a, b].map(volume);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (name, x, y, op, want) in [
            ("a + b", a, b, BooleanOp::Union, va + vb - both),
            ("a - b", a, b, BooleanOp::Subtract, va - both),
            ("b - a", b, a, BooleanOp::Subtract, vb - both),
            ("a * b", a, b, BooleanOp::Intersect, both),
            ("b * a", b, a, BooleanOp::Intersect, both),
        ] {
            match off(x, y, op, proofs, want) {
                Ok(d) if d.abs() <= most => {}
                Ok(d) => wrong.push(format!("{at}, {name}, {proofs:?}: off by {d:e}")),
                Err(e) => wrong.push(format!("{at}, {name}, {proofs:?}: {e:.300}")),
            }
        }
    }
}

/// How far apart the two knots are on the wall, in mm, and in the parameter.
const KNOTS: [[f64; 2]; 5] = [
    [3e-6, 8e-7],
    [3e-6, 1e-5],
    [9e-6, 2e-7],
    [2e-5, 8e-7],
    [8e-5, 6e-5],
];

#[test]
fn a_cut_that_ends_at_or_between_two_knots_a_hair_apart_is_the_plain_cut() {
    let doc = Document::default();
    let mut wrong = Vec::new();
    for [long, apart] in KNOTS {
        let wall = Wall::new(long, apart);
        let body = wall.block();
        for s in [-2.0, 0.0, 0.4, 1.0, 1.5] {
            let x = 18.0 + s * long;
            let frame = Frame::new(Point3::new(x, -20.0, -5.0), Vec3::Z, Vec3::X).unwrap();
            let size = [40.0, 60.0, 30.0].map(Length::from_mm);
            let tool = block(&frame, size, &doc).unwrap().body;
            let both = HIGH * wall.over([x, 38.0], |y| BACK - y);
            all(
                &body,
                &tool,
                (both, 1e-6),
                &format!("{long:e} {apart:e} at {s}"),
                &mut wrong,
            );
        }
    }
    assert!(wrong.is_empty(), "{}\n{}", wrong.len(), wrong.join("\n"));
}

/// The second wall is of the first kind, turned a quarter about x: over each `x` the two hold `y`
/// from the one wall to 8 and `z` from half a millimetre over the other to 9.
///
/// Moved by 5e-7 the knots of the two walls lie nearer each other than an edge may have a span between
/// them: they are met in one point.
#[test]
fn a_cut_by_a_second_such_wall_across_the_first_is_clean() {
    let doc = Document::default();
    let mut wrong = Vec::new();
    for ([long, apart], [other, there], by) in [
        ([3e-6, 8e-7], [8e-5, 6e-5], 1e-6),
        ([3e-6, 8e-7], [3e-6, 8e-7], 0.0),
        ([3e-6, 8e-7], [3e-6, 8e-7], 5e-7),
        ([3e-6, 8e-7], [8e-5, 6e-5], 0.3),
        ([2e-5, 6e-5], [9e-6, 1e-7], -1e-6),
        ([3e-6, 8e-7], [0.5, 0.01], 0.2),
        ([0.5, 0.01], [0.7, 0.05], 0.1),
        ([0.5, 0.01], [0.7, 0.05], 0.0),
    ] {
        let (first, second) = (Wall::new(long, apart), Wall::new(other, there));
        let mut turned = second.block().edit();
        // its y is up, its z runs down from y = 8
        let map = Affine::from_axes(
            Vec3::X,
            Vec3::Z,
            Vec3::new(0.0, -1.0, 0.0),
            Point3::new(by, 8.0, 0.5),
        );
        turned.transform(&map, &doc).unwrap();
        let turned = turned.finish(&doc).unwrap().0;
        let both = common(&first, &second, by);
        let at = format!("{long:e} {apart:e} and {other:e} {there:e} by {by}");
        all(&first.block(), &turned, (both, 3e-4), &at, &mut wrong);
    }
    assert!(wrong.is_empty(), "{}\n{}", wrong.len(), wrong.join("\n"));
}

/// The common part of the two, the second moved along x `by`.
fn common(first: &Wall, second: &Wall, by: f64) -> f64 {
    let height = |w: &Wall, x: f64| {
        let i = if x <= w.points[3][0] {
            0
        } else if x <= w.points[6][0] {
            3
        } else {
            6
        };
        let p = &w.points[i..i + 4];
        let at = |t: f64, k: usize| {
            let s = 1.0 - t;
            s * s * s * p[0][k]
                + 3.0 * s * s * t * p[1][k]
                + 3.0 * s * t * t * p[2][k]
                + t * t * t * p[3][k]
        };
        let (mut a, mut b) = (0.0, 1.0);
        for _ in 0..80 {
            let m = 0.5 * (a + b);
            if at(m, 0) < x { a = m } else { b = m }
        }
        at(0.5 * (a + b), 1)
    };
    // smooth but for the joins, which are cut at
    let mut cuts = vec![0.0_f64.max(by), 38.0_f64.min(38.0 + by)];
    for i in [3, 6] {
        cuts.extend([first.points[i][0], second.points[i][0] + by]);
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let n = 4000;
    cuts.windows(2)
        .map(|w| {
            let h = (w[1] - w[0]) / f64::from(2 * n);
            let f = |i: i32| {
                let x = w[0] + h * f64::from(i);
                (8.0 - height(first, x)) * (HIGH - 0.5 - height(second, x - by))
            };
            let inner: f64 = (1..2 * n).map(|i| f64::from(2 + 2 * (i % 2)) * f(i)).sum();
            h / 3.0 * (f(0) + inner + f(2 * n))
        })
        .sum()
}
