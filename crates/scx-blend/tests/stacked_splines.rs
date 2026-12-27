// Written for solidcorex. Apache-2.0.
//! PF9615: the rounds between spline shelves and the spline column they stand out of, one level
//! or two. The shelves are 10 apart, so rounds of 5 on both sides of a gap touch.
//!
//! What one round adds is the integral over the shelf outside the column of `r - sqrt(2 r d - d^2)`,
//! `d` the distance to the column's wall, worked out apart from the kernel (in `s` along the wall and
//! `d` out of it, `(1 + k d) ds dd`, clipped by the shelf's outline).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` with a context of its own under `proofs`.
fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

type Cubic = [Point2; 4];

/// The column's outline and the shelf's, each a closed cubic spline through its points.
const COLUMN: [[f64; 2]; 4] = [[0.0, 21.0], [-14.0, 9.0], [-5.0, -16.0], [19.0, -4.0]];
const SHELF: [[f64; 2]; 5] = [
    [11.0, 18.0],
    [1.0, 15.0],
    [8.0, -2.0],
    [9.0, -8.0],
    [33.0, 3.0],
];

fn outline(points: &[[f64; 2]]) -> Vec<Cubic> {
    let mut p: Vec<Point2> = points.iter().map(|q| Point2::new(q[0], q[1])).collect();
    p.push(p[0]);
    fit_beziers(&p, Closure::Closed).unwrap()
}

fn lerp(a: Point2, b: Point2, t: f64) -> Point2 {
    a + (b - a) * t
}

/// `c` cut at `t`, and the point there with the curve's derivative.
fn cut(c: &Cubic, t: f64) -> [Cubic; 2] {
    let [a, b, d, e] = *c;
    let (ab, bd, de) = (lerp(a, b, t), lerp(b, d, t), lerp(d, e, t));
    let (abd, bde) = (lerp(ab, bd, t), lerp(bd, de, t));
    let m = lerp(abd, bde, t);
    [[a, ab, abd, m], [m, bde, de, e]]
}

fn at(c: &Cubic, t: f64) -> (Point2, scx_num::vector2d::Vec2) {
    let [l, r] = cut(c, t);
    (l[3], (r[1] - l[2]) * 3.0)
}

/// Where `a` and `b` cross, as (span, parameter) on each.
fn crossings(a: &[Cubic], b: &[Cubic]) -> Vec<[(usize, f64); 2]> {
    let mut out: Vec<[(usize, f64); 2]> = Vec::new();
    for (i, ca) in a.iter().enumerate() {
        for (j, cb) in b.iter().enumerate() {
            for k in 0..64 {
                let (mut s, mut t) = (f64::from(k % 8) / 7.0, f64::from(k / 8) / 7.0);
                for _ in 0..40 {
                    let ((p, dp), (q, dq)) = (at(ca, s), at(cb, t));
                    let (r, det) = (q - p, dp.x * dq.y - dp.y * dq.x);
                    if det == 0.0 {
                        break;
                    }
                    s += (r.x * dq.y - r.y * dq.x) / det;
                    t += (r.x * dp.y - r.y * dp.x) / det;
                    if !(-0.5..=1.5).contains(&s) || !(-0.5..=1.5).contains(&t) {
                        break;
                    }
                }
                let inside = (0.0..1.0).contains(&s) && (0.0..1.0).contains(&t);
                if inside
                    && (at(ca, s).0 - at(cb, t).0).length() < 1e-12
                    && out
                        .iter()
                        .all(|o| o[0].0 != i || o[1].0 != j || (o[0].1 - s).abs() > 1e-6)
                {
                    out.push([(i, s), (j, t)]);
                }
            }
        }
    }
    out
}

/// The outline `c` from `from` round to `to`, both (span, parameter).
fn run(c: &[Cubic], from: (usize, f64), to: (usize, f64)) -> Vec<Cubic> {
    if from.0 == to.0 && from.1 < to.1 {
        let head = cut(&c[from.0], to.1)[0];
        return vec![cut(&head, from.1 / to.1)[1]];
    }
    let mut out = vec![cut(&c[from.0], from.1)[1]];
    let mut i = (from.0 + 1) % c.len();
    while i != to.0 {
        out.push(c[i]);
        i = (i + 1) % c.len();
    }
    out.push(cut(&c[to.0], to.1)[0]);
    out
}

fn back(c: &[Cubic]) -> Vec<Cubic> {
    c.iter().rev().map(|&[a, b, d, e]| [e, d, b, a]).collect()
}

/// The prism of the loop of `runs`, each run's pieces one wall, between two heights over `foot`.
fn prism(runs: &[Vec<Cubic>], foot: f64, z: [f64; 2]) -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, foot),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let whole = runs.len() == 1;
    let segs = runs
        .iter()
        .flatten()
        .map(|&[a, b, c, d]| Segment::cubic(a, b, c, d))
        .collect();
    let joins = runs
        .iter()
        .flat_map(|r| (0..r.len()).map(move |i| whole || i > 0))
        .collect();
    with_cx(Proofs::Prove, |cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        scx_make::extrude_arcs_joined(&region, &[joins], &frame, Span::new(mm(z[0]), mm(z[1])), cx)
            .unwrap()
            .body
    })
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(Proofs::Sample, |cx| {
        boolean(a, b, BooleanOp::Union, cx).unwrap().body
    })
}

/// How a level's prisms are drawn: each outline whole, or the parts the crossing outlines cut.
#[derive(Clone, Copy, PartialEq)]
enum Drawn {
    Whole,
    /// The column's wall whole, the shelf the part of its outline outside the column.
    Parts,
}

fn level(drawn: Drawn, z: f64) -> Brep {
    let (a, b) = (outline(&COLUMN), outline(&SHELF));
    let area = |c: &[Cubic]| {
        c.iter()
            .map(|c| (c[0].x * c[3].y - c[0].y * c[3].x) / 2.0)
            .sum::<f64>()
    };
    let a = if area(&a) < 0.0 { back(&a) } else { a };
    let b = if area(&b) < 0.0 { back(&b) } else { b };
    let (tall, low) = ([0.0, 20.0], [5.0, 15.0]);
    if drawn == Drawn::Whole {
        return union(&prism(&[a], z, tall), &prism(&[b], z, low));
    }
    let x = crossings(&a, &b);
    assert_eq!(x.len(), 2, "{x:?}");
    // the shelf enters the column where its outline turns to the inside of the column's
    let [p, q] = [x[0], x[1]];
    let turn = |[s, t]: [(usize, f64); 2]| {
        let (da, db) = (at(&a[s.0], s.1).1, at(&b[t.0], t.1).1);
        da.x * db.y - da.y * db.x
    };
    let (enter, leave) = if turn(p) > 0.0 { (p, q) } else { (q, p) };
    // the column's outline inside the shelf's runs from where the shelf leaves it to
    // where it enters
    let b_out = run(&b, leave[1], enter[1]);
    let a_in = run(&a, leave[0], enter[0]);
    let a_out = run(&a, enter[0], leave[0]);
    let mut whole = [a_out, a_in.clone()].concat();
    // the wall's seam at the outline's first point, not at a crossing
    let first = whole.iter().position(|c| c[0] == a[0][0]).unwrap();
    whole.rotate_left(first);
    let column = prism(&[whole], z, tall);
    union(&column, &prism(&[b_out, back(&a_in)], z, low))
}

fn stacked(drawn: Drawn, levels: usize) -> Brep {
    let mut out = level(drawn, 0.0);
    for i in 1..levels {
        out = union(&out, &level(drawn, 20.0 * i as f64));
    }
    out
}

/// The edge between a shelf's flat at height `z` and the column's wall.
fn inner_edge(b: &Brep, z: f64) -> EdgeId {
    let p = Point3::new(18.655405, 4.620141, z);
    b.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => (0..=400)
                    .map(|i| {
                        let t = interval.min() + f64::from(i) / 400.0 * interval.length();
                        (curve.point(t) - p).length()
                    })
                    .fold(f64::INFINITY, f64::min),
                EdgeShape::Collapsed => f64::INFINITY,
            };
            (d, e.id())
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

fn rounded(b: &Brep, at: &[f64], r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: at.iter().map(|&z| inner_edge(b, z)).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(proofs, |cx| {
        blend_with(b, &[ask], &BlendOptions::default(), cx).map(|m| m.done.body)
    })
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What a round of 4 and of 5 along one edge adds, integrated apart from the kernel (file docs).
const ONE_OF_4: f64 = 107.445_982;
const ONE_OF_5: f64 = 166.485_677;

/// The faces of `b` rounded `r` at `at`, its volume held to `more` past `b`'s, and the body clean.
/// The tolerance: every round's face within the zone (5e-6) of the ball's over at most 32 x 8, and
/// the integral's own 1e-6.
fn builds(b: &Brep, at: &[f64], r: f64, more: f64, proofs: Proofs) -> usize {
    let out = rounded(b, at, r, proofs).unwrap();
    let (got, tol) = (
        vol(&out) - vol(b),
        at.len() as f64 * (5e-6 * 32.0 * 8.0 + 1e-6),
    );
    assert!((got - more).abs() < tol, "{proofs:?}: {got} for {more}");
    let found = with_cx(proofs, |cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
    assert!(found.is_clean(), "{proofs:?}: {found:?}");
    out.faces().count()
}

/// The column's wall is carried on far past the shelf; the bound stated for that is of the part the
/// round uses, not of the whole net (it was past the kernel's accuracy: `blend_unbounded`).
#[test]
fn a_shelfs_edge_on_a_spline_column_is_rounded() {
    let b = stacked(Drawn::Parts, 1);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        // the column's wall and two ends, the shelf's wall and two flats, the round
        assert_eq!(builds(&b, &[5.0], 4.0, ONE_OF_4, proofs), 7, "{proofs:?}");
    }
}

/// The two rounds of a shelf reach the column's two rims: the rail and the rim are in two loops of
/// the wall, which become one (`blend_strip` before).
#[test]
fn rounds_that_reach_the_columns_rims_part_its_wall() {
    let b = stacked(Drawn::Whole, 1);
    builds(&b, &[5.0, 15.0], 5.0, 2.0 * ONE_OF_5, Proofs::Sample);
}

/// The rounds of 5 above and below the gap between two shelves touch along the smooth line between
/// the two levels, where the rail runs onto the closed wall's end (`trace_undecided` before).
fn rounds_that_touch(proofs: Proofs) {
    let b = stacked(Drawn::Parts, 2);
    builds(&b, &[15.0, 25.0], 5.0, 2.0 * ONE_OF_5, proofs);
}

#[test]
fn rounds_of_stacked_shelves_touch_between_the_levels() {
    rounds_that_touch(Proofs::Sample);
}

#[test]
fn rounds_of_stacked_shelves_touch_between_the_levels_in_prove() {
    rounds_that_touch(Proofs::Prove);
}
