// Written for solidcorex. Apache-2.0.
//! Row `PF10239`: a body whose side touches a rod along a line that parts into two crossings 1 in 200
//! apart, cut by the rod. The surfaces stay within the resolution of each other well past the point
//! they part at, so a curve begun where they first leave it is not near either crossing.
//!
//! **Truth.** The side is `x = 10 - 0.03 y^2 - 1e-4 y w` with `w = z + 10`, `y` from -1 to 3 and `w` from 0 to
//! 20; the body behind it
//! up to `x = 14` holds 325.68. The rod of radius 10 stands past it by
//! `1e-4 y w + 0.03 y^2 - y^2 / (10 + sqrt(100 - y^2))`, from `y = 0` to the second crossing. To second order
//! in `y` that is `1e-4 y w - 0.02 y^2` up to `y = w / 200`, `w^3 / 2.4e9` for each `w`, `1 / 60000` in all.
//! That is the value used here. The exact crossing at `w = 20` is at `y = 0.0999937508592`, and the
//! exact part (integrated over `w` first, then numerically over `y`) is 0.00001666583340866, less than
//! 8.4e-10 from it: the test allows 2e-6.

#![allow(missing_docs, clippy::unwrap_used)]

use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` under Sample, at the resolution 1e-5.
fn within<T>(f: impl FnOnce(&mut Cx<'_>, &Document) -> T) -> T {
    let doc = Document::with_resolution(Resolution::new(mm(1e-5)).unwrap());
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
        &doc,
    )
}

/// The plane `z` across the rod, in a frame turned about two axes.
fn across(z: f64) -> Frame {
    let turned = |[x, y, z]: [f64; 3]| {
        let (s, c) = fmath::sin_cos(0.7);
        let [x, y] = [c * x - s * y, s * x + c * y];
        let (s, c) = fmath::sin_cos(1.1);
        Vec3::new(x, c * y - s * z, s * y + c * z)
    };
    let o = turned([0.0, 0.0, z]);
    let at = Point3::new(o.x, o.y, o.z);
    Frame::new(at, turned([0.0, 0.0, 1.0]), turned([1.0, 0.0, 0.0])).unwrap()
}

/// The body behind the side.
fn sheet() -> Brep {
    let at = |z: f64| {
        // `yy` the blossom of `y^2` at the cubic's control point
        let p = |y: f64, yy: f64| Point2::new(10.0 - 0.03 * yy - 1e-4 * y * (z + 10.0), y);
        let side = [
            p(-1.0, 1.0),
            p(1.0 / 3.0, -5.0 / 3.0),
            p(5.0 / 3.0, 1.0),
            p(3.0, 9.0),
        ];
        let [a, b, c, d] = side;
        let (e, f) = (Point2::new(14.0, -1.0), Point2::new(14.0, 3.0));
        let round = vec![
            Segment::cubic(d, c, b, a),
            Segment::line(a, e),
            Segment::line(e, f),
            Segment::line(f, d),
        ];
        Section::new(across(z), round)
    };
    within(|cx, _| {
        loft(
            &[at(-10.0), at(10.0)],
            &Loft::new(LoftRules::as_saved()),
            cx,
        )
    })
    .unwrap()
    .body
}

/// The part of the rod beside it, its faces nets.
fn rod() -> Brep {
    let at = |a: f64| Point2::new(10.0 * fmath::cos(a), 10.0 * fmath::sin(a));
    let (a, b) = (at(-0.64), at(0.66));
    let (c, d) = (Point2::new(4.0, b.y), Point2::new(4.0, a.y));
    let round = vec![
        Segment::arc(Point2::new(0.0, 0.0), a, b, Sense::Forward),
        Segment::line(b, c),
        Segment::line(c, d),
        Segment::line(d, a),
    ];
    let body = within(|cx, doc| {
        let region = Region::new(round, vec![], doc.resolution()).unwrap();
        extrude(&region, &across(0.0), Span::new(mm(-12.0), mm(12.0)), cx)
    })
    .unwrap()
    .body;
    nurbs_twin(&body, &[]).unwrap().body
}

#[test]
fn a_side_whose_touch_line_parts_into_two_crossings_is_cut_by_the_rod() {
    let cut = within(|cx, _| boolean(&sheet(), &rod(), BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let found = within(|cx, _| scx_check::check(&cut, cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
    let left = volume(
        &cut,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = 325.68 - 1.0 / 60_000.0;
    assert!((left - want).abs() < 2e-6, "{left} for {want}");
}
