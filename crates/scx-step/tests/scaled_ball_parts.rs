// Written for solidcorex. Apache-2.0.
//! A part that holds a piece of a ball, scaled by a factor of its own for each axis: its volume is
//! the part's times the three factors, and it keeps that volume through a STEP file. The scale
//! makes the ball's face a net whose chart goes the whole turn round, so the face's own width has
//! to come from its edges: read off the chart, a narrow slice is taken for the ball or for what
//! was left out of it.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, block, prism, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_planar::{Region, Segment};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn at(p: [f64; 3]) -> Frame {
    Frame::new(Point3::from_array(p), Vec3::Z, Vec3::X).unwrap()
}

fn ball(centre: [f64; 3], r: f64) -> Brep {
    run(|cx| sphere(&at(centre), Length::from_mm(r), cx))
        .unwrap()
        .body
}

fn scaled(b: &Brep, by: [f64; 3]) -> Brep {
    let doc = Document::default();
    let map = Affine::from_axes(
        Vec3::new(by[0], 0.0, 0.0),
        Vec3::new(0.0, by[1], 0.0),
        Vec3::new(0.0, 0.0, by[2]),
        Point3::ORIGIN,
    );
    let mut draft = b.edit();
    draft.transform(&map, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// `b` written to STEP and read back.
fn reread(b: &Brep) -> Brep {
    let options = WriteOptions::default();
    let text = run(|cx| write_bodies("part", &[Body::new("part", b)], &options, cx))
        .unwrap()
        .into_parts()
        .0
        .text;
    let ex = parse(&text)
        .unwrap_or_else(|e| panic!("{}", e.one_line()))
        .exchange;
    let read = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert!(read.unbuilt.is_empty(), "{:?}", read.unbuilt);
    assert_eq!(read.built.len(), 1);
    read.built[0].body.clone()
}

/// `part` scaled by `by`, and the same read back from its file: a clean solid of volume `want`
/// times the factors.
fn holds(part: &Brep, want: f64, by: [f64; 3], what: &str) {
    let want = want * by[0] * by[1] * by[2];
    let made = scaled(part, by);
    for (b, way) in [(&made, "scaled"), (&reread(&made), "read back")] {
        let full = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
        assert!(full.is_clean(), "{what} {way}: {full:?}");
        assert_eq!(full.class, Class::Solid, "{what} {way}");
        let accuracy = RelAccuracy::new(1e-9).unwrap();
        let got = volume(
            b,
            accuracy,
            &mut Scratch::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (got - want).abs() <= 1e-6 * want,
            "{what} {way}: {got} for {want}"
        );
    }
}

/// A slice of `degrees` cut from a ball by two half planes through its axis: `degrees / 360` of it.
#[test]
fn a_slice_of_a_ball_keeps_its_volume_scaled_unevenly_and_read_back() {
    let whole = ball([0.0; 3], 25.0);
    let doc = Document::default();
    for degrees in [20.0_f64, 200.0, 340.0] {
        // the smaller of the slice and what is left of the ball, as a sector drawn past the ball
        let small = degrees.min(360.0 - degrees).to_radians();
        let mut corners = vec![Point2::new(0.0, 0.0)];
        for k in 0..=3 {
            let (s, c) = fmath::sin_cos(small * f64::from(k) / 3.0);
            corners.push(Point2::new(60.0 * c, 60.0 * s));
        }
        let n = corners.len();
        let sides = (0..n)
            .map(|i| Segment::line(corners[i], corners[(i + 1) % n]))
            .collect();
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        let span = Span {
            start: Length::from_mm(-40.0),
            end: Length::from_mm(40.0),
        };
        let sector = run(|cx| prism(&[region], &at([0.0; 3]), span, cx))
            .unwrap()
            .body;
        let op = if degrees < 180.0 {
            BooleanOp::Intersect
        } else {
            BooleanOp::Subtract
        };
        let slice = run(|cx| boolean(&whole, &sector, op, cx)).unwrap().body;
        let want = degrees / 360.0 * 4.0 / 3.0 * PI * 15_625.0;
        for by in [[1.0, 1.0, 3.0], [2.0, 2.0, 0.5]] {
            holds(&slice, want, by, &format!("{degrees} degrees by {by:?}"));
        }
    }
}

/// Half a ball joined to a block's side or cut out of it, where the ball's own seam lies.
#[test]
fn a_block_with_half_a_ball_keeps_its_volume_scaled_unevenly_and_read_back() {
    let plain = run(|cx| block(&at([0.0; 3]), [90.0, 60.0, 36.0].map(Length::from_mm), cx))
        .unwrap()
        .body;
    let half = 2.0 / 3.0 * PI * 1_728.0;
    for centre in [[90.0, 30.0, 18.0], [0.0, 30.0, 18.0]] {
        for (op, sign) in [(BooleanOp::Union, 1.0), (BooleanOp::Subtract, -1.0)] {
            let part = run(|cx| boolean(&plain, &ball(centre, 12.0), op, cx))
                .unwrap()
                .body;
            let want = 90.0 * 60.0 * 36.0 + sign * half;
            for by in [[1.0, 1.0, 3.0], [1.0, 1.0, 1.001]] {
                holds(&part, want, by, &format!("{op:?} at {centre:?} by {by:?}"));
            }
        }
    }
}
