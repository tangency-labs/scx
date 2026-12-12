// Written for solidcorex. Apache-2.0.
//! SolidCraft tests of PF3018 batch B30 restated over scx's planar splines, the extrusion and
//! the section blend's frames, with no app session:
//!
//! - `closed_control_point_spline_draws_and_extrudes_to_one_profile`
//!   (`crates/engine/src/cmd/sketch_modify_tests.rs`), held to the closed form of the closed
//!   cubic B-spline's area and the full check;
//! - `the_adapters_sections_carry_solidcores_words`
//!   (`crates/kernel-solidcore/src/backend/sections.rs`): SolidCraft checks that its adapter
//!   gives what solidcore's `point_frames` and `open_section_turns` give; here those two are
//!   held to the stations' closed forms and their refusals named by cause.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{
    SheetBlendError, SheetBlendRefusal, SheetBlendUnsupported, Span, extrude, open_section_turns,
    point_frames,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::spline::{Closure, control_beziers};
use scx_planar::{Segment, find_profiles};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

/// The area the closed uniform cubic B-spline over `cv` encloses, from its basis polynomials:
/// on each span `t` in 0..1 the point is `sum b_k(t) P_{i+k}` with `b` the uniform cubic
/// basis, and `(x y' - y x') / 2` is a polynomial of degree 5, integrated exactly by three
/// Gauss-Legendre points.
fn closed_cubic_area(cv: &[[f64; 2]]) -> f64 {
    let b = |t: f64| {
        let s = 1.0 - t;
        [
            s * s * s / 6.0,
            (3.0 * t * t * t - 6.0 * t * t + 4.0) / 6.0,
            (-3.0 * t * t * t + 3.0 * t * t + 3.0 * t + 1.0) / 6.0,
            t * t * t / 6.0,
        ]
    };
    let db = |t: f64| {
        let s = 1.0 - t;
        [
            -s * s / 2.0,
            (3.0 * t * t - 4.0 * t) / 2.0,
            (-3.0 * t * t + 2.0 * t + 1.0) / 2.0,
            t * t / 2.0,
        ]
    };
    let r = f64::sqrt(0.6);
    let gauss = [
        (0.5 - r / 2.0, 5.0 / 18.0),
        (0.5, 8.0 / 18.0),
        (0.5 + r / 2.0, 5.0 / 18.0),
    ];
    let n = cv.len();
    let mut twice = 0.0;
    for i in 0..n {
        for &(t, w) in &gauss {
            let (bt, dt) = (b(t), db(t));
            let (mut x, mut y, mut dx, mut dy) = (0.0, 0.0, 0.0, 0.0);
            for k in 0..4 {
                let p = cv[(i + k) % n];
                x += bt[k] * p[0];
                y += bt[k] * p[1];
                dx += dt[k] * p[0];
                dy += dt[k] * p[1];
            }
            twice += w * (x * dy - y * dx);
        }
    }
    (twice / 2.0).abs()
}

/// `closed_control_point_spline_draws_and_extrudes_to_one_profile` (#19337): a closed cubic
/// control-point spline over six points is one closed profile whose area is the closed cubic
/// B-spline's, and extruded 10 it is 10 times that (SolidCraft held 1e-4 of it); three points
/// cannot close a cubic spline.
#[test]
fn closed_control_point_spline_draws_and_extrudes_to_one_profile() {
    let cv = [
        [0.0, 0.0],
        [12.0, -2.0],
        [20.0, 8.0],
        [10.0, 16.0],
        [-3.0, 12.0],
        [-6.0, 3.0],
    ];
    let area = closed_cubic_area(&cv);
    let controls: Vec<Point2> = cv.iter().map(|p| Point2::new(p[0], p[1])).collect();
    let pieces: Vec<Segment> = control_beziers(&controls, 3, Closure::Closed)
        .unwrap()
        .iter()
        .map(|b| {
            let c = b.controls();
            Segment::cubic(c[0], c[1], c[2], c[3])
        })
        .collect();
    assert_eq!(pieces.len(), 6, "one piece per span");
    let found = find_profiles(
        &pieces,
        Document::default().resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .profiles;
    assert_eq!(found.len(), 1);
    near(found[0].region.area(), area, 1e-12, "profile");
    let xy = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = with_cx(|cx| {
        extrude(
            &found[0].region,
            &xy,
            Span::new(Length::ZERO, Length::from_mm(10.0)),
            cx,
        )
    })
    .unwrap()
    .body;
    let r = with_cx(|cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{r:?}");
    near(vol(&body), 10.0 * area, 1e-12, "extruded");
    let three: Vec<Point2> = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0]]
        .iter()
        .map(|p| Point2::new(p[0], p[1]))
        .collect();
    assert!(control_beziers(&three, 3, Closure::Closed).is_err());
}

/// `the_adapters_sections_carry_solidcores_words`, held to closed forms: the polyline (0, 0),
/// (5, 0), (10, 2) is `5 + sqrt 29` long, and its five frames are at even arc length, the ends
/// at its ends, each leaving along the `leave` given with no bend. Of two open sections the
/// second, running back, is turned; a section whose ends meet is closed; no stations and a
/// point that is no number are refused.
#[test]
fn section_frames_and_turns_hold_their_closed_forms() {
    let pts = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(5.0, 0.0, 0.0),
        Point3::new(10.0, 2.0, 0.0),
    ];
    let up = Vec3::new(0.0, 0.0, 1.0);
    let frames = point_frames(&pts, up, 5).unwrap();
    assert_eq!(frames.len(), 5);
    let root = f64::sqrt(29.0);
    let total = 5.0 + root;
    let along = |s: f64| {
        if s <= 5.0 {
            Point3::new(s, 0.0, 0.0)
        } else {
            let k = (s - 5.0) / root;
            Point3::new(5.0 + 5.0 * k, 2.0 * k, 0.0)
        }
    };
    for (i, f) in frames.iter().enumerate() {
        let want = along(total * i as f64 / 4.0);
        assert!(f.p.distance(want) < 1e-12, "{i}: {:?} {want:?}", f.p);
        assert_eq!(
            (f.leave, f.bend, f.bend_change),
            (up, Vec3::ZERO, Vec3::ZERO)
        );
    }
    let doc = Document::default();
    let p = |x: f64, z: f64| Point3::new(x, 0.0, z);
    let ends = [[p(0.0, 0.0), p(10.0, 0.0)], [p(10.0, 5.0), p(0.0, 5.0)]];
    assert_eq!(open_section_turns(&ends, &doc).unwrap(), vec![false, true]);
    let closed = [[p(0.0, 0.0), p(0.0, 0.0)], [p(0.0, 5.0), p(10.0, 5.0)]];
    assert_eq!(
        open_section_turns(&closed, &doc),
        Err(SheetBlendError::Unsupported(
            SheetBlendUnsupported::ClosedSection { section: 0 }
        ))
    );
    assert_eq!(
        point_frames(&pts, up, 0),
        Err(SheetBlendError::Refused(SheetBlendRefusal::Stations {
            count: 0
        }))
    );
    let lost = [pts[0], Point3::new(f64::NAN, 0.0, 0.0)];
    assert_eq!(
        point_frames(&lost, up, 5),
        Err(SheetBlendError::Refused(SheetBlendRefusal::NotFinite))
    );
}
