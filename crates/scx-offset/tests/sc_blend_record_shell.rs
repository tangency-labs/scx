// Written for solidcorex. Apache-2.0.
//! SolidCraft's `blend_definition_record.rs::a_body_rebuilt_from_its_record_takes_a_shell`
//! (`crates/kernel-solidcore/tests/blend_definition_record.rs`, row PF3018) as an scx library
//! test: a bored block whose bore's top rim is rounded R0.3, written to its record and read
//! back, takes a shell 1 thick open at the bottom. Its volume is held to the cavity's closed
//! form: the block shrunk by 1 (open at z = 0) less the bore grown to radius 6, its corner at
//! the rim sharp (the round is thinner than the wall).
//! (The round's record itself is `crates/scx-blend/tests/sc_kernel_blend_record.rs`.)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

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

fn z_frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// SolidCraft's `rounded_bore`: a 30 x 30 x 10 block bored through at (15, 15) by radius 5,
/// the bore's top rim rounded R0.3.
fn rounded_bore() -> Brep {
    let blk = with_cx(|cx| {
        scx_make::block(&z_frame([0.0; 3]), [mm(30.0), mm(30.0), mm(10.0)], cx)
            .unwrap()
            .body
    });
    let bore = with_cx(|cx| {
        scx_make::cylinder(&z_frame([15.0, 15.0, 0.0]), mm(5.0), mm(10.0), cx)
            .unwrap()
            .body
    });
    let drilled = with_cx(|cx| boolean(&blk, &bore, BooleanOp::Subtract, cx).unwrap().body);
    // the bore's top rim: the edge whose every point is at radius 5 from the axis, at z = 10
    let rim = drilled
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                (scx_num::fmath::hypot(p.x - 15.0, p.y - 15.0) - 5.0).abs() < 1e-9
                    && (p.z - 10.0).abs() < 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![rim],
        size: Size::Radius(mm(0.3)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&drilled, &[ask], cx).unwrap().done.body)
}

/// The cavity of the shell 1 thick open at the bottom: the points 1 or more inside the body,
/// the 28 x 28 square less the disc of radius 6, 9 high. The rim's round (radius 0.3, convex)
/// is thinner than the wall: every point 1 inside it is 1 from the top or the bore first, so
/// the cavity's corner there is sharp.
fn cavity() -> f64 {
    (28.0 * 28.0 - 36.0 * PI) * 9.0
}

#[test]
fn a_body_rebuilt_from_its_record_takes_a_shell() {
    let body = rounded_bore();
    let bytes = scx_record::encode(&body).unwrap();
    let reopened =
        scx_record::decode(&bytes, &Document::default(), scx_record::Limits::default()).unwrap();
    let bottom = reopened
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let o = Point2::new(0.0, 0.0);
                p.normal(o).z.abs() > 1.0 - 1e-12 && p.point(o).z.abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id();
    let shelled = with_cx(|cx| {
        shell(&reopened, &[bottom], mm(-1.0), Join::Extend, cx)
            .unwrap_or_else(|e| panic!("{e:?}"))
            .body
    });
    let report = with_cx(|cx| scx_check::check(&shelled, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{report:?}"
    );
    let want = vol(&reopened) - cavity();
    let got = vol(&shelled);
    assert!((got - want).abs() < 1e-6 * want, "{got} vs {want}");
}
