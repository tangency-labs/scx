// Written for solidcorex. Apache-2.0.
//! SolidCraft kernel boolean tests of batch B11 (row PF3018) as scx library tests, each judged
//! by closed forms and the Full check:
//!
//! - `kernel-solidcore/src/issue_788_tests.rs::equal_bores_crossing_at_right_angles`: a 45
//!   cube less two equal bores whose axes cross at right angles through its middle. Each bore
//!   takes `pi r^2 L` and the Steinmetz solid they share, `16 r^3 / 3`, is counted twice.
//! - `kernel-solidcore/src/issue_674_tests.rs::partial_circular_contact_preserves_material_and_history`:
//!   a short cylinder laid flat against a block's end, partly past its edge, joined either way
//!   round, placed square or turned. The material adds; the contact (the disc's part on the
//!   block's face) leaves the boundary twice. (The history half is the app's.)
//! - `kernel-solidcore/src/face_source_tests.rs::hollow_tool_booleans_keep_planar_support_certificates`:
//!   a bar cut by, and joined with, a spherical shell (r 18.5 to 40, a tool with a void)
//!   through both its spheres keeps its two ends where they were, exact planes. (The app's
//!   face-source certificates are its own; the kernel half is the planes.)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder, sphere};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The frame at `o` with normal `z`, its x axis square to it, moved by `place`.
fn frame(place: &Affine, o: Point3, z: Vec3) -> Frame {
    let x = if z.x.abs() > 0.5 {
        v(0.0, 1.0, 0.0)
    } else {
        v(1.0, 0.0, 0.0)
    };
    Frame::new(place.apply(o), place.apply_vec(z), place.apply_vec(x)).unwrap()
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| {
        boolean(a, b, how, cx)
            .unwrap_or_else(|e| panic!("{how:?}: {e:?}"))
            .body
    })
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

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Full clean and solid; the solid regions' shell counts.
fn sound(b: &Brep, what: &str) -> Vec<usize> {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
    b.regions()
        .filter(|r| r.is_solid())
        .map(|r| r.shells().count())
        .collect()
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} vs {want}"
    );
}

#[test]
fn equal_bores_crossing_at_right_angles() {
    const SIDE: f64 = 45.0;
    let id = Affine::IDENTITY;
    let h = SIDE / 2.0;
    let cube = with_cx(|cx| {
        block(
            &frame(&id, p(-h, -h, -h), v(0.0, 0.0, 1.0)),
            [mm(SIDE); 3],
            cx.doc,
        )
        .unwrap()
        .body
    });
    for r in [10.0, 17.5, 4.0] {
        let bore = |axis: Vec3| {
            with_cx(|cx| {
                cylinder(
                    &frame(&id, Point3::ORIGIN - axis * 30.0, axis),
                    mm(r),
                    mm(60.0),
                    cx.doc,
                )
                .unwrap()
                .body
            })
        };
        let one = op(&cube, &bore(v(0.0, 0.0, 1.0)), BooleanOp::Subtract);
        let two = op(&one, &bore(v(0.0, 1.0, 0.0)), BooleanOp::Subtract);
        assert_eq!(sound(&two, &format!("r {r}")), vec![1], "r {r}");
        let want = fmath::powi(SIDE, 3) - 2.0 * PI * r * r * SIDE + 16.0 * fmath::powi(r, 3) / 3.0;
        near(vol(&two), want, 1e-9, &format!("r {r}"));
    }
}

#[test]
fn partial_circular_contact_preserves_material_and_history() {
    let (a, b, c) = (25.0, 47.5, 37.5);
    for z in [-3.0_f64, 0.0, 3.0] {
        for angle in [0.0, 0.37] {
            let place = Affine::translation(v(4.0, -8.0, 2.0))
                * Affine::rotation(Point3::ORIGIN, v(1.0, 2.0, 3.0), angle).unwrap();
            let what = format!("z {z} angle {angle}");
            let (blk, disc) = with_cx(|cx| {
                (
                    block(
                        &frame(&place, p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0)),
                        [mm(a), mm(b), mm(c)],
                        cx.doc,
                    )
                    .unwrap()
                    .body,
                    cylinder(
                        &frame(&place, p(0.0, 7.5, z), v(-1.0, 0.0, 0.0)),
                        mm(5.0),
                        mm(2.5),
                        cx.doc,
                    )
                    .unwrap()
                    .body,
                )
            });
            let volume = a * b * c + PI * 25.0 * 2.5;
            let contact = 25.0 * fmath::acos(-z / 5.0) + z * (25.0 - z * z).sqrt();
            let surface =
                2.0 * (a * b + a * c + b * c) + 2.0 * PI * 5.0 * (5.0 + 2.5) - 2.0 * contact;
            for (x, y) in [(&blk, &disc), (&disc, &blk)] {
                let r = op(x, y, BooleanOp::Union);
                assert_eq!(sound(&r, &what), vec![1], "{what}");
                near(vol(&r), volume, 1e-9, &format!("{what}: volume"));
                near(area_of(&r), surface, 1e-9, &format!("{what}: area"));
            }
        }
    }
}

#[test]
fn hollow_tool_booleans_keep_planar_support_certificates() {
    let id = Affine::IDENTITY;
    let o = frame(&id, Point3::ORIGIN, v(0.0, 0.0, 1.0));
    let ball = |r: f64| with_cx(|cx| sphere(&o, mm(r), cx.doc).unwrap().body);
    let shell = op(&ball(40.0), &ball(18.5), BooleanOp::Subtract);
    assert_eq!(sound(&shell, "shell"), vec![2], "a solid with a void");
    let bar = with_cx(|cx| {
        block(
            &frame(&id, p(8.0, -4.0, -4.0), v(0.0, 0.0, 1.0)),
            [mm(42.0), mm(8.0), mm(8.0)],
            cx.doc,
        )
        .unwrap()
        .body
    });
    // the cut leaves the bar's piece in the void and its piece outside; the join keeps the void
    for (how, shells) in [
        (BooleanOp::Subtract, vec![1, 1]),
        (BooleanOp::Union, vec![2]),
    ] {
        let r = op(&bar, &shell, how);
        let mut got = sound(&r, &format!("{how:?}"));
        got.sort_unstable();
        assert_eq!(got, shells, "{how:?}");
        let ends: Vec<f64> = r
            .faces()
            .filter_map(|f| match f.surface() {
                Surface::Plane(pl) if pl.frame().z().x.abs() == 1.0 => Some(pl.frame().origin().x),
                _ => None,
            })
            .collect();
        assert!(
            [8.0, 50.0]
                .iter()
                .all(|x| ends.iter().any(|e| (e - x).abs() < 1e-9)),
            "{how:?}: {ends:?}"
        );
    }
}
