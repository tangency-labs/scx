// Written for solidcorex. Apache-2.0.
//! One face's area against its closed form (research 81 §15, TP-tess-mass): the faces of the
//! step-4 primitives at a far, tilted frame, among them a sphere with a round hole cut in it
//! and a cone wall, each within the accuracy asked and each stated error covering its miss;
//! the faces of one body add to the body's area; a face's area does not depend on where the
//! body sits. The pin's #1435 (a cylinder's side face), #2091 (a sphere face's trim integrals)
//! and #16735 (every origin) ask these of its integrator.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::f64::consts::PI;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{MassSpec, RelAccuracy, area, face_area, face_area_moment, mass, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_testkit::bodies::made::{cone, cut_sphere, cylinder, sphere, torus};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn at() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// Far from the origin, its axes along no coordinate direction.
fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

/// `face` of `body` to relative accuracy `acc`: the value and its stated error.
fn face(body: &Brep, id: FaceId, acc: f64) -> (f64, f64) {
    let f = body.faces().find(|f| f.id() == id).unwrap();
    let e = face_area(
        f,
        RelAccuracy::new(acc).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (e.value, e.error)
}

fn total(body: &Brep, acc: f64) -> f64 {
    area(
        body,
        RelAccuracy::new(acc).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Each face of each primitive holds its closed-form area at every accuracy asked, and its
/// stated error covers the miss; the faces add to the body.
#[test]
fn a_curved_faces_area_holds_its_closed_form() {
    let d = Document::default();
    for (tag, frame) in [("at", at()), ("tilted", tilted())] {
        let (r, h) = (5.0, 12.0);
        let cyl = cylinder(&frame, mm(r), mm(h), &d).unwrap();
        let (r0, r1, hc) = (4.0, 1.5, 10.0);
        let slant = sqrt(hc * hc + (r0 - r1) * (r0 - r1));
        let con = cone(&frame, [mm(r0), mm(r1)], mm(hc), &d).unwrap();
        let rs = 7.0;
        let ball = sphere(&frame, mm(rs), &d).unwrap();
        let (big, small) = (10.0, 3.0);
        let ring = torus(&frame, mm(big), mm(small), &d).unwrap();
        // The ball's cap beyond y = offset is cut off: the sphere's face is the rest.
        let (rc, offset) = (4.0, 1.5);
        let cut = cut_sphere(&frame, mm(rc), mm(offset), &d).unwrap();
        let cases: Vec<(&str, &Brep, FaceId, f64)> = vec![
            ("cylinder wall", &cyl.body, cyl.faces.wall, 2.0 * PI * r * h),
            ("cylinder cap", &cyl.body, cyl.faces.top, PI * r * r),
            (
                "cone wall",
                &con.body,
                con.faces.wall,
                PI * (r0 + r1) * slant,
            ),
            ("sphere", &ball.body, ball.faces.face, 4.0 * PI * rs * rs),
            (
                "torus",
                &ring.body,
                ring.faces.face,
                4.0 * PI * PI * big * small,
            ),
            (
                "sphere with a round hole",
                &cut.body,
                cut.faces.sphere,
                4.0 * PI * rc * rc - 2.0 * PI * rc * (rc - offset),
            ),
            (
                "disc closing it",
                &cut.body,
                cut.faces.disc,
                PI * (rc * rc - offset * offset),
            ),
        ];
        for (name, body, id, want) in cases {
            for e in [6, 9, 12] {
                let acc = scx_num::fmath::powi(10.0, -e);
                let (value, error) = face(body, id, acc);
                let miss = (value - want).abs();
                assert!(
                    miss <= acc * want,
                    "{tag} {name} at 1e-{e}: {value} against {want}, miss {miss:e}"
                );
                assert!(
                    miss <= error.max(1e-14 * want),
                    "{tag} {name} at 1e-{e}: miss {miss:e} past the stated error {error:e}"
                );
            }
        }
        // The faces add to the body.
        let parts: f64 = cyl
            .body
            .faces()
            .map(|f| face(&cyl.body, f.id(), 1e-10).0)
            .sum();
        let whole = total(&cyl.body, 1e-10);
        assert!(
            (parts - whole).abs() <= 1e-9 * whole,
            "{tag}: {parts} {whole}"
        );
        assert!(
            (whole - (2.0 * PI * r * h + 2.0 * PI * r * r)).abs() <= 1e-9 * whole,
            "{tag}: {whole}"
        );
    }
}

/// A face's area does not depend on where the body sits: the same cut sphere at the
/// origin and far away agree to the accuracy (the pin's every-origin checks of #16735).
#[test]
fn a_faces_area_does_not_depend_on_where_the_body_sits() {
    let d = Document::default();
    let (a, b) = (
        cut_sphere(&at(), mm(4.0), mm(1.5), &d).unwrap(),
        cut_sphere(&tilted(), mm(4.0), mm(1.5), &d).unwrap(),
    );
    let (x, ex) = face(&a.body, a.faces.sphere, 1e-10);
    let (y, ey) = face(&b.body, b.faces.sphere, 1e-10);
    assert!(
        (x - y).abs() <= 1e-9 * x + ex + ey,
        "{x} at the origin, {y} far away"
    );
}

/// The step-4 primitives, whole, at a far tilted frame: volume and area against their closed
/// forms (the pin's `cylinder_measures_match_analytic`, to the accuracy asked, not to 5e-4).
#[test]
fn made_primitives_hold_their_volume_and_area() {
    let d = Document::default();
    let frame = tilted();
    let (r, h) = (5.0, 12.0);
    let (r0, r1, hc) = (4.0, 1.5, 10.0);
    let slant = sqrt(hc * hc + (r0 - r1) * (r0 - r1));
    let acc = RelAccuracy::new(1e-10).unwrap();
    let cases = [
        (
            "cylinder",
            cylinder(&frame, mm(r), mm(h), &d).unwrap().body,
            PI * r * r * h,
            2.0 * PI * r * h + 2.0 * PI * r * r,
        ),
        (
            "frustum",
            cone(&frame, [mm(r0), mm(r1)], mm(hc), &d).unwrap().body,
            PI * hc / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1),
            PI * (r0 + r1) * slant + PI * (r0 * r0 + r1 * r1),
        ),
        (
            "sphere",
            sphere(&frame, mm(7.0), &d).unwrap().body,
            4.0 / 3.0 * PI * 343.0,
            4.0 * PI * 49.0,
        ),
        (
            "torus",
            torus(&frame, mm(10.0), mm(3.0), &d).unwrap().body,
            2.0 * PI * PI * 10.0 * 9.0,
            4.0 * PI * PI * 30.0,
        ),
    ];
    for (name, body, v, a) in cases {
        let got = volume(
            &body,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            (got.value - v).abs() <= 1e-9 * v && (got.value - v).abs() <= got.error.max(1e-13 * v),
            "{name}: volume {got:?} against {v}"
        );
        let got = total(&body, 1e-10);
        assert!(
            (got - a).abs() <= 1e-9 * a,
            "{name}: area {got} against {a}"
        );
    }
}

/// A face's moment is its area at its centre: the cylinder's wall and caps, whose centres are on
/// its axis at half and full height, about a point off it. The three add to the body's.
#[test]
fn a_faces_moment_is_its_area_at_its_centre() {
    let d = Document::default();
    let (r, h) = (5.0, 12.0);
    let acc = RelAccuracy::new(1e-10).unwrap();
    let about = Point3::new(3.0, -7.0, 2.0);
    let axes = |v: Vec3| [v.x, v.y, v.z];
    for frame in [at(), tilted()] {
        let cyl = cylinder(&frame, mm(r), mm(h), &d).unwrap();
        let (mut area, mut first, mut error) = (0.0, Vec3::ZERO, Vec3::ZERO);
        for (id, z, want) in [
            (cyl.faces.wall, h / 2.0, 2.0 * PI * r * h),
            (cyl.faces.top, h, PI * r * r),
            (cyl.faces.bottom, 0.0, PI * r * r),
        ] {
            let m = face_area_moment(
                cyl.body.face(id).unwrap(),
                about,
                acc,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let a = m.area;
            assert!(
                (a.value - want).abs() <= 1e-9 * want,
                "{a:?} against {want}"
            );
            let centre = frame.to_world(Point3::new(0.0, 0.0, z)) - about;
            let off = m.first - centre * want;
            let moment = want * centre.length().max(1.0);
            assert!(off.length() <= 1e-9 * moment, "{off:?}");
            // Each component within what it says of itself. The rounding of `want` is in there too:
            // an allowance for it would hide an error stated too small.
            for (off, error) in axes(off).into_iter().zip(axes(m.first_error)) {
                assert!(off.abs() <= error, "{off:e} {error:e}");
            }
            area += a.value;
            first += m.first;
            error += m.first_error;
        }
        let whole = mass(
            &cyl.body,
            &MassSpec::new(acc).with_about(about),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!((whole.area - area).abs() <= 1e-12 * area);
        assert!((whole.area_first - first).length() <= 1e-12 * first.length().max(area));
        // The faces' errors are the body's, but for the rounding of its sum.
        let rounding = 1e-15 * first.length().max(area);
        for (whole, faces) in axes(whole.error.area_first).into_iter().zip(axes(error)) {
            assert!(faces > 0.0, "{error:?}");
            assert!((whole - faces).abs() <= rounding, "{whole:e} {faces:e}");
        }
    }
}
