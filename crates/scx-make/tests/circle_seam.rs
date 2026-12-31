// Written for solidcorex. Apache-2.0.
//! A whole circle seamed at its start angle (PF1043; the pin's `Loop2::circle_from(centre,
//! radius, start)`): every maker puts the circle's closed edge, and the seam of the wall it
//! makes, where the profile puts the seam, and the body is the one seamed at angle 0 turned
//! about the circle's centre.
//!
//! **Truth.** The seam is a point of the circle given as data: the vertex of each closed rim
//! edge lies at `centre + radius (cos a, sin a)` placed, and the volume does not depend on
//! where the seam is (the same point set). Each body passes the contract and the oracle.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{
    Path, PathFrame, Piece, Screw, ScrewAxis, Shape, Span, Turn, extrude, revolve, screw, sweep,
};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

/// The seams tried: angle 0 (the plain circle), a quarter turn, and 37 degrees.
fn seams() -> [f64; 3] {
    [0.0, FRAC_PI_2, 37f64.to_radians()]
}

fn seam(a: f64) -> UnitVec2 {
    if a == 0.0 {
        UnitVec2::X
    } else {
        Vec2::new(a.cos(), a.sin()).normalized().unwrap()
    }
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn region(c: Point2, r: f64, a: f64, sense: Sense) -> Region {
    let doc = Document::default();
    Region::new(
        vec![Segment::circle_from(c, r, seam(a), sense)],
        vec![],
        doc.resolution(),
    )
    .unwrap()
}

fn valid(b: &Brep) {
    valid_to(b, Tolerance::default());
}

/// [`valid`], the oracle read to `tol`.
fn valid_to(b: &Brep, tol: Tolerance) {
    let bad = violations(&b.edit(), tol);
    assert!(bad.is_empty(), "{bad:?}");
    let doc = Document::default();
    scx_check::contract(b, &mut PlainCx::new().cx(&doc), Contacts::Refused)
        .unwrap_or_else(|e| panic!("contract {e:?}"));
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Whether some vertex of `b` lies at `p`.
fn has_vertex(b: &Brep, p: Point3) -> bool {
    b.vertices().any(|v| v.point().distance(p) <= 1e-9)
}

/// Each seam's body passes the checks, has a vertex at the seam's place, and the volume of
/// the body seamed at angle 0; its counts of faces, edges and vertices are the same.
fn same_body_wherever_the_seam(make: impl Fn(f64) -> Brep, at: impl Fn(f64) -> Point3) {
    same_body_to(make, at, Tolerance::default());
}

/// [`same_body_wherever_the_seam`], the oracle read to `tol`.
fn same_body_to(make: impl Fn(f64) -> Brep, at: impl Fn(f64) -> Point3, tol: Tolerance) {
    let base = make(0.0);
    valid_to(&base, tol);
    let v0 = volume(&base);
    let counts = |b: &Brep| (b.faces().len(), b.edges().len(), b.vertices().len());
    for a in seams() {
        let b = make(a);
        valid_to(&b, tol);
        assert!(has_vertex(&b, at(a)), "no vertex at the seam {a}");
        let v = volume(&b);
        assert!(
            (v - v0).abs() <= 1e-8 * v0,
            "seam {a}: volume {v} against {v0}"
        );
        assert_eq!(counts(&b), counts(&base), "seam {a}");
    }
}

#[test]
fn an_extruded_circle_is_seamed_where_its_profile_puts_it() {
    let (c, r) = (Point2::new(1.0, -2.0), 3.0);
    let make = |a: f64| {
        extrude(
            &region(c, r, a, Sense::Forward),
            &plain(),
            Span::new(Length::from_mm(0.0), Length::from_mm(4.0)),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    };
    same_body_wherever_the_seam(make, |a| {
        Point3::new(c.x + r * a.cos(), c.y + r * a.sin(), 4.0)
    });
    // pi r^2 h
    let v = volume(&make(1.0));
    let want = core::f64::consts::PI * r * r * 4.0;
    assert!((v - want).abs() <= 1e-9 * want, "{v} against {want}");
}

#[test]
fn a_circle_seamed_at_angle_zero_is_the_plain_circle() {
    let (c, r) = (Point2::new(1.0, -2.0), 3.0);
    assert_eq!(
        Segment::circle_from(c, r, UnitVec2::X, Sense::Reversed),
        Segment::circle(c, r, Sense::Reversed)
    );
    assert_eq!(
        Segment::circle(c, r, Sense::Forward).start(),
        Point2::new(4.0, -2.0)
    );
    let q = Segment::circle_from(c, r, seam(FRAC_PI_2), Sense::Forward);
    assert!(q.start().distance(Point2::new(1.0, 1.0)) <= 1e-15);
    assert_eq!(q.start(), q.end());
    // reversed and moved, the seam stays with the point set
    assert_eq!(q.reversed().start(), q.start());
    let moved = q.translated(Vec2::new(2.0, 0.5));
    assert!(moved.start().distance(Point2::new(3.0, 1.5)) <= 1e-15);
}

#[test]
fn a_revolved_circle_is_seamed_where_its_profile_puts_it() {
    let (c, r) = (Point2::new(5.0, 0.5), 1.0);
    let make = |a: f64| {
        revolve(
            &region(c, r, a, Sense::Forward),
            &plain(),
            Turn::Full,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    };
    same_body_wherever_the_seam(make, |a| {
        Point3::new(c.x + r * a.cos(), c.y + r * a.sin(), 0.0)
    });
    // Pappus: 2 pi R pi r^2
    let v = volume(&make(1.0));
    let want = TAU * c.x * core::f64::consts::PI * r * r;
    assert!((v - want).abs() <= 1e-8 * want, "{v} against {want}");
}

#[test]
fn a_screwed_circle_is_seamed_where_its_profile_puts_it() {
    let (c, r) = (Point2::new(5.0, 0.5), 0.4);
    let motion = Screw {
        pitch: 2.0,
        turns: 1.0,
        law: vec![],
    };
    let make = |a: f64| {
        screw(
            &region(c, r, a, Sense::Forward),
            &plain(),
            ScrewAxis::of(&plain()),
            &motion,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    };
    // The coil's wall is the net's rows, within `approx` of its definition (as tests/screw.rs).
    let rows = Tolerance::default();
    same_body_to(
        make,
        |a| Point3::new(c.x + r * a.cos(), c.y + r * a.sin(), 0.0),
        rows,
    );
}

#[test]
fn a_swept_circle_is_seamed_where_its_profile_puts_it() {
    let (c, r) = (Point2::new(0.5, -0.25), 1.5);
    let doc = Document::default();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, 6.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let make = |a: f64| {
        sweep(
            &region(c, r, a, Sense::Forward),
            &plain(),
            &path,
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    };
    same_body_wherever_the_seam(make, |a| {
        Point3::new(c.x + r * a.cos(), c.y + r * a.sin(), 0.0)
    });
}

#[test]
fn a_loft_of_seamed_circles_is_the_same_solid() {
    let level = |z: f64| {
        Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let make = |a: f64| {
        let ring = |r: f64| {
            vec![Segment::circle_from(
                Point2::new(0.0, 0.0),
                r,
                seam(a),
                Sense::Forward,
            )]
        };
        loft(
            &[
                Section::new(level(0.0), ring(5.0)),
                Section::new(level(10.0), ring(3.0)),
            ],
            &Loft::new(LoftRules::as_saved()),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    };
    let base = make(0.0);
    valid(&base);
    let v0 = volume(&base);
    for a in seams() {
        let b = make(a);
        valid(&b);
        let v = volume(&b);
        assert!(
            (v - v0).abs() <= 1e-8 * v0,
            "seam {a}: volume {v} against {v0}"
        );
    }
}
