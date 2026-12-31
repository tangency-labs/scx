// Written for solidcorex. Apache-2.0.
//! `loft` through squares and a D shape (TP-make-b): the solids are generalised frusta, so
//! volume and area are closed forms, and the walls are flat where the sections are the same
//! shape scaled about a point on the line through their centres. Ports the pin's
//! `a_loft_between_parallel_squares_has_planar_sides` (kernel and ops copies),
//! `a_loft_through_three_squares_in_line_has_planar_walls`, the D shape with an arc,
//! `a_skin_through_three_squares_out_of_line_keeps_curved_walls`,
//! `walls_are_planes_whichever_way_the_sections_run` and the corner directions of
//! `a_circle_between_two_sections_splits_at_their_corners` /
//! `a_circle_on_a_plane_facing_back_splits_at_the_corners`.
//!
//! Two sections of lines with flat walls are made with plane walls (CO33); any other skin's
//! flat walls are their planes too (R5, the pin's `flat_walls_as_planes`, WR-782): three
//! squares in line, and the D shape's lines.

#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::op::PlainCx;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, FaceSide};
use scx_make::Made;
use scx_make::MakeError;
use scx_make::loft::{Loft, LoftEnd, LoftError, LoftFaces, LoftRefusal, LoftRules, Section, loft};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The square of half-side `h` about the origin, counter-clockwise or clockwise.
fn square(h: f64, ccw: bool) -> Vec<Segment> {
    let mut p = [
        Point2::new(-h, -h),
        Point2::new(h, -h),
        Point2::new(h, h),
        Point2::new(-h, h),
    ];
    if !ccw {
        p.reverse();
    }
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

/// A D: the bottom line, a half circle bulging to `+x` about `(w, 0)`, the top line and the
/// left side, all scaled by `k` about the origin.
fn d_shape(k: f64) -> Vec<Segment> {
    let (w, h) = (30.0 * k, 20.0 * k);
    vec![
        Segment::line(Point2::new(-w, -h), Point2::new(w, -h)),
        Segment::arc(
            Point2::new(w, 0.0),
            Point2::new(w, -h),
            Point2::new(w, h),
            Sense::Forward,
        ),
        Segment::line(Point2::new(w, h), Point2::new(-w, h)),
        Segment::line(Point2::new(-w, h), Point2::new(-w, -h)),
    ]
}

fn made(sections: &[Section]) -> Made<LoftFaces> {
    loft(
        sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
}

fn assert_valid(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn assert_near(got: f64, want: f64, tol: f64, what: &str) {
    assert!(
        (got - want).abs() <= tol * want.abs().max(1.0),
        "{what}: {got} vs {want} (relative {tol:e})"
    );
}

fn planes(b: &Brep, m: &Made<LoftFaces>) -> usize {
    m.faces
        .walls
        .iter()
        .filter(|&&f| matches!(b.face(f).unwrap().surface(), Surface::Plane(_)))
        .count()
}

/// The frustum of two squares of half-sides `a` and `b` a height `h` apart: volume
/// `h/3 (A + B + sqrt(AB))`, area the two squares and four trapezoids of slant
/// `sqrt(h^2 + (b - a)^2)`.
fn frustum(a: f64, b: f64, h: f64) -> [f64; 2] {
    let (sa, sb) = (4.0 * a * a, 4.0 * b * b);
    let slant = fmath::hypot(h, b - a);
    [
        h / 3.0 * (sa + sb + (sa * sb).sqrt()),
        sa + sb + 4.0 * (a + b) * slant,
    ]
}

fn check_frustum(m: &Made<LoftFaces>, want: [f64; 2], what: &str) {
    assert_valid(&m.body);
    let got = measure(&m.body);
    assert_near(got.volume, want[0], 1e-9, &format!("{what}: volume"));
    assert_near(got.area, want[1], 1e-9, &format!("{what}: area"));
}

/// Two parallel squares loft to the frustum, taper or prism: six faces, the closed-form
/// volume and area.
#[test]
fn two_parallel_squares_loft_to_the_frustum() {
    for top in [100.0, 55.0, 30.0] {
        let m = made(&[
            Section::new(level(0.0), square(55.0, true)),
            Section::new(level(120.0), square(top, true)),
        ]);
        assert_eq!(m.body.faces().len(), 6, "top {top}");
        assert_eq!(m.faces.walls.len(), 4);
        check_frustum(&m, frustum(55.0, top, 120.0), &format!("top {top}"));
    }
}

/// Plane walls: the four walls of a duct of two squares are planes (CO33 made two sections of
/// lines with flat walls as the polyhedron they are).
#[test]
fn two_parallel_squares_have_planar_walls() {
    for top in [100.0, 55.0] {
        let m = made(&[
            Section::new(level(0.0), square(55.0, true)),
            Section::new(level(120.0), square(top, true)),
        ]);
        assert_eq!(planes(&m.body, &m), 4, "top {top}");
    }
}

/// Squares whose corners line up (half sides 55, 77.5 and 100 at 0, 60 and 120) are one
/// tapered duct: the quadratic skin is the straight one, so volume and area are the single
/// frustum's, whichever way the sections run round.
#[test]
fn three_squares_in_line_are_one_duct() {
    for ccw in [true, false] {
        let m = made(&[
            Section::new(level(0.0), square(55.0, ccw)),
            Section::new(level(60.0), square(77.5, ccw)),
            Section::new(level(120.0), square(100.0, ccw)),
        ]);
        assert_eq!(m.body.faces().len(), 6, "ccw {ccw}");
        check_frustum(&m, frustum(55.0, 100.0, 120.0), &format!("ccw {ccw}"));
    }
}

#[test]
fn three_squares_in_line_have_planar_walls_whichever_way_they_run() {
    for ccw in [true, false] {
        let m = made(&[
            Section::new(level(0.0), square(55.0, ccw)),
            Section::new(level(60.0), square(77.5, ccw)),
            Section::new(level(120.0), square(100.0, ccw)),
        ]);
        assert_eq!(planes(&m.body, &m), 4, "ccw {ccw}");
    }
}

/// Three squares out of line (55, 80, 100): the walls bend between the sections. The solid
/// is valid, the middle section is on the skin, and no wall is a plane (a wall bent by the
/// middle section is no flat one, so R5's predicate must refuse it).
#[test]
fn three_squares_out_of_line_keep_curved_walls() {
    let m = made(&[
        Section::new(level(0.0), square(55.0, true)),
        Section::new(level(60.0), square(80.0, true)),
        Section::new(level(120.0), square(100.0, true)),
    ]);
    assert_valid(&m.body);
    assert_eq!(m.faces.walls.len(), 4);
    assert_eq!(planes(&m.body, &m), 0);
    assert!(m.faces.certificate.through <= 1e-9);
    // The volume is more than the straight duct's (the middle bulges out, 80 against 77.5).
    let straight = frustum(55.0, 100.0, 120.0)[0];
    assert!(measure(&m.body).volume > straight);
}

/// Two D shapes, the top 0.6 of the bottom about the origin, 50 apart, are a generalised
/// frustum of sections of area `A` and `0.36 A`: volume `h/3 (A + B + sqrt(AB))`, the
/// closed form of a cone cut by two planes.
#[test]
fn two_d_shapes_loft_to_a_frustum() {
    let m = made(&[
        Section::new(level(0.0), d_shape(1.0)),
        Section::new(level(50.0), d_shape(0.6)),
    ]);
    assert_valid(&m.body);
    assert_eq!(m.faces.walls.len(), 4);
    let a = 60.0 * 40.0 + PI * 400.0 / 2.0;
    let b = 0.36 * a;
    let got = measure(&m.body);
    assert_near(
        got.volume,
        50.0 / 3.0 * (a + b + (a * b).sqrt()),
        1e-9,
        "volume",
    );
}

#[test]
fn two_d_shapes_have_planar_walls_on_their_lines() {
    let m = made(&[
        Section::new(level(0.0), d_shape(1.0)),
        Section::new(level(50.0), d_shape(0.6)),
    ]);
    assert_eq!(planes(&m.body, &m), 3, "the three lines, not the arc");
}

/// A square to a circle: the four walls meet the circle where the square's corners point,
/// at `45 + 90 k` degrees, and a rectangle's walls where its corners point. The circle's
/// plane may face either way.
#[test]
fn a_circle_between_squares_is_cut_where_their_corners_point() {
    let r = 7.0;
    let circle = vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)];
    let back = Frame::new(
        Point3::new(0.0, 0.0, 12.0),
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    for (name, to) in [("up", level(12.0)), ("back", back)] {
        let m = made(&[
            Section::new(level(0.0), square(5.0, true)),
            Section::new(to, circle.clone()),
        ]);
        assert_valid(&m.body);
        assert_eq!(m.faces.walls.len(), 4, "{name}");
        let mut on_circle: Vec<[f64; 3]> = m
            .body
            .vertices()
            .map(|v| v.point().to_array())
            .filter(|q| (q[2] - 12.0).abs() < 1e-9)
            .collect();
        assert_eq!(on_circle.len(), 4, "{name}");
        on_circle.sort_by(|a, b| a[1].atan2(a[0]).total_cmp(&b[1].atan2(b[0])));
        for (k, q) in on_circle.iter().enumerate() {
            let want = -3.0 * FRAC_PI_2 / 2.0 + FRAC_PI_2 * k as f64;
            let at = q[1].atan2(q[0]);
            assert!(
                (at - want).abs() < 1e-9,
                "{name}: corner {k} at {at}, want {want}"
            );
            assert!((fmath::hypot(q[0], q[1]) - r).abs() < 1e-9, "{name}");
        }
    }
}

/// A 40 by 20 rectangle to a circle: the circle's four vertices point where the rectangle's
/// corners do, `atan2(10, 20)` from the x axis.
#[test]
fn a_circle_after_a_rectangle_is_cut_at_the_rectangles_corner_directions() {
    let (w, h) = (20.0, 10.0);
    let rect = vec![
        Segment::line(Point2::new(-w, -h), Point2::new(w, -h)),
        Segment::line(Point2::new(w, -h), Point2::new(w, h)),
        Segment::line(Point2::new(w, h), Point2::new(-w, h)),
        Segment::line(Point2::new(-w, h), Point2::new(-w, -h)),
    ];
    let circle = vec![Segment::circle(Point2::new(0.0, 0.0), 9.0, Sense::Forward)];
    let m = made(&[
        Section::new(level(0.0), rect),
        Section::new(level(15.0), circle),
    ]);
    assert_valid(&m.body);
    let mut at: Vec<f64> = m
        .body
        .vertices()
        .map(|v| v.point().to_array())
        .filter(|q| (q[2] - 15.0).abs() < 1e-9)
        .map(|q| q[1].atan2(q[0]))
        .collect();
    assert_eq!(at.len(), 4);
    at.sort_by(f64::total_cmp);
    let a = fmath::atan2(h, w);
    for (got, want) in at.iter().zip([-PI + a, -a, a, PI - a]) {
        assert!((got - want).abs() < 1e-9, "{got} vs {want}");
    }
}

/// A square end leaves its section square to the section's plane, to the side the next
/// section is on; where the next section is no further off that plane than the resolution
/// there is no side, and the loft says so (`NoSide`, or `StepInPlane` when the second section
/// is within the resolution of the first's plane), where one a little further off is built.
#[test]
fn a_square_end_with_no_side_to_leave_to_is_refused() {
    let zone = Document::default().resolution().zone().mm();
    let run = |dz: f64| {
        loft(
            &[
                Section::new(level(0.0), square(5.0, true)),
                Section::new(level(dz), square(5.0, true)),
            ],
            &Loft::new(LoftRules::as_saved()).with_ends(
                LoftEnd::Square {
                    weight: 1.0,
                    order: 1,
                },
                LoftEnd::Free,
            ),
            &mut PlainCx::new().cx(&Document::default()),
        )
    };
    for dz in [0.5 * zone, -0.5 * zone, zone] {
        assert!(
            matches!(
                run(dz),
                Err(MakeError::Loft(LoftError::Refused(
                    LoftRefusal::NoSide { .. } | LoftRefusal::StepInPlane
                )))
            ),
            "dz {dz}"
        );
    }
    for dz in [4.0 * zone, -4.0 * zone] {
        assert!(run(dz).is_ok(), "dz {dz}");
    }
}

/// Three squares, the first and last side by side in one plane and the middle one upright
/// between them, 10 above it (an arch): the loft is a valid solid whose two caps face down,
/// outward, and whose volume is positive (a local reversal of a cap is a violation of the
/// shell orientation, apart from the sign of the volume). With the last square on the first
/// the skin goes up and comes back down itself, `S(u, v) = S(u, 1 - v)`: a wall of no
/// thickness round no volume, refused (PF3287; this test held that body until then, its
/// positive volume rounding).
#[test]
fn a_loft_returning_to_its_start_plane_has_two_outward_downward_caps() {
    let at = |o: [f64; 3], n: [f64; 3], x: [f64; 3]| {
        Frame::new(Point3::from(o), Vec3::from(n), Vec3::from(x)).unwrap()
    };
    let upright = at([10.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]);
    let last = at([20.0, 0.0, 0.0], [0.0, 0.0, -1.0], [-1.0, 0.0, 0.0]);
    let up = Section::new(level(0.0), square(5.0, true));
    let m = made(&[
        up.clone(),
        Section::new(upright, square(3.0, true)),
        Section::new(last, square(5.0, true)),
    ]);
    let back = [up.clone(), Section::new(level(10.0), square(3.0, true)), up];
    let e = loft(
        &back,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .err();
    assert!(
        matches!(
            e,
            Some(MakeError::Loft(LoftError::Refused(
                LoftRefusal::SectionsMeet { .. }
            )))
        ),
        "{e:?}"
    );
    assert_valid(&m.body);
    assert!(measure(&m.body).volume > 100.0);
    for cap in [m.faces.start.unwrap(), m.faces.end.unwrap()] {
        let face = m.body.face(cap).unwrap();
        let Surface::Plane(plane) = face.surface() else {
            panic!("a cap is a plane");
        };
        // The cap stands in z = 0, its front outside the solid and its back inside.
        assert!(plane.frame().origin().to_array()[2].abs() < 1e-9);
        assert!(!face.shell(FaceSide::Front).region().is_solid());
        assert!(face.shell(FaceSide::Back).region().is_solid());
    }
}
