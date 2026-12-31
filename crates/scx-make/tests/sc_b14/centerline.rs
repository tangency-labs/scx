// Written for solidcorex. Apache-2.0.
//! SolidCraft's loft along a centerline (`loft_centerline_tests.rs`, #20229), restated on
//! `loft_centerline`: equal circles along a quarter and a half circle make that part of a
//! torus, a straight centerline leaves the plain loft, and a centerline the loft cannot
//! follow is refused by name.

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_brep::Brep;
use scx_make::loft::{Loft, LoftError, LoftRefusal, LoftRules, Section, loft, loft_centerline};
use scx_make::{MakeError, Path, Piece};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use super::{at, circle, clean, close, doc, p3, plane, run, v3, volume};

/// The radius of the bends.
const R: f64 = 20.0;

/// A plane standing on XY at `origin`, its x along `x` and its y up.
fn standing(origin: Point3, x: Vec3) -> scx_num::frame::Frame {
    plane(origin, x, v3(0.0, 0.0, 1.0))
}

fn path(pieces: &[Piece]) -> Path {
    Path::new(pieces, doc().resolution()).unwrap()
}

/// The arc of radius [`R`] about the z axis from `(R, 0, 0)`, turning by `angle`.
fn bend(angle: f64) -> Path {
    path(&[Piece::Arc {
        centre: Point3::ORIGIN,
        axis: UnitVec3::Z,
        start: p3(R, 0.0, 0.0),
        angle,
    }])
}

fn along(sections: &[Section], centerline: &Path) -> Result<Brep, MakeError> {
    run(|cx| loft_centerline(sections, centerline, cx)).map(|m| m.body)
}

fn off(b: &Brep, p: Point3) -> f64 {
    b.faces()
        .map(|f| {
            f.surface()
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .foot()
                .distance
        })
        .fold(f64::INFINITY, f64::min)
}

fn refusal(e: MakeError) -> LoftRefusal {
    match e {
        MakeError::Loft(LoftError::Refused(r)) => r,
        other => panic!("not a loft refusal: {other:?}"),
    }
}

/// `loft_centerline_tests.rs::equal_circles_along_a_quarter_circle_make_a_quarter_torus`:
/// circles of radius 5 at the two ends of a quarter circle of radius 20, each square to it:
/// a quarter of the torus, `pi r^2 * (pi R / 2) = 250 pi^2`, and the torus's outermost point
/// halfway round is on it.
#[test]
fn equal_circles_along_a_quarter_circle_make_a_quarter_torus() {
    let s = [
        Section::new(standing(p3(R, 0.0, 0.0), v3(1.0, 0.0, 0.0)), circle(5.0)),
        Section::new(standing(p3(0.0, R, 0.0), v3(0.0, 1.0, 0.0)), circle(5.0)),
    ];
    let b = along(&s, &bend(PI / 2.0)).unwrap();
    clean(&b);
    let want = 250.0 * PI * PI;
    assert!(
        close(volume(&b), want, 1e-3),
        "volume {} vs {want}",
        volume(&b)
    );
    let d = off(
        &b,
        p3((R + 5.0) * FRAC_1_SQRT_2, (R + 5.0) * FRAC_1_SQRT_2, 0.0),
    );
    assert!(d <= 1e-3, "{d}");
}

/// `loft_centerline_tests.rs::circles_on_one_plane_joined_by_a_half_circle_make_half_a_torus`:
/// a U bend, both circles on one plane 40 apart, the centerline the half circle between their
/// middles: half the torus, `pi r^2 * pi R = 500 pi^2`, the top of the bend on it. The plain
/// loft refuses these sections: they span no volume.
#[test]
fn circles_on_one_plane_joined_by_a_half_circle_make_half_a_torus() {
    let s = [
        Section::new(standing(p3(R, 0.0, 0.0), v3(1.0, 0.0, 0.0)), circle(5.0)),
        Section::new(standing(p3(-R, 0.0, 0.0), v3(1.0, 0.0, 0.0)), circle(5.0)),
    ];
    assert!(run(|cx| loft(&s, &Loft::new(LoftRules::as_saved()), cx)).is_err());
    let b = along(&s, &bend(PI)).unwrap();
    clean(&b);
    let want = 500.0 * PI * PI;
    assert!(
        close(volume(&b), want, 1e-3),
        "volume {} vs {want}",
        volume(&b)
    );
    let d = off(&b, p3(0.0, R + 5.0, 0.0));
    assert!(d <= 1e-3, "{d}");
}

/// `loft_centerline_tests.rs::a_straight_centerline_leaves_the_plain_loft`: a straight
/// centerline beside the circles' middles, running on past both sections, never turns them:
/// the frustum between radii 10 and 5, 40 apart, `pi h (r0^2 + r0 r1 + r1^2) / 3`, the plain
/// loft's volume.
#[test]
fn a_straight_centerline_leaves_the_plain_loft() {
    let s = [
        Section::new(at(0.0), circle(10.0)),
        Section::new(at(40.0), circle(5.0)),
    ];
    let line = path(&[Piece::Line {
        from: p3(3.0, 0.0, -5.0),
        to: p3(3.0, 0.0, 50.0),
    }]);
    let b = along(&s, &line).unwrap();
    clean(&b);
    let v = volume(&b);
    let cone = PI * 40.0 * 175.0 / 3.0;
    assert!(close(v, cone, 1e-3), "volume {v} vs {cone}");
    let p = volume(
        &run(|cx| loft(&s, &Loft::new(LoftRules::as_saved()), cx))
            .unwrap()
            .body,
    );
    assert!(close(v, p, 1e-6), "{v} vs the plain loft's {p}");
}

/// `loft_centerline_tests.rs::a_centerline_the_loft_cannot_follow_is_refused`: refused, by
/// name: a centerline that stops short of the last section's plane, and one with a corner.
/// (A spline in the centerline is followed: `loft_centerline_spline.rs`.)
#[test]
fn a_centerline_the_loft_cannot_follow_is_refused() {
    let s = [
        Section::new(standing(p3(R, 0.0, 0.0), v3(1.0, 0.0, 0.0)), circle(5.0)),
        Section::new(standing(p3(0.0, R, 0.0), v3(0.0, 1.0, 0.0)), circle(5.0)),
    ];
    let r = refusal(along(&s, &bend(1.0)).unwrap_err());
    assert_eq!(r, LoftRefusal::CenterlineMissesPlane { section: 1 });
    let corner = p3(R, R, 0.0);
    let cornered = path(&[
        Piece::Line {
            from: p3(R, 0.0, 0.0),
            to: corner,
        },
        Piece::Line {
            from: corner,
            to: p3(0.0, R, 0.0),
        },
    ]);
    let r = refusal(along(&s, &cornered).unwrap_err());
    assert!(matches!(r, LoftRefusal::CenterlineCorner { .. }), "{r:?}");
}
