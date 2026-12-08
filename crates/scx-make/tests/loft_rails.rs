// Written for solidcorex. Apache-2.0.
//! `loft_rails` (research 75 `MK10b`), judged against closed forms: the frustum on one
//! straight rail (its volume and the rail on the skin), four rails bulging a square loft's
//! sides (each rail on the skin, sampled), six straight rails round a circle-to-circle
//! frustum (the cone's wall), and the refusals.
//!
//! Ported from the pin's `tests/loft_rails.rs:147, :364, :454, :498`; each pin number is
//! checked here against the closed form or a sample of the skin, not against the pin.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_make::MakeError;
use scx_make::RailFit;
use scx_make::loft::{
    Loft, LoftError, LoftFaces, LoftRefusal, MAX_RAILS, Section, WireAt, loft_rails,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::certificate::SpanBound;
use scx_testkit::bodies::check::{Tolerance, violations};

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The square of half-side `h` about the axis, counter-clockwise from its lowest corner.
fn square(h: f64) -> Vec<Segment> {
    let p = [
        Point2::new(-h, -h),
        Point2::new(h, -h),
        Point2::new(h, h),
        Point2::new(-h, h),
    ];
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

fn circle(r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)]
}

/// A document of resolution 1e-7, so the pin's 1e-6 tolerances are above it.
fn fine() -> Document {
    Document::with_resolution(Resolution::new(Length::from_mm(1e-7)).unwrap())
}

/// The Bezier curve on `points`.
fn bezier(points: Vec<[f64; 3]>) -> NurbsCurve<3> {
    let d = points.len() - 1;
    let mut knots = vec![0.0; d + 1];
    knots.extend(vec![1.0; d + 1]);
    NurbsCurve::new(KnotVector::new(d, knots).unwrap(), points, None).unwrap()
}

fn tol(mm: f64) -> Accuracy {
    Accuracy::new(Length::from_mm(mm)).unwrap()
}

fn railed(
    sections: &[Section],
    rails: &[NurbsCurve<3>],
    tolerance: f64,
) -> Result<scx_make::Made<LoftFaces>, LoftError> {
    match loft_rails(
        sections,
        &Loft::new(),
        rails,
        RailFit::Scale,
        tol(tolerance),
        &mut PlainCx::new().cx(&fine()),
    ) {
        Ok(m) => Ok(m),
        Err(MakeError::Loft(e)) => Err(e),
        Err(other) => panic!("not a loft error: {other:?}"),
    }
}

fn assert_valid(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

/// Every span's bound is proved within `tol` (else the loft is refused at the cap).
fn assert_certified(m: &scx_make::Made<LoftFaces>, rails: usize, tol: f64) {
    let cert = &m.faces.certificate;
    assert_eq!(cert.spans.len(), rails * (cert.wires - 1));
    for s in &cert.spans {
        let SpanBound::Bounded(b) = s.bound else {
            panic!("unbounded span {:?}", s.wires);
        };
        assert!(
            b.mm() <= tol,
            "rail {} span {:?}: {}",
            s.rail,
            s.wires,
            b.mm()
        );
    }
}

/// The largest distance from `samples + 1` points along `rail` to the walls of `m`.
fn sampled_off(m: &scx_make::Made<LoftFaces>, rail: &NurbsCurve<3>, samples: u32) -> f64 {
    let mut worst = 0.0_f64;
    for i in 0..=samples {
        let t = f64::from(i) / f64::from(samples);
        let q = Point3::from_array(rail.point(t, Approach::Above).unwrap());
        let d = m
            .faces
            .walls
            .iter()
            .map(|&f| {
                let s = m.body.face(f).unwrap().surface();
                s.invert(q, None, None, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
                    .foot()
                    .distance
            })
            .fold(f64::INFINITY, f64::min);
        worst = worst.max(d);
    }
    worst
}

// `tests/loft_rails.rs:147`: squares of half-sides 5 and 10, ten apart, on the straight rail
// through their first corners: every station is the frustum's row, so the loft is the
// frustum (volume h (A1 + A2 + sqrt(A1 A2)) / 3) and the rail is on its skin.
#[test]
fn one_straight_rail_tapering_similar_squares_gives_the_frustum() {
    let sections = [
        Section::new(level(0.0), square(5.0)),
        Section::new(level(10.0), square(10.0)),
    ];
    let rail = bezier(vec![[-5.0, -5.0, 0.0], [-10.0, -10.0, 10.0]]);
    let m = railed(&sections, core::slice::from_ref(&rail), 1e-6).unwrap();
    assert_valid(&m.body);
    assert_certified(&m, 1, 1e-6);
    assert_eq!(m.faces.certificate.wires, 2);
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let v = mass(
        &m.body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume;
    let want = 10.0 * (100.0 + 400.0 + 200.0) / 3.0;
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
    let off = sampled_off(&m, &rail, 50);
    assert!(off <= 1e-9, "{off}");
}

// `tests/loft_rails.rs:454`: squares of half-side 1, ten apart, each corner's rail the
// parabola bulging out through (1.5 x, 1.5 y, 5): the plain loft's straight corner lines are
// 0.5 sqrt 2 from the rails' middles; the railed loft is certified within 1e-3 of each and
// passes within it sampled.
#[test]
fn four_rails_bulge_the_sides_of_a_square_loft_through_their_bulges() {
    let sections = [
        Section::new(level(0.0), square(1.0)),
        Section::new(level(10.0), square(1.0)),
    ];
    let corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    // the quadratic through (x, y, 0), (1.5 x, 1.5 y, 5), (x, y, 10)
    let rails: Vec<NurbsCurve<3>> = corners
        .iter()
        .map(|&(x, y)| bezier(vec![[x, y, 0.0], [2.0 * x, 2.0 * y, 5.0], [x, y, 10.0]]))
        .collect();
    let m = railed(&sections, &rails, 1e-3).unwrap();
    assert_valid(&m.body);
    assert_certified(&m, 4, 1e-3);
    for rail in &rails {
        let off = sampled_off(&m, rail, 50);
        assert!(off <= 1e-3, "{off}");
    }
}

// `tests/loft_rails.rs:498`: circles of radii 5 and 10, ten apart, six straight rails from
// the lower circle's points at every sixth of a turn to the points above them on the upper:
// the rails lie on the cone through the circles, so the loft is that cone's wall and each
// rail is certified and sampled on it within 1e-6.
#[test]
fn six_rails_round_a_circle_to_circle_frustum_stay_on_the_skin() {
    let sections = [
        Section::new(level(0.0), circle(5.0)),
        Section::new(level(10.0), circle(10.0)),
    ];
    let rails: Vec<NurbsCurve<3>> = (0..6_u32)
        .map(|i| {
            let a = core::f64::consts::TAU * f64::from(i) / 6.0;
            let (s, c) = fmath::sin_cos(a);
            bezier(vec![[5.0 * c, 5.0 * s, 0.0], [10.0 * c, 10.0 * s, 10.0]])
        })
        .collect();
    let m = railed(&sections, &rails, 1e-6).unwrap();
    assert_valid(&m.body);
    assert_certified(&m, 6, 1e-6);
    for rail in &rails {
        let off = sampled_off(&m, rail, 50);
        assert!(off <= 1e-6, "{off}");
    }
    // The cone: every sampled point of the walls is at the radius 5 + z / 2.
    for &f in &m.faces.walls {
        let scx_surface::Surface::Nurbs(s) = m.body.face(f).unwrap().surface() else {
            panic!("not a NURBS wall");
        };
        let d = s.domain();
        for i in 0..=8 {
            for j in 0..=8 {
                let u = d.x_min() + (d.x_max() - d.x_min()) * f64::from(i) / 8.0;
                let v = d.y_min() + (d.y_max() - d.y_min()) * f64::from(j) / 8.0;
                let p = s.point([u, v], [Approach::Above; 2]).unwrap();
                let r = fmath::hypot(p[0], p[1]);
                assert!((r - (5.0 + p[2] / 2.0)).abs() <= 1e-6, "{p:?}");
            }
        }
    }
}

// `tests/loft_rails.rs:364`: the refusals the loft names.
#[test]
fn malformed_rail_lofts_are_refused() {
    let sections = [
        Section::new(level(0.0), square(1.0)),
        Section::new(level(5.0), square(1.0)),
    ];
    let rail = bezier(vec![[-1.0, -1.0, 0.0], [-1.0, -1.0, 5.0]]);
    let second = bezier(vec![[1.0, -1.0, 0.0], [1.0, -1.0, 5.0]]);
    let away = bezier(vec![[0.5, 3.0, 0.0], [0.5, 3.0, 5.0]]);
    let short = bezier(vec![[-1.0, -1.0, 0.0], [-1.0, -1.0, 2.0]]);
    let refused =
        |rails: &[NurbsCurve<3>], tolerance: f64| railed(&sections, rails, tolerance).unwrap_err();
    // a tolerance below the resolution
    let e = refused(core::slice::from_ref(&rail), 1e-12);
    assert!(
        matches!(e, LoftError::Refused(LoftRefusal::Tolerance { .. })),
        "{e:?}"
    );
    // no rail, seventeen rails
    for count in [0, MAX_RAILS + 1] {
        let rails = vec![rail.clone(); count];
        let e = refused(&rails, 1e-6);
        assert_eq!(e, LoftError::Refused(LoftRefusal::Rails { count }));
        assert_eq!(e.name(), "loft_rail_count");
    }
    // two rails, and three, at one point of the sections
    for count in [2, 3] {
        let e = refused(&vec![rail.clone(); count], 1e-6);
        assert_eq!(e, LoftError::Refused(LoftRefusal::RailsMeet { section: 0 }));
    }
    // a rail crossing a section's plane away from it, alone and among three
    let e = refused(core::slice::from_ref(&away), 1e-6);
    assert_eq!(
        e,
        LoftError::Refused(LoftRefusal::OffSection {
            rail: 0,
            section: 0
        })
    );
    let e = refused(&[rail.clone(), second, away], 1e-6);
    assert_eq!(
        e,
        LoftError::Refused(LoftRefusal::OffSection {
            rail: 2,
            section: 0
        })
    );
    // a rail that stops short of the last section
    let e = refused(&[short], 1e-6);
    assert!(
        matches!(
            e,
            LoftError::Refused(LoftRefusal::RailCrossing {
                rail: 0,
                at: WireAt::Section(1),
                ..
            })
        ),
        "{e:?}"
    );
    assert_eq!(e.name(), "loft_rail_crossing");
}

// `PF2320`: the frustum's rail started `d` outside the lower square's corner, along x
// (past the resolution, 1e-7, within the tolerance), is held through the corner and the move
// reported; past the tolerance it is refused. The skin runs through both squares' corners.
#[test]
fn a_rail_a_hair_off_a_section_is_held_through_it_and_reported() {
    let sections = [
        Section::new(level(0.0), square(5.0)),
        Section::new(level(10.0), square(10.0)),
    ];
    let rail = |d: f64| bezier(vec![[-5.0 - d, -5.0, 0.0], [-10.0, -10.0, 10.0]]);
    let tol = 1e-3;
    let d = 4.1e-5;
    let m = railed(&sections, &[rail(d)], tol).unwrap();
    assert_valid(&m.body);
    assert_certified(&m, 1, tol);
    let held = &m.faces.certificate.held;
    assert_eq!(held.len(), 1, "{held:?}");
    assert_eq!((held[0].rail, held[0].section), (0, 0));
    assert!((held[0].moved - d).abs() <= 1e-12, "{held:?}");
    let off = sampled_off(&m, &rail(d), 50);
    assert!(off <= tol, "{off}");
    // On the corner and within the resolution: nothing held.
    for d in [0.0, 5e-8] {
        let m = railed(&sections, &[rail(d)], tol).unwrap();
        assert!(m.faces.certificate.held.is_empty(), "{d}");
    }
    // Past the tolerance: refused.
    assert_eq!(
        railed(&sections, &[rail(2e-3)], tol).unwrap_err(),
        LoftError::Refused(LoftRefusal::OffSection {
            rail: 0,
            section: 0
        })
    );
}
