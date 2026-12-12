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
use scx_make::RailFit;
use scx_make::loft::{
    Loft, LoftError, LoftFaces, LoftRefusal, MAX_RAILS, Section, WireAt, loft_rails,
    loft_rails_to_point,
};
use scx_make::{Made, MakeError};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::Surface;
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
) -> Result<Made<LoftFaces>, LoftError> {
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
fn assert_certified(m: &Made<LoftFaces>, rails: usize, tol: f64) {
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
fn sampled_off(m: &Made<LoftFaces>, rail: &NurbsCurve<3>, samples: u32) -> f64 {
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
        let Surface::Nurbs(s) = m.body.face(f).unwrap().surface() else {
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

/// The natural cubic through `points` as one B-spline on `[0, 1]`: its Bezier pieces joined,
/// knots at the chord-length parameters over the whole length, each inner one three times
/// (the pin test's `natural`).
fn natural(points: &[[f64; 3]]) -> NurbsCurve<3> {
    let p: Vec<Point3> = points.iter().map(|&q| Point3::from_array(q)).collect();
    let n = p.len() - 1;
    let h: Vec<f64> = p.windows(2).map(|w| w[0].distance(w[1])).collect();
    // second derivatives (0 at both ends) by the tridiagonal system
    let mut m = vec![Vec3::new(0.0, 0.0, 0.0); n + 1];
    let size = n - 1;
    let mut diag: Vec<f64> = (1..n).map(|i| 2.0 * (h[i - 1] + h[i])).collect();
    let mut rhs: Vec<Vec3> = (1..n)
        .map(|i| ((p[i + 1] - p[i]) * (1.0 / h[i]) - (p[i] - p[i - 1]) * (1.0 / h[i - 1])) * 6.0)
        .collect();
    for i in 1..size {
        let w = h[i] / diag[i - 1];
        diag[i] -= w * h[i];
        rhs[i] = rhs[i] - rhs[i - 1] * w;
    }
    m[size] = rhs[size - 1] * (1.0 / diag[size - 1]);
    for i in (0..size - 1).rev() {
        m[i + 1] = (rhs[i] - m[i + 2] * h[i + 1]) * (1.0 / diag[i]);
    }
    let total: f64 = h.iter().sum();
    let mut controls = vec![p[0].to_array()];
    let mut knots = vec![0.0; 4];
    let mut t = 0.0;
    for i in 0..n {
        let (p0, p3, hi) = (p[i], p[i + 1], h[i]);
        let chord = (p3 - p0) * (1.0 / hi);
        let d0 = chord - (m[i] * 2.0 + m[i + 1]) * (hi / 6.0);
        let d1 = chord + (m[i] + m[i + 1] * 2.0) * (hi / 6.0);
        controls.extend([
            (p0 + d0 * (hi / 3.0)).to_array(),
            (p3 - d1 * (hi / 3.0)).to_array(),
            p3.to_array(),
        ]);
        t += hi;
        let at = if i + 1 == n { 1.0 } else { t / total };
        knots.extend([at; 3]);
    }
    knots.push(1.0);
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), controls, None).unwrap()
}

// `tests/loft_rails.rs` `a_fuselage_of_one_curve_ellipses_follows_a_rail_beside_its_seam`
// (solidcore#27346, #25084): the fuselage of SolidCraft's four-rail shell test with each
// section one closed ellipse starting at the end of its axis along y. Four natural cubic
// rails along the top, the bottom and both sides; the side rail at +y runs through the first
// ellipse's start and a little round from the others' (about 7 and 30 degrees), so it runs
// beside the seam of the loft's one closed wall. Each guided span is certified within the
// tolerance, the skin sampled along each rail is within it, and the capped loft is a solid.
#[test]
fn a_fuselage_of_one_curve_ellipses_follows_a_rail_beside_its_seam() {
    let at = [
        (30.0, 0.0, 22.0, 20.0),
        (150.0, 5.0, 40.0, 40.0),
        (380.0, 5.0, 10.0, 10.0),
    ];
    let sections: Vec<Section> = at
        .iter()
        .map(|&(x, z, a, b)| {
            let plane = Frame::new(
                Point3::new(x, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            )
            .unwrap();
            let centre = Point2::new(0.0, z);
            // A circle is one closed segment; a whole ellipse is two arcs here, from the end
            // of its axis along y round to the other end and back.
            let segments = if a == b {
                vec![Segment::circle(centre, a, Sense::Forward)]
            } else {
                let (start, half) = (Point2::new(a, z), Point2::new(-a, z));
                let arc = |from, to| {
                    let major = scx_num::vector2d::Vec2::new(a, 0.0);
                    Segment::ellipse(centre, major, b / a, [from, to], Sense::Forward)
                };
                vec![arc(start, half), arc(half, start)]
            };
            Section::new(plane, segments)
        })
        .collect();
    let rails = [
        natural(&[
            [30.0, 0.0, 20.0],
            [80.0, 0.0, 42.0],
            [150.0, 0.0, 45.0],
            [260.0, 0.0, 35.0],
            [380.0, 0.0, 15.0],
        ]),
        natural(&[
            [30.0, 0.0, -20.0],
            [90.0, 0.0, -38.0],
            [150.0, 0.0, -35.0],
            [270.0, 0.0, -15.0],
            [380.0, 0.0, -5.0],
        ]),
        natural(&[
            [30.0, 22.0, 0.0],
            [90.0, 40.0, 0.0],
            [150.0, 39.686_269_665_968_86, 0.0],
            [260.0, 26.0, 0.0],
            [380.0, 8.660_254_037_844_386, 0.0],
        ]),
        natural(&[
            [30.0, -22.0, 0.0],
            [90.0, -40.0, 0.0],
            [150.0, -39.686_269_665_968_86, 0.0],
            [260.0, -26.0, 0.0],
            [380.0, -8.660_254_037_844_386, 0.0],
        ]),
    ];
    let tol = 0.05;
    let m = railed(&sections, &rails, tol).unwrap();
    // scx has no whole ellipse of one segment: each section is two half-ellipses, so two walls
    // where the pin's one curve makes one.
    assert_eq!(m.faces.walls.len(), 2);
    assert_valid(&m.body);
    assert_certified(&m, 4, tol);
    for rail in &rails {
        let off = sampled_off(&m, rail, 50);
        assert!(off <= tol, "{off}");
    }
    let d = fine();
    let report = scx_check::check(
        &m.body,
        &mut PlainCx::new().cx(&d),
        scx_check::Scope::Import,
    )
    .unwrap();
    assert!(report.is_clean(), "{report:?}");
    assert_eq!(report.class, scx_check::Class::Solid);
}

/// The rational quadratic quarter arc from `a` round the corner `c` to `b`.
fn quarter(a: [f64; 3], c: [f64; 3], b: [f64; 3]) -> NurbsCurve<3> {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![a, c, b],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap()
}

/// The polyline through `n + 1` points evenly round the quarter circle about `(75, 0, 0)` in
/// the plane `y = 0` of radius `r`, from `(75 - r, 0, 0)` to `(75, 0, r)`.
fn quarter_polyline(r: f64, n: usize) -> NurbsCurve<3> {
    let points: Vec<[f64; 3]> = (0..=n)
        .map(|i| {
            let a = core::f64::consts::FRAC_PI_2 * i as f64 / n as f64;
            [75.0 - r * fmath::cos(a), 0.0, r * fmath::sin(a)]
        })
        .collect();
    let mut knots = vec![0.0; 2];
    knots.extend((1..n).map(|i| i as f64 / n as f64));
    knots.extend([1.0; 2]);
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap()
}

// PF2724 (SolidCraft's railed-loft shells; the pin's SolidCraft adapter faces the normals as
// here, #12031): a circle of radius 25 bent a quarter turn about the axis through (75, 0, 0)
// along y, between its two sections, on rails round the outside (radius 100) and the inside
// (radius 50) of the bend. The far section's plane is square to the near one's, its normal
// along x give or take a rounding residue of either sign, or facing back along -x (its sketch
// drawn the other way). Each rail crosses the middle station's plane once: the plane square
// to the sections' normals turned half way, (1, 0, 1) / sqrt 2. The residue's sign used to
// turn the far normal back to -x, and the station's plane with it to (-1, 0, 1) / sqrt 2,
// which the outer rail crosses twice: the loft was refused `RailCrossing { Twice }`.
//
// Each build is checked, certified within its tolerance and on its rails (sampled); every
// facing gives the same body (volume to 1e-9). The loft has no closed form (its stations are
// the seam-matched plain loft's rows, scaled between the rails, not the torus's circles), so
// the rails' two forms, the arcs and SolidCraft's polylines of 75 and 31 spans, are held to
// one volume within their tolerances' worth (1e-3 relative). The polylines' kinks need
// SolidCraft's tolerance, 1e-4 of the loft's size (150): at 1e-3 their stations stop at the
// cap (`RailPastStationCap`, as the pin's do).
#[test]
fn a_quarter_bend_on_rails_builds_whichever_way_its_far_section_faces() {
    let residue = fmath::cos(core::f64::consts::FRAC_PI_2);
    let far = |z: Vec3, x: Vec3| {
        Section::new(
            Frame::new(Point3::new(75.0, 0.0, 75.0), z, x).unwrap(),
            circle(25.0),
        )
    };
    let facings = [
        far(Vec3::new(1.0, 0.0, -residue), Vec3::new(0.0, 1.0, 0.0)),
        far(Vec3::new(1.0, 0.0, residue), Vec3::new(0.0, 1.0, 0.0)),
        far(Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)),
        far(Vec3::new(-1.0, 0.0, 0.0), Vec3::new(0.0, -1.0, 0.0)),
    ];
    let rail_sets = [
        (
            vec![
                quarter([-25.0, 0.0, 0.0], [-25.0, 0.0, 100.0], [75.0, 0.0, 100.0]),
                quarter([25.0, 0.0, 0.0], [25.0, 0.0, 50.0], [75.0, 0.0, 50.0]),
            ],
            1e-3,
        ),
        (
            vec![quarter_polyline(100.0, 75), quarter_polyline(50.0, 31)],
            1.5e-2,
        ),
    ];
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::ORIGIN);
    let mut volumes = Vec::new();
    for (rails, tol) in &rail_sets {
        let first = volumes.len();
        for section in &facings {
            let sections = [Section::new(level(0.0), circle(25.0)), section.clone()];
            let m = railed(&sections, rails, *tol).unwrap();
            assert_valid(&m.body);
            assert_certified(&m, 2, *tol);
            for rail in rails {
                let off = sampled_off(&m, rail, 40);
                assert!(off <= *tol, "{off}");
            }
            let v = mass(
                &m.body,
                &spec,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .volume;
            volumes.push(v);
        }
        for v in &volumes[first..] {
            assert!((v - volumes[first]).abs() <= 1e-9 * v, "{volumes:?}");
        }
    }
    let (arcs, polylines) = (volumes[0], volumes[facings.len()]);
    assert!((arcs - polylines).abs() <= 1e-3 * arcs, "{volumes:?}");
}

// SolidCraft PR #29456 (after the pin): a side a rail runs in keeps its plane. Ported from
// that PR's `tests/loft_rails.rs`; the half nose's box is the engine test's
// (`a_half_nose_lofted_along_rails_joins_its_mirror_image_on_x_0`).

/// [`loft_rails`] by `fit`, built (the side-plane tests, SolidCraft PR #29456).
fn kept(
    sections: &[Section],
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    within: f64,
) -> Made<LoftFaces> {
    match loft_rails(
        sections,
        &Loft::new(),
        rails,
        fit,
        tol(within),
        &mut PlainCx::new().cx(&fine()),
    ) {
        Ok(m) => m,
        Err(e) => panic!("{e:?}"),
    }
}

/// The section plane `y = y`, its `x` along world x and its `y` down world z (SolidCraft's XZ
/// sketch).
fn at_y(y: f64) -> Frame {
    Frame::new(Point3::new(0.0, y, 0.0), Vec3::Y, Vec3::X).unwrap()
}

/// The straight rail from `a` to `b`.
fn straight(a: Point3, b: Point3) -> NurbsCurve<3> {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsCurve::new(knots, vec![a.to_array(), b.to_array()], None).unwrap()
}

/// The walls that are planes, each its unit normal and its height along it.
fn plane_walls(m: &Made<LoftFaces>) -> Vec<(Vec3, f64)> {
    m.faces
        .walls
        .iter()
        .filter_map(|&f| match m.body.face(f).unwrap().surface() {
            Surface::Plane(pl) => {
                let n: Vec3 = *pl.frame().z();
                Some((n, n.dot(pl.frame().origin() - Point3::ORIGIN)))
            }
            _ => None,
        })
        .collect()
}

/// Whether a plane wall lies on `axis . x = at`.
fn on(planes: &[(Vec3, f64)], axis: Vec3, at: f64) -> bool {
    planes
        .iter()
        .any(|&(n, h)| n.cross(axis).length() <= 1e-12 && (h - at * n.dot(axis)).abs() <= 1e-9)
}

/// The least and greatest `x` and `z` of the walls' control points and plane walls' corners
/// (the body lies in their hull).
fn reach(b: &Brep) -> ([f64; 2], [f64; 2]) {
    let (mut x, mut z) = (
        [f64::INFINITY, f64::NEG_INFINITY],
        [f64::INFINITY, f64::NEG_INFINITY],
    );
    let mut take = |p: [f64; 3]| {
        x = [x[0].min(p[0]), x[1].max(p[0])];
        z = [z[0].min(p[2]), z[1].max(p[2])];
    };
    for f in b.faces() {
        match f.surface() {
            Surface::Nurbs(s) => s.points().points().iter().for_each(|&p| take(p)),
            _ => f.uses().for_each(|u| take(u.start().point().to_array())),
        }
    }
    (x, z)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The half nose of SolidCraft's issue: six sections on the planes y = 0 ... 128, each a line
/// along its flat bottom (z = 10), a cubic over its top and a line down its inner side on
/// x = 0, its sections' widths and heights `(y, w, h)`.
fn half_nose() -> (Vec<Section>, [NurbsCurve<3>; 2]) {
    let at = [
        (0.0, 21.0, 40.0),
        (30.0, 19.5, 39.0),
        (60.0, 16.5, 36.0),
        (90.0, 12.5, 31.0),
        (115.0, 8.5, 23.0),
        (128.0, 5.5, 18.0),
    ];
    let p = Point2::new;
    let sections = at
        .iter()
        .map(|&(y, w, h)| {
            let over = Segment::cubic(
                p(w, -10.0),
                p(w, -10.0 - 0.55 * (h - 10.0)),
                p(0.55 * w, -h),
                p(0.0, -h),
            );
            Section::new(
                at_y(y),
                vec![
                    Segment::line(p(0.0, -10.0), p(w, -10.0)),
                    over,
                    Segment::line(p(0.0, -h), p(0.0, -10.0)),
                ],
            )
        })
        .collect();
    let top: Vec<[f64; 3]> = at.iter().map(|&(y, _, h)| [0.0, y, h]).collect();
    let side: Vec<[f64; 3]> = at.iter().map(|&(y, w, _)| [w, y, 10.0]).collect();
    (sections, [natural(&top), natural(&side)])
}

/// PR #29456's `a_half_nose_along_two_rails_keeps_its_symmetry_plane_and_its_flat_bottom` and
/// the engine test's box: the plain loft keeps both columns of lines in their planes and each
/// rail lies in one, so every station is sized along x and z and not turned. The inner side
/// stays on x = 0 and the bottom on z = 10, and both are plane walls; turned about the loft's
/// direction the inner side reached x = -0.0368 (SolidCraft's report; -0.0395 in the PR's).
#[test]
fn a_half_nose_along_two_rails_keeps_its_symmetry_plane_and_its_flat_bottom() {
    let (sections, rails) = half_nose();
    for fit in [RailFit::Scale, RailFit::Stretch] {
        let m = kept(&sections, &rails, fit, 1e-3);
        let planes = plane_walls(&m);
        assert!(
            on(&planes, Vec3::X, 0.0),
            "{fit:?}: no inner wall on x = 0: {planes:?}"
        );
        assert!(
            on(&planes, Vec3::Z, 10.0),
            "{fit:?}: no bottom wall on z = 10: {planes:?}"
        );
        assert_eq!(planes.len(), 2, "{fit:?}: {planes:?}");
        let (x, z) = reach(&m.body);
        assert!(x[0].abs() <= 1e-9, "{fit:?}: the half reaches x = {}", x[0]);
        assert!(
            (z[0] - 10.0).abs() <= 1e-9,
            "{fit:?}: the bottom reaches z = {}",
            z[0]
        );
        assert!(volume(&m.body) > 0.0);
    }
}

/// The half disc of radius `r` on the plane y = `y`, its flat side on x = 0: the half circle
/// from (0, y, -r) over (r, y, 0) to (0, y, r) and the line back down.
fn half_disc(y: f64, r: f64) -> Section {
    let p = Point2::new;
    Section::new(
        at_y(y),
        vec![
            Segment::arc(p(0.0, 0.0), p(0.0, r), p(0.0, -r), Sense::Reversed),
            Segment::line(p(0.0, -r), p(0.0, r)),
        ],
    )
}

/// PR #29456's `a_half_frustum_along_two_straight_rails_is_exact`: half discs of radius 10
/// (y = 0) and 5 (y = 30), along straight rails over the flat side's top edge (in x = 0) and
/// along the rim at z = 0. The side in x = 0 is kept, every station is the frustum's half disc,
/// and the loft is the half frustum, `pi h (R1^2 + R1 R2 + R2^2) / 6 = 875 pi`, its flat side
/// a plane on x = 0.
#[test]
fn a_half_frustum_along_two_straight_rails_is_exact() {
    let sections = [half_disc(0.0, 10.0), half_disc(30.0, 5.0)];
    let rails = [
        straight(Point3::new(0.0, 0.0, 10.0), Point3::new(0.0, 30.0, 5.0)),
        straight(Point3::new(10.0, 0.0, 0.0), Point3::new(5.0, 30.0, 0.0)),
    ];
    let m = kept(&sections, &rails, RailFit::Scale, 1e-6);
    let want = 875.0 * core::f64::consts::PI;
    let v = volume(&m.body);
    assert!((v - want).abs() <= 1e-9 * want, "volume {v} vs {want}");
    assert!(on(&plane_walls(&m), Vec3::X, 0.0), "no flat side on x = 0");
    let (x, _) = reach(&m.body);
    assert!(x[0].abs() <= 1e-12, "{}", x[0]);
}

/// The polyline through `points` as a degree-1 curve, its knots the points' indices.
fn polyline(points: &[[f64; 3]]) -> NurbsCurve<3> {
    let n = points.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64));
    knots.push((n - 1) as f64);
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None).unwrap()
}

/// The closed polygon through `points`, in order.
fn polygon(points: &[(f64, f64)]) -> Vec<Segment> {
    let n = points.len();
    (0..n)
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % n]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect()
}

fn to_point(
    section: &[Segment],
    apex: Point3,
    rails: &[NurbsCurve<3>],
    tolerance: f64,
) -> Result<Made<LoftFaces>, LoftError> {
    match loft_rails_to_point(
        &Section::new(level(0.0), section.to_vec()),
        apex,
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

fn volume_of(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// Whether `e` is the warp's fold refusal between the rails `pair` (either order).
fn folds(e: &LoftError, pair: Option<[usize; 2]>) -> bool {
    match e {
        LoftError::Refused(LoftRefusal::StationFolds { at, rails, .. }) => {
            (0.0..=1.0).contains(at)
                && pair.is_none_or(|[a, b]| *rails == [a, b] || *rails == [b, a])
        }
        _ => false,
    }
}

// `PF3317` (helix-review-1): rails that cross between the section and the apex fold the warped
// stations. Two opposite corners' rails meet on the axis at z = 10 and swap sides above it, so
// the stations above turn inside out (main built it, volume the signed 1500 - 500); two
// neighbours swap sides, so the stations above are bowties. Each is refused by name before
// the warp, with no body.
#[test]
fn rails_that_cross_on_to_the_apex_refuse_the_folded_station() {
    let apex = Point3::new(0.0, 0.0, 30.0);
    let straight = |x: f64, y: f64| polyline(&[[10.0 * x, 10.0 * y, 0.0], [0.0, 0.0, 30.0]]);
    // through the axis at z = 10, on to the far side and back to the apex
    let across = |x: f64, y: f64| {
        polyline(&[
            [10.0 * x, 10.0 * y, 0.0],
            [0.0, 0.0, 10.0],
            [-5.0 * x, -5.0 * y, 20.0],
            [0.0, 0.0, 30.0],
        ])
    };
    let e = to_point(
        &square(10.0),
        apex,
        &[
            across(-1.0, -1.0),
            straight(1.0, -1.0),
            across(1.0, 1.0),
            straight(-1.0, 1.0),
        ],
        2e-3,
    )
    .unwrap_err();
    assert!(folds(&e, None), "{e:?}");
    assert_eq!(e.name(), "loft_station_folds");
    // neighbours swapping sides: they meet at (0, 6.7, 13.3)
    let swap = |x: f64| {
        polyline(&[
            [10.0 * x, -10.0, 0.0],
            [-5.0 * x, -5.0, 20.0],
            [0.0, 0.0, 30.0],
        ])
    };
    let e = to_point(
        &square(10.0),
        apex,
        &[
            swap(-1.0),
            swap(1.0),
            straight(1.0, 1.0),
            straight(-1.0, 1.0),
        ],
        2e-3,
    )
    .unwrap_err();
    assert!(folds(&e, None), "{e:?}");
}

// `PF3317` on `loft_rails` (three or more rails between two sections): rails that leave and
// reach each section at their own corners but swap sides between, two opposite ones bowing
// past the axis (quadratics whose middles, at z = 20, are at the other's side), turn the
// middle stations inside out: refused by name. Rails whose places move round the sections
// are another matter: two diagonals of the front wall cross on it, and the box is the loft
// they guide (built, its volume 16000, as main); opposite corners' straight rails through
// the axis stay main's RailsInLine (the middle station's guided points meet).
#[test]
fn rails_that_cross_between_sections_refuse_the_folded_station() {
    let sections = [
        Section::new(level(0.0), square(10.0)),
        Section::new(level(40.0), square(10.0)),
    ];
    let up = |x: f64, y: f64| bezier(vec![[10.0 * x, 10.0 * y, 0.0], [10.0 * x, 10.0 * y, 40.0]]);
    // at z = 20 the quadratic is at (-5 x, -5 y)
    let bow = |x: f64, y: f64| {
        bezier(vec![
            [10.0 * x, 10.0 * y, 0.0],
            [-20.0 * x, -20.0 * y, 20.0],
            [10.0 * x, 10.0 * y, 40.0],
        ])
    };
    let e = railed(
        &sections,
        &[bow(-1.0, -1.0), up(1.0, -1.0), bow(1.0, 1.0), up(-1.0, 1.0)],
        1e-3,
    )
    .unwrap_err();
    assert!(folds(&e, None), "{e:?}");
    assert_eq!(e.name(), "loft_station_folds");
    // the front wall's diagonals: the box
    let swap = |x: f64| bezier(vec![[10.0 * x, -10.0, 0.0], [-10.0 * x, -10.0, 40.0]]);
    let m = railed(
        &sections,
        &[swap(-1.0), swap(1.0), up(1.0, 1.0), up(-1.0, 1.0)],
        1e-3,
    )
    .unwrap();
    assert_valid(&m.body);
    let v = volume_of(&m.body);
    assert!((v - 16000.0).abs() <= 1e-6 * 16000.0, "{v}");
    let over = |x: f64, y: f64| {
        bezier(vec![
            [10.0 * x, 10.0 * y, 0.0],
            [-10.0 * x, -10.0 * y, 40.0],
        ])
    };
    let e = railed(
        &sections,
        &[
            over(-1.0, -1.0),
            up(1.0, -1.0),
            over(1.0, 1.0),
            up(-1.0, 1.0),
        ],
        1e-3,
    )
    .unwrap_err();
    assert_eq!(e, LoftError::Refused(LoftRefusal::RailsInLine { span: 0 }));
}

// `PF3317`'s built side (helix-review-1's probes): rails that do not cross keep building, the
// stations' shapes kept, concave ones too. A five-point star (outer 10, inner 4) on straight
// rails at all ten corners to the apex 30 above: `A h / 3`, `A = 5 R r sin(pi / 5)`; an L
// with a rail at its reflex corner, `400 x 30 / 3`; sixteen rails round a circle of 20, the
// cone `4000 pi`.
#[test]
fn rails_that_keep_their_order_still_build_concave_stations() {
    let apex = Point3::new(0.0, 0.0, 30.0);
    let to_apex = |(x, y): (f64, f64)| polyline(&[[x, y, 0.0], [0.0, 0.0, 30.0]]);
    let star: Vec<(f64, f64)> = (0..10_u32)
        .map(|i| {
            let r = if i % 2 == 0 { 10.0 } else { 4.0 };
            let (s, c) = fmath::sin_cos(core::f64::consts::PI * f64::from(i) / 5.0);
            (r * c, r * s)
        })
        .collect();
    let rails: Vec<NurbsCurve<3>> = star.iter().copied().map(to_apex).collect();
    let m = to_point(&polygon(&star), apex, &rails, 2e-3).unwrap();
    assert_valid(&m.body);
    let area = 5.0 * 10.0 * 4.0 * fmath::sin(core::f64::consts::PI / 5.0);
    let (v, want) = (volume_of(&m.body), area * 10.0);
    assert!((v - want).abs() <= 1e-6 * want, "star {v} vs {want}");
    // the L (area 400), its reflex corner under the apex carrying a rail
    let l = [
        (-10.0, -10.0),
        (20.0, -10.0),
        (20.0, 0.0),
        (0.0, 0.0),
        (0.0, 10.0),
        (-10.0, 10.0),
    ];
    let rails: Vec<NurbsCurve<3>> = [l[0], l[1], l[3], l[5]]
        .into_iter()
        .map(|(x, y)| polyline(&[[x, y, 0.0], [0.0, 0.0, 30.0]]))
        .collect();
    let m = to_point(&polygon(&l), apex, &rails, 2e-3).unwrap();
    assert_valid(&m.body);
    let (v, want) = (volume_of(&m.body), 4000.0);
    assert!((v - want).abs() <= 1e-6 * want, "L {v} vs {want}");
    // sixteen rails round the circle: the cone
    let rails: Vec<NurbsCurve<3>> = (0..16_u32)
        .map(|i| {
            let (s, c) = fmath::sin_cos(core::f64::consts::TAU * f64::from(i) / 16.0);
            to_apex((20.0 * c, 20.0 * s))
        })
        .collect();
    let m = to_point(&circle(20.0), apex, &rails, 2e-3).unwrap();
    assert_valid(&m.body);
    let (v, want) = (volume_of(&m.body), 4000.0 * core::f64::consts::PI);
    assert!((v - want).abs() <= 1e-6 * want, "cone {v} vs {want}");
}

// helix-review-1's two odd causes: a rail ending 0.5 off the apex is refused as missing it
// (it read RailsTooClose); one ending 1e-3 off (past the resolution, within the tolerance) is
// held through the apex and the move recorded (it built with nothing held).
#[test]
fn a_rail_off_the_apex_is_held_within_the_tolerance_and_refused_past_it() {
    let apex = Point3::new(0.0, 0.0, 30.0);
    let corner = |x: f64, y: f64, end: [f64; 3]| polyline(&[[10.0 * x, 10.0 * y, 0.0], end]);
    let rails = |d: f64| {
        vec![
            corner(1.0, 1.0, [d, 0.0, 30.0]),
            corner(-1.0, 1.0, [0.0, 0.0, 30.0]),
            corner(-1.0, -1.0, [0.0, 0.0, 30.0]),
            corner(1.0, -1.0, [0.0, 0.0, 30.0]),
        ]
    };
    let e = to_point(&square(10.0), apex, &rails(0.5), 2e-3).unwrap_err();
    assert_eq!(e, LoftError::Refused(LoftRefusal::OffApex { rail: 0 }));
    assert_eq!(e.name(), "loft_rail_off_apex");
    let m = to_point(&square(10.0), apex, &rails(1e-3), 2e-3).unwrap();
    assert_valid(&m.body);
    let held = &m.faces.certificate.held;
    assert_eq!(held.len(), 1, "{held:?}");
    assert_eq!((held[0].rail, held[0].section), (0, 1));
    assert!((held[0].moved - 1e-3).abs() <= 1e-12, "{held:?}");
    let (v, want) = (volume_of(&m.body), 4000.0);
    assert!((v - want).abs() <= 1e-3 * want, "{v} vs {want}");
    // on the apex: nothing held
    let m = to_point(&square(10.0), apex, &rails(0.0), 2e-3).unwrap();
    assert!(m.faces.certificate.held.is_empty());
}
