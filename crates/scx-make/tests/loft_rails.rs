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
use scx_brep::op::{Cx, NoTrace, Outcome, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_make::loft::{
    Guides, Loft, LoftEnd, LoftError, LoftFaces, LoftRefusal, LoftRules, MAX_RAILS, RailNode,
    Section, Wire, WireAt, loft_guided, loft_rails, loft_rails_to_point,
};
use scx_make::{Made, MakeError};
use scx_make::{RailFault, RailFit};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Proofs};
use scx_num::domain::ParamDomain;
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
        &Loft::new(LoftRules::as_saved()),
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
    let whole: Vec<Section> = at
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
            let joins = (0..segments.len()).map(|i| i > 0).collect();
            Section::new(plane, segments).with_joins(joins)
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
    // scx has no whole ellipse of one segment: each section is two half-ellipses. Joined into the
    // one curve they are they make one wall, as the pin's; not joined, two.
    let apart = |s: &Section| Section::new(s.frame, s.segments.clone());
    let halves: Vec<Section> = whole.iter().map(apart).collect();
    for (sections, walls) in [(&whole, 1), (&halves, 2)] {
        let m = railed(sections, &rails, tol).unwrap();
        assert_eq!(m.faces.walls.len(), walls);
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
        &Loft::new(LoftRules::as_saved()),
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
    // PF5455: every span keeps its planes, decided once per span (sampled): the returned
    // result carries the debt, warned and noted, in both modes, and keeps it through the
    // binary and the text record.
    let (m, owed) = railed_owing(&sections, &rails, 1e-3);
    assert!(owed.contains(&scx_num::cert::Owed::KeptSpan), "{owed:?}");
    let kept = Basis::Sampled {
        owed: scx_num::cert::Owed::KeptSpan,
    };
    let doc = fine();
    let limits = scx_record::Limits::default();
    let bytes = scx_record::encode(&m.body).unwrap();
    let back = scx_record::decode(&bytes, &doc, limits).unwrap();
    assert!(back.noted().contains(&kept), "binary: {:?}", back.noted());
    let text = scx_record::write_text(&m.body).unwrap();
    assert!(text.contains("sampled kept_span"), "text record");
    let back = scx_record::read_text(&text, &doc, limits).unwrap();
    assert!(back.noted().contains(&kept), "text: {:?}", back.noted());
}

/// PF5455's plain control: a square lofted up two straight rails along two of its corners
/// keeps its sides in their planes with no kept station on a sampled decision, so the result
/// owes nothing for it.
#[test]
fn a_square_up_straight_corner_rails_owes_no_kept_span() {
    let sections = [
        Section::new(level(0.0), square(1.0)),
        Section::new(level(10.0), square(1.0)),
    ];
    let a = bezier(vec![[1.0, 1.0, 0.0], [1.0, 1.0, 10.0]]);
    let b = bezier(vec![[1.0, -1.0, 0.0], [1.0, -1.0, 10.0]]);
    let (m, owed) = railed_owing(&sections, &[a, b], 1e-3);
    assert!(!owed.contains(&scx_num::cert::Owed::KeptSpan), "{owed:?}");
    let v = volume_of(&m.body);
    assert!((v - 40.0).abs() <= 1e-6 * 40.0, "{v} vs 40");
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

/// The rail from `a` to `b` that bows out by `out` half way.
fn bowed(a: Point3, b: Point3, out: Vec3) -> NurbsCurve<3> {
    let apex = a.midpoint(b) + out * 2.0;
    bezier(vec![a.to_array(), apex.to_array(), b.to_array()])
}

/// The closed profile through `corners` on z = `z`, started at its corner `start`.
fn outline(z: f64, corners: &[Point2], start: usize) -> Section {
    let n = corners.len();
    let side = |i: usize| Segment::line(corners[(start + i) % n], corners[(start + i + 1) % n]);
    Section::new(level(z), (0..n).map(side).collect())
}

/// How far the wall nearest the plane through `at` of normal `n` reaches off it.
fn off_side(m: &Made<LoftFaces>, at: Point3, n: Vec3) -> f64 {
    let off = |f: &scx_brep::FaceId| match m.body.face(*f).unwrap().surface() {
        Surface::Plane(p) => {
            let normal: Vec3 = *p.frame().z();
            (p.frame().origin() - at).dot(n).abs() + normal.cross(n).length() * 40.0
        }
        Surface::Nurbs(s) => (s.points().points().iter())
            .map(|&q| (Point3::from_array(q) - at).dot(n).abs())
            .fold(0.0, f64::max),
        _ => f64::INFINITY,
    };
    m.faces.walls.iter().map(off).fold(f64::INFINITY, f64::min)
}

/// `f` over 0 to 1, by the midpoint rule.
fn integral(f: impl Fn(f64) -> f64) -> f64 {
    let n = 20_000;
    (0..n)
        .map(|i| f((f64::from(i) + 0.5) / f64::from(n)))
        .sum::<f64>()
        / f64::from(n)
}

/// Issue 1498: a plate 40 long and 10 thick whose top falls by `deg` along the loft, its bottom on
/// y = 0, from x = `left` to 10. Each rail bows out by 1: over the bottom's left edge where `left`
/// is not 0 (a half plate's stays on x = 0), and over the top's right edge.
///
/// Truth: every flat side is kept and the rails widen the plate, so its volume is width times
/// thickness over the length. (With the top level, `deg = 0`, it is what the kept move of parallel
/// planes gives too.)
fn plate(left: f64, deg: f64, start: usize, swapped: bool, fit: RailFit) {
    let what = format!("from x {left}, {deg} degrees, corner {start}, {swapped}, {fit:?}");
    let (sin, cos) = fmath::sin_cos(deg.to_radians());
    let high = |z: f64| 10.0 - z * sin / cos;
    let p = Point2::new;
    let section = |z: f64| {
        let h = high(z);
        outline(
            z,
            &[p(left, 0.0), p(10.0, 0.0), p(10.0, h), p(left, h)],
            start,
        )
    };
    let out = if left == 0.0 { 0.0 } else { 1.0 };
    let edge = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let mut rails = vec![
        bowed(edge(left, 0.0, 0.0), edge(left, 0.0, 40.0), Vec3::X * -out),
        bowed(
            edge(10.0, high(0.0), 0.0),
            edge(10.0, high(40.0), 40.0),
            Vec3::X,
        ),
    ];
    if swapped {
        rails.reverse();
    }
    let m = kept(&[section(0.0), section(40.0)], &rails, fit, 1e-4);
    assert_valid(&m.body);
    let mut sides = vec![
        (Point3::ORIGIN, Vec3::Y),
        (Point3::new(0.0, 10.0, 0.0), Vec3::new(0.0, cos, sin)),
    ];
    if left == 0.0 {
        sides.push((Point3::ORIGIN, Vec3::X));
    }
    for (at, n) in sides {
        let off = off_side(&m, at, n);
        assert!(off <= 1e-12, "{what}: {off} off the side of normal {n:?}");
    }
    let wide = |t: f64| 10.0 - left + (1.0 + out) * 4.0 * t * (1.0 - t);
    let truth = 40.0 * integral(|t| wide(t) * high(40.0 * t));
    let v = volume(&m.body);
    assert!((v - truth).abs() <= 1e-5, "{what}: {v} vs {truth}");
}

/// Issue 1498: the sides of a plate that thins along the loft meet in a line that lies in the
/// sections. Sized across that line the sections leaned over instead of widening (8503.546 mm3 came
/// out as 7972.075 at 0.1 degrees).
#[test]
fn a_plate_that_thins_along_the_loft_widens_between_its_flat_sides() {
    for deg in [0.0, 0.1, 1.0, 10.0] {
        for fit in [RailFit::Scale, RailFit::Stretch] {
            plate(-10.0, deg, 0, false, fit);
        }
        for start in 1..4 {
            plate(-10.0, deg, start, start % 2 == 1, RailFit::Scale);
        }
    }
}

/// Issue 1498: half of such a plate has a third flat side, on its mirror plane, and lost all three:
/// each came out up to 1 mm off, and the two halves did not join into one body.
#[test]
fn half_a_plate_that_thins_along_the_loft_keeps_its_three_flat_sides() {
    for deg in [0.0, 0.01, 0.1, 1.0, 10.0] {
        for fit in [RailFit::Scale, RailFit::Stretch] {
            plate(0.0, deg, 0, false, fit);
        }
        for start in 1..4 {
            plate(0.0, deg, start, start % 2 == 1, RailFit::Scale);
        }
    }
}

/// Whether a span keeps its flat sides is read from its stations, and that work is charged: a grant
/// that ends in it ends the loft, and never makes one with its sides turned. The plate of
/// [`plate`] at 1 degree, given each 64th of the work it takes.
#[test]
fn a_plate_short_of_work_is_not_turned_instead() {
    let high = [10.0, 10.0 - 40.0 * fmath::tan(1.0_f64.to_radians())];
    let p = Point2::new;
    let sections = [0, 1].map(|i| {
        let h = high[i];
        let corners = [p(-10.0, 0.0), p(10.0, 0.0), p(10.0, h), p(-10.0, h)];
        outline([0.0, 40.0][i], &corners, 0)
    });
    let at = Point3::new;
    let rails = [
        bowed(at(-10.0, 0.0, 0.0), at(-10.0, 0.0, 40.0), -Vec3::X),
        bowed(at(10.0, high[0], 0.0), at(10.0, high[1], 40.0), Vec3::X),
    ];
    let (doc, within) = (fine(), tol(1e-4));
    let made = |limit: u64| {
        let mut cx = PlainCx::with_budget(limit);
        let fit = RailFit::Scale;
        let m = loft_rails(
            &sections,
            &Loft::new(LoftRules::as_saved()),
            &rails,
            fit,
            within,
            &mut cx.cx(&doc),
        );
        (m, cx.charged())
    };
    let (whole, work) = made(1 << 40);
    let truth = volume(&whole.unwrap().body);
    for i in 0..64 {
        match made(work * i / 64).0 {
            Ok(m) => assert!((volume(&m.body) - truth).abs() <= 1e-9, "{i}"),
            Err(e) => assert!(
                matches!(e, MakeError::Loft(LoftError::Exhausted(_))),
                "{i}: {e:?}"
            ),
        }
    }
}

/// A plate 40 long, 20 wide and 10 thick at z = 0, its bottom on y = 0 and its top falling by 1 degree,
/// whose far end sits `shift` further along x: the loft leans along the line its flat sides meet in.
/// Each rail bows out by 1, one up the bottom's left edge and one up the top's right.
///
/// Truth: both flat sides are kept and the rails widen the plate, so its volume is width times
/// thickness over the length, whatever the shift.
#[test]
fn a_plate_that_thins_widens_between_its_flat_sides_where_the_loft_leans_along_them() {
    let (sin, cos) = fmath::sin_cos(1.0_f64.to_radians());
    let high = |z: f64| 10.0 - z * sin / cos;
    let p = Point2::new;
    let truth = 40.0 * integral(|t| (20.0 + 8.0 * t * (1.0 - t)) * high(40.0 * t));
    // up to and past a loft that leans as far as it is long
    for shift in [1e-6, 1e-3, 5.0, 39.0, 41.0, 60.0] {
        let section = |z: f64| {
            let (l, r) = (shift * z / 40.0 - 10.0, shift * z / 40.0 + 10.0);
            let corners = [p(l, 0.0), p(r, 0.0), p(r, high(z)), p(l, high(z))];
            outline(z, &corners, 0)
        };
        let at = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        let rails = [
            bowed(at(-10.0, 0.0, 0.0), at(shift - 10.0, 0.0, 40.0), -Vec3::X),
            bowed(
                at(10.0, high(0.0), 0.0),
                at(shift + 10.0, high(40.0), 40.0),
                Vec3::X,
            ),
        ];
        for fit in [RailFit::Scale, RailFit::Stretch] {
            let m = kept(&[section(0.0), section(40.0)], &rails, fit, 1e-4);
            assert_valid(&m.body);
            for (at, n) in [
                (Point3::ORIGIN, Vec3::Y),
                (Point3::new(0.0, 10.0, 0.0), Vec3::new(0.0, cos, sin)),
            ] {
                let off = off_side(&m, at, n);
                assert!(off <= 1e-12, "{shift} {fit:?}: {off} off {n:?}");
            }
            let v = volume(&m.body);
            assert!((v - truth).abs() <= 3e-2, "{shift} {fit:?}: {v} vs {truth}");
        }
    }
}

/// A plate 40 long, 20 wide and 10 thick at z = 0, its bottom on y = 0, its top falling by `deg`
/// and its far end `shift` further along x, thinned by its two rails to `least` at the share `at` of its
/// length: one runs up the left edge of its bottom and the other up the right edge of its top, or, as
/// `other`, the left of its top and the right of its bottom. `middle` widens the neck. The loft, and
/// its width at a share.
#[allow(clippy::type_complexity)] // the loft as `loft_rails` gives it, and the width asked
fn necked(
    (deg, shift): (f64, f64),
    (at, middle, least): (f64, f64, f64),
    other: bool,
    proofs: Proofs,
) -> (Result<Made<LoftFaces>, MakeError>, impl Fn(f64) -> f64) {
    // (t - at)^2 times a polynomial that is 1 over it at both ends, as Bernstein coefficients
    let a = [at * at, at * (at - 1.0), (1.0 - at) * (1.0 - at)];
    let b = [1.0 / a[0], middle, 1.0 / a[2]];
    let q = [
        1.0,
        0.5 * (a[0] * b[1] + a[1] * b[0]),
        (a[0] * b[2] + 4.0 * a[1] * b[1] + a[2] * b[0]) / 6.0,
        0.5 * (a[1] * b[2] + a[2] * b[1]),
        1.0,
    ];
    let tan = fmath::tan(deg.to_radians());
    let high = |z: f64| 10.0 - z * tan;
    let section = |z: f64| {
        let (m, h) = (shift * z / 40.0, high(z));
        let (l, r) = (m - 10.0, m + 10.0);
        let p = Point2::new;
        outline(z, &[p(l, 0.0), p(r, 0.0), p(r, h), p(l, h)], 0)
    };
    let rail = |side: f64, top: bool| {
        let pole = |(z, q): (f64, f64)| {
            let wide = least + (20.0 - least) * q;
            [
                shift * z / 40.0 + side * 0.5 * wide,
                if top { high(z) } else { 0.0 },
                z,
            ]
        };
        bezier(
            [0.0, 10.0, 20.0, 30.0, 40.0]
                .into_iter()
                .zip(q)
                .map(pole)
                .collect(),
        )
    };
    let coarse = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let (doc, mut scratch, stop) = (coarse, Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let made = loft_rails(
        &[section(0.0), section(40.0)],
        &Loft::new(LoftRules::as_saved()),
        &[rail(-1.0, other), rail(1.0, !other)],
        RailFit::Scale,
        tol(1e-3),
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    );
    let wide = move |t: f64| {
        let s = 1.0 - t;
        let c = [1.0, 4.0, 6.0, 4.0, 1.0];
        let q: f64 = (0..5)
            .map(|i| c[i] * q[i] * fmath::powi(t, i as i32) * fmath::powi(s, 4 - i as i32))
            .sum();
        least + (20.0 - least) * q
    };
    (made, wide)
}

/// The x of a wall of a loft along z at the height `z`, halfway across it.
fn wall_x(m: &Made<LoftFaces>, wall: usize, z: f64) -> f64 {
    let face = m.body.face(m.faces.walls[wall]).unwrap();
    let Surface::Nurbs(s) = face.surface() else {
        panic!("wall {wall} is flat");
    };
    let d = s.domain();
    let at = |u: f64, v: f64| {
        let uv = [
            d.x_min() + u * (d.x_max() - d.x_min()),
            d.y_min() + v * (d.y_max() - d.y_min()),
        ];
        Point3::from_array(s.point(uv, [Approach::Above; 2]).unwrap())
    };
    let along_v = (at(0.5, 1.0).z - at(0.5, 0.0).z).abs() > (at(1.0, 0.5).z - at(0.0, 0.5).z).abs();
    let point = |t: f64| if along_v { at(0.5, t) } else { at(t, 0.5) };
    let up = point(1.0).z > point(0.0).z;
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if (point(mid).z < z) == up {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    point(0.5 * (lo + hi)).x
}

/// Rails that thin a plate to two resolutions between its flat sides, far under the tolerance they are
/// held to: the skin's own error took the two other walls through each other and back beside the neck
/// (-0.0000706 apart at z = 16.4), with every rail held and every station right. They stay apart by what
/// the rails ask, along either two opposite edges, sampled and proved; and at a wider neck, and where the
/// plate is level.
#[test]
fn a_plate_thinned_to_a_neck_under_the_tolerance_keeps_its_walls_apart() {
    let (thinning, level) = ((1.0, 5.0), (0.0, 0.0));
    for (plate, middle, other, proofs) in [
        (thinning, 0.0, false, Proofs::Sample),
        (thinning, 0.0, false, Proofs::Prove),
        (thinning, 0.0, true, Proofs::Sample),
        (thinning, 12.0, false, Proofs::Sample),
        (thinning, 12.0, true, Proofs::Prove),
        (level, 0.0, false, Proofs::Sample),
        (level, 0.0, true, Proofs::Prove),
    ] {
        let what = format!("{plate:?} {middle} {other} {proofs:?}");
        let (made, wide) = necked(plate, (0.41, middle, 2e-5), other, proofs);
        let m = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_valid(&m.body);
        // every 0.004 beside the neck, and every 0.1 over the length
        let near = (-200..=200).map(|i| 16.4 + 0.004 * f64::from(i));
        for z in near.chain((1..400).map(|i| 0.1 * f64::from(i))) {
            let (gap, asked) = (wall_x(&m, 1, z) - wall_x(&m, 3, z), wide(z / 40.0));
            assert!(gap > 1e-5, "{what}: {gap} apart at {z}");
            assert!((gap - asked).abs() <= 2e-3, "{what}: {gap} for {asked}");
        }
        let tan = fmath::tan(plate.0.to_radians());
        let truth = 40.0 * integral(|t| wide(t) * (10.0 - 40.0 * t * tan));
        let v = volume(&m.body);
        assert!((v - truth).abs() <= 0.1, "{what}: {v} vs {truth}");
    }
}

/// Thinned to half the resolution the plate has no width there, and is refused by name: once its rails
/// are held where a station is on the neck, and else when its walls are not proved apart on all the
/// stations there can be.
#[test]
fn a_plate_thinned_under_the_resolution_is_refused() {
    for (at, most) in [(0.5, 256), (0.41, 257)] {
        for other in [false, true] {
            match necked((1.0, 5.0), (at, 0.0, 5e-6), other, Proofs::Sample).0 {
                Err(MakeError::Loft(LoftError::Refused(LoftRefusal::WidthLost {
                    span: 0,
                    wires,
                }))) => assert!(wires <= most, "{at}: {wires} wires"),
                e => panic!("{at} {other}: {e:?}"),
            }
        }
    }
}

/// Two flat sides from the line x = y = 0 out: one 10 along -x, one 10 at `deg` over +x, under a
/// roof at y = 12, tapering to 0.6 of that over 40; its section's area at z = 0.
fn keel(deg: f64) -> ([Section; 2], f64) {
    let (sin, cos) = fmath::sin_cos(deg.to_radians());
    let corners = [
        [-10.0, 0.0],
        [0.0, 0.0],
        [10.0 * cos, 10.0 * sin],
        [8.0, 12.0],
        [-8.0, 12.0],
    ];
    let at = |z: f64, k: f64| {
        let scaled: Vec<Point2> = (corners.iter())
            .map(|c| Point2::new(c[0] * k, c[1] * k))
            .collect();
        outline(z, &scaled, 0)
    };
    let next = corners.iter().cycle().skip(1);
    let twice: f64 = (corners.iter().zip(next))
        .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
        .sum();
    ([at(0.0, 1.0), at(40.0, 0.6)], 0.5 * twice)
}

/// Issue 1498: two flat sides that cross at 0.1, 1 and 10 degrees in a line along the loft, a rail
/// at the outer end of each, both bowing out by 1. Every station is its section sized as much both
/// ways, so the volume is the section's area times the size squared over the length.
#[test]
fn two_flat_sides_crossing_at_a_small_angle_are_both_kept() {
    for deg in [0.1f64, 1.0, 10.0] {
        let (sin, cos) = fmath::sin_cos(deg.to_radians());
        let (sections, area) = keel(deg);
        let top = Point3::new(0.0, 0.0, 40.0);
        let rails = [-Vec3::X, Vec3::new(cos, sin, 0.0)]
            .map(|way| bowed(Point3::ORIGIN + way * 10.0, top + way * 6.0, way));
        let sized = |t: f64| 1.0 - 0.4 * t + 0.4 * t * (1.0 - t);
        let truth = 40.0 * area * integral(|t| sized(t) * sized(t));
        for fit in [RailFit::Scale, RailFit::Stretch] {
            let m = kept(&sections, &rails, fit, 1e-5);
            for n in [Vec3::Y, Vec3::new(-sin, cos, 0.0)] {
                let off = off_side(&m, Point3::ORIGIN, n);
                assert!(off <= 1e-12, "{deg} {fit:?}: {off} off {n:?}");
            }
            let v = volume(&m.body);
            assert!((v - truth).abs() <= 1e-3, "{deg} {fit:?}: {v} vs {truth}");
        }
    }
}

/// Issue 1498: the same two sides, one rail on the line they meet in and one at the first side's
/// outer end, `4e-8` off its plane: within the `1e-9` of the loft's size (46) a rail counts as
/// running in it. That hair, divided by the sine between the planes, read as a way the rails ask
/// about, and both sides were lost.
///
/// Stretched, the section is sized along the first side only, which no move that keeps the second
/// does without leaning it over by the sine's inverse: it is turned as before, and its volume is
/// that of the stretched section, not of one sized both ways.
#[test]
fn a_rail_a_hair_off_its_side_keeps_both_sides() {
    for deg in [0.1f64, 1.0, 10.0] {
        let (sin, cos) = fmath::sin_cos(deg.to_radians());
        let (sections, area) = keel(deg);
        let hair = Vec3::Y * 4e-8;
        let (low, top) = (Point3::ORIGIN, Point3::new(0.0, 0.0, 40.0));
        let (from, to) = (low - Vec3::X * 10.0 + hair, top - Vec3::X * 6.0 + hair);
        let rails = [bowed(from, to, -Vec3::X), straight(low, top)];
        let plain = |t: f64| 1.0 - 0.4 * t;
        let sized = |t: f64| plain(t) + 0.4 * t * (1.0 - t);
        let m = kept(&sections, &rails, RailFit::Scale, 1e-4);
        for n in [Vec3::Y, Vec3::new(-sin, cos, 0.0)] {
            let off = off_side(&m, low, n);
            assert!(off <= 1e-12, "{deg}: {off} off {n:?}");
        }
        let truth = 40.0 * area * integral(|t| sized(t) * sized(t));
        let v = volume(&m.body);
        assert!((v - truth).abs() <= 3e-2, "{deg}: {v} vs {truth}");
        let m = kept(&sections, &rails, RailFit::Stretch, 1e-4);
        let truth = 40.0 * area * integral(|t| sized(t) * plain(t));
        let v = volume(&m.body);
        assert!((v - truth).abs() <= 3e-2, "{deg} stretched: {v} vs {truth}");
    }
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
    through_to_point(
        &[Section::new(level(0.0), section.to_vec())],
        apex,
        rails,
        tolerance,
    )
}

fn through_to_point(
    sections: &[Section],
    apex: Point3,
    rails: &[NurbsCurve<3>],
    tolerance: f64,
) -> Result<Made<LoftFaces>, LoftError> {
    match loft_rails_to_point(
        sections,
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
// the axis are each half a loop on, the turn undecided (PF5446).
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
    // Opposite corners swapping through the axis are each half a loop round the sections from
    // where they left: neither way round is the shorter, refused by name before any station
    // (main refused them later, RailsInLine, at the middle station's guided points in line).
    assert_eq!(
        e,
        LoftError::Refused(LoftRefusal::TurnUndecided { span: 0 })
    );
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

// PF3556: a rail whose first leg lies in the first section's plane is met at the end of that
// run on the section, not refused `InPlane`. Along the bottom square's edge from its corner to
// the middle of that edge, then up to the middle of the top square's edge: both ends of the
// leg lie on the square, and scx meets it where it leaves the plane, the edge's middle, so the
// leg lies on the bottom cap's edge, the rest of the rail on the sheet, and every station is
// the frustum's row: the frustum. (The pin meets it at its first point, the corner, and folds
// its sheet back over the leg: volume 1973.328947; docs/12 rail-leg-inside-a-section.) A first
// leg inside the bottom square, from (-3, -3) to its corner, then the frustum's corner line:
// the rail's own end is 2 from the square and its departure on the corner, which meets it;
// again the frustum, the inner leg on its bottom cap (the pin refuses it, the rail's first
// point 2 from the square).
#[test]
fn a_rail_running_in_a_sections_plane_is_met_at_the_end_of_its_run_on_it() {
    let sections = [
        Section::new(level(0.0), square(5.0)),
        Section::new(level(10.0), square(10.0)),
    ];
    let edge = polyline(&[[-5.0, -5.0, 0.0], [0.0, -5.0, 0.0], [0.0, -10.0, 10.0]]);
    let want = 10.0 * (100.0 + 400.0 + 200.0) / 3.0;
    let m = railed(&sections, core::slice::from_ref(&edge), 1e-6).unwrap();
    assert_valid(&m.body);
    assert_certified(&m, 1, 1e-6);
    let v = volume_of(&m.body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
    let inner = polyline(&[[-3.0, -3.0, 0.0], [-5.0, -5.0, 0.0], [-10.0, -10.0, 10.0]]);
    let m = railed(&sections, core::slice::from_ref(&inner), 1e-6).unwrap();
    assert_valid(&m.body);
    assert_certified(&m, 1, 1e-6);
    let v = volume_of(&m.body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
}

/// How many neighbouring pairs of a 41 x 41 grid of normals over each of `m`'s walls point
/// apart (dot below 0): a sheet folding back over itself flips them; the Full check does not
/// see it (depart-review-1).
fn normal_flips(m: &Made<LoftFaces>) -> usize {
    const N: u32 = 40;
    let mut flips = 0;
    for &f in &m.faces.walls {
        let s = m.body.face(f).unwrap().surface();
        let d = s.domain();
        // a plane wall does not fold
        let (ParamDomain::Bounded(u), ParamDomain::Bounded(v)) = (d.u, d.v) else {
            continue;
        };
        let at = |i: u32, j: u32| {
            let (fu, fv) = (f64::from(i) / f64::from(N), f64::from(j) / f64::from(N));
            let uv = Point2::new(
                u.min() + fu * (u.max() - u.min()),
                v.min() + fv * (v.max() - v.min()),
            );
            s.normal(uv, [Approach::Above; 2])
        };
        for i in 0..=N {
            for j in 0..=N {
                let Some(n) = at(i, j) else { continue };
                for (a, b) in [(i + 1, j), (i, j + 1)] {
                    if a <= N
                        && b <= N
                        && let Some(m) = at(a, b)
                        && n.as_vec().dot(m.as_vec()) < 0.0
                    {
                        flips += 1;
                    }
                }
            }
        }
    }
    flips
}

// depart-review-1 F1, F2: a rail whose run along the bottom square's edge leaves the plane
// within the loft's tolerance of the section is met where it leaves toward the loft, not at
// the run's other end (the corner, which folds the sheet back over the leg): "on the section"
// is the loft's tolerance, as the pin's (`d > tol` refused), not the resolution. Departures
// 5e-7, 2e-6 and 5e-5 off the edge (each way) at the tolerance 1e-3, and 5e-7 at 1e-6, give
// the frustum. A rail that comes up from below to the corner, runs along the edge and leaves
// upward has two departures on the section: the one leaving toward the loft is met, the
// frustum again. One that comes down to the corner and leaves upward again only touches the
// plane. None of these builds a wall whose normals flip.
#[test]
fn a_rail_leaving_a_sections_edge_within_the_tolerance_is_met_where_it_leaves_for_the_loft() {
    let sections = [
        Section::new(level(0.0), square(5.0)),
        Section::new(level(10.0), square(10.0)),
    ];
    let want = 10.0 * (100.0 + 400.0 + 200.0) / 3.0;
    let frustum = |rail: &NurbsCurve<3>, tolerance: f64| {
        let m = railed(&sections, core::slice::from_ref(rail), tolerance).unwrap();
        assert_valid(&m.body);
        assert_eq!(normal_flips(&m), 0, "{rail:?} at {tolerance}");
        let v = volume_of(&m.body);
        assert!(
            (v - want).abs() <= 1e-6 * want,
            "{v} vs {want}: {rail:?} at {tolerance}"
        );
    };
    let edge = |off: f64| {
        polyline(&[
            [-5.0, -5.0, 0.0],
            [0.0, -5.0 - off, 0.0],
            [0.0, -10.0, 10.0],
        ])
    };
    for off in [5e-7, 2e-6, 5e-5] {
        for sign in [1.0, -1.0] {
            frustum(&edge(sign * off), 1e-3);
        }
    }
    for sign in [1.0, -1.0] {
        frustum(&edge(sign * 5e-7), 1e-6);
    }
    let from_below = polyline(&[
        [-8.0, -8.0, -3.0],
        [-5.0, -5.0, 0.0],
        [0.0, -5.0, 0.0],
        [0.0, -10.0, 10.0],
    ]);
    frustum(&from_below, 1e-6);
    frustum(&from_below, 1e-3);
    let from_above = polyline(&[
        [-8.0, -8.0, 3.0],
        [-5.0, -5.0, 0.0],
        [0.0, -5.0, 0.0],
        [0.0, -10.0, 10.0],
    ]);
    let e = railed(&sections, core::slice::from_ref(&from_above), 1e-6).unwrap_err();
    assert!(
        matches!(
            e,
            LoftError::Refused(LoftRefusal::RailCrossing {
                fault: RailFault::Touches,
                ..
            })
        ),
        "{e:?}"
    );
}

// depart-review-1 F3, the pin's way (ruling (b)): a rail that runs on past the last section and
// back down across both sections' planes, away from them, meets each plane twice. It is met at
// the one place on each section (the pin's `rail_crossing` takes the first crossing on from
// its cursor), and each station between at its one crossing between the sections' (the
// pin's walk): the frustum's corner line, so the frustum, with no wall normal flipped.
#[test]
fn a_rail_crossing_the_sections_planes_again_away_from_them_is_met_on_them() {
    let sections = [
        Section::new(level(0.0), square(5.0)),
        Section::new(level(10.0), square(10.0)),
    ];
    let rail = polyline(&[
        [-5.0, -5.0, 0.0],
        [-10.0, -10.0, 10.0],
        [-15.0, -15.0, 20.0],
        [40.0, 40.0, -5.0],
    ]);
    let m = railed(&sections, core::slice::from_ref(&rail), 1e-6).unwrap();
    assert_valid(&m.body);
    assert_eq!(normal_flips(&m), 0);
    let want = 10.0 * (100.0 + 400.0 + 200.0) / 3.0;
    let v = volume_of(&m.body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
}

/// The cause of `e`, a rail's refusal on a section: `(section, fault)`.
fn crossing_refused(e: &LoftError) -> Option<(usize, RailFault)> {
    match e {
        LoftError::Refused(LoftRefusal::RailCrossing {
            at: WireAt::Section(s),
            fault,
            ..
        }) => Some((*s, *fault)),
        _ => None,
    }
}

// ld-review-2 G1, G2: a rail met on a section must keep to the slab between that section and
// the next: it may not meet either section's plane strictly between its meetings with the two
// (a crossing, or an end of a run in the plane), and its meetings run one way along it. Each
// refuses up front, with main's cause, before any station is cut.
// - The edge leg whose departure is past the tolerance (2e-6 and 5e-5 off the edge, either way,
//   at 1e-6) is met at the corner, its one place on the section, but its run to the departure
//   lies in the section's plane, off the section: refused `InPlane` (the sheet through the
//   corner folds back over the leg: flipped walls, no mass).
// - A rail through three squares that passes the middle section's plane off it, reaches the top
//   section, then loops back down through the middle section's corner: met there, out of
//   order, and its first pass lies between: refused `Twice` on the middle section.
// - A rail along the bottom square's edge from outside it whose one departure on the section
//   leaves away from the loft, crossing the plane again off the section on its way up:
//   refused `InPlane`.
#[test]
fn a_rail_leaving_the_slab_between_two_sections_is_refused_up_front() {
    let two = [
        Section::new(level(0.0), square(5.0)),
        Section::new(level(10.0), square(10.0)),
    ];
    for off in [2e-6, -2e-6, 5e-5, -5e-5] {
        let rail = polyline(&[
            [-5.0, -5.0, 0.0],
            [0.0, -5.0 - off, 0.0],
            [0.0, -10.0, 10.0],
        ]);
        let e = railed(&two, core::slice::from_ref(&rail), 1e-6).unwrap_err();
        assert_eq!(
            crossing_refused(&e),
            Some((0, RailFault::InPlane)),
            "{off}: {e:?}"
        );
    }
    let three = [
        Section::new(level(0.0), square(5.0)),
        Section::new(level(10.0), square(5.0)),
        Section::new(level(20.0), square(5.0)),
    ];
    let rail = polyline(&[
        [-5.0, -5.0, 0.0],
        [-8.0, -8.0, 10.0],
        [-5.0, -5.0, 20.0],
        [-5.0, -5.0, 25.0],
        [-20.0, -20.0, 25.0],
        [-20.0, -20.0, 15.0],
        [-5.0, -5.0, 10.0],
        [-5.0, -5.0, 8.0],
    ]);
    for tol in [1e-6, 1e-3] {
        let e = railed(&three, core::slice::from_ref(&rail), tol).unwrap_err();
        assert_eq!(
            crossing_refused(&e),
            Some((1, RailFault::Twice)),
            "{tol}: {e:?}"
        );
    }
    let away = polyline(&[
        [-20.0, -5.0, 0.0],
        [0.0, -5.0, 0.0],
        [0.0, -5.0, -3.0],
        [0.0, -10.0, 10.0],
    ]);
    for tol in [1e-6, 1e-3] {
        let e = railed(&two, core::slice::from_ref(&away), tol).unwrap_err();
        assert_eq!(
            crossing_refused(&e),
            Some((0, RailFault::InPlane)),
            "{tol}: {e:?}"
        );
    }
}

/// The rectangle `x0..x1` by `y0..y1` with its corners rounded by `r`, counter-clockwise from
/// its lowest side (SolidCraft's `sketch.rectangle.rounded`).
fn rounded(x0: f64, y0: f64, x1: f64, y1: f64, r: f64) -> Vec<Segment> {
    let p = Point2::new;
    let arc = |cx: f64, cy: f64, start: f64| {
        let at = |a: f64| p(cx + r * fmath::cos(a), cy + r * fmath::sin(a));
        let quarter = core::f64::consts::FRAC_PI_2;
        Segment::arc(p(cx, cy), at(start), at(start + quarter), Sense::Forward)
    };
    let pi = core::f64::consts::PI;
    vec![
        Segment::line(p(x0 + r, y0), p(x1 - r, y0)),
        arc(x1 - r, y0 + r, -pi / 2.0),
        Segment::line(p(x1, y0 + r), p(x1, y1 - r)),
        arc(x1 - r, y1 - r, 0.0),
        Segment::line(p(x1 - r, y1), p(x0 + r, y1)),
        arc(x0 + r, y1 - r, pi / 2.0),
        Segment::line(p(x0, y1 - r), p(x0, y0 + r)),
        arc(x0 + r, y0 + r, pi),
    ]
}

/// The polyline through `points`, of degree 1 with knots by chord length on `[0, 1]`
/// (SolidCraft-on-scx's `rail_curve`).
fn chorded(points: &[[f64; 3]]) -> NurbsCurve<3> {
    let mut at = vec![0.0];
    for w in points.windows(2) {
        let d = Point3::from_array(w[0]).distance(Point3::from_array(w[1]));
        at.push(at[at.len() - 1] + d);
    }
    let total = at[at.len() - 1];
    let mut knots = vec![0.0];
    knots.extend(at.iter().map(|t| t / total));
    knots.push(1.0);
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None).unwrap()
}

/// PF4820: SolidCraft's railed loft between rounded rectangles (`shell_regressions`, #18091's
/// sections: 100 x 50 at z = 0, 120 x 70 at z = 100, corners r 5) along the parabola rails
/// `x = +-(z^2 / 150 - 17 z / 30 + 50)` drawn as 201-point polylines, at SolidCraft's
/// tolerance (1e-4 of the sections' box diagonal). Each of the polylines' 200 knots cuts the
/// certificate's pieces with a node placed by the line between two wires, which slides off
/// the rail between stations; such a piece was halved twelve deep, a projection a halving,
/// before it kept its bound (58 506 pieces bounded, 28 368 projections; 4.4 times the pin's
/// even-station loft). A piece with an end off its rail point now keeps its bound at once
/// (the pin's `bound_reaching`, solidcore#25084): certified within the tolerance on
/// a third of the pin's 26 wires (PF7529: a wire is at its way along the rails), the rails on
/// the walls when sampled, the volume the pin's within the tolerance over the walls' area, and
/// the work a small fraction of what it was.
#[test]
fn a_loft_along_dense_polyline_rails_keeps_a_cut_off_its_rail_unhalved() {
    let sections = [
        Section::new(level(0.0), rounded(-50.0, -25.0, 50.0, 25.0, 5.0)),
        Section::new(level(100.0), rounded(-60.0, -35.0, 60.0, 35.0, 5.0)),
    ];
    let rail = |s: f64| {
        let points: Vec<[f64; 3]> = (0..=200)
            .map(|i| {
                let z = f64::from(i) * 0.5;
                [s * (z * z / 150.0 - 17.0 * z / 30.0 + 50.0), 0.0, z]
            })
            .collect();
        chorded(&points)
    };
    let rails = [rail(1.0), rail(-1.0)];
    let tolerance = 1e-4 * (120.0_f64 * 120.0 + 70.0 * 70.0 + 100.0 * 100.0).sqrt();
    let mut cx = PlainCx::new();
    let m = loft_rails(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &rails,
        RailFit::Scale,
        tol(tolerance),
        &mut cx.cx(&Document::default()),
    )
    .unwrap();
    assert_valid(&m.body);
    assert_certified(&m, 2, tolerance);
    // 9 wires, where the stations at even parameters took 26 (as the pin's).
    assert!(
        m.faces.certificate.wires <= 12,
        "{} wires",
        m.faces.certificate.wires
    );
    for r in &rails {
        let off = sampled_off(&m, r, 400);
        assert!(off <= tolerance, "{off}");
    }
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::ORIGIN);
    let v = mass(
        &m.body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume;
    // The pin's (45f4a1dfd5) volume of the same loft, and its walls' area: its whole area
    // less the two rounded rectangles.
    let corners = (4.0 - core::f64::consts::PI) * 25.0;
    let caps = 100.0 * 50.0 + 120.0 * 70.0 - 2.0 * corners;
    let (pin, walls) = (427_578.748, 41_168.082 - caps);
    assert!((v - pin).abs() <= tolerance * walls, "{v} vs {pin}");
    // 2 887 units at PF4820 (the 58 506 pieces bounded before it alone are 20 times that).
    assert!(cx.charged() <= 6_000, "{}", cx.charged());
}

// SolidCraft `loft_rails_tests.rs`
// `a_fuselage_of_one_curve_a_section_along_four_rails_does_not_crease` (#25084, scx PF5416),
// from plain values: the fuselage above, each section one drawn curve given as its pieces
// joined (`Section::with_joins`), an ellipse of four quarter conics or a closed fit point
// spline through 8, 12 and 16 of its points, along four rails each a fit point spline sampled
// to a polyline within 1e-3 mm. Along all four rails the loft has as many walls as along the
// top and bottom two, each rail is on the skin (certified per span and sampled), and it is a
// clean solid. The splines' seams are matched apart (8, 12 and 16 spans), so the third section's
// seam leaves a narrow second wall, and the side rail on the seams crosses it between the last
// two sections: half the loop away in walls either way, it goes the way that passes no other
// rail, not through them (scx PF5416; the pin goes that way by its rounding).
fn fuselage_sections(splines: bool) -> Vec<Section> {
    let shapes: [(f64, f64, f64, f64, u32); 3] = [
        (30.0, 0.0, 22.0, 20.0, 8),
        (150.0, 5.0, 40.0, 40.0, 12),
        (380.0, 5.0, 10.0, 10.0, 16),
    ];
    shapes
        .iter()
        .map(|&(x, z, a, b, n)| {
            let plane = Frame::new(
                Point3::new(x, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            )
            .unwrap();
            let segments: Vec<Segment> = if splines {
                let side = fmath::asin(-z / b);
                let pi = std::f64::consts::PI;
                let marks = [side, 0.5 * pi, pi - side, 1.5 * pi, side + 2.0 * pi];
                let m = n / 4;
                let mut points: Vec<Point2> = marks
                    .windows(2)
                    .flat_map(|w| {
                        (0..m).map(move |j| w[0] + (w[1] - w[0]) * f64::from(j) / f64::from(m))
                    })
                    .map(|t| Point2::new(a * fmath::cos(t), z + b * fmath::sin(t)))
                    .collect();
                points.push(points[0]);
                scx_planar::spline::fit_beziers(&points, scx_planar::spline::Closure::Closed)
                    .unwrap()
                    .iter()
                    .map(|&[a, b, c, d]| Segment::cubic(a, b, c, d))
                    .collect()
            } else {
                let at = |sx: f64, sy: f64| Point2::new(sx * a, z + sy * b);
                let w = std::f64::consts::FRAC_1_SQRT_2;
                [
                    ((1.0, 0.0), (1.0, 1.0), (0.0, 1.0)),
                    ((0.0, 1.0), (-1.0, 1.0), (-1.0, 0.0)),
                    ((-1.0, 0.0), (-1.0, -1.0), (0.0, -1.0)),
                    ((0.0, -1.0), (1.0, -1.0), (1.0, 0.0)),
                ]
                .iter()
                .map(|&(s, k, e)| {
                    Segment::conic(at(s.0, s.1), at(k.0, k.1), at(e.0, e.1), w).unwrap()
                })
                .collect()
            };
            let joins = (0..segments.len()).map(|i| i > 0).collect();
            Section::new(plane, segments).with_joins(joins)
        })
        .collect()
}

/// The open fit point spline through `points` in the plane y = 0 (`xz`) or z = 0, sampled to
/// a polyline whose chords are within 1e-3 mm of it, its knots at the chord lengths.
fn fuselage_rail(points: &[[f64; 2]], xz: bool) -> NurbsCurve<3> {
    let p: Vec<Point2> = points.iter().map(|q| Point2::new(q[0], q[1])).collect();
    let lift = |q: Point2| {
        if xz {
            Point3::new(q.x, 0.0, q.y)
        } else {
            Point3::new(q.x, q.y, 0.0)
        }
    };
    let mut out = vec![lift(p[0]).to_array()];
    for piece in scx_planar::spline::fit_beziers(&p, scx_planar::spline::Closure::Open).unwrap() {
        let [a, b, c, d] = piece.map(|q| lift(q).to_array());
        // The second difference of the control polygon bounds the chord error.
        let second = |u: [f64; 3], v: [f64; 3], w: [f64; 3]| {
            let e = [0, 1, 2].map(|k| u[k] - 2.0 * v[k] + w[k]);
            (e[0] * e[0] + e[1] * e[1] + e[2] * e[2]).sqrt()
        };
        let bend = second(a, b, c).max(second(b, c, d));
        let n = (0.75 * 6.0 * bend / 1e-3)
            .sqrt()
            .ceil()
            .clamp(1.0, 20_000.0) as usize;
        for i in 1..=n {
            let t = i as f64 / n as f64;
            let s = 1.0 - t;
            out.push([0, 1, 2].map(|k| {
                a[k] * (s * s * s)
                    + b[k] * (3.0 * s * s * t)
                    + c[k] * (3.0 * s * t * t)
                    + d[k] * (t * t * t)
            }));
        }
    }
    let out: Vec<Point3> = out.into_iter().map(Point3::from_array).collect();
    let mut at = vec![0.0];
    for w in out.windows(2) {
        at.push(at.last().unwrap() + w[0].distance(w[1]));
    }
    let total = *at.last().unwrap();
    let mut knots = vec![0.0];
    knots.extend(at.iter().map(|t| t / total));
    knots.push(1.0);
    NurbsCurve::new(
        KnotVector::new(1, knots).unwrap(),
        out.iter().map(|q| q.to_array()).collect(),
        None,
    )
    .unwrap()
}

/// SolidCraft's #25084 fuselage's four rails: top, bottom and the two sides.
fn fuselage_rails() -> [NurbsCurve<3>; 4] {
    let side = 1575f64.sqrt();
    let stern = 75f64.sqrt();
    [
        fuselage_rail(
            &[
                [30.0, 20.0],
                [80.0, 42.0],
                [150.0, 45.0],
                [260.0, 35.0],
                [380.0, 15.0],
            ],
            true,
        ),
        fuselage_rail(
            &[
                [30.0, -20.0],
                [90.0, -38.0],
                [150.0, -35.0],
                [270.0, -15.0],
                [380.0, -5.0],
            ],
            true,
        ),
        fuselage_rail(
            &[
                [30.0, 22.0],
                [90.0, 40.0],
                [150.0, side],
                [260.0, 26.0],
                [380.0, stern],
            ],
            false,
        ),
        fuselage_rail(
            &[
                [30.0, -22.0],
                [90.0, -40.0],
                [150.0, -side],
                [260.0, -26.0],
                [380.0, -stern],
            ],
            false,
        ),
    ]
}

#[test]
fn a_fuselage_of_one_curve_a_section_along_four_rails_has_a_wall_per_curve() {
    let rails = fuselage_rails();
    // SolidCraft's rail tolerance: 1e-4 of the diagonal of the sections' control points.
    let tol = 1e-4 * (350.0f64 * 350.0 + 80.0 * 80.0 + 80.0 * 80.0).sqrt();
    for splines in [false, true] {
        let sections = fuselage_sections(splines);
        let two = railed(&sections, &rails[..2], tol).unwrap();
        let four =
            railed(&sections, &rails, tol).unwrap_or_else(|e| panic!("splines {splines}: {e}"));
        assert_eq!(
            four.faces.walls.len(),
            two.faces.walls.len(),
            "splines {splines}"
        );
        assert_valid(&four.body);
        // Each rail on the skin: certified per guided span, and sampled within the tolerance.
        assert_certified(&four, 4, tol);
        for rail in &rails {
            let off = sampled_off(&four, rail, 50);
            assert!(off <= tol, "splines {splines}: {off}");
        }
        let d = fine();
        let report = scx_check::check(
            &four.body,
            &mut PlainCx::new().cx(&d),
            scx_check::Scope::Import,
        )
        .unwrap();
        assert!(report.is_clean(), "splines {splines}: {report:?}");
        assert_eq!(report.class, scx_check::Class::Solid);
    }
}

/// The least and greatest `x`, `y` and `z` of the walls, read at a grid of their own points
/// (not their control hull, PF5446 review), and the other faces' corners.
fn extent(b: &Brep) -> [[f64; 2]; 3] {
    let mut out = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    let mut take = |p: [f64; 3]| {
        for (o, x) in out.iter_mut().zip(p) {
            *o = [o[0].min(x), o[1].max(x)];
        }
    };
    for f in b.faces() {
        match f.surface() {
            Surface::Nurbs(s) => {
                let d = s.domain();
                for i in 0..=GRID {
                    for j in 0..=GRID {
                        let (a, c) = (i as f64 / GRID as f64, j as f64 / GRID as f64);
                        let uv = [
                            d.x_min() + a * (d.x_max() - d.x_min()),
                            d.y_min() + c * (d.y_max() - d.y_min()),
                        ];
                        take(s.point(uv, [Approach::Above; 2]).unwrap());
                    }
                }
            }
            _ => f.uses().for_each(|u| take(u.start().point().to_array())),
        }
    }
    out
}

/// How finely [`extent`] samples a surface each way.
const GRID: usize = 32;

/// The body is Full clean, nothing undecided, a solid.
fn full_clean(body: &Brep, what: &str) {
    assert_valid(body);
    let report = scx_check::check(
        body,
        &mut PlainCx::new().cx(&fine()),
        scx_check::Scope::Full,
    )
    .unwrap();
    assert!(report.is_clean(), "{what}: {report:?}");
    assert_eq!(report.class, scx_check::Class::Solid, "{what}");
}

/// `a` and `b` are one solid: each valid and Full clean, with the same faces, volume and
/// extent (to `size * 1e-9`).
fn same_solid(a: &Brep, b: &Brep, size: f64, what: &str) {
    for body in [a, b] {
        full_clean(body, what);
    }
    assert_eq!(a.faces().count(), b.faces().count(), "{what}");
    let (va, vb) = (volume(a), volume(b));
    assert!((va - vb).abs() <= 1e-9 * va.abs(), "{what}: {va} vs {vb}");
    for (x, y) in extent(a).iter().flatten().zip(extent(b).iter().flatten()) {
        assert!(
            (x - y).abs() <= 1e-9 * size,
            "{what}: {:?} vs {:?}",
            extent(a),
            extent(b)
        );
    }
}

/// The square of half-side `h`, its seam `k` corners on counter-clockwise from the lowest.
fn square_from(h: f64, k: usize) -> Vec<Segment> {
    let mut s = square(h);
    s.rotate_left(k % 4);
    s
}

// PF5446 (the reviewer's objection to PF5416's greedy turns): two rails on a square loft, A
// from (-1, -1, 0) to (1, 0, 10) and B straight up the corner (1, -1). A's shorter way round
// passes B's corner; one order of the rails sent A the long way, the other sent B a whole
// turn round (a different six-face solid). All the rails' turns are now chosen together: A
// goes the long way, B stays, in either order; the same with A leaving (-0.2, -1), and with
// the far section's seam at each of its corners.
//
// The oracle (t2's PF5446 review): the station turned to the rails at height 10 f is the
// square moved by the similarity in the station's plane taking A's guided point to A and B's
// to B (RailFit::Scale, no lean: both rails' points at one height), so its corners leave the
// square (at z = 5 with A from -1, the corner (0.2, -1.4)). Checked: Full clean in either
// order, the wall corners at z = 2.5, 5 and 7.5 against that map, and the volume against the
// continuous turned rows' (t2's integral: 15.58081258 from -1, 9.96676242 from -0.2; fitted
// at 1e-3, 15.58399537 and 9.96755057, within 2.1e-4 of them).
//
// PF5455: the kept side planes (PF3014; x = 1 and y = -1, B's corner) cannot be kept across
// the span (near its ends A's guided chord has no part along a side its rails' chord has), so
// the span is turned throughout, decided once before any station is built; a station switching
// from kept to turned part-way folded the skin.
#[test]
fn two_rails_on_a_square_loft_give_one_solid_in_either_order() {
    let b = bezier(vec![[1.0, -1.0, 0.0], [1.0, -1.0, 10.0]]);
    for (start, continuous) in [(-1.0, 15.580_812_58), (-0.2, 9.966_762_42)] {
        let a = bezier(vec![[start, -1.0, 0.0], [1.0, 0.0, 10.0]]);
        for k in 0..4 {
            let sections = [
                Section::new(level(0.0), square(1.0)),
                Section::new(level(10.0), square_from(1.0, k)),
            ];
            let what = format!("A from x {start}, far seam {k}");
            let ab = railed(&sections, &[a.clone(), b.clone()], 1e-3);
            let ba = railed(&sections, &[b.clone(), a.clone()], 1e-3);
            let (ab, ba) = match (ab, ba) {
                (Ok(ab), Ok(ba)) => (ab, ba),
                // A seam moved round twists the plain loft; refused, then alike.
                (Err(x), Err(y)) if k > 0 => {
                    assert_eq!(x.name(), y.name(), "{what}");
                    continue;
                }
                (x, y) => panic!("{what}: {:?} vs {:?}", x.err(), y.err()),
            };
            same_solid(&ab.body, &ba.body, 10.0, &what);
            if k > 0 {
                continue;
            }
            // turned throughout: nothing rests on the sampled kept decision
            let (_, owed) = railed_owing(&sections, &[a.clone(), b.clone()], 1e-3);
            assert!(
                !owed.contains(&scx_num::cert::Owed::KeptSpan),
                "{what}: {owed:?}"
            );
            let v = volume_of(&ab.body);
            assert!(
                (v - continuous).abs() <= 2.5e-4 * continuous,
                "{what}: {v} vs {continuous}"
            );
            for f in [0.25, 0.5, 0.75] {
                let got = corners_at(&ab.body, 10.0 * f);
                assert_eq!(got.len(), 4, "{what} at {f}: {got:?}");
                for want in turned_square(start, f) {
                    let near = got
                        .iter()
                        .map(|p| p.distance(want))
                        .fold(f64::INFINITY, f64::min);
                    // Ten times the rails' tolerance: the skin is fitted to its stations, and
                    // a corner is no rail (PF5455 tightens this with the fit's bound).
                    assert!(near <= 1e-2, "{what} at {f}: {want:?} vs {got:?}");
                }
            }
        }
    }
}

/// The loft `railed` makes, Scale, at `tolerance`, with the kinds of Sampled debt its
/// returned result carries ([`sampled_on`]), alike under Sample and Prove.
fn railed_owing(
    sections: &[Section],
    rails: &[NurbsCurve<3>],
    tolerance: f64,
) -> (Made<LoftFaces>, Vec<scx_num::cert::Owed>) {
    let doc = fine();
    let made = [Proofs::Sample, Proofs::Prove].map(|proofs| {
        let (settings, mut scratch, stop) = (
            Settings::new().with_proofs(proofs),
            Scratch::new(),
            Stop::new(),
        );
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let m = loft_rails(
            sections,
            &Loft::new(LoftRules::as_saved()),
            rails,
            RailFit::Scale,
            tol(tolerance),
            &mut cx,
        )
        .unwrap();
        // PF5455: read off the result as returned, before anything settles the scratch
        let owed = sampled_on(&m);
        (m, owed)
    });
    let [(m, sample), (_, prove)] = made;
    assert_eq!(sample, prove, "Sample and Prove owe alike");
    (m, sample)
}

/// The debts the returned result `m` carries: its warnings' Sampled debts, each matched by
/// a `Basis::Sampled` note on its body and every such note warned of (PF5455).
fn sampled_on(m: &Made<LoftFaces>) -> Vec<scx_num::cert::Owed> {
    let mut warned: Vec<_> = m
        .warnings()
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::Sampled { owed } => Some(owed),
            _ => None,
        })
        .collect();
    let mut noted: Vec<_> = m
        .body
        .noted()
        .iter()
        .filter_map(|b| match *b {
            Basis::Sampled { owed } => Some(owed),
            _ => None,
        })
        .collect();
    warned.sort_unstable();
    warned.dedup();
    noted.sort_unstable();
    noted.dedup();
    assert_eq!(warned, noted, "warnings and body notes");
    warned
}

// PF5455: kept and turned spans meeting at a shared section. Three unit squares at z = 0, 10
// and 20, B straight up the corner (1, -1) (so the sides x = 1 and y = -1 are kept planes), A a
// polyline that stays on the side x = 1 across the first span, bowed off the plain loft's
// guided point ((1, 0) -> (1, 0.6, 5) -> (1, 0.5, 10)), then leaves it for the top side at
// (0, 1, 20) round the corner (1, 1). The first span keeps its planes throughout (A's chord to
// B runs along y only, the rails' too, sizes 1.6 / 1.25 and the like, positive); the second
// cannot (past the corner A's guided chord has no x part while the rails' has), so it is
// turned throughout. Either order of the rails gives one Full-clean solid; a station of the
// first span is built kept (the debt `kept_span` is recorded), and the first span's side
// x = 1 stays in its plane at its middle.
#[test]
fn a_kept_span_and_a_turned_span_meet_at_a_section_in_either_order() {
    let sections = [
        Section::new(level(0.0), square(1.0)),
        Section::new(level(10.0), square(1.0)),
        Section::new(level(20.0), square(1.0)),
    ];
    let b = bezier(vec![[1.0, -1.0, 0.0], [1.0, -1.0, 20.0]]);
    let a = polyline(&[
        [1.0, 0.0, 0.0],
        [1.0, 0.6, 5.0],
        [1.0, 0.5, 10.0],
        [0.0, 1.0, 20.0],
    ]);
    let (ab, owed_ab) = railed_owing(&sections, &[a.clone(), b.clone()], 1e-3);
    let (ba, owed_ba) = railed_owing(&sections, &[b, a], 1e-3);
    same_solid(&ab.body, &ba.body, 20.0, "kept then turned");
    for owed in [&owed_ab, &owed_ba] {
        assert!(owed.contains(&scx_num::cert::Owed::KeptSpan), "{owed:?}");
    }
    // A turns at the middle section, so the first span's walls are faces of their own, and the two
    // sides it keeps are planes (PF10626); the corner between the other two is on the side x = 1.
    let planes = plane_walls(&ab);
    assert!(on(&planes, Vec3::X, 1.0), "{planes:?}");
    assert!(on(&planes, Vec3::Y, -1.0), "{planes:?}");
    let got = corners_at(&ab.body, 5.0);
    assert_eq!(got.len(), 2, "{got:?}");
    assert!(got.iter().any(|p| (p.x - 1.0).abs() <= 1e-9), "{got:?}");
}

/// The corners of the square loft turned to its two rails at height `10 f` (A leaving
/// `(start, -1)` for `(1, 0)` the long way round, B up the corner `(1, -1)`): the square's
/// corners moved by the similarity of the plane taking A's guided point to A's point and B's
/// corner to itself.
fn turned_square(start: f64, f: f64) -> [Point3; 4] {
    let c = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    let on = |u: f64| {
        let u = u.rem_euclid(4.0);
        let j = (u.floor() as usize).min(3);
        let (p, q) = (c[j], c[(j + 1) % 4]);
        let t = u - j as f64;
        (p.0 + t * (q.0 - p.0), p.1 + t * (q.1 - p.1))
    };
    // A leaves u = (start + 1) / 2 on the first side for u = 1.5, the long way (past B's 1).
    let u0 = 0.5 * (start + 1.0);
    let guided = on(u0 + f * (1.5 - u0 - 4.0));
    let rail = (start + (1.0 - start) * f, -1.0 + f);
    let fixed = (1.0, -1.0);
    // The complex ratio (rail - fixed) / (guided - fixed): the similarity's turn and size.
    let (gx, gy) = (guided.0 - fixed.0, guided.1 - fixed.1);
    let (rx, ry) = (rail.0 - fixed.0, rail.1 - fixed.1);
    let n = gx * gx + gy * gy;
    let (re, im) = ((rx * gx + ry * gy) / n, (ry * gx - rx * gy) / n);
    c.map(|(x, y)| {
        let (dx, dy) = (x - fixed.0, y - fixed.1);
        Point3::new(
            fixed.0 + re * dx - im * dy,
            fixed.1 + im * dx + re * dy,
            10.0 * f,
        )
    })
}

/// The corners of `b`'s section at height `z`: on each wall, the point of its first side (its
/// least parameter across the loft) at that height, found by halving the parameter along it.
fn corners_at(b: &Brep, z: f64) -> Vec<Point3> {
    let mut out = Vec::new();
    for face in b.faces() {
        let Surface::Nurbs(s) = face.surface() else {
            continue;
        };
        let d = s.domain();
        let at = |uv: [f64; 2]| Point3::from_array(s.point(uv, [Approach::Above; 2]).unwrap());
        // Which parameter runs along the loft: the one `z` changes with.
        let along_v = (at([d.x_min(), d.y_max()]).z - at([d.x_min(), d.y_min()]).z).abs()
            > (at([d.x_max(), d.y_min()]).z - at([d.x_min(), d.y_min()]).z).abs();
        let point = |t: f64| {
            if along_v {
                at([d.x_min(), t])
            } else {
                at([t, d.y_min()])
            }
        };
        let (mut lo, mut hi) = if along_v {
            (d.y_min(), d.y_max())
        } else {
            (d.x_min(), d.x_max())
        };
        let (z_lo, z_hi) = (point(lo).z, point(hi).z);
        if (z_lo - z) * (z_hi - z) > 0.0 || (z_lo - z_hi).abs() < 1e-9 {
            continue;
        }
        let up = z_hi > z_lo;
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if (point(mid).z < z) == up {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        out.push(point(0.5 * (lo + hi)));
    }
    out
}

// PF5446: rails that swap places between the sections (the front wall's diagonals, crossing
// on it) come round the far section in another order: each goes the shorter way, as the pin,
// and the box they guide (volume 16000) is built whatever order the four rails are given in.
#[test]
fn rails_swapping_places_build_the_box_in_every_order() {
    let sections = [
        Section::new(level(0.0), square(10.0)),
        Section::new(level(40.0), square(10.0)),
    ];
    let up = |x: f64, y: f64| bezier(vec![[10.0 * x, 10.0 * y, 0.0], [10.0 * x, 10.0 * y, 40.0]]);
    let swap = |x: f64| bezier(vec![[10.0 * x, -10.0, 0.0], [-10.0 * x, -10.0, 40.0]]);
    let rails = [swap(-1.0), swap(1.0), up(1.0, 1.0), up(-1.0, 1.0)];
    for order in orders(4) {
        let given: Vec<NurbsCurve<3>> = order.iter().map(|&r| rails[r].clone()).collect();
        let m = railed(&sections, &given, 1e-3).unwrap_or_else(|e| panic!("{order:?}: {e}"));
        assert_valid(&m.body);
        let v = volume_of(&m.body);
        assert!((v - 16000.0).abs() <= 1e-6 * 16000.0, "{order:?}: {v}");
    }
}

// PF5446 D1's positive control (t2's review): the box's front diagonals cross on the front
// wall, and the back rails bow the back out, `y = 10 + 8 f (1 - f)` (the quadratics through
// `(x, 10, 0)`, `(x, 14, 20)`, `(x, 10, 40)`, x = +-10), so the plain loft misses them and the
// guide builds a station: the rails' crossing is met there, the front ones asking for one
// point. The volume is `20 x 40 x (20 + 8 / 6)`, Full clean, three wires, in either order of
// the rails; the same with the front rails crossing at three eighths of the way up (`x`
// from -10 to 10 and from 2 to -10), away from the middle.
#[test]
fn rails_swapping_places_on_a_bowed_box_meet_on_its_front_wall() {
    let sections = [
        Section::new(level(0.0), square(10.0)),
        Section::new(level(40.0), square(10.0)),
    ];
    let back = |x: f64| bezier(vec![[x, 10.0, 0.0], [x, 14.0, 20.0], [x, 10.0, 40.0]]);
    let front = |x0: f64, x1: f64| bezier(vec![[x0, -10.0, 0.0], [x1, -10.0, 40.0]]);
    let truth = 20.0 * 40.0 * (20.0 + 8.0 / 6.0);
    for (a, b) in [
        ((-10.0, 10.0), (10.0, -10.0)),
        ((-10.0, 10.0), (2.0, -10.0)),
    ] {
        let rails = [front(a.0, a.1), front(b.0, b.1), back(10.0), back(-10.0)];
        let reversed: Vec<NurbsCurve<3>> = rails.iter().rev().cloned().collect();
        let mut bodies = Vec::new();
        for given in [rails.to_vec(), reversed] {
            let what = format!("{a:?} {b:?} {}", bodies.len());
            let m = railed(&sections, &given, 1e-3).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_eq!(m.faces.certificate.wires, 3, "{what}");
            assert_certified(&m, 4, 1e-3);
            let v = volume_of(&m.body);
            assert!((v - truth).abs() <= 1e-6 * truth, "{what}: {v} vs {truth}");
            full_clean(&m.body, &what);
            bodies.push(m.body);
        }
    }
}

// PF5446 D1's conflicting control: rails swapping places meet where their `u` round the
// sections agree, but there they must ask for one point. A front rail bowed out of the wall
// (through `(0, -14, 20)` where the straight one is at `(0, -10, 20)`) asks for a point 4 off
// the other's: refused by name, the span, where across it and which rails, in either order.
#[test]
fn rails_swapping_places_but_apart_where_they_meet_are_refused_by_name() {
    let sections = [
        Section::new(level(0.0), square(10.0)),
        Section::new(level(40.0), square(10.0)),
    ];
    let up = |x: f64, y: f64| bezier(vec![[10.0 * x, 10.0 * y, 0.0], [10.0 * x, 10.0 * y, 40.0]]);
    let straight = bezier(vec![[-10.0, -10.0, 0.0], [10.0, -10.0, 40.0]]);
    let bowed = bezier(vec![
        [10.0, -10.0, 0.0],
        [0.0, -18.0, 20.0],
        [-10.0, -10.0, 40.0],
    ]);
    let rails = [straight, bowed, up(1.0, 1.0), up(-1.0, 1.0)];
    for (given, pair) in [
        (rails.to_vec(), [0, 1]),
        (rails.iter().rev().cloned().collect::<Vec<_>>(), [2, 3]),
    ] {
        match railed(&sections, &given, 1e-3).unwrap_err() {
            LoftError::Refused(LoftRefusal::RailsMeetApart { span, at, rails }) => {
                assert_eq!(span, 0);
                assert!((at - 0.5).abs() < 1e-9, "{at}");
                assert!(rails == pair || rails == [pair[1], pair[0]], "{rails:?}");
            }
            other => panic!("{other:?}"),
        }
    }
}

/// Every order of `0..n`.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for o in orders(n - 1) {
        for at in 0..=o.len() {
            let mut p = o.clone();
            p.insert(at, n - 1);
            out.push(p);
        }
    }
    out
}

// PF5446: SolidCraft's #25084 fuselage (PF5416) is one solid whatever order its four rails are
// given in: reversed, each cyclic shift and two swaps (each loft takes about 10 s in a debug
// build; the turns' order-independence over all 24 orders is the unit tests' in rails.rs).
#[test]
fn a_fuselage_along_four_rails_is_one_solid_in_every_order_of_them() {
    let rails = fuselage_rails();
    let tol = 1e-4 * (350.0f64 * 350.0 + 80.0 * 80.0 + 80.0 * 80.0).sqrt();
    let sections = fuselage_sections(true);
    let given = railed(&sections, &rails, tol).unwrap();
    for order in [
        [3, 2, 1, 0],
        [1, 2, 3, 0],
        [2, 3, 0, 1],
        [3, 0, 1, 2],
        [1, 0, 2, 3],
        [0, 2, 1, 3],
    ] {
        let r: Vec<NurbsCurve<3>> = order.iter().map(|&k| rails[k].clone()).collect();
        let m = railed(&sections, &r, tol).unwrap_or_else(|e| panic!("{order:?}: {e}"));
        same_solid(&given.body, &m.body, 400.0, &format!("{order:?}"));
    }
}

/// The pin's `a_loft_of_three_or_more_sections_closes_at_a_point` (#34991), its rails: circles
/// of radius 15 and 10 at 0 and 10 on to the point at 30, along the cone's own side line, are the
/// cone; along a rail bowed out past it, a larger valid solid inside the cylinder; and a square
/// pyramid's sections along its four corner lines are the pyramid.
#[test]
fn rails_through_two_sections_on_to_the_apex_guide_the_loft() {
    let apex = Point3::new(0.0, 0.0, 30.0);
    let circles = [
        Section::new(level(0.0), circle(15.0)),
        Section::new(level(10.0), circle(10.0)),
    ];
    let pi = core::f64::consts::PI;
    let cone = pi * 2250.0;
    let side = polyline(&[[15.0, 0.0, 0.0], [0.0, 0.0, 30.0]]);
    let m = through_to_point(&circles, apex, &[side], 2e-3).unwrap();
    assert_valid(&m.body);
    assert_certified(&m, 1, 2e-3);
    let v = volume_of(&m.body);
    assert!((v - cone).abs() < 1e-6 * cone, "{v} against {cone}");
    let bowed = polyline(&[
        [15.0, 0.0, 0.0],
        [10.0, 0.0, 10.0],
        [7.0, 0.0, 20.0],
        [0.0, 0.0, 30.0],
    ]);
    let m = through_to_point(&circles, apex, &[bowed], 2e-3).unwrap();
    assert_valid(&m.body);
    let v = volume_of(&m.body);
    assert!(v > cone * 1.02 && v < pi * 225.0 * 30.0, "{v}");
    let squares = [
        Section::new(level(0.0), square(15.0)),
        Section::new(level(10.0), square(10.0)),
    ];
    let corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
        .map(|(x, y)| polyline(&[[15.0 * x, 15.0 * y, 0.0], [0.0, 0.0, 30.0]]));
    let m = through_to_point(&squares, apex, &corners, 2e-3).unwrap();
    assert_valid(&m.body);
    assert_eq!(m.faces.walls.len(), 4);
    let v = volume_of(&m.body);
    assert!((v - 9000.0).abs() < 1e-6 * 9000.0, "{v}");
}

/// The pin's `a_loft_to_a_point_through_sections_makes_one_wall_per_drawn_curve` (#34991): a
/// closed spline of five spans told to be one drawn curve, and a circle, on to a point: one wall
/// and the base, along a rail through them as without one.
#[test]
fn a_drawn_spline_through_a_circle_to_a_point_is_one_wall() {
    // the closed smooth cubic through the pin's five points, by its Bezier spans: tangents a
    // third of the chord between each point's neighbours, over 2
    let p = [
        [0.0, 12.0],
        [-11.41, 3.71],
        [-7.05, -9.71],
        [7.05, -9.71],
        [11.41, 3.71],
    ];
    let at = |i: usize| p[i % 5];
    let way = |i: usize| {
        let (a, b) = (at(i + 4), at(i + 1));
        [(b[0] - a[0]) / 6.0, (b[1] - a[1]) / 6.0]
    };
    let spline: Vec<Segment> = (0..5)
        .map(|i| {
            let (a, b, s, e) = (at(i), at(i + 1), way(i), way(i + 1));
            Segment::cubic(
                Point2::new(a[0], a[1]),
                Point2::new(a[0] + s[0], a[1] + s[1]),
                Point2::new(b[0] - e[0], b[1] - e[1]),
                Point2::new(b[0], b[1]),
            )
        })
        .collect();
    let sections = [
        Section::new(level(0.0), spline).with_joins(vec![false, true, true, true, true]),
        Section::new(level(10.0), circle(6.0)).with_joins(vec![false]),
    ];
    let apex = Point3::new(0.0, 0.0, 30.0);
    let plain = scx_make::loft::loft_to_point(
        &sections,
        apex,
        LoftEnd::Free,
        &mut PlainCx::new().cx(&fine()),
    )
    .unwrap();
    let rail = polyline(&[[0.0, 12.0, 0.0], [0.0, 6.0, 10.0], [0.0, 0.0, 30.0]]);
    let railed = through_to_point(&sections, apex, &[rail], 2e-3).unwrap();
    // The rail turns at the circle, and the wall is cut into two faces there (PF10626).
    for (m, walls) in [(plain, 1), (railed, 2)] {
        assert_valid(&m.body);
        assert_eq!(m.faces.walls.len(), walls);
    }
}

/// Arches 100 wide whose tops stand 50 out at x = 30 (z = 0) and x = 70 (z = `high`), each a cubic
/// closed by a line, and the rail from the one's top to the other's through `middle` half way up.
fn arches(middle: f64, high: f64) -> ([Section; 2], NurbsCurve<3>) {
    let across = |x: f64| (8.0 * x - 100.0) / 6.0;
    let arch = |z: f64, top: f64| {
        let p = Point2::new;
        let out = p(across(top), -200.0 / 3.0);
        let (a, b) = (p(0.0, 0.0), p(100.0, 0.0));
        Section::new(
            level(z),
            vec![Segment::cubic(a, out, out, b), Segment::line(b, a)],
        )
    };
    let by = across(middle);
    let rail = bezier(vec![
        [30.0, -50.0, 0.0],
        [by, -50.0, high / 3.0],
        [by, -50.0, 2.0 * high / 3.0],
        [70.0, -50.0, high],
    ]);
    ([arch(0.0, 30.0), arch(high, 70.0)], rail)
}

/// Two arches 100 wide whose tops stand at x = 30 (z = 0) and x = 70 (z = 2), a cubic closed by a
/// line, lofted along a rail from the one's top to the other's that lies at `middle` half way (its
/// height 2 t, solidcore #38038). The arches' middles move sideways, so the loft's own direction
/// leans far from z; stations turned about it are tipped through each other, and the body has no
/// volume or reaches past its sections.
///
/// Each station belongs in its own plane z = 2 f: the arches' plain blend there, sized by k and
/// turned about its middle (the centroid of its outline by length) so that its top is on the
/// rail's point. The volume is 2 times the integral of k^2 A, A the blend's area, by Simpson's rule
/// apart from the kernel: 5971.845, 6522.799 and 8382.266.
#[test]
fn a_curved_rail_keeps_the_stations_between_parallel_sections_in_their_planes() {
    let mut wrong = Vec::new();
    for (middle, want) in [
        (55.0, 5_971.845_367),
        (65.0, 6_522.798_687),
        (80.0, 8_382.266_143),
    ] {
        let (sections, rail) = arches(middle, 2.0);
        let made = match railed(&sections, &[rail], 1e-3) {
            Ok(made) => made,
            Err(e) => {
                wrong.push(format!("{middle}: {e:?}"));
                continue;
            }
        };
        let found = scx_check::check(
            &made.body,
            &mut PlainCx::new().cx(&fine()),
            scx_check::Scope::Full,
        )
        .unwrap();
        let (got, (_, z)) = (volume(&made.body), reach(&made.body));
        let inside = z[0] > -0.05 && z[1] < 2.05;
        if !inside || (got - want).abs() > 5e-3 * want || !found.list.is_empty() {
            let first = found.list.first();
            wrong.push(format!("{middle}: {got}, want {want}, z {z:?}, {first:?}"));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The axis such a span's stations turn about is read off trial stations, so the result owes it in
/// both modes (`railed_owing` compares them). Where they fold they turn about the planes' normal
/// (the arches 2 apart). Where they only lean they keep the loft's own direction: 40 apart, the
/// rail through x = 65, each station turned about the line of the middles, the walls so made
/// enclose 128863 by the divergence theorem apart from the kernel, and 130450 turned about the
/// normal. A loft whose sections are each their own half turn about one line along the normal
/// owes nothing: both axes are one.
#[test]
fn the_axis_a_leaning_span_turns_about_is_owed() {
    let axis = scx_num::cert::Owed::StationAxis;
    for (middle, high, want) in [(80.0, 2.0, 8_382.266), (65.0, 40.0, 128_863.0)] {
        let (sections, rail) = arches(middle, high);
        let (m, owed) = railed_owing(&sections, &[rail], 1e-3);
        assert!(owed.contains(&axis), "{middle} {high}: {owed:?}");
        let got = volume(&m.body);
        assert!((got - want).abs() < 4e-3 * want, "{middle} {high}: {got}");
    }
    let bowed = bezier(vec![[1.0, 1.0, 0.0], [2.0, 2.0, 5.0], [1.0, 1.0, 10.0]]);
    let squares = [0.0, 10.0].map(|z| Section::new(level(z), square(1.0)));
    let (m, owed) = railed_owing(&squares, &[bowed], 1e-3);
    assert!(m.faces.certificate.wires > 2, "stations were built");
    assert!(!owed.contains(&axis), "{owed:?}");
}

/// Rectangles `2 x` by `2 y` wide at each `[x, y, z]` of `levels`, held to the four polylines
/// through the corners such rectangles have at `along`, within `tolerance`; and the rails.
fn boxed(
    levels: &[[f64; 3]],
    along: &[[f64; 3]],
    tolerance: f64,
) -> (Result<Made<LoftFaces>, LoftError>, Vec<NurbsCurve<3>>) {
    let corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    let sections: Vec<Section> = levels
        .iter()
        .map(|&[x, y, z]| Section::new(level(z), polygon(&corners.map(|(a, b)| (a * x, b * y)))))
        .collect();
    let rails: Vec<NurbsCurve<3>> = corners
        .iter()
        .map(|&(a, b)| {
            let points: Vec<[f64; 3]> = along.iter().map(|&[x, y, z]| [a * x, b * y, z]).collect();
            polyline(&points)
        })
        .collect();
    (railed(&sections, &rails, tolerance), rails)
}

/// The largest distance from 60 points along `rail` to the nearest edge of `b`.
fn off_the_edges(b: &Brep, rail: &NurbsCurve<3>) -> f64 {
    let d = rail.domain();
    let mut worst = 0.0_f64;
    for i in 0..=60 {
        let t = d.min() + (d.max() - d.min()) * f64::from(i) / 60.0;
        let q = Point3::from_array(rail.point(t, Approach::Above).unwrap());
        let near = b.edges().filter_map(|e| match e.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => {
                let foot = curve
                    .invert_within(q, Some(interval), &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
                Some(curve.foot_within(interval, q, foot).distance)
            }
            scx_brep::EdgeShape::Collapsed => None,
        });
        worst = worst.max(near.fold(f64::INFINITY, f64::min));
    }
    worst
}

// PF10626, pin #41707: the flat walls at x = -1 and 1 hold every rail whatever the edges do, and
// the walls between them ran as a parabola through the sections (133.33 for 120, 338.33 for 295).
// Between the sections the walls are ruled, so each volume is two prismoids. A rail's corner is an
// edge: two faces a wall.
#[test]
fn rails_that_turn_at_a_section_crease_the_walls_there() {
    for (levels, want) in [
        ([[1.0, 1.0, 0.0], [1.0, 2.0, 10.0], [1.0, 1.0, 20.0]], 120.0),
        (
            [[1.0, 1.0, -20.0], [1.0, 3.0, 0.0], [1.0, 1.5, 15.0]],
            295.0,
        ),
        // both ways: two frustums of a pyramid
        (
            [[1.0, 1.0, 0.0], [2.0, 2.0, 10.0], [1.0, 1.0, 20.0]],
            560.0 / 3.0,
        ),
        ([[1.0, 1.0, 0.0], [1.0, 1.01, 10.0], [1.0, 1.0, 20.0]], 80.4),
    ] {
        let (m, rails) = boxed(&levels, &levels, 2e-3);
        let m = m.unwrap();
        full_clean(&m.body, "creased");
        assert_eq!(m.faces.walls.len(), 8, "{want}");
        let v = volume_of(&m.body);
        assert!((v - want).abs() <= 1e-9 * want, "{v} for {want}");
        for rail in &rails {
            let off = off_the_edges(&m.body, rail);
            assert!(off <= 1e-9, "{off} for {want}");
        }
    }
}

// The same corner halfway between two sections, where the walls run smooth: stations hold the
// edges to the tolerance (133.33 before, the rail inside the flat walls again).
#[test]
fn rails_that_turn_between_sections_hold_the_edges_within_the_tolerance() {
    let levels = [[1.0, 1.0, 0.0], [1.0, 2.0, 10.0], [1.0, 1.0, 20.0]];
    let (m, rails) = boxed(&[levels[0], levels[2]], &levels, 2e-3);
    let m = m.unwrap();
    assert_valid(&m.body);
    let v = volume_of(&m.body);
    // the tolerance over the two walls the rails move, 2 by 20 each
    assert!((v - 120.0).abs() <= 2e-3 * 80.0, "{v}");
    for rail in &rails {
        let off = off_the_edges(&m.body, rail);
        assert!(off <= 2e-3, "{off}");
    }
}

// Round ends on flat sides: the rails are where a flat side runs on smooth into a half circle of
// radius 1. A slice is a 2 by 2 h rectangle and near enough a unit circle, h ruled between the
// sections. Straight rails up the walls' own edges ask for nothing the two plain lofts, each
// between two sections, do not have: the solid is theirs, whichever of the edges have a rail.
#[test]
fn rails_that_turn_where_flat_and_round_walls_meet_hold_both() {
    let p = Point2::new;
    let levels = [(1.0, 0.0), (2.0, 10.0), (1.0, 20.0)];
    let sections = levels.map(|(h, z)| {
        let outline = vec![
            Segment::line(p(1.0, -h), p(1.0, h)),
            Segment::arc(p(0.0, h), p(1.0, h), p(-1.0, h), Sense::Forward),
            Segment::line(p(-1.0, h), p(-1.0, -h)),
            Segment::arc(p(0.0, -h), p(-1.0, -h), p(1.0, -h), Sense::Forward),
        ];
        Section::new(level(z), outline)
    });
    let rails = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
        .map(|(a, b)| polyline(&levels.map(|(h, z)| [a, b * h, z])));
    let half = |k: usize| {
        let m = scx_make::loft::loft(
            &sections[k..k + 2],
            &Loft::new(LoftRules::as_saved()),
            &mut PlainCx::new().cx(&fine()),
        )
        .unwrap();
        volume_of(&m.body)
    };
    let want = half(0) + half(1);
    let drawn = 120.0 + 20.0 * core::f64::consts::PI;
    assert!((want - drawn).abs() <= 5e-4 * drawn, "{want}");
    for some in [&rails[..], &rails[..3], &rails[1..3], &rails[..1]] {
        let m = railed(&sections, some, 2e-3).unwrap();
        full_clean(&m.body, "round ends");
        let v = volume_of(&m.body);
        assert!((v - want).abs() <= 1e-9 * want, "{} rails: {v}", some.len());
    }
}

// A smooth rail sampled to chords turns a little at every vertex, and a section on one of them is
// no edge (SolidCraft draws every curved rail so). The parabola y = 1 + z (20 - z) / 100 in 80
// chords, the middle section on its vertex at z = 10: four smooth walls, 400 / 3 under them.
#[test]
fn a_smooth_rail_drawn_as_chords_creases_no_wall() {
    let y = |z: f64| 1.0 + z * (20.0 - z) / 100.0;
    let along: Vec<[f64; 3]> = (0..=80)
        .map(|i| 0.25 * f64::from(i))
        .map(|z| [1.0, y(z), z])
        .collect();
    let levels = [0.0, 10.0, 20.0].map(|z| [1.0, y(z), z]);
    let (m, _) = boxed(&levels, &along, 2e-3);
    let m = m.unwrap();
    full_clean(&m.body, "chords");
    assert_eq!(m.faces.walls.len(), 4);
    let v = volume_of(&m.body);
    assert!((v - 400.0 / 3.0).abs() <= 2e-3 * 80.0, "{v}");
}

/// [`polyline`] stored at degree 2: the same line, every vertex a double knot.
fn raised(points: &[[f64; 3]]) -> NurbsCurve<3> {
    let mid = |a: [f64; 3], b: [f64; 3]| [0, 1, 2].map(|i| 0.5 * (a[i] + b[i]));
    let mut net = vec![points[0]];
    let mut knots = vec![0.0; 3];
    for (i, w) in points.windows(2).enumerate() {
        net.extend([mid(w[0], w[1]), w[1]]);
        knots.extend([(i + 1) as f64; 2]);
    }
    knots.push((points.len() - 1) as f64);
    NurbsCurve::new(KnotVector::new(2, knots).unwrap(), net, None).unwrap()
}

/// `rails` through the corners of rectangles `2 x` by `2 y` wide at `along`, each `drawn`.
fn corner_rails(
    along: &[[f64; 3]],
    drawn: impl Fn(&[[f64; 3]]) -> NurbsCurve<3>,
) -> Vec<NurbsCurve<3>> {
    [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
        .iter()
        .map(|&(a, b)| {
            let at: Vec<[f64; 3]> = along.iter().map(|&[x, y, z]| [a * x, b * y, z]).collect();
            drawn(&at)
        })
        .collect()
}

fn rectangles(levels: &[[f64; 3]]) -> Vec<Section> {
    let corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    levels
        .iter()
        .map(|&[x, y, z]| Section::new(level(z), polygon(&corners.map(|(a, b)| (a * x, b * y)))))
        .collect()
}

// The walls are the line's, not its drawing's: a point put in anywhere on a straight leg, the other
// way along it, or the line stored at degree 2 leave the eight faces and the 120 they were. Counted
// by the chord beside the corner alone, a point 5 / 64 mm from it made them four smooth ones.
#[test]
fn a_rails_corner_is_the_same_however_its_legs_are_drawn() {
    let levels = [[1.0, 1.0, 0.0], [1.0, 2.0, 10.0], [1.0, 1.0, 20.0]];
    let sections = rectangles(&levels);
    let near = |f: f64| [1.0, 2.0 - f, 10.0 - 10.0 * f];
    let past = |f: f64| [1.0, 2.0 - f, 10.0 + 10.0 * f];
    let (a, b, c) = (levels[0], levels[1], levels[2]);
    let drawings = [
        vec![a, b, c],
        vec![a, near(1.0 / 64.0), b, c],
        vec![a, near(1.0 / 128.0), b, c],
        // nearer than the tolerance, both sides
        vec![a, near(1e-2), near(1e-5), b, past(1e-5), past(0.5), c],
    ];
    for (i, line) in drawings.iter().enumerate() {
        let back: Vec<[f64; 3]> = line.iter().rev().copied().collect();
        for (how, rails) in [
            ("drawn", corner_rails(line, polyline)),
            ("degree 2", corner_rails(line, raised)),
            ("reversed", corner_rails(&back, polyline)),
        ] {
            let tag = format!("{i}, {how}");
            let m = railed(&sections, &rails, 2e-3).unwrap_or_else(|e| panic!("{tag}: {e}"));
            full_clean(&m.body, &tag);
            assert_eq!(m.faces.walls.len(), 8, "{tag}");
            let v = volume_of(&m.body);
            assert!((v - 120.0).abs() <= 1e-9 * 120.0, "{tag}: {v}");
        }
    }
}

/// The line through `a`, `b` and `c` at degree 2, its inner control points the shares `f` and `g` of
/// the way from `b` to `a` and to `c`: at 0 it comes to a stand at `b` on that side.
fn paced(f: f64, g: f64) -> impl Fn(&[[f64; 3]]) -> NurbsCurve<3> {
    move |p| {
        let part = |q: [f64; 3], f: f64| [0, 1, 2].map(|i| p[1][i] + f * (q[i] - p[1][i]));
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let net = vec![p[0], part(p[0], f), p[1], part(p[2], g), p[2]];
        NurbsCurve::new(knots, net, None).unwrap()
    }
}

// Nor does how fast the line is run through: rails that stand still at the corner, on both sides or
// on one, have no tangent there, and the walls ran smooth past it (four, 120.0004). Straight rails
// that stand at a section are no corner.
#[test]
fn a_rail_that_stands_still_at_its_corner_still_turns_there() {
    let bent = [[1.0, 1.0, 0.0], [1.0, 2.0, 10.0], [1.0, 1.0, 20.0]];
    let straight = [[1.0, 1.0, 0.0], [1.0, 1.0, 10.0], [1.0, 1.0, 20.0]];
    for (levels, walls, want) in [(bent, 8, 120.0), (straight, 4, 80.0)] {
        let sections = rectangles(&levels);
        for (f, g) in [(0.5, 0.5), (1e-5, 1e-5), (0.0, 0.0), (0.0, 0.5), (0.5, 0.0)] {
            let tag = format!("{want}: {f}, {g}");
            let rails = corner_rails(&levels, paced(f, g));
            let m = railed(&sections, &rails, 2e-3).unwrap_or_else(|e| panic!("{tag}: {e}"));
            full_clean(&m.body, &tag);
            assert_eq!(m.faces.walls.len(), walls, "{tag}");
            let v = volume_of(&m.body);
            assert!((v - want).abs() <= 1e-9 * want, "{tag}: {v}");
        }
    }
}

// The control: the parabola in 80 chords, each chord cut in two, and at degree 2, still creases
// no wall.
#[test]
fn a_smooth_rails_chords_cut_in_two_crease_no_wall() {
    let y = |z: f64| 1.0 + z * (20.0 - z) / 100.0;
    let chords: Vec<[f64; 3]> = (0..=80)
        .map(|i| 0.25 * f64::from(i))
        .map(|z| [1.0, y(z), z])
        .collect();
    let mut cut = Vec::new();
    for w in chords.windows(2) {
        cut.push(w[0]);
        cut.push([0, 1, 2].map(|i| 0.5 * (w[0][i] + w[1][i])));
    }
    cut.push(chords[80]);
    let sections = rectangles(&[0.0, 10.0, 20.0].map(|z| [1.0, y(z), z]));
    for (how, rails) in [
        ("cut", corner_rails(&cut, polyline)),
        ("degree 2", corner_rails(&chords, raised)),
    ] {
        let m = railed(&sections, &rails, 2e-3).unwrap();
        assert_valid(&m.body);
        assert_eq!(m.faces.walls.len(), 4, "{how}");
        let v = volume_of(&m.body);
        assert!((v - 400.0 / 3.0).abs() <= 2e-3 * 80.0, "{how}: {v}");
    }
}

/// A rail up the corner (1, 1) of a square prism that leaves it by half a millimetre halfway, and
/// stations that are the skin's own rows, the rail where it meets them: inside the wall x = 1.
struct Loose([NurbsCurve<3>; 1]);

impl Guides for Loose {
    fn rails(&self) -> &[NurbsCurve<3>] {
        &self.0
    }

    fn nodes(&self, wire: &Wire<'_>) -> Result<Vec<RailNode>, LoftError> {
        let [_, _, z] = wire.curve.point(0.0, Approach::Above)?;
        let t = z / 10.0;
        let [_, y, _] = self.0[0].point(t, Approach::Above)?;
        Ok(vec![RailNode {
            t,
            u: 1.0 + (y + 1.0) / 2.0,
        }])
    }

    fn station(&self, _: usize, _: f64, skin: &NurbsCurve<3>) -> Result<NurbsCurve<3>, LoftError> {
        Ok(skin.clone())
    }
}

// A guide that puts each station's node inside the flat wall does not free the edge the rail runs
// along from section to section: the prism of volume 80 left it by 0.5 mm without a word. Free ends
// and square ones go through the one certificate.
#[test]
fn stations_inside_a_wall_do_not_free_the_edge_a_rail_runs_along() {
    let sections = rectangles(&[[1.0, 1.0, 0.0], [1.0, 1.0, 20.0]]);
    let rail = polyline(&[[1.0, 1.0, 0.0], [1.0, 0.5, 10.0], [1.0, 1.0, 20.0]]);
    let square = LoftEnd::Square {
        weight: 1.0,
        order: 1,
    };
    for how in [
        Loft::new(LoftRules::as_saved()),
        Loft::new(LoftRules::as_saved()).with_ends(square, square),
    ] {
        let made = loft_guided(
            &sections,
            &how,
            &Loose([rail.clone()]),
            tol(2e-3),
            &mut PlainCx::new().cx(&fine()),
        );
        let e = made.map(|m| volume_of(&m.body)).unwrap_err();
        let MakeError::Loft(LoftError::Refused(LoftRefusal::RailPastStationCap {
            rail,
            reached,
            ..
        })) = e
        else {
            panic!("{e:?}");
        };
        assert_eq!(rail, 0);
        assert!((reached - 0.5).abs() <= 1e-2, "{reached}");
    }
}

// The sides x = -1 and 1 each have joints 0.5 um from their corners, where they run straight on, and
// the rails run between the two, 0.1 um from the joint. The guide has the rail on neither, so both
// edges are held where the rails turn halfway between the sections.
#[test]
fn a_joint_nearer_a_rail_than_the_corner_does_not_hide_it() {
    let d = 5e-4;
    let corners = [
        (-1.0, -1.0),
        (1.0, -1.0),
        (1.0, -1.0 + d),
        (1.0, 1.0 - d),
        (1.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 1.0 - d),
        (-1.0, -1.0 + d),
    ];
    let sections = [0.0, 20.0].map(|z| Section::new(level(z), polygon(&corners)));
    let e = 4e-4;
    let line = [
        [1.0, 1.0 - e, 0.0],
        [1.0, 2.0 - e, 10.0],
        [1.0, 1.0 - e, 20.0],
    ];
    let rails = corner_rails(&line, polyline);
    let m = railed(&sections, &rails, 2e-3).unwrap();
    assert_valid(&m.body);
    let v = volume_of(&m.body);
    // the tolerance over the two walls the rails move
    assert!((v - 120.0).abs() <= 2.5e-3 * 80.0, "{v}");
    for s in &m.faces.certificate.spans {
        // held by an edge, and the nodes given are the ones it was held at
        assert_eq!(s.nodes[0].uv.x, s.nodes[1].uv.x);
        assert_eq!(s.nodes[0].uv.x.fract(), 0.0);
    }
}

// Each face is named after the section's segment it runs over: a wall cut into faces at a rail's
// corner has an entry for each of them, in the order the faces are given.
#[test]
fn every_face_of_a_wall_cut_at_a_corner_names_its_segment() {
    let apex = Point3::new(0.0, 0.0, 30.0);
    let levels = [
        [1.0, 1.0, 0.0],
        [2.0, 2.0, 10.0],
        [2.5, 2.5, 20.0],
        [1.0, 1.0, 30.0],
    ];
    let boxed = |n: usize| boxed(&levels[..n], &levels[..n], 2e-3).0.unwrap();
    let pointed = {
        let mut line = levels[..2].to_vec();
        line.push([0.0, 0.0, 30.0]);
        let rails = corner_rails(&line, polyline);
        through_to_point(&rectangles(&levels[..2]), apex, &rails, 2e-3).unwrap()
    };
    // (loft, sections, faces a wall)
    for (m, n, bands) in [(boxed(3), 3, 2), (boxed(4), 4, 3), (pointed, 2, 2)] {
        assert_eq!(m.faces.walls.len(), 4 * bands);
        let want: Vec<Vec<usize>> = (0..4 * bands).map(|f| vec![f / bands]).collect();
        assert_eq!(m.faces.sources.len(), n);
        for sources in &m.faces.sources {
            assert_eq!(sources, &want);
        }
        // and the face is where that segment is: band b of a wall holds its segment of section b
        for (f, &id) in m.faces.walls.iter().enumerate() {
            let [x, y, z] = levels[f % bands];
            let ends = [(-x, -y), (x, -y), (x, y), (-x, y), (-x, -y)];
            let surface = m.body.face(id).unwrap().surface();
            for (a, b) in [ends[f / bands], ends[f / bands + 1]] {
                let p = Point3::new(a, b, z);
                let off = surface
                    .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
                    .into_foot()
                    .distance;
                assert!(off <= 1e-9, "face {f}: {off}");
            }
        }
    }
}
