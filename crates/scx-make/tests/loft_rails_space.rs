// Written for solidcorex. Apache-2.0.
//! `loft_rails_space` (the pin's #23617, guide rails through sections in space), judged
//! against closed forms: a non-planar curve carried along a straight rail sweeps the
//! translational sheet; the same curve doubled at the far end, between two line rails, the
//! ruled sheet that scales it; a quarter-circle rail stays on the sheet within the
//! tolerance at its exact points. Then the pin's application case (one, two and three rails
//! through two spline sections in space, and a planar section with one in space), and the
//! refusals: a rail off a section, a rail turning back, a closed section.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use std::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};
use std::sync::Arc;

use scx_brep::Document;
use scx_curve::Curve;
use scx_make::loft::{
    CurveSection, LoftError, LoftRefusal, OpenSection, Section, SpaceEnds, SpaceLoft, SpaceSection,
    SpaceSkin, loft_rails_space, open_space_curves,
};
use scx_make::{Made, MakeError, PatchSide, RailFit};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::fit::{End, Param, interpolate, parameters};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_planar::Segment;
use scx_surface::Surface;
use scx_surface::certificate::SpanBound;

/// A document of resolution 1e-7.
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

/// The polyline through `points`, its knots at their counts.
fn polyline(points: Vec<[f64; 3]>) -> NurbsCurve<3> {
    let n = points.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64));
    knots.push((n - 1) as f64);
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap()
}

/// The cubic through `fit`, at chord-length parameters, free ends.
fn spline(fit: &[[f64; 3]]) -> NurbsCurve<3> {
    let t = parameters(fit, Param::ChordLength).unwrap();
    interpolate(fit, &t, 3, &End::Point, &End::Point)
        .unwrap()
        .into_curve()
        .unwrap()
}

/// A section in space.
fn space(curve: NurbsCurve<3>) -> CurveSection {
    CurveSection { curve, plane: None }
}

/// The non-planar cubic of the closed-form cases: it rises to z = 3.75 and swings across y.
const BOW: [[f64; 3]; 4] = [
    [-10.0, 0.0, 0.0],
    [-3.0, 2.0, 5.0],
    [3.0, -2.0, 5.0],
    [10.0, 0.0, 0.0],
];

/// `BOW` at the Bezier parameter `u`.
fn bow_at(u: f64) -> Point3 {
    let b = [
        fmath::powi(1.0 - u, 3),
        3.0 * u * (1.0 - u) * (1.0 - u),
        3.0 * u * u * (1.0 - u),
        fmath::powi(u, 3),
    ];
    let mut q = Vec3::ZERO;
    for (w, c) in b.iter().zip(BOW) {
        q += Vec3::from_array(c) * *w;
    }
    q.to_point()
}

/// `BOW` moved by `by` and scaled about the origin by `k`.
fn bow(k: f64, by: [f64; 3]) -> NurbsCurve<3> {
    bezier(
        BOW.iter()
            .map(|p| [k * p[0] + by[0], k * p[1] + by[1], k * p[2] + by[2]])
            .collect(),
    )
}

fn lofted(
    sections: &[CurveSection],
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    tolerance: f64,
) -> Result<Made<SpaceLoft>, LoftError> {
    lofted_with(sections, rails, fit, tolerance, SpaceEnds::Open)
}

fn lofted_with(
    sections: &[CurveSection],
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    tolerance: f64,
    ends: SpaceEnds,
) -> Result<Made<SpaceLoft>, LoftError> {
    match loft_rails_space(
        sections,
        rails,
        fit,
        Accuracy::new(Length::from_mm(tolerance)).unwrap(),
        ends,
        &mut PlainCx::new().cx(&fine()),
    ) {
        Ok(m) => Ok(m),
        Err(MakeError::Loft(e)) => Err(e),
        Err(other) => panic!("not a loft error: {other:?}"),
    }
}

/// The sheet's one face.
fn face(m: &Made<SpaceLoft>) -> scx_brep::FaceId {
    let SpaceSkin::Sheet(f) = m.faces.skin else {
        panic!("not a sheet: {:?}", m.faces.skin);
    };
    f
}

fn sheet(m: &Made<SpaceLoft>) -> Arc<NurbsSurface<3>> {
    let Surface::Nurbs(s) = m.body.face(face(m)).unwrap().surface() else {
        panic!("not a NURBS sheet");
    };
    s.clone()
}

fn at(s: &NurbsSurface<3>, u: f64, v: f64) -> Point3 {
    Point3::from_array(s.point([u, v], [Approach::Above; 2]).unwrap())
}

/// Every span proved within `tol` (else the loft is refused at the cap).
fn assert_certified(m: &Made<SpaceLoft>, rails: usize, tol: f64) {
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

/// The distance from `q` to the sheet of `m`.
fn off(m: &Made<SpaceLoft>, q: Point3) -> f64 {
    let s = m.body.face(face(m)).unwrap().surface();
    s.invert(q, None, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .foot()
        .distance
}

#[test]
fn a_bow_along_a_straight_rail_sweeps_the_translational_sheet() {
    // The bow and its copy 20 along y, the rail the line through their starts: every
    // station is the bow moved along y, so the sheet is bow(u) + (0, y, 0).
    let sections = [space(bow(1.0, [0.0; 3])), space(bow(1.0, [0.0, 20.0, 0.0]))];
    let rail = bezier(vec![[-10.0, 0.0, 0.0], [-10.0, 20.0, 0.0]]);
    for fit in [RailFit::Scale, RailFit::Stretch] {
        let m = lofted(&sections, core::slice::from_ref(&rail), fit, 1e-6).unwrap();
        assert_certified(&m, 1, 1e-6);
        let s = sheet(&m);
        for i in 0..=10 {
            for j in 0..=10 {
                let (u, v) = (f64::from(i) / 10.0, f64::from(j) / 10.0);
                let p = at(&s, u, v);
                let want = bow_at(u) + Vec3::new(0.0, 20.0 * v, 0.0);
                assert!(
                    p.distance(want) <= 1e-9,
                    "{fit:?} {u} {v}: {p:?} vs {want:?}"
                );
            }
        }
    }
}

/// PF1775 (SolidCraft's `a_hull_side_follows_a_stem_that_turns_tightly`, whose planar
/// sections were built 42.7 mm and 578.5 mm off their rails at a tolerance of 0.5 with the
/// sheet's accuracy raised): a rail the skin cannot be held to by [`MAX_WIRES`] wires is
/// refused by name, the pin's `RailPastStationCap`. Here the bow along a rail zigzagging 0.2
/// either side of its straight line with 400 teeth, more kinks than the cap has spans.
///
/// [`MAX_WIRES`]: scx_make::loft::MAX_WIRES
#[test]
fn a_rail_not_held_by_the_wire_cap_is_refused() {
    let sections = [space(bow(1.0, [0.0; 3])), space(bow(1.0, [0.0, 20.0, 0.0]))];
    let teeth = 400;
    let rail = polyline(
        (0..=2 * teeth)
            .map(|i| {
                let side = if i == 0 || i == 2 * teeth {
                    0.0
                } else if i % 2 == 1 {
                    0.2
                } else {
                    -0.2
                };
                [
                    -10.0 + side,
                    20.0 * f64::from(i) / f64::from(2 * teeth),
                    0.0,
                ]
            })
            .collect(),
    );
    let tol = 1e-3;
    match lofted(&sections, &[rail], RailFit::Scale, tol) {
        Err(LoftError::Refused(LoftRefusal::RailPastStationCap {
            asked,
            reached,
            wires,
        })) => {
            assert_eq!(asked, tol);
            assert!(reached > tol, "{reached}");
            assert_eq!(wires, scx_make::loft::MAX_WIRES);
        }
        other => panic!("{:?}", other.map(|_| ())),
    }
}

#[test]
fn a_bow_doubled_between_line_rails_is_the_ruled_sheet_that_scales_it() {
    // The far section is the bow doubled about the origin and moved 20 along y; the rails
    // join the ends. At the share f along, the section is (1 + f) bow(u) + (0, 20 f, 0).
    let sections = [space(bow(1.0, [0.0; 3])), space(bow(2.0, [0.0, 20.0, 0.0]))];
    let rails = [
        bezier(vec![[-10.0, 0.0, 0.0], [-20.0, 20.0, 0.0]]),
        bezier(vec![[10.0, 0.0, 0.0], [20.0, 20.0, 0.0]]),
    ];
    let m = lofted(&sections, &rails, RailFit::Scale, 1e-6).unwrap();
    assert_certified(&m, 2, 1e-6);
    let s = sheet(&m);
    for i in 0..=10 {
        for j in 0..=10 {
            let (u, v) = (f64::from(i) / 10.0, f64::from(j) / 10.0);
            let p = at(&s, u, v);
            let want = (bow_at(u).to_vec() * (1.0 + v)).to_point() + Vec3::new(0.0, 20.0 * v, 0.0);
            assert!(p.distance(want) <= 1e-9, "{u} {v}: {p:?} vs {want:?}");
        }
    }
}

#[test]
fn a_quarter_circle_rail_stays_on_the_sheet_at_its_exact_points() {
    // The rail is the quarter of the circle about (0, 10, 0) of radius 10 sqrt 2 from the
    // bow's start to its copy's: a rational quadratic, checked at the circle's own points.
    let sections = [space(bow(1.0, [0.0; 3])), space(bow(1.0, [0.0, 20.0, 0.0]))];
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let rail = NurbsCurve::new(
        kv,
        vec![[-10.0, 0.0, 0.0], [-20.0, 10.0, 0.0], [-10.0, 20.0, 0.0]],
        Some(vec![1.0, FRAC_1_SQRT_2, 1.0]),
    )
    .unwrap();
    let tol = 1e-4;
    let m = lofted(&sections, core::slice::from_ref(&rail), RailFit::Scale, tol).unwrap();
    assert_certified(&m, 1, tol);
    assert!(
        m.faces.certificate.wires >= 3,
        "{}",
        m.faces.certificate.wires
    );
    for i in 0..=32 {
        let a = 1.25 * PI - 0.5 * PI * f64::from(i) / 32.0;
        let q = Point3::new(
            10.0 * SQRT_2 * fmath::cos(a),
            10.0 + 10.0 * SQRT_2 * fmath::sin(a),
            0.0,
        );
        let d = off(&m, q);
        assert!(d <= tol, "{a}: {d}");
    }
    // The sheet's ends are the sections.
    let s = sheet(&m);
    for i in 0..=10 {
        let u = f64::from(i) / 10.0;
        assert!(at(&s, u, 0.0).distance(bow_at(u)) <= 1e-9);
        let far = bow_at(u) + Vec3::new(0.0, 20.0, 0.0);
        assert!(at(&s, u, 1.0).distance(far) <= 1e-9);
    }
}

/// The pin's rail: 41 points at t = i / 40, b = sin(pi t), from (x0, 0, z0) out to `x_mid`,
/// `z_mid` at y = 20 and back to (x0, 40, z0).
fn rail_pts(x0: f64, x_mid: f64, z0: f64, z_mid: f64) -> Vec<[f64; 3]> {
    (0..=40)
        .map(|i| {
            let t = f64::from(i) / 40.0;
            let b = fmath::sin(PI * t);
            [x0 + (x_mid - x0) * b, 40.0 * t, z0 + (z_mid - z0) * b]
        })
        .collect()
}

/// The pin's sections: splines through five points, at y = 0 and y = 40.
fn pin_section(y: f64) -> CurveSection {
    space(spline(&[
        [-40.0, y, -4.0],
        [-20.0, y, -1.0],
        [0.0, y, 0.0],
        [20.0, y, -1.0],
        [40.0, y, -4.0],
    ]))
}

/// The largest distance from `points` to the sheet of `m`.
fn worst(m: &Made<SpaceLoft>, points: &[[f64; 3]]) -> f64 {
    points
        .iter()
        .map(|&p| off(m, Point3::from_array(p)))
        .fold(0.0, f64::max)
}

// The pin's `loft_sheet_space_follows_one_two_and_three_rails` (application
// `loft_rails_tests.rs`), its bounds kept: the rails' points within 0.05 of the sheet. Here the
// sheet is certified within the tolerance too.
#[test]
fn pin_space_sheet_follows_one_two_and_three_rails() {
    let (s1, s2) = (pin_section(0.0), pin_section(40.0));
    let sections = [s1, s2.clone()];
    let (right, left, mid) = (
        rail_pts(40.0, 55.0, -4.0, -4.0),
        rail_pts(-40.0, -50.0, -4.0, -4.0),
        rail_pts(0.0, 0.0, 0.0, 6.0),
    );
    let (r_right, r_left, r_mid) = (
        polyline(right.clone()),
        polyline(left.clone()),
        polyline(mid.clone()),
    );
    let tol = 1e-3;
    for fit in [RailFit::Scale, RailFit::Stretch] {
        let m = lofted(&sections, core::slice::from_ref(&r_right), fit, tol).unwrap();
        assert_certified(&m, 1, tol);
        let w = worst(&m, &right);
        assert!(w < 0.05, "1 rail {fit:?}: worst {w}");
        assert!(off(&m, Point3::new(0.0, 0.0, 0.0)) < 1e-4);
        assert!(off(&m, Point3::new(0.0, 40.0, 0.0)) < 1e-4);
    }
    for fit in [RailFit::Scale, RailFit::Stretch] {
        let m = lofted(&sections, &[r_left.clone(), r_right.clone()], fit, tol).unwrap();
        assert_certified(&m, 2, tol);
        for (k, r) in [&left, &right].into_iter().enumerate() {
            let w = worst(&m, r);
            assert!(w < 0.05, "2 rails {fit:?} rail {k}: worst {w}");
        }
    }
    let m = lofted(
        &sections,
        &[r_left.clone(), r_mid, r_right.clone()],
        RailFit::Scale,
        tol,
    )
    .unwrap();
    assert_certified(&m, 3, tol);
    for (k, r) in [&left, &mid, &right].into_iter().enumerate() {
        let w = worst(&m, r);
        assert!(w < 0.05, "3 rails rail {k}: worst {w}");
    }
    // A planar section (a line in the xz plane at z = -4) with the one in space.
    let flat = CurveSection {
        curve: bezier(vec![[-40.0, 0.0, -4.0], [40.0, 0.0, -4.0]]),
        plane: Some((Point3::ORIGIN, UnitVec3::Y)),
    };
    let m = lofted(&[flat, s2], &[r_left, r_right], RailFit::Scale, tol).unwrap();
    assert_certified(&m, 2, tol);
    for (k, r) in [&left, &right].into_iter().enumerate() {
        let w = worst(&m, r);
        assert!(w < 0.05, "mixed rail {k}: worst {w}");
    }
}

// The mixed part of the pin's `loft_sheet_space_follows_one_two_and_three_rails` (application
// `loft_rails_tests.rs`) as the application gives it: a planar section and one in space, matched by
// `open_space_curves` (the application's `open_space_sections`, KC-20) and held to two rails.
#[test]
fn a_planar_and_a_space_section_matched_follow_two_rails() {
    let xz = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let line = Segment::line(Point2::new(-40.0, -4.0), Point2::new(40.0, -4.0));
    let s2 = pin_section(40.0).curve;
    let on = Extent1d::new(s2.knots()[0], s2.knots()[s2.knots().len() - 1]).unwrap();
    let given = [
        OpenSection::Flat(Section::new(xz, vec![line])),
        OpenSection::Space(SpaceSection::new(vec![PatchSide::new(
            Curve::Nurbs(s2.into()),
            on,
        )])),
    ];
    let sections = open_space_curves(&given, &PlainCx::new().cx(&fine())).unwrap();
    assert_eq!(sections[0].plane, Some((Point3::ORIGIN, -UnitVec3::Y)));
    assert_eq!(sections[1].plane, None);
    let (left, right) = (
        rail_pts(-40.0, -50.0, -4.0, -4.0),
        rail_pts(40.0, 55.0, -4.0, -4.0),
    );
    let rails = [polyline(left.clone()), polyline(right.clone())];
    let tol = 1e-3;
    let m = lofted(&sections, &rails, RailFit::Scale, tol).unwrap();
    assert_certified(&m, 2, tol);
    for (k, r) in [&left, &right].into_iter().enumerate() {
        let w = worst(&m, r);
        assert!(w < 0.05, "mixed rail {k}: worst {w}");
    }
}

#[test]
fn a_rail_off_a_section_turning_back_or_a_closed_section_is_refused() {
    let sections = [space(bow(1.0, [0.0; 3])), space(bow(1.0, [0.0, 20.0, 0.0]))];
    // A rail that passes 5 off the far section.
    let off_rail = bezier(vec![[-10.0, 0.0, 0.0], [-15.0, 20.0, 0.0]]);
    assert_eq!(
        lofted(&sections, &[off_rail], RailFit::Scale, 1e-6).unwrap_err(),
        LoftError::Refused(LoftRefusal::OffSection {
            rail: 0,
            section: 1
        })
    );
    // Sections at y = 0, 20 and 10 on one straight rail: its parameters run 0, 1, 0.5.
    let back = [
        space(bow(1.0, [0.0; 3])),
        space(bow(1.0, [0.0, 20.0, 0.0])),
        space(bow(1.0, [0.0, 10.0, 0.0])),
    ];
    let rail = bezier(vec![[-10.0, 0.0, 0.0], [-10.0, 20.0, 0.0]]);
    assert_eq!(
        lofted(&back, core::slice::from_ref(&rail), RailFit::Scale, 1e-6).unwrap_err(),
        LoftError::Refused(LoftRefusal::RailTurnsBack { rail: 0 })
    );
    // A closed section.
    let closed = space(bezier(vec![
        [-10.0, 0.0, 0.0],
        [0.0, 0.0, 10.0],
        [10.0, 0.0, 0.0],
        [-10.0, 0.0, 0.0],
    ]));
    assert_eq!(
        lofted(
            &[closed, sections[1].clone()],
            &[rail],
            RailFit::Scale,
            1e-6
        )
        .unwrap_err(),
        LoftError::Refused(LoftRefusal::Mixed { section: 1 })
    );
}

/// The skew quadrilateral `(1, 0, 0.3), (0, 1, -0.3), (-1, 0, 0.3), (0, -1, -0.3)`, closed,
/// raised by `z`.
fn skew_loop(z: f64) -> NurbsCurve<3> {
    polyline(
        [
            [1.0, 0.0, 0.3],
            [0.0, 1.0, -0.3],
            [-1.0, 0.0, 0.3],
            [0.0, -1.0, -0.3],
            [1.0, 0.0, 0.3],
        ]
        .iter()
        .map(|p| [p[0], p[1], p[2] + z])
        .collect(),
    )
}

/// A tube's walls.
fn walls(m: &Made<SpaceLoft>) -> &[scx_brep::FaceId] {
    let SpaceSkin::Tube(w) = &m.faces.skin else {
        panic!("not a tube: {:?}", m.faces.skin);
    };
    w
}

/// `PF28b`: a closed loop in space carried 5 along `z` by a straight rail
/// through its first corner sweeps the open tube of its four sides moved along `z`, each a
/// plane strip as wide as the side runs across `z`: `4 sqrt 2 * 5`.
#[test]
fn a_closed_loop_in_space_along_a_straight_rail_sweeps_its_tube() {
    use scx_brep::op::Scratch;
    use scx_mass::RelAccuracy;
    let sections = [space(skew_loop(0.0)), space(skew_loop(5.0))];
    let rail = bezier(vec![[1.0, 0.0, -1.0], [1.0, 0.0, 7.0]]);
    let made = lofted(&sections, &[rail], RailFit::Scale, 1e-6).unwrap();
    assert_eq!(walls(&made).len(), 2);
    assert!(
        made.faces.certificate.spans.iter().all(|s| matches!(
            s.bound,
            SpanBound::Bounded(b) if b.mm() <= 1e-6
        )),
        "{:?}",
        made.faces.certificate.spans
    );
    let area = scx_mass::area(
        &made.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let exact = 20.0 * SQRT_2;
    assert!((area - exact).abs() <= 1e-6 * exact, "{area} vs {exact}");
}

/// An open section among a tube's closed ones is refused, naming it.
#[test]
fn a_tube_through_an_open_section_is_refused() {
    let sections = [space(skew_loop(0.0)), space(bow(0.1, [0.0, 0.0, 5.0]))];
    let rail = bezier(vec![[1.0, 0.0, -1.0], [1.0, 0.0, 7.0]]);
    assert_eq!(
        lofted(&sections, &[rail], RailFit::Scale, 1e-6).unwrap_err(),
        LoftError::Refused(LoftRefusal::Mixed { section: 1 })
    );
}

/// The area of `m`'s body.
fn area_of(m: &Made<SpaceLoft>) -> f64 {
    use scx_brep::op::Scratch;
    use scx_mass::RelAccuracy;
    scx_mass::area(
        &m.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `PF28b`, the seam: a rail that runs from the skew loop's last side (`u = 0.95`) at the
/// bottom to its first (`u = 0.05`) at the top crosses the sections' seam at their first
/// corner. The tube's seam is moved clear of it, the same on both sections, so every span
/// is proved within the tolerance; the rail's points lie on the tube.
#[test]
fn a_rail_across_the_seam_of_a_tube_is_proved() {
    let sections = [space(skew_loop(0.0)), space(skew_loop(5.0))];
    // Side 4 at 80% is (0.8, -0.2, 0.18); side 1 at 20% is (0.8, 0.2, 0.18), 5 higher.
    let (a, b) = (Vec3::new(0.8, -0.2, 0.18), Vec3::new(0.8, 0.2, 5.18));
    let ext = (b - a) * 0.05;
    let rail = bezier(vec![(a - ext).to_array(), (b + ext).to_array()]);
    let tol = 1e-4;
    let made = lofted(&sections, core::slice::from_ref(&rail), RailFit::Scale, tol).unwrap();
    assert_eq!(walls(&made).len(), 2);
    let cert = &made.faces.certificate;
    for s in &cert.spans {
        let SpanBound::Bounded(b) = s.bound else {
            panic!("unbounded span {:?}", s.wires);
        };
        assert!(b.mm() <= tol, "{b:?} at {:?}", s.wires);
        // No node on the seam's either side: both nodes' u read the same way round.
        assert!(
            (s.nodes[0].uv.x - s.nodes[1].uv.x).abs() < 0.5,
            "{:?}",
            s.nodes
        );
    }
    for k in 0..=10 {
        let q = (a + (b - a) * (f64::from(k) / 10.0)).to_point();
        let d = walls(&made)
            .iter()
            .map(|&f| {
                made.body
                    .face(f)
                    .unwrap()
                    .surface()
                    .invert(q, None, None, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
                    .foot()
                    .distance
            })
            .fold(f64::INFINITY, f64::min);
        assert!(d <= tol, "{d} at {k}");
    }
}

/// `PF28b`, several rails: the skew loop carried along `z` by straight rails through two
/// opposite corners (one on the seam) sweeps the same tube as one rail, `20 sqrt 2`.
#[test]
fn a_tube_follows_two_rails() {
    let sections = [space(skew_loop(0.0)), space(skew_loop(5.0))];
    let rails = [
        bezier(vec![[1.0, 0.0, -1.0], [1.0, 0.0, 7.0]]),
        bezier(vec![[-1.0, 0.0, -1.0], [-1.0, 0.0, 7.0]]),
    ];
    let made = lofted(&sections, &rails, RailFit::Scale, 1e-6).unwrap();
    assert_certified(&made, 2, 1e-6);
    let exact = 20.0 * SQRT_2;
    let area = area_of(&made);
    assert!((area - exact).abs() <= 1e-6 * exact, "{area} vs {exact}");
}

/// The unit circle about `z` at height `z`, an exact rational quadratic of nine points.
fn circle(z: f64) -> NurbsCurve<3> {
    let h = FRAC_1_SQRT_2;
    let pts = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let w = vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0];
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsCurve::new(
        KnotVector::new(2, knots).unwrap(),
        pts.iter().map(|p| [p[0], p[1], z]).collect(),
        Some(w),
    )
    .unwrap()
}

/// `PF28b`, curved sections: unit circles at `z = 0` and `5` (in space: no plane given)
/// along a straight rail on their seam sweep the cylinder's wall, `10 pi`.
#[test]
fn circles_along_a_rail_on_their_seam_sweep_the_cylinder_wall() {
    let sections = [space(circle(0.0)), space(circle(5.0))];
    let rail = bezier(vec![[1.0, 0.0, -1.0], [1.0, 0.0, 7.0]]);
    let made = lofted(&sections, &[rail], RailFit::Scale, 1e-6).unwrap();
    assert_certified(&made, 1, 1e-6);
    let exact = 10.0 * PI;
    let area = area_of(&made);
    assert!((area - exact).abs() <= 1e-6 * exact, "{area} vs {exact}");
}

/// `circle` at height `z` given with its plane.
fn flat_circle(z: f64) -> CurveSection {
    CurveSection {
        curve: circle(z),
        plane: Some((Point3::new(0.0, 0.0, z), UnitVec3::Z)),
    }
}

/// `PF28b`, the capped solid: circles on the planes `z = 0` and `5` along a rail on their
/// seam, capped, close the cylinder: volume `5 pi`, area `10 pi + 2 pi`, both caps out.
#[test]
fn capped_circles_along_a_rail_close_the_cylinder() {
    let sections = [flat_circle(0.0), flat_circle(5.0)];
    let rail = bezier(vec![[1.0, 0.0, -1.0], [1.0, 0.0, 7.0]]);
    let made = lofted_with(&sections, &[rail], RailFit::Scale, 1e-6, SpaceEnds::Capped).unwrap();
    let SpaceSkin::Solid { walls, ends } = &made.faces.skin else {
        panic!("not a solid: {:?}", made.faces.skin);
    };
    assert_eq!((walls.len(), ends.len()), (2, 2));
    let volume = scx_mass::volume(
        &made.body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let exact = 5.0 * PI;
    assert!(
        (volume - exact).abs() <= 1e-6 * exact,
        "{volume} vs {exact}"
    );
    let area = area_of(&made);
    assert!((area - 12.0 * PI).abs() <= 1e-6 * 12.0 * PI, "{area}");
}

/// Caps need closed sections, and a plane on the first and last: each refusal names the
/// section.
#[test]
fn caps_on_open_sections_or_without_a_plane_are_refused() {
    let rail = bezier(vec![[1.0, 0.0, -1.0], [1.0, 0.0, 7.0]]);
    let open = [
        space(bow(0.1, [1.0, 0.0, 0.0])),
        space(bow(0.1, [1.0, 0.0, 5.0])),
    ];
    assert_eq!(
        lofted_with(
            &open,
            core::slice::from_ref(&rail),
            RailFit::Scale,
            1e-6,
            SpaceEnds::Capped
        )
        .unwrap_err(),
        LoftError::Refused(LoftRefusal::NoCap { section: 0 })
    );
    let unplanar = [flat_circle(0.0), space(circle(5.0))];
    assert_eq!(
        lofted_with(&unplanar, &[rail], RailFit::Scale, 1e-6, SpaceEnds::Capped).unwrap_err(),
        LoftError::Refused(LoftRefusal::NoCap { section: 1 })
    );
}

/// The arch `(-10, y, 0), (0, y, 5), (10, y, 0)` on the plane at `y`.
fn arch(y: f64) -> CurveSection {
    CurveSection {
        curve: bezier(vec![[-10.0, y, 0.0], [0.0, y, 5.0], [10.0, y, 0.0]]),
        plane: Some((Point3::new(0.0, y, 0.0), UnitVec3::Y)),
    }
}

/// `PF2320`: a rail crossing a planar section's plane a hair off the section (past the
/// resolution, 1e-7, within the tolerance) is held through the section's nearest point and
/// the move reported; past the tolerance it is refused, and within the resolution nothing
/// is reported. The arches at `y = 0` and `20` on the straight rail along their starts sweep
/// the translational sheet; the rail lifted `d` at its start crosses the first plane `d`
/// above the arch's start, whose nearest point of the arch is within `d` of it.
#[test]
fn a_rail_a_hair_off_a_planar_section_is_held_through_it_and_reported() {
    let sections = [arch(0.0), arch(20.0)];
    let lifted = |d: f64| bezier(vec![[-10.0, 0.0, d], [-10.0, 20.0, 0.0]]);
    let tol = 1e-3;
    // On the sections: nothing held.
    let m = lofted(&sections, &[lifted(0.0)], RailFit::Scale, tol).unwrap();
    assert!(m.faces.certificate.held.is_empty());
    // Within the resolution: met, nothing held.
    let m = lofted(&sections, &[lifted(5e-8)], RailFit::Scale, tol).unwrap();
    assert!(m.faces.certificate.held.is_empty());
    // 4.1e-5 off (the hull's keel): held through the section, reported.
    let d = 4.1e-5;
    let m = lofted(&sections, &[lifted(d)], RailFit::Scale, tol).unwrap();
    assert_certified(&m, 1, tol);
    let held = &m.faces.certificate.held;
    assert_eq!(held.len(), 1, "{held:?}");
    assert_eq!((held[0].rail, held[0].section), (0, 0));
    assert!(held[0].moved > 1e-7 && held[0].moved <= d, "{held:?}");
    // The sheet runs through both sections' ends, and the rail stays within the tolerance.
    for q in [
        [-10.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [-10.0, 20.0, 0.0],
        [10.0, 20.0, 0.0],
    ] {
        let e = off(&m, Point3::from_array(q));
        assert!(e <= 1e-7, "{q:?}: {e}");
    }
    let start = off(&m, Point3::new(-10.0, 0.0, d));
    assert!(start <= tol, "{start}");
    // Past the tolerance: refused.
    assert_eq!(
        lofted(&sections, &[lifted(2e-3)], RailFit::Scale, tol).unwrap_err(),
        LoftError::Refused(LoftRefusal::OffSection {
            rail: 0,
            section: 0
        })
    );
}
