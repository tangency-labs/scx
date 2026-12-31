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

use scx_brep::op::{Cx, NoTrace, Outcome, PlainCx, Scratch, Settings, WarningKind};
use std::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};
use std::sync::Arc;

use scx_brep::Document;
use scx_curve::Curve;
use scx_make::loft::{
    CurveSection, LoftError, LoftRefusal, OpenSection, Section, SpaceEnds, SpaceLoft, SpaceSection,
    SpaceSkin, WireAt, loft_rails_space, open_space_curves,
};
use scx_make::{Made, MakeError, PatchSide, RailFault, RailFit};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::fit::{End, Param, interpolate, parameters};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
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
            ..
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
    // A rail that passes 5 off the far section does not reach it: a section in space has no
    // plane to cross off it (the pin's "a guide rail does not reach section 2").
    let off_rail = bezier(vec![[-10.0, 0.0, 0.0], [-15.0, 20.0, 0.0]]);
    assert_eq!(
        lofted(&sections, &[off_rail], RailFit::Scale, 1e-6).unwrap_err(),
        LoftError::Refused(LoftRefusal::RailCrossing {
            rail: 0,
            at: WireAt::Section(1),
            fault: RailFault::Short,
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

/// SolidCraft's `surface_loft_through_3d_sketch_curves` (sc-911 G7): two 3D lines,
/// `(0, 0, 0)-(40, 0, 10)` and the same 30 along y, and a rail drawn far from both,
/// `(0, 120, 0)-(20, 120, 0)`: the rail does not reach the first section, as the pin says
/// ("guide rail 1 does not reach section 1"), not a crossing off it.
#[test]
fn a_rail_far_from_two_lines_in_space_does_not_reach_them() {
    let sections = [
        space(bezier(vec![[0.0, 0.0, 0.0], [40.0, 0.0, 10.0]])),
        space(bezier(vec![[0.0, 30.0, 0.0], [40.0, 30.0, 10.0]])),
    ];
    let near = bezier(vec![[0.0, 120.0, 0.0], [20.0, 120.0, 0.0]]);
    let e = lofted(&sections, &[near], RailFit::Scale, 1e-6).unwrap_err();
    assert_eq!(
        e,
        LoftError::Refused(LoftRefusal::RailCrossing {
            rail: 0,
            at: WireAt::Section(0),
            fault: RailFault::Short,
        })
    );
    assert_eq!(e.name(), "loft_rail_crossing");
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
    assert_eq!(walls(&made).len(), 4);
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

/// The sections `m` is said to run through a corner at.
fn straddled(m: &Made<SpaceLoft>) -> Vec<usize> {
    let warnings = m.warnings();
    let named = warnings.iter().filter_map(|w| match w.kind {
        WarningKind::SectionMayStraddleCorner { section } => Some(section),
        _ => None,
    });
    named.collect()
}

/// The volume of `m`'s body, a solid.
fn volume_of(m: &Made<SpaceLoft>) -> f64 {
    scx_mass::volume(
        &m.body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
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
    assert_eq!(walls(&made).len(), 4);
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
    let volume = volume_of(&made);
    let exact = 5.0 * PI;
    assert!(
        (volume - exact).abs() <= 1e-6 * exact,
        "{volume} vs {exact}"
    );
    let area = area_of(&made);
    assert!((area - 12.0 * PI).abs() <= 1e-6 * 12.0 * PI, "{area}");
}

/// `body`'s findings under Full, its proofs made as `proofs`.
fn full_findings(body: &scx_brep::Brep, proofs: Proofs) -> String {
    let doc = Document::default();
    let set = Settings::new().with_proofs(proofs);
    let report = scx_check::check(
        body,
        &mut Cx::new(&doc, &set, &mut Scratch::new(), &Stop::new(), &NoTrace),
        scx_check::Scope::Full,
    )
    .unwrap();
    if report.is_clean() && report.undecided.is_empty() {
        String::new()
    } else {
        format!("{:?} undecided {:?}", report.list, report.undecided)
    }
}

/// A square tube 10 wide round 60 degrees, on a rail up its outer side whose corner is cut by a chord 8
/// long, drawn either way, with a section on the chord: the loft goes along the legs and the chord, mitred
/// between them, where it ran smooth over all of it and named the section (PF11526).
///
/// The section on the chord is `mid` wide, less than 10, so the tube tapers evenly to it: `at` wide where
/// the leg, `leg` long, meets the chord. Between the rail and the tube's inner side, cut at 15 degrees
/// there, lie a leg's four corners and those of half the chord. Along a straight rail it is 6000.
#[test]
fn a_tube_round_a_chord_with_a_section_on_it_goes_along_the_rail() {
    let turn = PI / 3.0;
    let (s, c) = (fmath::sin(turn), fmath::cos(turn));
    let (half_s, half_c) = (fmath::sin(turn / 2.0), fmath::cos(turn / 2.0));
    // The square from `lo` to `hi` out of the turn and 10 high, in the plane square to the way `a` on.
    let square = |[x, y]: [f64; 2], a: f64, lo: f64, hi: f64| {
        let (sin, cos) = (fmath::sin(a), fmath::cos(a));
        let ring = [[lo, -5.0], [hi, -5.0], [hi, 5.0], [lo, 5.0], [lo, -5.0]];
        let points = ring.map(|[u, z]| [x + u * cos, y + u * sin, z]).to_vec();
        CurveSection {
            curve: polyline(points),
            plane: Vec3::new(-sin, cos, 0.0)
                .normalized()
                .map(|n| (Point3::new(x, y, 0.0), n)),
        }
    };
    let off = 8.0 / (2.0 * half_c);
    let corner = [5.0, 5.0 * half_s / half_c];
    let bent = (
        vec![
            square([0.0, -30.0], 0.0, -5.0, 5.0),
            square(
                [0.0, 0.0],
                turn / 2.0,
                -5.0 / half_c,
                5.0 / half_c - off * half_s,
            ),
            square([-30.0 * s, 30.0 * c], turn, -5.0, 5.0),
        ],
        vec![
            [5.0, -30.0, 0.0],
            [corner[0], corner[1] - off, 0.0],
            [corner[0] - off * s, corner[1] + off * c, 0.0],
            [-30.0 * s + 5.0 * c, 30.0 * c + 5.0 * s, 0.0],
        ],
        {
            let (leg, mid) = (30.0 + corner[1] - off, 10.0 / half_c - off * half_s);
            let at = 10.0 + (mid - 10.0) * leg / (leg + 4.0);
            let cut = at * fmath::tan(turn / 4.0);
            let leg = leg * at + (leg - cut) * 10.0;
            10.0 * (leg + 4.0 * mid + 4.0 * at - cut * mid)
        },
    );
    let straight = (
        [-30.0, 0.0, 30.0]
            .map(|y| square([0.0, y], 0.0, -5.0, 5.0))
            .to_vec(),
        vec![[5.0, -30.0, 0.0], [5.0, 30.0, 0.0]],
        6000.0,
    );
    for (mut sections, mut rail, right) in [bent, straight] {
        for back in [false, true] {
            if back {
                sections.reverse();
                rail.reverse();
            }
            let rail = [polyline(rail.clone())];
            let made = lofted_with(&sections, &rail, RailFit::Scale, 4e-3, SpaceEnds::Capped);
            let made = made.unwrap();
            assert_eq!(straddled(&made), [0_usize; 0], "back {back}");
            let v = volume_of(&made);
            assert!((v - right).abs() < 1e-4 * right, "{back}: {v} for {right}");
        }
    }
}

/// A section in space on the turn, a square warped out of its plane, does not say how the loft goes round
/// there: it runs smooth over the turn, as it did, and the section is named (PF11526). With the square flat
/// the tube goes along the rail, `60 - 2 half + 8` long, and with the rail straight on there is no turn to
/// name.
#[test]
fn a_tube_with_a_section_in_space_on_the_turn_is_named() {
    let bend = PI / 3.0;
    let square = |[x, y]: [f64; 2], a: f64, warp: f64| {
        let (s, c) = (fmath::sin(a), fmath::cos(a));
        let ring = [
            [-5.0, -5.0, warp],
            [5.0, -5.0, -warp],
            [5.0, 5.0, warp],
            [-5.0, 5.0, -warp],
            [-5.0, -5.0, warp],
        ];
        let at = |[u, z, n]: [f64; 3]| [x + u * c - n * s, y + u * s + n * c, z];
        CurveSection {
            curve: polyline(ring.map(at).to_vec()),
            plane: Vec3::new(-s, c, 0.0)
                .normalized()
                .filter(|_| warp == 0.0)
                .map(|n| (Point3::new(x, y, 0.0), n)),
        }
    };
    let (s, c) = (fmath::sin(bend), fmath::cos(bend));
    let (sin, cos) = (fmath::sin(0.5 * bend), fmath::cos(0.5 * bend));
    // The rail along the middle of the top, with a flat of 8 across the turn.
    let half = 4.0 / cos;
    let bent = [
        [0.0, -30.0, 5.0],
        [0.0, -half, 5.0],
        [-half * s, half * c, 5.0],
        [-30.0 * s, 30.0 * c, 5.0],
    ];
    let ends = |turn: f64| {
        let far = [-30.0 * fmath::sin(turn), 30.0 * fmath::cos(turn)];
        [square([0.0, -30.0], 0.0, 0.0), square(far, turn, 0.0)]
    };
    let on = [-half * sin * cos, -half * sin * sin];
    let long = 60.0 - 2.0 * half + 8.0;
    for (warp, turn, on, rail, want, right) in [
        (0.0, bend, on, &bent[..], &[][..], Some(100.0 * long)),
        (0.2, bend, on, &bent[..], &[1][..], None),
        (
            0.2,
            0.0,
            [0.0; 2],
            &[[0.0, -30.0, 5.0], [0.0, 30.0, 5.0]][..],
            &[][..],
            None,
        ),
    ] {
        let what = format!("warped by {warp}, round {turn}");
        let [first, last] = ends(turn);
        let sections = [first, square(on, 0.5 * turn, warp), last];
        let rail = [polyline(rail.to_vec())];
        let made = lofted_with(&sections, &rail, RailFit::Scale, 4e-3, SpaceEnds::Capped);
        let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(straddled(&made), want, "{what}");
        if let Some(right) = right {
            let v = volume_of(&made);
            assert!((v - right).abs() < 1e-9 * right, "{what}: {v} for {right}");
        }
    }
}

/// A square tube 10 wide round a quarter bend of radius 20 on a rail from the middle of
/// one outer side to that of the other: it is refused where the rail comes inside the bend, by 1.5 halfway,
/// and built where it stays outside, by 1 (PF11666).
#[test]
fn a_tube_whose_rail_crosses_its_middle_is_refused() {
    let square = |a: f64| {
        let (sin, cos) = (fmath::sin(a), fmath::cos(a));
        let ring = [
            [-5.0, -5.0],
            [5.0, -5.0],
            [5.0, 5.0],
            [-5.0, 5.0],
            [-5.0, -5.0],
        ];
        let points = ring.map(|[u, z]| [(20.0 + u) * cos, (20.0 + u) * sin, z]);
        CurveSection {
            curve: polyline(points.to_vec()),
            plane: Vec3::new(-sin, cos, 0.0)
                .normalized()
                .map(|n| (Point3::new(20.0 * cos, 20.0 * sin, 0.0), n)),
        }
    };
    let sections = [square(0.0), square(PI / 2.0)];
    for (halfway, crosses) in [(18.5, true), (21.0, false)] {
        let k = 0.5 * (4.0 * halfway * FRAC_1_SQRT_2 - 25.0);
        let rail = bezier(vec![[25.0, 0.0, 0.0], [k, k, 0.0], [0.0, 25.0, 0.0]]);
        for fit in [RailFit::Scale, RailFit::Stretch] {
            match lofted(&sections, core::slice::from_ref(&rail), fit, 4e-3) {
                Err(LoftError::Refused(LoftRefusal::RailMeetsMiddle { span: 0, place })) => {
                    assert!(crosses, "{fit:?} {halfway}: {place:?}");
                    let from = place.distance(Point3::ORIGIN);
                    assert!((from - 20.0).abs() < 1e-6, "{fit:?}: {place:?}");
                }
                other => assert!(!crosses && other.is_ok(), "{fit:?} {halfway}: {other:?}"),
            }
        }
    }
}

/// PF7610: squares of side 20 at `z = 0` and `20`, each one curve from corner to corner, lofted
/// along a rail up each corner and capped, are the block `20 x 20 x 20`. Its walls part at the
/// squares' corners, where the skin creases: cut at the middle of the curve alone, the other
/// corners lay inside two walls and on the caps' edges, and Full found the creases and kinks.
#[test]
fn squares_drawn_as_one_curve_loft_to_a_block_of_four_walls() {
    let corners = [[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]];
    let section = |z: f64| CurveSection {
        curve: polyline(
            corners
                .iter()
                .chain(corners.first())
                .map(|c| [c[0], c[1], z])
                .collect(),
        ),
        plane: Some((Point3::new(0.0, 0.0, z), UnitVec3::Z)),
    };
    let rails: Vec<NurbsCurve<3>> = corners
        .iter()
        .map(|c| polyline(vec![[c[0], c[1], 0.0], [c[0], c[1], 20.0]]))
        .collect();
    let sections = [section(0.0), section(20.0)];
    let made = lofted_with(&sections, &rails, RailFit::Scale, 1e-4, SpaceEnds::Capped).unwrap();
    let SpaceSkin::Solid { walls, .. } = &made.faces.skin else {
        panic!("not a solid: {:?}", made.faces.skin);
    };
    assert_eq!(walls.len(), 4);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        assert_eq!(full_findings(&made.body, proofs), "", "{proofs:?}");
    }
    let volume = volume_of(&made);
    assert!((volume - 8000.0).abs() <= 1e-6 * 8000.0, "{volume}");
    assert!((area_of(&made) - 2400.0).abs() <= 1e-6 * 2400.0);
}

/// The closed curve round `corners` at height `z`, from the first: at degree 2, every span's inner
/// control points the shares `f` and `g` of half the span from its end and from its start (at 0 it
/// stands still at every corner), or, given none, the polyline with each corner twice.
fn round_corners(corners: &[[f64; 2]], z: f64, how: Option<(f64, f64)>) -> NurbsCurve<3> {
    let n = corners.len();
    let at = |i: usize| [corners[i % n][0], corners[i % n][1], z];
    let Some((f, g)) = how else {
        return polyline((0..=n).flat_map(|i| [at(i); 2]).collect());
    };
    let part = |a: [f64; 3], b: [f64; 3], f: f64| [0, 1, 2].map(|i| a[i] + f * (b[i] - a[i]));
    let mut net = vec![at(0)];
    let mut knots = vec![0.0; 3];
    for i in 0..n {
        let (a, b) = (at(i), at(i + 1));
        net.extend([part(a, b, 0.5 * g), part(a, b, 0.5), part(b, a, 0.5 * f), b]);
        knots.extend([
            i as f64 + 0.5,
            i as f64 + 0.5,
            i as f64 + 1.0,
            i as f64 + 1.0,
        ]);
    }
    knots.push(n as f64);
    NurbsCurve::new(KnotVector::new(2, knots).unwrap(), net, None).unwrap()
}

/// PF10626, PF10882: two sections 2 x 2, each one curve, and rails that widen them to 2 x 4 halfway:
/// 120 by hand with a rail up each corner. How fast the sections are run through at their corners,
/// down to a stand, or with every corner twice, changes nothing, with the rail up the first corner
/// alone too, at the curve's seam or inside it. Read off velocities, sections that stand still had no
/// edge there: 133.3333 and, with the one rail, 156.3976 for 133.3338, on no station.
///
/// Volumes only: the walls of a section that stands still are cut at its middle alone, and Full names
/// the edges that stand (`TrimShape`, `Slow`), before as after.
#[test]
fn a_section_that_stands_at_its_corners_is_held_by_its_edges() {
    let corners = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    let rails: Vec<NurbsCurve<3>> = corners
        .iter()
        .map(|&[x, y]| polyline(vec![[x, y, 0.0], [x, 2.0 * y, 10.0], [x, y, 20.0]]))
        .collect();
    let volume = |from: &[[f64; 2]], how: Option<(f64, f64)>, held: &[NurbsCurve<3>]| {
        let sections = [0.0, 20.0].map(|z| CurveSection {
            curve: round_corners(from, z, how),
            plane: Some((Point3::new(0.0, 0.0, z), UnitVec3::Z)),
        });
        let made = lofted_with(&sections, held, RailFit::Scale, 2e-3, SpaceEnds::Capped).unwrap();
        assert_certified(&made, held.len(), 2e-3);
        scx_mass::volume(
            &made.body,
            scx_mass::RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    // the first corner at the seam, and inside the curve
    for turn in [0, 1] {
        let mut from = corners;
        from.rotate_left(turn);
        for held in [&rails[..], &rails[..1]] {
            let at_speed = volume(&from, Some((0.5, 0.5)), held);
            if held.len() == 4 {
                // the tolerance over the two walls the rails move
                assert!((at_speed - 120.0).abs() <= 2e-3 * 80.0, "{at_speed}");
            }
            for how in [Some((0.0, 0.0)), Some((0.0, 0.5)), Some((0.5, 0.0)), None] {
                let v = volume(&from, how, held);
                let tag = format!("{turn}, {how:?}, {} rails: {v} for {at_speed}", held.len());
                assert!((v - at_speed).abs() <= 1e-9 * at_speed, "{tag}");
            }
        }
    }
}

/// PF7529's review: two quadratics on one set of control points, `16` and `15` steps of `2^-49`
/// to their first knot. The knots differ by a rounding of the parameter, but the first spans are
/// 16 roundings long, so taking one section's knot for the other's moves it 0.011 mm. The end rows
/// of the sheet are the curves as drawn, in either order; `x - y` of the one with its first knot
/// midway, `2 s (1 - s)` on the first span and nothing after it, never passes a half.
#[test]
fn sections_whose_knots_nearly_agree_stay_as_drawn() {
    let step = fmath::powi(2.0, -49);
    let end = 32.0 * step;
    let drawn = |first: f64, z: f64| {
        let points = [
            [0.0, 0.0, z],
            [1.0, 0.0, z],
            [0.0, 1.0, z],
            [-1.0, 1.0, z],
            [-2.0, 1.0, z],
            [-3.0, 1.0, z],
        ];
        let knots = vec![0.0, 0.0, 0.0, first, end, end, 1.0, 1.0, 1.0];
        NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points.to_vec(), None).unwrap()
    };
    // Parameters at the middle and the ends of every span, and between.
    let places = |c: &NurbsCurve<3>, n: u32| -> Vec<Point3> {
        let breaks: Vec<f64> = c.knot_vector().breakpoints().map(|(k, _)| k).collect();
        breaks
            .windows(2)
            .flat_map(|w| (0..=n).map(|i| w[0] + (w[1] - w[0]) * (f64::from(i) / f64::from(n))))
            .map(|u| Point3::from_array(c.point(u, Approach::Above).unwrap()))
            .collect()
    };
    let rail = bezier(vec![[-3.0, 1.0, 0.0], [-3.0, 1.0, 1.0]]);
    for (low, high) in [(15.0, 16.0), (16.0, 15.0)] {
        let curves = [drawn(low * step, 0.0), drawn(high * step, 1.0)];
        let sections = curves.clone().map(|curve| CurveSection {
            plane: Some((Point3::new(0.0, 0.0, curve.points()[0][2]), UnitVec3::Z)),
            curve,
        });
        let made = lofted(
            &sections,
            core::slice::from_ref(&rail),
            RailFit::Scale,
            1e-4,
        )
        .unwrap();
        let s = sheet(&made);
        for (c, v) in curves.iter().zip([0.0, 1.0]) {
            let row = places(&s.iso(ParamAxis::V, v).unwrap(), 1024);
            let own = places(c, 1024);
            // Each way: neighbouring points of either stand under 0.004 apart.
            for (of, to) in [(&own, &row), (&row, &own)] {
                for p in of.iter().step_by(8) {
                    let d = to.iter().fold(f64::MAX, |m, q| m.min(q.distance(*p)));
                    assert!(d <= 3e-3, "{low} at {v}: {p:?} is {d} off");
                }
            }
            if c.knots()[3] == 16.0 * step {
                let widest = row.iter().fold(0.0_f64, |m, p| m.max(p.x - p.y));
                assert!(widest <= 0.5 + 1e-12, "{low} at {v}: {widest}");
            }
        }
    }
}

/// PF7529's review: a section bent by `2^-14` mm at its middle, against a straight one drawn with
/// its ends alone, on straight rails up the ends. The bend is on the sheet where it was drawn, at
/// the origin and `2^23` mm out, with the bent section first or last (16 mm apart:
/// nearer, the middles out there part by too little to say which way the loft runs). The far one
/// was taken for a rounding of its place and left out.
#[test]
fn a_bend_in_a_section_far_from_the_origin_stays_on_the_loft() {
    let h = fmath::powi(2.0, -14);
    for far in [0.0, fmath::powi(2.0, 23)] {
        for bent_first in [true, false] {
            let section = |z: f64, bent: bool| {
                let mut points = vec![[0.0, 0.0, z], [2.0, 0.0, z]];
                if bent {
                    points.insert(1, [1.0, h, z]);
                }
                CurveSection {
                    curve: polyline(points),
                    plane: Some((Point3::new(0.0, 0.0, z), UnitVec3::Z)),
                }
            };
            let sections = [section(far, bent_first), section(far + 16.0, !bent_first)];
            let rails = [0.0, 2.0].map(|x| polyline(vec![[x, 0.0, far], [x, 0.0, far + 16.0]]));
            let made = lofted(&sections, &rails, RailFit::Scale, 1e-4).unwrap();
            let (z, v) = if bent_first {
                (far, 0.0)
            } else {
                (far + 16.0, 1.0)
            };
            let row = sheet(&made).iso(ParamAxis::V, v).unwrap();
            let middle = Point3::from_array(row.point(0.5, Approach::Above).unwrap());
            let off = middle.distance(Point3::new(1.0, h, z));
            assert!(off <= 1e-8, "{far}, bent first {bent_first}: {off} off");
            let through = made.faces.certificate.through;
            assert!(off <= through && through <= 2e-6, "{far}: {through} said");
        }
    }
}

/// A section whose last spans are a few roundings of its parameter long, on `[-4, 4]` and `[1, 4]`:
/// put on `[0, 1]`, its knots round, and a knot midway between two others lands four to seven parts
/// of eleven along, or on one of them. The sheet's end rows are the curve as drawn, or the loft is
/// refused by name; the curve is never bent to where its knots landed.
#[test]
fn a_section_with_spans_too_short_for_the_unit_range_is_not_bent() {
    let ulp = fmath::powi(2.0, -51);
    let drawn = |from: f64, steps: f64, z: f64| {
        let points = [
            [-3.0, 1.0, z],
            [-2.0, 1.0, z],
            [-1.0, 1.0, z],
            [0.0, 1.0, z],
            [1.0, 0.0, z],
            [0.0, 0.0, z],
        ];
        let (near, mid) = (4.0 - 2.0 * steps * ulp, 4.0 - steps * ulp);
        let knots = vec![from, from, from, near, near, mid, 4.0, 4.0, 4.0];
        NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points.to_vec(), None).unwrap()
    };
    // Points along every span, from the span's own control points: its parameters are only a few
    // numbers.
    let places = |c: &NurbsCurve<3>| -> Vec<Point3> {
        let p = c.degree();
        let mut c = c.clone();
        let breaks: Vec<(f64, usize)> = c.knot_vector().breakpoints().collect();
        for &(k, times) in &breaks[1..breaks.len() - 1] {
            if times < p {
                c = c.insert_knot(k, p - times).unwrap();
            }
        }
        let mut out = Vec::new();
        for span in c.points().windows(p + 1).step_by(p) {
            for i in 0..=1024 {
                let t = f64::from(i) / 1024.0;
                let mut q = span.to_vec();
                while q.len() > 1 {
                    q = q
                        .windows(2)
                        .map(|w| [0, 1, 2].map(|k| (1.0 - t) * w[0][k] + t * w[1][k]))
                        .collect();
                }
                out.push(Point3::from_array(q[0]));
            }
        }
        out
    };
    let rail = bezier(vec![[-3.0, 1.0, 0.0], [-3.0, 1.0, 1.0]]);
    // The curve in closed form: a line from (-3, 1) to (-1, 1), then two quadratics about
    // (0, 1), (0.5, 0.5) and (1, 0), the knot between them midway.
    let quad = |p: [[f64; 2]; 3], t: f64| {
        let w = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t];
        [0, 1].map(|k| w[0] * p[0][k] + w[1] * p[1][k] + w[2] * p[2][k])
    };
    let mut truth: Vec<[f64; 2]> = Vec::new();
    for i in 0..=1024 {
        let t = f64::from(i) / 1024.0;
        truth.push([-3.0 + 2.0 * t, 1.0]);
        truth.push(quad([[-1.0, 1.0], [0.0, 1.0], [0.5, 0.5]], t));
        truth.push(quad([[0.5, 0.5], [1.0, 0.0], [0.0, 0.0]], t));
    }
    let mut bad = Vec::new();
    for (from, steps) in [(1.0, 1.0), (1.0, 2.0), (1.0, 4.0), (-4.0, 1.0), (-4.0, 3.0)] {
        let sections = [0.0, 1.0].map(|z| CurveSection {
            plane: Some((Point3::new(0.0, 0.0, z), UnitVec3::Z)),
            curve: drawn(from, steps, z),
        });
        let made = match lofted(
            &sections,
            core::slice::from_ref(&rail),
            RailFit::Scale,
            1e-4,
        ) {
            Ok(made) => made,
            Err(e) => {
                // On `[-4, 4]` a step is half a rounding of 8, and one step short of 4 comes to 1
                // as 4 does. No other two of the five curves' knots come to one number.
                let collides = (from, steps) == (-4.0, 1.0);
                if !(collides && matches!(e, LoftError::Refused(LoftRefusal::SpansTooShort))) {
                    bad.push(format!("{from} {steps}: {e:?}"));
                }
                continue;
            }
        };
        let s = sheet(&made);
        for (v, z) in [(0.0, 0.0), (1.0, 1.0)] {
            let own: Vec<Point3> = truth.iter().map(|p| Point3::new(p[0], p[1], z)).collect();
            let row = places(&s.iso(ParamAxis::V, v).unwrap());
            let mut off = 0.0_f64;
            // Each way: neighbouring points of either stand under 0.004 apart.
            for (of, to) in [(&own, &row), (&row, &own)] {
                for p in of.iter().step_by(8) {
                    off = off.max(to.iter().fold(f64::MAX, |m, q| m.min(q.distance(*p))));
                }
            }
            if off > 3e-3 {
                bad.push(format!("{from} {steps} at {v}: {off} off"));
            }
        }
    }
    assert!(bad.is_empty(), "{bad:?}");
}

/// PF7529's review: squares drawn as one curve whose first side takes four roundings of the
/// parameter. A rail up the middle of that side meets it within roundings of `u = 0`, 10 mm from
/// the corner there: it is held where it met the squares, not at their corner.
#[test]
fn a_rail_up_a_side_a_few_roundings_long_is_not_taken_to_the_seam() {
    let side = 4.0 * f64::EPSILON;
    let section = |z: f64| {
        let points = [
            [-10.0, -10.0, z],
            [10.0, -10.0, z],
            [10.0, 10.0, z],
            [-10.0, 10.0, z],
            [-10.0, -10.0, z],
        ];
        let knots = vec![0.0, 0.0, side, 0.5, 0.75, 1.0, 1.0];
        CurveSection {
            curve: NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None)
                .unwrap(),
            plane: Some((Point3::new(0.0, 0.0, z), UnitVec3::Z)),
        }
    };
    // Out 1 mm half way up, so that the wires between follow the rail and not the corner.
    let rail = bezier(vec![
        [0.0, -10.0, 0.0],
        [0.0, -12.0, 10.0],
        [0.0, -10.0, 20.0],
    ]);
    let sections = [section(0.0), section(20.0)];
    let tol = 1e-3;
    let made = lofted(
        &sections,
        core::slice::from_ref(&rail),
        RailFit::Stretch,
        tol,
    )
    .unwrap();
    for i in 0..=32 {
        let p = Point3::from_array(rail.point(f64::from(i) / 32.0, Approach::Above).unwrap());
        let d = walls(&made)
            .iter()
            .map(|&f| {
                let s = made.body.face(f).unwrap().surface();
                s.invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
                    .foot()
                    .distance
            })
            .fold(f64::MAX, f64::min);
        assert!(d <= tol, "{p:?} is {d} off");
    }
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

/// The pin's `a_rail_through_the_sections_middles_moves_them_along_it` (#32177; the pin lofts
/// open sections on its planar `loft_rails` with no cap, scx through `loft_rails_space`): one
/// rail through the middle of two lines 20 long on the planes `z = 0` and `10`, bowing to
/// `y = -5` between them. Each station moves with the rail, so the sheet is the line times the
/// parabola, whose length is `10 (sqrt 5 / 2 + asinh 2 / 4)`: area 295.7885715089195.
///
/// The pin's test also has a rail crossing the middle between the sections refused (its first
/// station, at each span's middle, has nothing to turn about there). scx places stations only
/// where its certificate asks, and the sections' plain loft already holds that rail (it lies in
/// the sheet's plane), so it builds the 20 x 10 rectangle, clean under the Full check: scx
/// keeps that build rather than turn it into a refusal.
#[test]
fn a_rail_through_the_sections_middles_moves_them_along_it() {
    let sections = [0.0, 10.0].map(|z| CurveSection {
        curve: bezier(vec![[-10.0, 0.0, z], [10.0, 0.0, z]]),
        plane: Some((Point3::new(0.0, 0.0, z), UnitVec3::Z)),
    });
    let rail = bezier(vec![[0.0, 0.0, 0.0], [0.0, -10.0, 5.0], [0.0, 0.0, 10.0]]);
    let made = lofted(&sections, &[rail], RailFit::Scale, 1e-6).unwrap();
    let area = area_of(&made);
    // 200 (sqrt 5 / 2 + asinh 2 / 4), written out as the pin's test does
    let want = 295.788_571_508_919_5;
    assert!((area - want).abs() <= 1e-5 * want, "{area} against {want}");
    let crossing = bezier(vec![[-5.0, 0.0, 0.0], [5.0, 0.0, 10.0]]);
    let made = lofted(&sections, &[crossing], RailFit::Scale, 1e-6).unwrap();
    let area = area_of(&made);
    assert!((area - 200.0).abs() <= 1e-9 * 200.0, "{area}");
    let found = scx_check::check(
        &made.body,
        &mut PlainCx::new().cx(&fine()),
        scx_check::Scope::Full,
    )
    .unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
    assert_eq!(found.class, scx_check::Class::Sheet);
}

/// The debts `m`, as returned, carries: its warnings' Sampled debts, each matched by a
/// `Basis::Sampled` note on its body and every such note warned of (PF5455).
fn sampled_on(m: &Made<SpaceLoft>) -> Vec<Owed> {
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

/// The open sheet through the segments from (-1, 0, z) to (1, 0, z) at z = 0 and 10, each in
/// the plane z = const, along a rail from each end `x` (= +-1) through `(x, 0, 0)`,
/// `(mid * x, 0, 5)` and `(x, 0, 10)`; Scale at 1e-3 under `proofs`, with the Sampled debts
/// of the result as returned.
fn segment_sheet(mid: f64, proofs: Proofs) -> (Made<SpaceLoft>, Vec<Owed>) {
    let segment = |z: f64| CurveSection {
        curve: bezier(vec![[-1.0, 0.0, z], [1.0, 0.0, z]]),
        plane: Some((Point3::new(0.0, 0.0, z), UnitVec3::Z)),
    };
    let rail = |x: f64| bezier(vec![[x, 0.0, 0.0], [mid * x, 0.0, 5.0], [x, 0.0, 10.0]]);
    let doc = fine();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let m = loft_rails_space(
        &[segment(0.0), segment(10.0)],
        &[rail(-1.0), rail(1.0)],
        RailFit::Scale,
        Accuracy::new(Length::from_mm(1e-3)).unwrap(),
        SpaceEnds::Open,
        &mut cx,
    )
    .unwrap();
    let owed = sampled_on(&m);
    (m, owed)
}

/// PF5455 (t2's space reproducer): the segment sheet widened to twice its width at its middle
/// by two quadratic rails keeps its station at f = 0.5 in the sections' plane on the sampled
/// decision; the returned sheet carries that debt (warned and noted) in both modes, where it
/// once was lost with the guides. Its straight-railed control keeps nothing and owes nothing.
#[test]
fn a_kept_station_in_space_is_the_returned_sheets_debt() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let (m, owed) = segment_sheet(2.0, proofs);
        assert!(owed.contains(&Owed::KeptSpan), "{proofs:?}: {owed:?}");
        // the kept station holds the sheet in the plane y = 0 of its sections and rails
        let s = sheet(&m);
        let d = s.domain();
        for (u, v) in [
            (d.x_min(), 0.5),
            (0.5 * (d.x_min() + d.x_max()), 0.5),
            (d.x_max(), 0.25),
        ] {
            let v = d.y_min() + v * (d.y_max() - d.y_min());
            let p = at(&s, u, v);
            assert!(p.y.abs() <= 1e-9, "{proofs:?}: {p:?}");
        }
        let (plain, owed) = segment_sheet(1.0, proofs);
        assert!(!owed.contains(&Owed::KeptSpan), "{proofs:?}: {owed:?}");
        assert!(plain.body.noted().is_empty(), "{proofs:?}");
    }
}

/// The new loft of the pin's
/// `a_loft_along_three_rails_saved_by_0_69_0_keeps_its_shape_until_it_is_edited` (#36339): two
/// lines through (-20, 0, 0), (10, 20, 40) and (40, 0, -10), scaled about (10, 0, 100) by 1, 3/4
/// and 1/2, along the three straight lines toward that point, in three orders. The loft is two flat
/// walls, 3/4 of the triangles from the point to the first section's lines. The skin through the
/// sections holds such rails, so no station is added.
#[test]
fn three_rails_to_one_point_through_slanted_sections_give_flat_walls() {
    let p = [[-20.0, 0.0, 0.0], [10.0, 20.0, 40.0], [40.0, 0.0, -10.0]];
    let o = [10.0, 0.0, 100.0];
    let to = |q: [f64; 3], k: f64| [0, 1, 2].map(|i| o[i] + (q[i] - o[i]) * k);
    let sections = [1.0, 0.75, 0.5].map(|k| space(polyline(p.map(|q| to(q, k)).to_vec())));
    let rails = p.map(|q| bezier(vec![q, to(q, 0.5)]));
    let flat = 0.375 * (7_600_000f64.sqrt() + 8_440_000f64.sqrt());
    for order in [[0, 1, 2], [1, 0, 2], [2, 1, 0]] {
        let rails = order.map(|i: usize| rails[i].clone());
        let m = lofted(&sections, &rails, RailFit::Scale, 1e-2).unwrap();
        assert_eq!(m.faces.certificate.wires, 3, "{order:?}");
        let area = area_of(&m);
        assert!(
            (area - flat).abs() < 1e-9 * flat,
            "{order:?}: {area}, wanted {flat}"
        );
    }
}

/// Two lines through (-20, 0, 0), (10, 20, 40) and (40, 0, -10) carried along three rails, each a
/// point of them moved along the one quadratic `c` from the origin over to (0, 0, 60): the sheet is
/// the two lines swept by `c`, so it holds `p + c(t)` for every point `p` of them, between the
/// rails too (#36339: stations leaning off the slanted section bow the lines there).
#[test]
fn a_slanted_section_along_three_curved_rails_sweeps_its_lines() {
    let p = [[-20.0, 0.0, 0.0], [10.0, 20.0, 40.0], [40.0, 0.0, -10.0]];
    let way = [[0.0, 0.0, 0.0], [15.0, 0.0, 30.0], [0.0, 0.0, 60.0]];
    let sum = |a: [f64; 3], b: [f64; 3]| [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
    let section = |by: [f64; 3]| space(polyline(p.map(|q| sum(q, by)).to_vec()));
    let rails = p.map(|q| bezier(way.map(|c| sum(q, c)).to_vec()));
    let tol = 1e-3;
    let m = lofted(
        &[section(way[0]), section(way[2])],
        &rails,
        RailFit::Scale,
        tol,
    )
    .unwrap();
    assert_certified(&m, 3, tol);
    for i in 1..10 {
        let t = f64::from(i) / 10.0;
        let c = [30.0 * t * (1.0 - t), 0.0, 60.0 * t];
        for s in p.windows(2) {
            for f in [0.0, 0.25, 0.5, 0.75, 1.0] {
                let q = [0, 1, 2].map(|k| s[0][k] + (s[1][k] - s[0][k]) * f + c[k]);
                let d = off(&m, Point3::from_array(q));
                assert!(d < 2.0 * tol, "{d} at {t}, {f}");
            }
        }
    }
}

/// PF8960: the axis a leaning span's stations turn about is read off trial stations, and the
/// returned sheet owes it in both modes: a segment lofted to one moved 10 along itself, along a
/// rail that bows between their ends.
#[test]
fn the_axis_of_a_leaning_span_in_space_is_the_returned_sheets_debt() {
    let segment = |x: f64, z: f64| CurveSection {
        curve: bezier(vec![[x - 5.0, 0.0, z], [x + 5.0, 0.0, z]]),
        plane: Some((Point3::new(x, 0.0, z), UnitVec3::Z)),
    };
    let rail = bezier(vec![[5.0, 0.0, 0.0], [11.0, 0.0, 5.0], [15.0, 0.0, 10.0]]);
    let doc = fine();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let (settings, mut scratch, stop) = (
            Settings::new().with_proofs(proofs),
            Scratch::new(),
            Stop::new(),
        );
        let m = loft_rails_space(
            &[segment(0.0, 0.0), segment(10.0, 10.0)],
            core::slice::from_ref(&rail),
            RailFit::Scale,
            Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            SpaceEnds::Open,
            &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
        )
        .unwrap();
        let owed = sampled_on(&m);
        assert!(owed.contains(&Owed::StationAxis), "{proofs:?}: {owed:?}");
    }
}
