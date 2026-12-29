// Written for solidcorex. Apache-2.0.
//! Tilt the wall of a clipped cylinder, leaving its base fixed. The
//! base-side rail misses the stop at x = 10. Its closest point is in
//! the symmetry section y = 1. The round ends partly on this section,
//! partly along the stop, and leaves the other arc sharp.

#![allow(clippy::unwrap_used)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{
    Document,
    op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings},
};
use scx_local::Motion;
use scx_num::{
    budget::Stop,
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_surface::{Surface, blend::Section};

#[test]
fn the_crest_on_an_oblique_rim_has_the_rolling_balls_section() {
    check(Vec3::Y, &[(-0.0001, 0.4), (0.01, 0.5)]);
}

#[test]
fn a_cap_follows_the_tangent_of_the_other_cut() {
    check(Vec3::new(1., 1.5, 0.12), &[(-0.008, 0.28), (-0.008, 0.49)]);
}

fn check(axis: Vec3, cases: &[(f64, f64)]) {
    let d = Document::default();
    let alpha = 0.04;
    let (s, c) = scx_num::fmath::sin_cos(alpha);
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let mm = Length::from_mm;
    let base = Frame::new(Point3::new(-10., -11.875, -9.5), Vec3::Z, Vec3::X).unwrap();
    let frame = Frame::new(
        Point3::new(-1. + 8.5 * s, 1., 0.4 - 8.5 * c),
        Vec3::new(-s, 0., c),
        Vec3::new(c, 0., s),
    )
    .unwrap();
    let drum = scx_make::cylinder(&frame, mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let block = scx_make::block(&base, [mm(20.), mm(23.75), mm(19.)], cx)
        .unwrap()
        .body;
    let stock = boolean(&block, &drum, BooleanOp::Intersect, cx)
        .unwrap()
        .body;

    let above = |p: Point3| p.x > 0. && p.y > 0. && p.z < -6.;
    let wall = stock
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(_))
                && f.uses().any(|u| above(u.edge().start().point()))
        })
        .unwrap();
    for &(angle, r) in cases {
        let by = Motion::Rotate {
            point: Point3::ORIGIN,
            axis: axis.length_and_unit().unwrap().1,
            angle,
        };
        let moved = scx_local::move_faces(&stock, &[wall.id()], by, cx)
            .unwrap()
            .body;
        let arc = moved
            .edges()
            .find(|e| {
                above(e.start().point())
                    && above(e.end().point())
                    && e.fins().any(|f| f.face == wall.id())
            })
            .unwrap();
        let ask = BlendAsk {
            edges: vec![arc.id()],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let out = blend(&moved, &[ask], cx).unwrap().done.body;
        let check = scx_check::check(&out, cx, scx_check::Scope::Full).unwrap();
        assert!(
            check.is_clean() && check.class == scx_check::Class::Solid,
            "{check:?}"
        );
        let tol = out.resolution().approx().mm();
        for v in moved.vertices().filter(|v| !arc.ends().contains(&v.id())) {
            assert!(out.vertices().any(|w| v.point().distance(w.point()) < tol));
        }
        if axis != Vec3::Y {
            // At the other end the stop is y = 11.875. The tangent of
            // its cut on the cylinder is perpendicular to both normals.
            let p = [arc.start(), arc.end()]
                .into_iter()
                .find(|v| (v.point().y - 11.875).abs() < tol)
                .unwrap()
                .point();
            let Surface::Cylinder(w) = moved.face(wall.id()).unwrap().surface() else {
                unreachable!()
            };
            let u = w.frame().z().as_vec();
            let v = p - w.frame().origin();
            let tangent = Vec3::Y.cross(v - u * v.dot(u)).normalized().unwrap();
            let cap = out
                .faces()
                .find(|f| {
                    f.uses().count() == 3
                        && matches!(f.surface(), Surface::Plane(_))
                        && f.uses().any(|e| {
                            e.edge().start().point().distance(p) < tol
                                || e.edge().end().point().distance(p) < tol
                        })
                })
                .unwrap();
            let Surface::Plane(flat) = cap.surface() else {
                unreachable!()
            };
            assert!(flat.frame().z().as_vec().dot(*tangent).abs() < 1e-10);
            assert!(cap.uses().all(|e| {
                [e.edge().start(), e.edge().end()]
                    .into_iter()
                    .all(|v| v.point().y <= 11.875 + tol)
            }));
            continue;
        }
        // In the symmetry section the ball centre lies r above the
        // base and 11-r from the tilted cylinder axis. Intersect the
        // two offset lines, then intersect the circle with the stop.
        let (sin, cos) = scx_num::fmath::sin_cos(angle);
        let (sm, cm) = scx_num::fmath::sin_cos(alpha - angle);
        let o = Point3::new(-cos + 0.4 * sin, 1., sin + 0.4 * cos);
        let m = Vec3::new(cm, 0., sm);
        let n = Vec3::new(-s, 0., c);
        let along = Vec3::new(c, 0., s);
        let start = frame.origin() + n * r;
        let centre = start + along * ((11. - r - m.dot(start - o)) / m.dot(along));
        let foot = centre - n * r;
        let dx = 10. - centre.x;
        let cut = Point3::new(10., 1., centre.z - (r * r - dx * dx).sqrt());
        let corner = frame.origin() + along * ((10. - frame.origin().x) / c);
        let on_cap = |p: Point3| [foot, cut, corner].into_iter().any(|q| q.distance(p) < tol);
        assert!(out.faces().any(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses().count() == 3
                && f.uses()
                    .all(|u| on_cap(u.edge().start().point()) && on_cap(u.edge().end().point()))
        }));
    }
}

/// A cylinder of radius `rad` leaning by `beta` towards the stop, on the base `z = 0`, cut off at
/// `y = +-0.85 rad` and by the stop, the plane through `(x0, 0, 0)` leaning by `lean` in `x` per `z`;
/// and the rim's arc from the stop on its positive side.
fn leaning(rad: f64, beta: f64, x0: f64, lean: f64) -> (scx_brep::Brep, scx_brep::EdgeId) {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let mm = Length::from_mm;
    let (s, c) = scx_num::fmath::sin_cos(beta);
    let axis = Vec3::new(s, 0., c);
    let foot = Point3::ORIGIN - axis * (4. * rad);
    let drum = Frame::new(foot, axis, Vec3::new(-c, 0., s)).unwrap();
    let drum = scx_make::cylinder(&drum, mm(rad), mm(8. * rad), cx)
        .unwrap()
        .body;
    let low = Frame::new(Point3::new(-0.5 * rad, -0.85 * rad, 0.), Vec3::Z, Vec3::X).unwrap();
    let slab = scx_make::block(&low, [mm(6. * rad), mm(1.7 * rad), mm(0.8 * rad)], cx)
        .unwrap()
        .body;
    let l = (1. + lean * lean).sqrt();
    let (up, out) = (
        Vec3::new(lean / l, 0., 1. / l),
        Vec3::new(1. / l, 0., -lean / l),
    );
    let at = Point3::new(x0, -110., 0.) - out * 110. - up * 110.;
    let at = Frame::new(at, up, out).unwrap();
    let stop = scx_make::block(&at, [mm(110.), mm(220.), mm(220.)], cx)
        .unwrap()
        .body;
    let b = boolean(&slab, &stop, BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let b = boolean(&b, &drum, BooleanOp::Intersect, cx).unwrap().body;
    // the point of the rim at y = rad / 2: (x cos b)^2 + y^2 = rad^2
    let p = Point3::new(rad * 0.75_f64.sqrt() / c, 0.5 * rad, 0.);
    let e = b
        .edges()
        .find(|e| match e.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => {
                matches!(
                    curve.invert_within(p, Some(interval), &mut scx_num::budget::Budget::unlimited(), &Stop::new()),
                    Ok(scx_curve::Inversion::Inside(f)) if f.distance < 1e-6
                )
            }
            scx_brep::EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    (b, e)
}

fn round(
    b: &scx_brep::Brep,
    e: scx_brep::EdgeId,
    r: f64,
) -> Result<scx_brep::Brep, scx_blend::InsertError> {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let out = blend(b, &[ask], cx)?.done.body;
    let check = scx_check::check(&out, cx, scx_check::Scope::Full).unwrap();
    assert!(
        check.is_clean() && check.class == scx_check::Class::Solid,
        "{check:?}"
    );
    Ok(out)
}

/// The stop leans out over the round and crosses the whole tube of the ball in a loop: the end
/// is the short arc of it, from the cap to the wall's rail, not the way round the outside.
#[test]
fn a_stop_leaning_over_the_round_cuts_it_by_the_near_arc() {
    let (beta, r) = (0.01, 2.2);
    let (s, c) = scx_num::fmath::sin_cos(beta);
    let t = 11. / c - r * (1. / c - s / c);
    let x0 = t + 0.7 * r * (1. / c - s / c);
    let (b, e) = leaning(11., beta, x0, 0.2);
    let out = round(&b, e, r).unwrap();
    // the ball's sections swept along its centre's ellipse, integrated by themselves
    let gone = crate::sc::b3::vol(&b) - crate::sc::b3::vol(&out);
    assert!((gone - 10.22614).abs() < 1e-3, "{gone}");
}

/// The rail ends a hair short of the stop: refused, naming the radius whose rail reaches it,
/// which builds.
#[test]
fn a_rail_a_hair_short_names_the_radius_that_reaches_the_stop() {
    let (beta, r) = (0.04, 0.2);
    let (s, c) = scx_num::fmath::sin_cos(beta);
    let per = 1. / c - s / c;
    let (b, e) = leaning(5., beta, 5. / c - 0.99 * r * per, 0.);
    let refused = round(&b, e, r).map(|_| ()).unwrap_err();
    let scx_blend::InsertError::TooLarge { fits, .. } = refused else {
        panic!("{refused:?}")
    };
    assert!((fits - 0.99 * r).abs() < 1e-6, "{fits}");
    round(&b, e, fits).unwrap();
}

/// The cap stands where the ball does, wherever the wall's seam lies: with the cylinder leaning
/// along the stop, its corners and the ball's foot are 2.2 tan 0.04 along the rim. A rail traced
/// within tolerance has its own nearest point 5e-5 mm from there at the second seam.
#[test]
fn the_crest_stands_at_the_balls_place_at_any_seam() {
    let mm = Length::from_mm;
    let (s, c) = scx_num::fmath::sin_cos(0.04);
    let (axis, y) = (Vec3::new(0., s, c), 2.2 * s / c);
    let across = axis.cross(Vec3::X);
    let want = [
        Point3::new(8.8, y, 0.),
        Point3::new(10.34, y, 0.),
        Point3::new(10.34, y, 2.2 - (2.2_f64 * 2.2 - 1.54 * 1.54).sqrt()),
    ];
    for (seam, proofs) in [core::f64::consts::PI, 0.75]
        .into_iter()
        .flat_map(|a| [Proofs::Sample, Proofs::Prove].map(|p| (a, p)))
    {
        let d = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let (sa, ca) = scx_num::fmath::sin_cos(seam);
        let at = Frame::new(
            Point3::ORIGIN - axis * 44.,
            axis,
            Vec3::X * ca + across * sa,
        )
        .unwrap();
        let drum = scx_make::cylinder(&at, mm(11.), mm(88.), cx).unwrap().body;
        let low = Frame::new(Point3::new(-5.5, -9.35, 0.), Vec3::Z, Vec3::X).unwrap();
        let slab = scx_make::block(&low, [mm(15.84), mm(18.7), mm(8.8)], cx)
            .unwrap()
            .body;
        let b = boolean(&slab, &drum, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let e = b
            .edges()
            .find(|e| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| v.point().z.abs() < 1e-6 && v.point().y > 1.)
                    && e.fins()
                        .any(|f| matches!(b.face(f.face).unwrap().surface(), Surface::Cylinder(_)))
            })
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(2.2)),
            section: Section::Circle,
        };
        let out = blend(&b, &[ask], cx).unwrap().done.body;
        for p in want {
            let off = (out.vertices().map(|v| v.point().distance(p))).fold(f64::MAX, f64::min);
            assert!(off < 1e-6, "seam {seam}, {proofs:?}: {off:e} from {p:?}");
        }
    }
}

/// The rim runs round to its own start: both ends crest on one section, a hair short of the
/// stop, and the round closes there without its two ends overlapping.
#[test]
fn a_rim_whose_two_ends_crest_together_closes() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let mm = Length::from_mm;
    let (beta, r) = (0.01, 2.2);
    let (s, c) = scx_num::fmath::sin_cos(beta);
    let axis = Vec3::new(s, 0., c);
    let drum = Frame::new(Point3::ORIGIN - axis * 44., axis, Vec3::new(-c, 0., s)).unwrap();
    let drum = scx_make::cylinder(&drum, mm(11.), mm(88.), cx)
        .unwrap()
        .body;
    let x0 = 11. / c - 0.9 * r * (1. / c - s / c);
    let low = Frame::new(Point3::new(-33., -33., 0.), Vec3::Z, Vec3::X).unwrap();
    let slab = scx_make::block(&low, [mm(33. + x0), mm(66.), mm(8.8)], cx)
        .unwrap()
        .body;
    let b = boolean(&slab, &drum, BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let e = b
        .edges()
        .find(|e| {
            e.ends()
                .iter()
                .all(|&v| b.vertex(v).unwrap().point().z.abs() < 1e-6)
                && e.fins()
                    .any(|f| matches!(b.face(f.face).unwrap().surface(), Surface::Cylinder(_)))
        })
        .unwrap()
        .id();
    let out = round(&b, e, r).unwrap();
    assert_eq!(out.faces().len(), 5);
    // the ball's sections swept along its centre's ellipse, integrated by themselves
    let gone = crate::sc::b3::vol(&b) - crate::sc::b3::vol(&out);
    assert!((gone - 57.23357).abs() < 1e-3, "{gone}");
}
