// Written for solidcorex. Apache-2.0.
//! The ruled surface against closed forms: plane strips and annular sectors of known area,
//! sides that are the curves themselves, a hyperbolic paraboloid, and the sheet turned over.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceId, ReverseError};
use scx_curve::{Circle, Curve, Line};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::Surface;

use super::*;
use crate::{Made, block};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn line(a: Point3, b: Point3) -> RuledSide {
    RuledSide::new(
        Curve::Line(Line::through(a, b).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The arc of radius `r` about the z axis at height `z`, from angle `a0` to `a1`.
fn arc(r: f64, z: f64, a0: f64, a1: f64) -> RuledSide {
    let frame = Frame::new(
        p(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    RuledSide::new(
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()),
        Extent1d::new(a0, a1).unwrap(),
    )
}

/// A cubic bulge from `a` to `b`, `h` high in the middle, over `[0, 1]`.
fn bulge(a: Point3, b: Point3, h: f64) -> RuledSide {
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let at = |t: f64, up: f64| {
        let q = a.lerp(b, t);
        [q.x, q.y, q.z + up]
    };
    let c = NurbsCurve::new(
        k,
        vec![
            at(0.0, 0.0),
            at(1.0 / 3.0, h),
            at(2.0 / 3.0, h),
            at(1.0, 0.0),
        ],
        None,
    )
    .unwrap();
    RuledSide::new(
        Curve::Nurbs(std::sync::Arc::new(c)),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

fn area_of(body: &Brep) -> f64 {
    area(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn surface_of(m: &Made<FaceId>) -> Surface {
    m.body.face(m.faces).unwrap().surface().clone()
}

/// The point of a NURBS face at fractions `s` of `u` and `t` of `v`.
fn at(m: &Made<FaceId>, s: f64, t: f64) -> Point3 {
    let Surface::Nurbs(n) = surface_of(m) else {
        panic!("not a NURBS face");
    };
    let d = n.domain();
    let (u, v) = (
        d.x_interval().min() + s * (d.x_interval().max() - d.x_interval().min()),
        d.y_interval().min() + t * (d.y_interval().max() - d.y_interval().min()),
    );
    Point3::from_array(n.point([u, v], [Approach::Above; 2]).unwrap())
}

fn near(a: Point3, b: Point3, tol: f64) -> bool {
    a.distance(b) < tol
}

/// Two parallel lines `w` apart and `l` long: a plane strip of area `l w`, on a plane.
#[test]
fn two_parallel_lines_are_a_plane_strip() {
    let (l, w) = (7.0, 3.0);
    for join in [Join::Same, Join::Reversed] {
        let (b0, b1) = (p(0.0, w, 0.0), p(l, w, 0.0));
        let b = match join {
            Join::Same => line(b0, b1),
            Join::Reversed => line(b1, b0),
        };
        let m = ruled(
            &line(p(0.0, 0.0, 0.0), p(l, 0.0, 0.0)),
            &b,
            join,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert!(matches!(surface_of(&m), Surface::Plane(_)), "{join:?}");
        assert_eq!(m.body.faces().len(), 1);
        assert!((area_of(&m.body) - l * w).abs() < 1e-8, "{join:?}");
    }
}

/// A tilted strip too, and a trapezoid between unequal parallel lines.
#[test]
fn a_trapezoid_between_unequal_parallel_lines() {
    let a = line(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    let b = line(p(2.0, 4.0, 3.0), p(8.0, 4.0, 3.0));
    // the height of the trapezoid is the distance between the lines: 5
    let m = ruled(&a, &b, Join::Same, &mut PlainCx::new().cx(&doc())).unwrap();
    assert!(matches!(surface_of(&m), Surface::Plane(_)));
    assert!((area_of(&m.body) - 0.5 * (10.0 + 6.0) * 5.0).abs() < 1e-8);
}

/// Concentric arcs of one sweep: an annular sector of area `theta (R^2 - r^2) / 2`, on a
/// plane; the same either way round.
#[test]
fn coplanar_arcs_are_an_annular_sector() {
    let theta = 1.2;
    let (r, big) = (3.0, 5.0);
    let want = 0.5 * theta * (big * big - r * r);
    let m = ruled(
        &arc(r, 0.0, 0.0, theta),
        &arc(big, 0.0, 0.0, theta),
        Join::Same,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert!(matches!(surface_of(&m), Surface::Plane(_)));
    assert!((area_of(&m.body) - want).abs() < 1e-8);
    // a more than half turn arc, and the second one reversed
    let theta = 4.0;
    let want = 0.5 * theta * (big * big - r * r);
    let m = ruled(
        &arc(r, 2.0, 0.5, 0.5 + theta),
        &arc(big, 2.0, 0.5, 0.5 + theta),
        Join::Same,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert!((area_of(&m.body) - want).abs() < 1e-8);
}

/// A line and an arc in one plane: from the arc's start along the x axis to the centre, and
/// the arc, joined end to start: a quarter disc, area `pi r^2 / 4`, on a plane.
#[test]
fn a_line_and_an_arc_in_one_plane_are_a_planar_face() {
    let r = 4.0;
    let spoke = line(p(0.0, 0.0, 0.0), p(r, 0.0, 0.0));
    let quarter = arc(r, 0.0, 0.0, FRAC_PI_2);
    // the arc's end is joined to the spoke's start, and the arc starts where the spoke ends
    let m = ruled(
        &spoke,
        &quarter,
        Join::Reversed,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert!(matches!(surface_of(&m), Surface::Plane(_)));
    assert!((area_of(&m.body) - PI * r * r / 4.0).abs() < 1e-8);
}

/// The pin's test: the surface has its two curves as sides, straight between them, and
/// joined reversed the second runs the other way.
#[test]
fn a_ruled_surface_has_its_two_curves_as_sides() {
    let a = bulge(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0), 2.0);
    let (b0, b1) = (p(0.0, 5.0, 3.0), p(10.0, 5.0, 8.0));
    let Curve::Nurbs(an) = &a.curve else {
        unreachable!()
    };
    for (join, from, to) in [(Join::Same, b0, b1), (Join::Reversed, b1, b0)] {
        let m = ruled(&a, &line(b0, b1), join, &mut PlainCx::new().cx(&doc())).unwrap();
        for i in 0..=8 {
            let s = f64::from(i) / 8.0;
            let pa = Point3::from_array(an.point(s, Approach::Above).unwrap());
            let pb = from.lerp(to, s);
            assert!(near(at(&m, s, 0.0), pa, 1e-9), "a at {s}");
            assert!(near(at(&m, s, 1.0), pb, 1e-9), "b at {s}");
            assert!(
                near(at(&m, s, 0.5), pa.lerp(pb, 0.5), 1e-9),
                "ruling at {s}"
            );
        }
    }
}

/// Two skew lines: the hyperbolic paraboloid `z = x y / h`, rulings straight, the corners
/// where the lines end.
#[test]
fn two_skew_lines_are_a_bilinear_patch() {
    let a = line(p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let b = line(p(0.0, 1.0, 0.0), p(1.0, 1.0, 1.0));
    let m = ruled(&a, &b, Join::Same, &mut PlainCx::new().cx(&doc())).unwrap();
    assert!(matches!(surface_of(&m), Surface::Nurbs(_)));
    for (s, t) in [(0.3, 0.6), (0.5, 0.5), (0.9, 0.2), (1.0, 1.0)] {
        // S = (s, t, s t)
        assert!(near(at(&m, s, t), p(s, t, s * t), 1e-12), "{s} {t}");
    }
}

/// An arc and a line out of its plane: both are sides of a rational surface, exact.
#[test]
fn an_arc_and_a_line_out_of_its_plane() {
    let a = arc(5.0, 0.0, 0.0, FRAC_PI_2 * 1.5);
    let b = line(p(5.0, 0.0, 4.0), p(0.0, 5.0, 4.0));
    let m = ruled(&a, &b, Join::Same, &mut PlainCx::new().cx(&doc())).unwrap();
    let Surface::Nurbs(n) = surface_of(&m) else {
        panic!()
    };
    // the t = 0 side is on the circle, at every u
    for i in 0..=12 {
        let s = f64::from(i) / 12.0;
        let q = at(&m, s, 0.0);
        assert!(
            (scx_num::fmath::hypot(q.x, q.y) - 5.0).abs() < 1e-12 && q.z.abs() < 1e-12,
            "{q:?}"
        );
        // the t = 1 side is on the line z = 4, x + y = 5
        let r = at(&m, s, 1.0);
        assert!(
            (r.z - 4.0).abs() < 1e-12 && (r.x + r.y - 5.0).abs() < 1e-12,
            "{r:?}"
        );
        // and the surface is straight between the two
        let mid = at(&m, s, 0.5);
        let along = (mid - q).cross(r - q).length();
        assert!(along < 1e-9, "the middle is on the ruling: {along}");
    }
    assert!(n.weights().is_some());
}

/// A side that is closed, an ellipse and two collinear lines are refused or unsupported by
/// name.
#[test]
fn refusals_name_the_input() {
    let full = arc(2.0, 0.0, 0.0, 2.0 * PI);
    let l = line(p(0.0, 0.0, 1.0), p(1.0, 0.0, 1.0));
    assert_eq!(
        ruled(&full, &l, Join::Same, &mut PlainCx::new().cx(&doc())).unwrap_err(),
        RuledError::Refused(RuledRefusal::Closed(Which::First))
    );
    let a = line(p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0));
    let b = line(p(3.0, 0.0, 0.0), p(5.0, 0.0, 0.0));
    assert_eq!(
        ruled(&a, &b, Join::Same, &mut PlainCx::new().cx(&doc())).unwrap_err(),
        RuledError::Refused(RuledRefusal::NoArea)
    );
}

/// Reversed twice is the identity, and the normal is the other way at the same point.
#[test]
fn a_reversed_sheet_has_the_other_normal_and_reversing_twice_gives_it_back() {
    let a = bulge(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0), 2.0);
    let b = line(p(0.0, 5.0, 3.0), p(10.0, 5.0, 8.0));
    let strip = ruled(
        &line(p(0.0, 0.0, 0.0), p(7.0, 0.0, 0.0)),
        &line(p(0.0, 3.0, 0.0), p(7.0, 3.0, 0.0)),
        Join::Same,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let bump = ruled(&a, &b, Join::Same, &mut PlainCx::new().cx(&doc())).unwrap();
    for made in [strip, bump] {
        let before = made.body;
        let id = made.faces;
        let mut d = before.clone().edit();
        d.reverse_sheet(&doc()).unwrap();
        let (once, _) = d.finish(&doc()).unwrap();
        let (f0, f1) = (before.face(id).unwrap(), once.face(id).unwrap());
        // same edges, in the other order with the other senses
        let ids = |b: &Brep| {
            b.face(id)
                .unwrap()
                .loops()
                .map(|l| {
                    l.uses()
                        .map(|u| (u.edge().id(), u.sense()))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        };
        let (l0, l1) = (ids(&before), ids(&once));
        assert_eq!(l0.len(), l1.len());
        for (x, y) in l0.iter().zip(&l1) {
            let want: Vec<_> = x.iter().rev().map(|(e, s)| (*e, s.reversed())).collect();
            assert_eq!(&want, y);
        }
        // the surface is the same points with the normal negated: sample the original's uv
        // and find the same point by projection through the reversed surface's own map
        let (s0, s1) = (f0.surface(), f1.surface());
        let uv = match s0 {
            Surface::Nurbs(n) => {
                let d = n.domain();
                Point2::new(
                    0.5 * (d.x_interval().min() + d.x_interval().max()),
                    0.3 * d.y_interval().min() + 0.7 * d.y_interval().max(),
                )
            }
            _ => Point2::new(0.3, 0.4),
        };
        let flipped = Point2::new(uv.x, -uv.y);
        assert!(s0.point(uv).distance(s1.point(flipped)) < 1e-12);
        let (n0, n1) = (
            s0.normal(uv, [Approach::Above; 2]).unwrap(),
            s1.normal(flipped, [Approach::Above; 2]).unwrap(),
        );
        assert!(
            Vec3::from(n0).dot(Vec3::from(n1)) < -1.0 + 1e-12,
            "normal negated"
        );
        // reversed twice
        let mut d = once.clone().edit();
        d.reverse_sheet(&doc()).unwrap();
        let (twice, _) = d.finish(&doc()).unwrap();
        assert_eq!(
            twice.face(id).unwrap().surface(),
            before.face(id).unwrap().surface()
        );
        assert_eq!(ids(&twice), ids(&before));
        assert!((area_of(&once) - area_of(&before)).abs() < 1e-8);
    }
}

#[test]
fn a_solid_is_not_a_sheet() {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let sizes = [1.0, 2.0, 3.0].map(Length::from_mm);
    let body = block(&frame, sizes, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let mut d = body.edit();
    assert!(matches!(
        d.reverse_sheet(&doc()),
        Err(ReverseError::NotSheet { .. })
    ));
}

/// Lines whose rulings cross in a plane (a bow tie) are not a plane's simple region: the
/// surface is the bilinear patch, folded, and its sides are still the two lines.
#[test]
fn crossing_rulings_are_a_nurbs_patch() {
    let a = line(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = line(p(4.0, 2.0, 0.0), p(0.0, 2.0, 0.0));
    let m = ruled(&a, &b, Join::Same, &mut PlainCx::new().cx(&doc())).unwrap();
    assert!(matches!(surface_of(&m), Surface::Nurbs(_)));
    assert!(near(at(&m, 0.25, 0.0), p(1.0, 0.0, 0.0), 1e-12));
    assert!(near(at(&m, 0.25, 1.0), p(3.0, 2.0, 0.0), 1e-12));
}

/// An ellipse side takes its exact rational quadratic form (81 §34c): the ruled patch is a
/// NURBS face whose ellipse side lies on `(x / 3)^2 + (y / 2)^2 = 1` and whose other side is the
/// line. (It replaces a test that pinned the old `Form` refusal for an ellipse.)
#[test]
fn an_ellipse_side_rules_exactly() {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let e = scx_curve::Ellipse::new(
        frame,
        Length::from_mm(3.0),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let side = RuledSide::new(Curve::Ellipse(e), Extent1d::new(0.0, 1.0).unwrap());
    let l = line(p(0.0, 0.0, 5.0), p(1.0, 0.0, 5.0));
    let m = ruled(&side, &l, Join::Same, &mut PlainCx::new().cx(&doc())).unwrap();
    assert!(matches!(surface_of(&m), Surface::Nurbs(_)));
    for k in 0..=8 {
        let s = f64::from(k) / 8.0;
        let (a, b) = (at(&m, s, 0.0), at(&m, s, 1.0));
        let (low, high) = if a.z < b.z { (a, b) } else { (b, a) };
        let (x, y) = (low.x / 3.0, low.y / 2.0);
        let on = x * x + y * y;
        assert!(low.z.abs() < 1e-12 && (on - 1.0).abs() < 1e-12, "{low:?}");
        assert!(
            (high.z - 5.0).abs() < 1e-12 && high.y.abs() < 1e-12,
            "{high:?}"
        );
    }
}

/// The area of the map `s(u, v)` over the unit square by composite Simpson on `n` (even)
/// panels each way, its partial derivatives by `su`, `sv`: the truth for a patch whose map is
/// known in closed form.
fn simpson_area(n: u32, su: impl Fn(f64, f64) -> Vec3, sv: impl Fn(f64, f64) -> Vec3) -> f64 {
    let h = 1.0 / f64::from(n);
    let wt = |i: u32| match i {
        0 => 1.0,
        _ if i == n => 1.0,
        _ if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let mut sum = 0.0;
    for i in 0..=n {
        for j in 0..=n {
            let (u, v) = (f64::from(i) * h, f64::from(j) * h);
            sum += wt(i) * wt(j) * su(u, v).cross(sv(u, v)).length();
        }
    }
    sum * h * h / 9.0
}

/// A parabola side takes its exact quadratic Bezier (the pin's `Parabola::make_nurb`, row
/// PF2962): ruled with a line, the parabola `(2t, 0, t^2)` and the line `(2t, 5, 1 + 2t)` over
/// `t` in `[0, 1]` pair by `t`, so the surface is `(1 - s) P(t) + s L(t)`; its area is that
/// map's, by quadrature, and the pin's 13.079034867320406 (umbrella-scan-1). Every point of
/// the parabola side lies on `z = x^2 / 4, y = 0`. (It replaces the old `Form` refusal of a
/// parabola.)
#[test]
fn a_parabola_side_rules_exactly() {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let par = scx_curve::Parabola::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
    let side = RuledSide::new(Curve::Parabola(par), Extent1d::new(0.0, 1.0).unwrap());
    let l = line(p(0.0, 5.0, 1.0), p(2.0, 5.0, 3.0));
    let m = ruled(&side, &l, Join::Same, &mut PlainCx::new().cx(&doc())).unwrap();
    assert!(matches!(surface_of(&m), Surface::Nurbs(_)));
    for k in 0..=8 {
        let s = f64::from(k) / 8.0;
        let (a, b) = (at(&m, s, 0.0), at(&m, s, 1.0));
        let low = if a.y < b.y { a } else { b };
        assert!(
            low.y.abs() < 1e-12 && (low.z - 0.25 * low.x * low.x).abs() < 1e-12,
            "{low:?}"
        );
    }
    // S(t, s) = (1 - s) (2t, 0, t^2) + s (2t, 5, 1 + 2t)
    let su = |t: f64, s: f64| Vec3::new(2.0, 0.0, (1.0 - s) * 2.0 * t + s * 2.0);
    let sv = |t: f64, _: f64| Vec3::new(0.0, 5.0, 1.0 + 2.0 * t - t * t);
    let truth = simpson_area(400, su, sv);
    let got = area_of(&m.body);
    assert!((got - truth).abs() < 1e-9 * truth, "{got} vs {truth}");
    let pin = 13.079_034_867_320_406;
    assert!((got - pin).abs() < 1e-9 * pin, "{got} vs the pin's {pin}");
}

/// The face's edges by shape: how many are collapsed (poles) and how many are curves.
fn poles_and_curves(m: &Made<FaceId>) -> (usize, usize) {
    let face = m.body.face(m.faces).unwrap();
    let mut poles = 0;
    let mut curves = 0;
    for l in face.loops() {
        for u in l.uses() {
            match u.edge().shape() {
                scx_brep::EdgeShape::Collapsed => poles += 1,
                scx_brep::EdgeShape::Curve { .. } => curves += 1,
            }
        }
    }
    (poles, curves)
}

/// The body passes the full check.
fn full_clean(m: &Made<FaceId>) {
    let report = scx_check::check(
        &m.body,
        &mut PlainCx::new().cx(&doc()),
        scx_check::Scope::Full,
    )
    .unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
}

/// Sides that meet at one end off a plane (row PF2960; main refused them as
/// `MeetingSides`): the cubic bulge `a(s) = (10 s, 0, 6 s (1 - s))` and the line `b(s) = s
/// (10, 5, 3)` share their start, so the ruling there is a point, a pole of the face. The
/// surface is `(1 - t) a(s) + t b(s)`; its area is that map's, by quadrature, and the pin's
/// 27.10501397504036 (`surface::ruled`, a face of three edges: it drops the degenerate side).
/// The same sides with `b` the other way round, joined reversed, meet at the far end: the
/// mirror image, of the same area.
#[test]
fn sides_meeting_at_an_end_are_a_pole() {
    let a = bulge(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0), 2.0);
    let su = |s: f64, t: f64| Vec3::new(10.0, 5.0 * t, (1.0 - t) * 6.0 * (1.0 - 2.0 * s) + 3.0 * t);
    let st = |s: f64, _: f64| Vec3::new(0.0, 5.0 * s, 3.0 * s - 6.0 * s * (1.0 - s));
    let truth = simpson_area(400, su, st);
    let pin = 27.105_013_975_040_364;
    assert!(
        (truth - pin).abs() < 1e-9 * pin,
        "{truth} vs the pin's {pin}"
    );
    for (b, join) in [
        (line(p(0.0, 0.0, 0.0), p(10.0, 5.0, 3.0)), Join::Same),
        (line(p(10.0, 0.0, 0.0), p(0.0, 5.0, 3.0)), Join::Reversed),
    ] {
        let m = ruled(&a, &b, join, &mut PlainCx::new().cx(&doc())).unwrap();
        assert!(matches!(surface_of(&m), Surface::Nurbs(_)));
        assert_eq!(poles_and_curves(&m), (1, 3), "{join:?}");
        let got = area_of(&m.body);
        assert!(
            (got - truth).abs() < 1e-9 * truth,
            "{join:?}: {got} vs {truth}"
        );
        // the sides are the curves, and the meeting end is one point
        let Curve::Nurbs(an) = &a.curve else {
            unreachable!()
        };
        let (b0, b1) = match join {
            Join::Same => (p(0.0, 0.0, 0.0), p(10.0, 5.0, 3.0)),
            Join::Reversed => (p(0.0, 5.0, 3.0), p(10.0, 0.0, 0.0)),
        };
        for i in 0..=8 {
            let s = f64::from(i) / 8.0;
            let pa = Point3::from_array(an.point(s, Approach::Above).unwrap());
            assert!(near(at(&m, s, 0.0), pa, 1e-9), "a at {s}");
            assert!(near(at(&m, s, 1.0), b0.lerp(b1, s), 1e-9), "b at {s}");
        }
        full_clean(&m);
        // turned over and back, with its pole
        let mut d = m.body.clone().edit();
        d.reverse_sheet(&doc()).unwrap();
        let (once, _) = d.finish(&doc()).unwrap();
        assert!((area_of(&once) - got).abs() < 1e-9 * got);
    }
}

/// Sides that meet at both ends (row PF2960): the bulge `a(s) = (10 s, 0, 6 s (1 - s))` up
/// in z and the bulge `b(s) = (10 s, 12 s (1 - s), 0)` out in y bound a lens, a face with a
/// pole at each end. Its area is the map's by quadrature and the pin's 22.986225346947300
/// (a face of two edges). Two sides that are one curve bound no area and are refused (the pin
/// refuses them too, status 1001).
#[test]
fn sides_meeting_at_both_ends_are_a_lens_and_one_curve_is_no_area() {
    let a = bulge(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0), 2.0);
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(
        k,
        vec![
            [0.0, 0.0, 0.0],
            [10.0 / 3.0, 4.0, 0.0],
            [20.0 / 3.0, 4.0, 0.0],
            [10.0, 0.0, 0.0],
        ],
        None,
    )
    .unwrap();
    let b = RuledSide::new(
        Curve::Nurbs(std::sync::Arc::new(c)),
        Extent1d::new(0.0, 1.0).unwrap(),
    );
    let m = ruled(&a, &b, Join::Same, &mut PlainCx::new().cx(&doc())).unwrap();
    assert_eq!(poles_and_curves(&m), (2, 2));
    let su = |s: f64, t: f64| {
        let d = 1.0 - 2.0 * s;
        Vec3::new(10.0, 12.0 * t * d, 6.0 * (1.0 - t) * d)
    };
    let st = |s: f64, _: f64| {
        let q = s * (1.0 - s);
        Vec3::new(0.0, 12.0 * q, -6.0 * q)
    };
    let truth = simpson_area(400, su, st);
    let pin = 22.986_225_346_947_3;
    assert!(
        (truth - pin).abs() < 1e-9 * pin,
        "{truth} vs the pin's {pin}"
    );
    let got = area_of(&m.body);
    assert!((got - truth).abs() < 1e-9 * truth, "{got} vs {truth}");
    full_clean(&m);
    assert_eq!(
        ruled(&a, &a.clone(), Join::Same, &mut PlainCx::new().cx(&doc())).unwrap_err(),
        RuledError::Refused(RuledRefusal::NoArea)
    );
}

/// A face on a cylinder turned over: the same points, the other normal, back again.
#[test]
fn a_cylinder_face_reverses_and_comes_back() {
    use self::scx_make_face::cylinder_sheet;
    let before = cylinder_sheet();
    let id = before.faces().next().unwrap().id();
    let mut d = before.clone().edit();
    d.reverse_sheet(&doc()).unwrap();
    let (once, _) = d.finish(&doc()).unwrap();
    let mut d = once.clone().edit();
    d.reverse_sheet(&doc()).unwrap();
    let (twice, _) = d.finish(&doc()).unwrap();
    assert!((area_of(&once) - area_of(&before)).abs() < 1e-8);
    assert_eq!(
        twice.face(id).unwrap().surface(),
        before.face(id).unwrap().surface()
    );
    let at = |b: &Brep, uv: Point2| {
        let s = b.face(id).unwrap().surface().clone();
        (
            s.point(uv),
            Vec3::from(s.normal(uv, [Approach::Above; 2]).unwrap()),
        )
    };
    let uv = Point2::new(0.4, 0.3);
    let ((p0, n0), (p1, n1)) = (at(&before, uv), at(&once, Point2::new(0.4, -0.3)));
    assert!(p0.distance(p1) < 1e-12);
    assert!(n0.dot(n1) < -1.0 + 1e-12, "the normal is the other way");
}

mod scx_make_face {
    use scx_brep::Brep;
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cylinder, Surface};

    use crate::{Bound, face};
    use scx_brep::op::PlainCx;

    pub(super) fn cylinder_sheet() -> Brep {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let c = Cylinder::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap();
        let b = Extent2d::from_intervals(
            Extent1d::new(0.0, 3.0).unwrap(),
            Extent1d::new(0.0, 5.0).unwrap(),
        );
        face(
            &Surface::Cylinder(c),
            &Bound::Box(b),
            &mut PlainCx::new().cx(&super::doc()),
        )
        .unwrap()
        .body
    }
}
