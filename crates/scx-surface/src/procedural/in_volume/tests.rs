// Written for solidcorex. Apache-2.0.
//! The in-volume kind against its closed form `map(base(uv))`: points, enclosures, jets by
//! finite differences, the net within its bound, reversal and affine maps, the exact rules
//! kept, the helix truth, bend then unbend, a NURBS base, and the typed refusals.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::*;
use crate::approximate::ApproximateError;
use crate::procedural::Definition;
use crate::volume_map::{Bend, Twist};
use crate::{Cylinder, Plane};

const ABOVE: [Approach; 2] = [Approach::Above; 2];
/// The tests' aim: loose, so the debug build's fits stay a few seconds; the bent plane's
/// test fits within `1e-6` too, over many spans.
const AIM: f64 = 1e-3;

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn bend(d: f64) -> VolumeMap {
    VolumeMap::Bend(Bend::new(world(), Length::from_mm(d)).unwrap())
}

fn twist(pitch: f64) -> VolumeMap {
    VolumeMap::Twist(Twist::new(world(), Length::from_mm(pitch)).unwrap())
}

/// A plane through `(10, 0, 0)` leaning off every axis of the bend's frame: no rule.
fn oblique_plane() -> Surface {
    let f = Frame::new(
        Point3::new(10.0, 0.5, 1.0),
        Vec3::new(1.0, 1.0, 1.0),
        Vec3::new(1.0, -1.0, 0.0),
    )
    .unwrap();
    Surface::Plane(Plane::new(f))
}

/// A cylinder along the twist axis, off it: no rule.
fn offset_cylinder() -> Surface {
    let f = Frame::new(
        Point3::new(3.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Surface::Cylinder(Cylinder::new(f, Length::from_mm(1.5), Sense::Forward).unwrap())
}

fn boxed(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

fn build(base: Surface, map: VolumeMap, over: Extent2d) -> Procedural {
    build_within(base, map, over, AIM)
}

fn build_within(base: Surface, map: VolumeMap, over: Extent2d, aim: f64) -> Procedural {
    let mut budget = Budget::new(50_000_000);
    let v = InVolume::new(base, map, over, aim, &mut budget, &Stop::new()).unwrap();
    assert!(v.bound() <= aim, "{}", v.bound());
    assert_eq!(v.aim(), aim);
    Procedural::new(v).unwrap()
}

fn grid(over: Extent2d, n: u32) -> Vec<Point2> {
    let (lo, hi) = (over.min(), over.max());
    let mut out = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            let (a, b) = (f64::from(i) / f64::from(n), f64::from(j) / f64::from(n));
            out.push(Point2::new(
                lo.x + (hi.x - lo.x) * a,
                lo.y + (hi.y - lo.y) * b,
            ));
        }
    }
    out
}

/// The definition is `map(base(uv))`; the net is within its bound of it; a box's
/// enclosure holds the points of the box.
#[track_caller]
fn check_definition(p: &Procedural, base: &Surface, map: &VolumeMap, over: Extent2d) {
    for uv in grid(over, 9) {
        let want = map.map(base.point(uv));
        let got = p.point(uv);
        assert!(
            got.distance(want) <= 1e-12 * (1.0 + want.to_vec().length()),
            "{uv:?}"
        );
        let n = p.net().point([uv.x, uv.y], ABOVE).unwrap();
        let n = Point3::new(n[0], n[1], n[2]);
        assert!(
            n.distance(got) <= p.bound() + 1e-12,
            "{uv:?}: {}",
            n.distance(got)
        );
    }
    let (lo, hi) = (over.min(), over.max());
    let e = p.eval(Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y), lo);
    for uv in grid(over, 7) {
        let q = p.point(uv);
        for (i, x) in [(e.x, q.x), (e.y, q.y), (e.z, q.z)] {
            assert!(i.lo <= x && x <= i.hi, "{uv:?}: {i:?} {x}");
        }
    }
}

/// The jet's partials against central differences of the points.
#[track_caller]
fn check_jet(p: &Procedural, uv: Point2) {
    if let Definition::InVolume(o) = &p.def {
        crate::procedural::series::assert_sized_like_default(&(o.def(), ABOVE), uv);
    }
    let h = 1e-4;
    let s = |du: f64, dv: f64| p.point(Point2::new(uv.x + du, uv.y + dv)).to_vec();
    let j = p.jet::<2>(uv, ABOVE);
    let get = |i, k| j.get(i, k).unwrap();
    let near = |a: Vec3, b: Vec3, tol: f64| (a - b).length() <= tol * (1.0 + b.length());
    assert!(near(get(0, 0), s(0.0, 0.0), 1e-14));
    assert!(near(get(1, 0), (s(h, 0.0) - s(-h, 0.0)) / (2.0 * h), 1e-7));
    assert!(near(get(0, 1), (s(0.0, h) - s(0.0, -h)) / (2.0 * h), 1e-7));
    let suu = (s(h, 0.0) - s(0.0, 0.0) * 2.0 + s(-h, 0.0)) / (h * h);
    assert!(near(get(2, 0), suu, 1e-4), "{:?} {suu:?}", get(2, 0));
    let svv = (s(0.0, h) - s(0.0, 0.0) * 2.0 + s(0.0, -h)) / (h * h);
    assert!(near(get(0, 2), svv, 1e-4), "{:?} {svv:?}", get(0, 2));
    let suv = (s(h, h) - s(h, -h) - s(-h, h) + s(-h, -h)) / (4.0 * h * h);
    assert!(near(get(1, 1), suv, 1e-4), "{:?} {suv:?}", get(1, 1));
}

#[test]
fn bent_oblique_plane_is_its_definition() {
    let (base, map) = (oblique_plane(), bend(10.0));
    let near = base.point(Point2::new(0.0, 0.0));
    assert_eq!(map.image(&base, near), Image::NotExact(NotExact::NoRule));
    let over = boxed(-2.0, -2.0, 2.0, 2.0);
    let p = build_within(base.clone(), map.clone(), over, 1e-6);
    let net = p.net();
    let spans = |axis| net.knots(axis).len() - 7;
    assert!(spans(ParamAxis::U) * spans(ParamAxis::V) > 1);
    check_definition(&p, &base, &map, over);
    check_jet(&p, Point2::new(0.3, -0.7));
    assert!(p.closed_form().is_none());
    assert_eq!(p.domain(), base.domain());
}

#[test]
fn twisted_offset_cylinder_is_its_definition() {
    let (base, map) = (offset_cylinder(), twist(40.0));
    let near = base.point(Point2::new(0.0, 0.0));
    assert_eq!(map.image(&base, near), Image::NotExact(NotExact::NoRule));
    // u over more than a quarter turn of the cylinder, so boxes cross its arcs' breaks.
    let period = 2.0 * std::f64::consts::PI * 1.5;
    let over = boxed(0.1, -1.0, 0.6 * period, 2.0);
    let p = build(base.clone(), map.clone(), over);
    check_definition(&p, &base, &map, over);
    // Not at a quarter break: the arcs' rational formula has a second derivative that jumps
    // there, so a central difference across it is off by `h` times the jump.
    check_jet(&p, Point2::new(0.25 * period + 0.3, 0.5));
    check_jet(&p, Point2::new(1.0, 0.5));
}

/// 77's truth: a line parallel to the twist axis maps to the closed-form helix. The plane
/// `x = 3` holds such lines (its `v` along the axis); each maps to `(3 cos t - u sin t,
/// 3 sin t + u cos t, w)`, `t = 2 pi w / p`.
#[test]
fn line_along_twist_axis_is_the_helix() {
    let f = Frame::new(
        Point3::new(3.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let base = Surface::Plane(Plane::new(f));
    let pitch = 25.0;
    let map = twist(pitch);
    let over = boxed(-1.0, 0.0, 1.0, 10.0);
    let p = build(base.clone(), map, over);
    for uv in grid(over, 8) {
        let q = base.point(uv);
        assert_eq!(q.x, 3.0);
        let t = 2.0 * std::f64::consts::PI * q.z / pitch;
        let (s, c) = scx_num::fmath::sin_cos(t);
        let helix = Point3::new(3.0 * c - q.y * s, 3.0 * s + q.y * c, q.z);
        assert!(p.point(uv).distance(helix) <= 1e-12, "{uv:?}");
    }
}

/// Bend then unbend is the identity: the in-volume surface of the chain is its base.
#[test]
fn bend_then_unbend_is_the_base() {
    let b = Bend::new(world(), Length::from_mm(10.0)).unwrap();
    let map = VolumeMap::Chain(Arc::from(vec![VolumeMap::Bend(b), VolumeMap::Unbend(b)]));
    let base = oblique_plane();
    let over = boxed(-2.0, -2.0, 2.0, 2.0);
    let p = build(base.clone(), map, over);
    for uv in grid(over, 6) {
        assert!(p.point(uv).distance(base.point(uv)) <= 1e-12, "{uv:?}");
    }
}

/// Reversal maps every point through its uv map, the net reversed with it; an affine map
/// that is not a similarity maps every point, the net within its grown bound.
#[test]
fn reversed_and_transformed_map_every_point() {
    let (base, map) = (oblique_plane(), bend(10.0));
    let over = boxed(-2.0, -2.0, 2.0, 2.0);
    let p = build(base, map, over);
    for axis in [ParamAxis::U, ParamAxis::V] {
        let (r, m) = p.reversed(axis);
        let Definition::InVolume(iv) = r.definition() else {
            panic!("not in-volume");
        };
        for uv in grid(over, 5) {
            let w = m.apply(uv);
            assert!(r.point(w).distance(p.point(uv)) <= 1e-12);
            let n = r.net().point([w.x, w.y], ABOVE).unwrap();
            assert!(Point3::new(n[0], n[1], n[2]).distance(r.point(w)) <= r.bound() + 1e-12);
        }
        assert!(
            iv.over()
                .contains_point(m.apply(Point2::new(1.5, -1.5)), 0.0)
        );
        check_jet(&r, m.apply(Point2::new(0.3, -0.7)));
        let (back, _) = r.reversed(axis);
        assert_eq!(
            back.point(Point2::new(0.4, 0.2)),
            p.point(Point2::new(0.4, 0.2))
        );
    }
    let a = Affine::from_axes(
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(0.5, 1.0, 0.0),
        Vec3::new(0.0, 0.25, 3.0),
        Point3::new(1.0, -2.0, 0.5),
    );
    let (t, m) = p.transformed(&a).unwrap();
    assert_eq!(m, crate::UvMap::IDENTITY);
    assert!(t.bound() > p.bound() && t.bound() < 10.0 * p.bound());
    for uv in grid(over, 5) {
        let want = a.apply(p.point(uv));
        assert!(t.point(uv).distance(want) <= 1e-11 * (1.0 + want.to_vec().length()));
        let n = t.net().point([uv.x, uv.y], ABOVE).unwrap();
        assert!(Point3::new(n[0], n[1], n[2]).distance(t.point(uv)) <= t.bound() + 1e-11);
    }
    check_jet(&t, Point2::new(0.3, -0.7));
}

/// `image_over` keeps a rule's exact image and gives the in-volume kind only where no rule
/// names one, in the same uv.
#[test]
fn image_over_keeps_the_rules() {
    let map = bend(10.0);
    let square = Surface::Plane(Plane::new(world()));
    let near = Point3::new(1.0, 0.0, 0.0);
    let over = boxed(-1.0, -1.0, 1.0, 1.0);
    let (mut budget, stop) = (Budget::new(50_000_000), Stop::new());
    let exact = map
        .image_over(&square, near, over, AIM, &mut budget, &stop)
        .unwrap();
    assert_eq!(exact, map.image(&square, near));
    assert!(matches!(
        exact,
        Image::Exact {
            surface: Surface::Plane(_),
            ..
        }
    ));
    // A cylinder coaxial with a twist is itself (77's truth): exact, with no fit.
    let coaxial =
        Surface::Cylinder(Cylinder::new(world(), Length::from_mm(2.0), Sense::Forward).unwrap());
    let near = coaxial.point(Point2::new(0.0, 0.0));
    let used = budget.used();
    let same = twist(30.0)
        .image_over(&coaxial, near, over, AIM, &mut budget, &stop)
        .unwrap();
    assert_eq!(budget.used(), used);
    let Image::Exact {
        surface: Surface::Cylinder(c),
        ..
    } = same
    else {
        panic!("{same:?}");
    };
    assert!((c.radius().mm() - 2.0).abs() <= 1e-12);
    assert!(
        c.frame()
            .z()
            .as_vec()
            .cross(Vec3::new(0.0, 0.0, 1.0))
            .length()
            <= 1e-12
    );
    let base = oblique_plane();
    let near = base.point(Point2::new(0.0, 0.0));
    let over = boxed(-2.0, -2.0, 2.0, 2.0);
    let got = map
        .image_over(&base, near, over, AIM, &mut budget, &stop)
        .unwrap();
    let Image::Exact {
        surface: Surface::Procedural(p),
        uv: Uv::Same,
    } = got
    else {
        panic!("{got:?}");
    };
    assert!(matches!(p.definition(), Definition::InVolume(_)));
    let uv = Point2::new(0.5, 1.0);
    assert!(p.point(uv).distance(map.map(base.point(uv))) <= 1e-12);
}

/// A NURBS base: the definition through its `point_over`, the jets through the series.
#[test]
fn nurbs_base_is_its_definition() {
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..5_u32 {
        for j in 0..3_u32 {
            let (x, y) = (f64::from(i), f64::from(j));
            pts.push([8.0 + 0.5 * y + 0.1 * x * y, x - 2.0, 0.3 * x * x - y]);
        }
    }
    let n = NurbsSurface::new(u, v, Net::new(5, 3, pts).unwrap(), None).unwrap();
    let base = Surface::Nurbs(Arc::new(n));
    let map = bend(6.0);
    let over = boxed(0.0, 0.0, 1.0, 1.0);
    let p = build(base.clone(), map.clone(), over);
    check_definition(&p, &base, &map, over);
    check_jet(&p, Point2::new(0.3, 0.6));
    check_jet(&p, Point2::new(0.7, 0.2));
}

/// The refusals are typed: the fit's own, the budget's, and `to_nurbs`'s.
#[test]
fn refusals_are_typed() {
    let (base, map) = (oblique_plane(), bend(10.0));
    let over = boxed(-2.0, -2.0, 2.0, 2.0);
    let stop = Stop::new();
    let mut budget = Budget::new(50_000_000);
    let e = InVolume::new(base.clone(), map.clone(), over, -1.0, &mut budget, &stop).unwrap_err();
    assert!(matches!(
        e,
        ProceduralError::Fit(ApproximateError::Aim { .. })
    ));
    assert_eq!(e.kind(), ErrorKind::Refused);
    assert_eq!(e.name(), "procedural_fit");
    assert!(std::error::Error::source(&e).is_some());
    let mut few = Budget::new(10);
    let e = InVolume::new(base.clone(), map.clone(), over, AIM, &mut few, &stop).unwrap_err();
    assert!(matches!(
        e,
        ProceduralError::Fit(ApproximateError::Exhausted(_))
    ));
    assert_eq!(e.kind(), ErrorKind::Exhausted);
    let p = build(base, map, over);
    let e = p.to_nurbs(&over).unwrap_err();
    assert!(matches!(
        e,
        SurfaceError::Procedural(ProceduralError::Inexact { .. })
    ));
}

/// FT7's deeper enclosures of the definition (research 75 §13.79b): over boxes of
/// each truth, they hold the value and every partial to total order 4 at points of the box;
/// a box not finite has none.
#[test]
fn deep_enclosures_hold_the_partials() {
    let b = Bend::new(world(), Length::from_mm(10.0)).unwrap();
    let chain = VolumeMap::Chain(Arc::from(vec![VolumeMap::Bend(b), VolumeMap::Unbend(b)]));
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..5_u32 {
        for j in 0..3_u32 {
            let (x, y) = (f64::from(i), f64::from(j));
            pts.push([8.0 + 0.5 * y + 0.1 * x * y, x - 2.0, 0.3 * x * x - y]);
        }
    }
    let nurbs = Surface::Nurbs(Arc::new(
        NurbsSurface::new(u, v, Net::new(5, 3, pts).unwrap(), None).unwrap(),
    ));
    // (base, map, box): each box inside one piece of its base.
    let cases = [
        (oblique_plane(), bend(10.0), boxed(0.2, -0.7, 0.45, -0.45)),
        (offset_cylinder(), twist(40.0), boxed(0.3, 0.2, 0.5, 0.4)),
        (oblique_plane(), chain, boxed(-1.0, 0.5, -0.75, 0.75)),
        (nurbs, bend(6.0), boxed(0.55, 0.1, 0.65, 0.2)),
    ];
    for (base, map, over) in &cases {
        let def = Def {
            base,
            map,
            place: &Affine::IDENTITY,
            flip: [false, false],
        };
        let (lo, hi) = (over.min(), over.max());
        let (u, v) = (Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y));
        let source = Source {
            def,
            over: *over,
            breaks: [
                breaks(base, ParamAxis::U, over.x_interval()).unwrap(),
                breaks(base, ParamAxis::V, over.y_interval()).unwrap(),
            ],
        };
        let t = source.partials_over_deep(u, v).unwrap();
        let orders = (0..=4).flat_map(|i| (0..=4 - i).map(move |j| (i, j)));
        for uv in grid(*over, 6) {
            let p = def.eval::<Ser<f64>, Top>(
                Ser::<f64>::variable(uv.x, 1.0, 0, 4),
                Ser::<f64>::variable(uv.y, 1.0, 1, 4),
                ABOVE,
            );
            for (i, j) in orders.clone() {
                let e = t.get(i, j).unwrap();
                for (k, x) in [p.x, p.y, p.z].iter().enumerate() {
                    let x = x.partial(i, j);
                    let slack = 1e-9 * (1.0 + x.abs());
                    let ek = e[k];
                    assert!(
                        ek.lo - slack <= x && x <= ek.hi + slack,
                        "{uv:?} {i}{j}: {x} {ek:?}"
                    );
                }
            }
        }
    }
    // A box not finite has no enclosure.
    let def = Def {
        base: &cases[0].0,
        map: &cases[0].1,
        place: &Affine::IDENTITY,
        flip: [false, false],
    };
    let source = Source {
        def,
        over: cases[0].2,
        breaks: [Vec::new(), Vec::new()],
    };
    assert!(
        source
            .partials_over_deep(Ivl::new(0.0, f64::INFINITY), Ivl::new(0.0, 0.1))
            .is_none()
    );
}
