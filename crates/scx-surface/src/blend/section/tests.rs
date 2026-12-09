// Written for solidcorex. Apache-2.0.
//! The section generator against closed forms (research 80, BL2's truth row), and the pin's
//! `section.rs` and `tay.rs` tests that assert geometry.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::eft::two_prod;
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use super::area::{
    GAUSS_NODES, GAUSS_WEIGHTS, NODE_SLACK, WEIGHT_SLACK, certified, equal_area_weight, pole_gap,
    seed,
};
use super::cells::{AreaCells, integral, weight_series};
use super::tay::{Tay, half_angle, invert, target, target_enclosed, tay_sin_cos, tay_sqrt};
use super::*;
use crate::blend::{Rho, Side, Size, Support};
use crate::{Cylinder, Plane, Surface};

const PI: f64 = core::f64::consts::PI;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn plane(origin: Point3, z: Vec3) -> Surface {
    Surface::Plane(Plane::new(
        Frame::new(origin, z, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ))
}

fn rail(origin: Point2, direction: Vec2) -> Curve2 {
    Curve2::Line(Line2::new(origin, direction).unwrap())
}

fn x_line(origin: Point3) -> Curve {
    Curve::Line(Line::new(origin, Vec3::new(1.0, 0.0, 0.0)).unwrap())
}

/// The wedge of angle `a` between the plane `z = 0` and the plane through the x axis along
/// `(0, cos a, sin a)`, its edge the spine (BL1's test wedge): the ball's centre is at
/// `(t, r cot(a/2), r)`.
#[derive(Clone, Copy)]
struct Wedge {
    cos: f64,
    sin: f64,
}

impl Wedge {
    fn angle(self) -> f64 {
        scx_num::fmath::atan2(self.sin, self.cos)
    }

    fn blend(self, r: f64, section: Section) -> Blend {
        let o = Point3::ORIGIN;
        let p1 = plane(o, Vec3::new(0.0, 0.0, 1.0));
        let p2 = plane(o, Vec3::new(0.0, -self.sin, self.cos));
        let edge = rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0));
        Blend::new(
            [
                Support::new(Arc::new(p1), Side::Front, edge.clone()),
                Support::new(Arc::new(p2), Side::Back, edge),
            ],
            x_line(o),
            Size::Constant(mm(r)),
            section,
        )
        .unwrap()
    }

    fn station(self, r: f64, section: Section, t: f64) -> (Blend, Station) {
        let b = self.blend(r, section);
        let s = b
            .station_in(t, &mut crate::blend::StationCache::new())
            .unwrap();
        (b, s)
    }

    /// The area between the ball's arc and the corner, `r^2 (cot(a/2) - (pi - a)/2)`.
    fn circle_area(self, r: f64) -> f64 {
        let cot = (1.0 + self.cos) / self.sin;
        r * r * (cot - 0.5 * (PI - self.angle()))
    }
}

/// The square, `cos a = 3/5` and `cos a = -3/5` wedges.
const WEDGES: [Wedge; 3] = [
    Wedge { cos: 0.0, sin: 1.0 },
    Wedge { cos: 0.6, sin: 0.8 },
    Wedge {
        cos: -0.6,
        sin: 0.8,
    },
];

const SQUARE: Wedge = Wedge { cos: 0.0, sin: 1.0 };

fn smooth(order: SmoothOrder) -> Section {
    Section::Smooth {
        order,
        fullness: Fullness::EqualArea,
    }
}

const ORDERS: [SmoothOrder; 3] = [SmoothOrder::G2, SmoothOrder::G3, SmoothOrder::G4];

fn n_of(o: SmoothOrder) -> usize {
    order_of(o)
}

fn at(c: &NurbsCurve<3>, u: f64) -> Point3 {
    let side = if u < 1.0 {
        Approach::Above
    } else {
        Approach::Below
    };
    let [p] = c.derivs::<1>(u, side).unwrap();
    Point3::new(p[0], p[1], p[2])
}

/// The curve's point, first and second derivatives at `u`.
fn jet2(c: &NurbsCurve<3>, u: f64) -> [Vec3; 3] {
    let side = if u < 1.0 {
        Approach::Above
    } else {
        Approach::Below
    };
    c.derivs::<3>(u, side).unwrap().map(Vec3::from)
}

/// The area between the curve (in the plane `x = t`) and the corner at the origin of the
/// y-z plane: `|1/2 closed integral of (y dz - z dy)|` over the curve and the two segments
/// back through the corner (the segments through the origin add nothing), by 5-point
/// Gauss-Legendre on 256 panels.
fn corner_area(c: &NurbsCurve<3>) -> f64 {
    const X: [f64; 5] = [
        0.0,
        -0.538_469_310_105_683_1,
        0.538_469_310_105_683_1,
        -0.906_179_845_938_664,
        0.906_179_845_938_664,
    ];
    const W: [f64; 5] = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
        0.236_926_885_056_189_1,
    ];
    let panels = 256;
    let mut sum = 0.0;
    for k in 0..panels {
        let (a, b) = (
            f64::from(k) / f64::from(panels),
            f64::from(k + 1) / f64::from(panels),
        );
        for (x, w) in X.iter().zip(W) {
            let u = 0.5 * (a + b) + 0.5 * (b - a) * x;
            let [p, d, _] = jet2(c, u);
            sum += w * 0.5 * (b - a) * (p.y * d.z - p.z * d.y);
        }
    }
    (0.5 * sum).abs()
}

/// The weights of the pin's table (`equal_area_thumbweights_are_the_fork_s`), orders 2 to 4
/// at the wedge angles below: the roots of the pin's Simpson sum on 2048 intervals.
const ANGLES: [f64; 8] = [
    0.05,
    0.3,
    1.0,
    core::f64::consts::FRAC_PI_2,
    2.0,
    2.5,
    3.0,
    3.1,
];
const PIN: [[f64; 8]; 3] = [
    [
        -40.158432198687606,
        -5.9593132523273784,
        -1.2200674332497643,
        -0.52521240458755813,
        -0.29072725674815347,
        -0.1505880430432826,
        -0.097163726970223796,
        -0.094769962349426001,
    ],
    [
        -41.536688806991449,
        -6.1966199386802323,
        -1.299175030152564,
        -0.58094928730219575,
        -0.3385247245324452,
        -0.19361792885821072,
        -0.13837023281846145,
        -0.13589468192029808,
    ],
    [
        -42.664956195284432,
        -6.3873279899518245,
        -1.3609708400917411,
        -0.62397886337619157,
        -0.37522338561877655,
        -0.22652960634299257,
        -0.16983693311526854,
        -0.16729661577416338,
    ],
];

/// The equal-area weights are the pin's, to the error of its Simpson sum; each is proved
/// by an interval under `1e-11` of its size (about `3e-12` at the sharpest wedge, under
/// `1.1e-12` elsewhere), and the square corner's takes off `1 - pi/4`.
#[test]
fn equal_area_weights_are_the_pin_s_to_its_quadrature() {
    for (n, row) in (2..=4).zip(PIN) {
        for (&alpha, want) in ANGLES.iter().zip(row) {
            let w = equal_area_weight(n, 0.5 * (PI - alpha)).unwrap();
            assert!(w.proved.lo <= w.w && w.w <= w.proved.hi);
            assert!(
                w.proved.hi - w.proved.lo <= 1e-11 * w.w.abs(),
                "{n} {alpha} {:?}",
                w.proved
            );
            assert!(
                (w.w - want).abs() <= 1e-10 * want.abs(),
                "n {n} alpha {alpha}: {} {want}",
                w.w
            );
        }
    }
    assert!(equal_area_weight(2, 0.0).is_err());
    assert!(equal_area_weight(2, 0.5 * PI).is_err());
    for n in 2..=4 {
        let w = equal_area_weight(n, 0.25 * PI).unwrap();
        let (i, _) = integral(n, Ivl::from(w.w), 1e-18).unwrap();
        let area = Ivl::from(0.5) * i;
        let want = 1.0 - PI / 4.0;
        assert!(
            area.lo - 1e-15 <= want && want <= area.hi + 1e-15,
            "{n} {area:?}"
        );
    }
}

/// Equal area (the law at three angles and two orders): the area between the section and
/// the corner is the ball's arc's, `r^2 (cot(a/2) - (pi - a)/2)`.
#[test]
fn equal_area_section_takes_off_the_circle_s_area() {
    for w in WEDGES {
        for order in [SmoothOrder::G2, SmoothOrder::G4] {
            for r in [1.0, 2.5] {
                let (b, s) = w.station(r, smooth(order), 0.5);
                let c = b.section_at(&s, &mut SectionMemo::new()).unwrap();
                let got = corner_area(c.curve());
                let want = w.circle_area(r);
                assert!(
                    (got - want).abs() <= 1e-12 * want,
                    "{} {order:?} {r}: {got} {want}",
                    w.cos
                );
                // the circle's own area, by the same quadrature
                let (bc, sc) = w.station(r, Section::Circle, 0.5);
                let circle = bc.section_at(&sc, &mut SectionMemo::new()).unwrap();
                assert!((corner_area(circle.curve()) - want).abs() <= 1e-12 * want);
            }
        }
    }
}

/// The section ends at the feet and its control points lie in the station's plane.
#[test]
fn sections_run_foot_to_foot_in_the_station_plane() {
    let sections = [
        Section::Chord,
        Section::Circle,
        Section::Conic(Rho::new(0.3).unwrap()),
        smooth(SmoothOrder::G2),
        smooth(SmoothOrder::G3),
        smooth(SmoothOrder::G4),
    ];
    for w in WEDGES {
        for section in sections {
            let t = 1.75;
            let (b, s) = w.station(1.5, section, t);
            let c = b.section_at(&s, &mut SectionMemo::new()).unwrap();
            let [f1, f2] = s.feet();
            assert!(at(c.curve(), 0.0).distance(f1) <= 1e-13);
            assert!(at(c.curve(), 1.0).distance(f2) <= 1e-13);
            for u in [0.1, 0.37, 0.5, 0.8] {
                assert!((at(c.curve(), u).x - t).abs() <= 1e-13, "{section:?}");
            }
        }
    }
}

/// The chord is the ruled chamfer: the line between the feet.
#[test]
fn chord_is_the_chamfer_line() {
    for w in WEDGES {
        let (b, s) = w.station(2.0, Section::Chord, 0.0);
        let c = b.section_at(&s, &mut SectionMemo::new()).unwrap();
        assert_eq!(c.curve().degree(), 1);
        assert_eq!(c.weight(), None);
        let [f1, f2] = s.feet();
        for u in [0.0, 0.25, 0.5, 0.9, 1.0] {
            let want = f1 + (f2 - f1) * u;
            assert!(at(c.curve(), u).distance(want) <= 1e-14);
        }
    }
}

/// The circle is the ball's arc: every point at the radius from the centre, one arc up to
/// 120° between the radii and two past it (the `cos a = 3/5` wedge, 126.9°).
#[test]
fn circle_is_the_ball_s_arc() {
    for w in WEDGES {
        let r = 1.25;
        let (b, s) = w.station(r, Section::Circle, 0.0);
        let c = b.section_at(&s, &mut SectionMemo::new()).unwrap();
        for k in 0..=20 {
            let p = at(c.curve(), f64::from(k) / 20.0);
            assert!((p.distance(s.centre()) - r).abs() <= 1e-14, "{} {k}", w.cos);
        }
        let spans = if w.cos > 0.5 { 2 } else { 1 };
        assert_eq!(c.curve().points().len(), 2 * spans + 1, "{}", w.cos);
    }
}

/// `cos(theta/2) = 3/5` between the radii (the wedge `cos a = 7/25`): the circle's middle
/// weight is 3/5, and the conic of that weight (`rho = 3/8`) is the circle.
#[test]
fn conic_of_weight_three_fifths_is_the_circle_there() {
    let w = Wedge {
        cos: 0.28,
        sin: 0.96,
    };
    let r = 2.0;
    let (b, s) = w.station(r, Section::Circle, 0.0);
    let circle = b.section_at(&s, &mut SectionMemo::new()).unwrap();
    let weights = circle.curve().weights().unwrap();
    assert!((weights[1] - 0.6).abs() <= 2e-16, "{weights:?}");
    let (b, s) = w.station(r, Section::Conic(Rho::new(3.0 / 8.0).unwrap()), 0.0);
    let conic = b.section_at(&s, &mut SectionMemo::new()).unwrap();
    for k in 0..=16 {
        let u = f64::from(k) / 16.0;
        assert!((at(conic.curve(), u).distance(s.centre()) - r).abs() <= 1e-14);
        assert!(at(conic.curve(), u).distance(at(circle.curve(), u)) <= 1e-14);
    }
}

/// `rho = sqrt(2) - 1` at a square edge is the quarter circle: the middle weight
/// `rho / (1 - rho)` squares to 1/2 in double-double (the error-free product leaves less
/// than an ulp), and the conic's points are at the radius.
#[test]
fn rho_root_two_less_one_at_a_square_edge_is_the_quarter_circle() {
    let rho = core::f64::consts::SQRT_2 - 1.0;
    let (b, s) = SQUARE.station(1.0, Section::Conic(Rho::new(rho).unwrap()), 0.0);
    let c = b.section_at(&s, &mut SectionMemo::new()).unwrap();
    let k = c.curve().weights().unwrap()[1];
    let (hi, lo) = two_prod(k, k);
    let off = (hi - 0.5) + lo;
    assert!(off.abs() <= 2.0 * f64::EPSILON, "{k} {off:e}");
    for i in 0..=16 {
        let p = at(c.curve(), f64::from(i) / 16.0);
        assert!((p.distance(s.centre()) - 1.0).abs() <= 1e-15);
    }
}

/// Two unequal offsets with the square circle's conic (the pin's two-distance fillet, row
/// `PF1391`): the section runs from foot to foot with its apex on the edge, where the faces'
/// tangents meet, and is the quarter ellipse about the offsets' point whose semi-axes are the
/// setbacks: `((y - r2)/r2)^2 + ((z - r1)/r1)^2 = 1`.
#[test]
fn a_conic_between_two_offsets_is_the_quarter_ellipse_at_a_square_edge() {
    let o = Point3::ORIGIN;
    let edge = rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0));
    let (r1, r2) = (2.0, 5.0);
    let rho = core::f64::consts::SQRT_2 - 1.0;
    let b = Blend::new(
        [
            Support::new(
                Arc::new(plane(o, Vec3::new(0.0, 0.0, 1.0))),
                Side::Front,
                edge.clone(),
            ),
            Support::new(
                Arc::new(plane(o, Vec3::new(0.0, -1.0, 0.0))),
                Side::Back,
                edge,
            ),
        ],
        x_line(o),
        Size::Offsets([mm(r1), mm(r2)]),
        Section::Conic(Rho::new(rho).unwrap()),
    )
    .unwrap();
    let s = b
        .station_in(0.0, &mut crate::blend::StationCache::new())
        .unwrap();
    let c = b.section_at(&s, &mut SectionMemo::new()).unwrap();
    let pts = c.curve().points();
    let apex = Point3::new(pts[1][0], pts[1][1], pts[1][2]);
    assert!(apex.distance(o) <= 1e-14, "{apex:?}");
    for i in 0..=16 {
        let q = at(c.curve(), f64::from(i) / 16.0);
        let (y, z) = ((q.y - r2) / r2, (q.z - r1) / r1);
        assert!((y * y + z * z - 1.0).abs() <= 1e-14, "{q:?}");
    }
}

/// The conic's points satisfy its implicit equation `l_A^2 = 4 k^2 l_0 l_2` in barycentric
/// coordinates on its control triangle (`k` the middle weight).
#[test]
fn conic_lies_on_its_implicit_equation() {
    for w in WEDGES {
        for rho in [0.1, 0.4142, 0.5, 0.77] {
            let (b, s) = w.station(1.0, Section::Conic(Rho::new(rho).unwrap()), 0.0);
            let c = b.section_at(&s, &mut SectionMemo::new()).unwrap();
            let k = rho / (1.0 - rho);
            let pts = c.curve().points();
            let tri = |i: usize| Point2::new(pts[i][1], pts[i][2]);
            let (p0, pa, p2) = (tri(0), tri(1), tri(2));
            let area = |a: Point2, b: Point2, c: Point2| {
                let (u, v) = (b - a, c - a);
                u.x * v.y - u.y * v.x
            };
            let whole = area(p0, pa, p2);
            for i in 1..16 {
                let q = at(c.curve(), f64::from(i) / 16.0);
                let q = Point2::new(q.y, q.z);
                let l0 = area(q, pa, p2) / whole;
                let la = area(p0, q, p2) / whole;
                let l2 = area(p0, pa, q) / whole;
                assert!((l0 + la + l2 - 1.0).abs() < 1e-14);
                assert!((la * la - 4.0 * k * k * l0 * l2).abs() < 1e-13, "{rho} {i}");
            }
        }
    }
}

/// The distance from `p` to the cylinder of radius `big` about the line `y = 0, z = big`.
fn off_cylinder(p: Point3, big: f64) -> f64 {
    ((p.y * p.y + (p.z - big) * (p.z - big)).sqrt() - big).abs()
}

/// A plane and a cylinder of radius 3 on it along the x axis, the ball of radius 3/4 in
/// their corner (BL1's test): its centre at `(t, 2 sqrt(R r), r)`.
fn plane_and_cylinder(section: Section) -> (Blend, Station, f64) {
    let (big, r) = (3.0_f64, 0.75_f64);
    let y = 2.0 * (big * r).sqrt();
    let axis_frame = Frame::new(
        Point3::new(0.0, 0.0, big),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    let cyl = Surface::Cylinder(Cylinder::new(axis_frame, mm(big), Sense::Forward).unwrap());
    let floor = plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
    let centre = Point3::new(0.0, y, r);
    let Surface::Cylinder(k) = &cyl else {
        unreachable!()
    };
    let foot =
        Point3::new(0.0, 0.0, big) + (centre - Point3::new(0.0, 0.0, big)) * (big / (big + r));
    let foot_uv = k.invert(foot, None).into_foot().at;
    let floor_rail = rail(Point2::new(0.0, y - 0.2), Vec2::new(1.0, 0.0));
    let cyl_rail = rail(Point2::new(foot_uv.x + 0.1, 0.0), Vec2::new(0.0, 1.0));
    let side = |s: &Surface, uv: Point2| {
        let n = Vec3::from(s.normal(uv, [Approach::Above; 2]).unwrap());
        if n.dot(centre - s.point(uv)) > 0.0 {
            Side::Front
        } else {
            Side::Back
        }
    };
    let s0 = side(&floor, Point2::new(0.0, y));
    let s1 = side(&cyl, foot_uv);
    let b = Blend::new(
        [
            Support::new(Arc::new(floor), s0, floor_rail),
            Support::new(Arc::new(cyl), s1, cyl_rail),
        ],
        x_line(centre),
        Size::Constant(mm(r)),
        section,
    )
    .unwrap();
    let s = b
        .station_in(0.0, &mut crate::blend::StationCache::new())
        .unwrap();
    (b, s, big)
}

/// `log2(d(h) / d(h/2))`: the order of the distance's leading term, seen at `h`.
fn order_of_distance(d: impl Fn(f64) -> f64, h: f64) -> f64 {
    scx_num::fmath::log2(d(h) / d(0.5 * h))
}

/// The order of the distance's leading term with the next term's drift removed: the
/// estimate at `h` is `p + c h + ...`, so `2 p(h/2) - p(h)` is `p` to second order. `h`
/// is kept where the distance `h^p` stays well above rounding.
fn contact_order(d: impl Fn(f64) -> f64, h: f64) -> f64 {
    2.0 * order_of_distance(&d, 0.5 * h) - order_of_distance(&d, h)
}

/// Contact of order `n + 1` at least: off a cylinder near its foot the Gⁿ section strays by
/// `h^(n+1)` or less at parameter distance `h`. With the top jet along the normal only (row
/// BL56) the order seen off the cylinder lies between `n + 1` and `n + 2` (4.0, 4.0 and 5.0
/// for G2, G3 and G4), as on the floor beside it.
/// Between two planes that term vanishes and it strays by `h^(n+2)` (the pin's
/// `two_planes_meet_the_section_at_order_n_plus_2`). Orders are read by
/// [`contact_order`].
#[test]
fn smooth_section_meets_its_supports_with_contact_of_order_n_plus_1() {
    for order in ORDERS {
        let n = n_of(order) as f64;
        let (b, s, big) = plane_and_cylinder(smooth(order));
        let c = b.section_at(&s, &mut SectionMemo::new()).unwrap();
        let curve = c.curve();
        let got = contact_order(|h| off_cylinder(at(curve, 1.0 - h), big), 0.01);
        assert!(got > n + 0.9 && got < n + 2.1, "{order:?} cylinder: {got}");
        let got = contact_order(|h| at(curve, h).z.abs(), 0.01);
        assert!(got > n + 0.9 && got < n + 2.1, "{order:?} floor: {got}");
        for w in [
            SQUARE,
            Wedge {
                cos: 0.5,
                sin: 0.75_f64.sqrt(),
            },
        ] {
            let (b, s) = w.station(1.5, smooth(order), 0.0);
            let c = b.section_at(&s, &mut SectionMemo::new()).unwrap();
            let curve = c.curve();
            let e = Vec3::new(0.0, -w.sin, w.cos);
            let got = contact_order(|h| at(curve, h).z.abs(), 0.04);
            assert!((got - (n + 2.0)).abs() < 0.1, "{order:?} plane 0: {got}");
            let got = contact_order(|h| (at(curve, 1.0 - h) - Point3::ORIGIN).dot(e).abs(), 0.04);
            assert!((got - (n + 2.0)).abs() < 0.1, "{order:?} plane 1: {got}");
        }
    }
}

/// Meusnier: at a foot the section's curvature along the support's normal is the support's
/// normal curvature in the section's direction, `-1/R` on the cylinder (the ball outside
/// it) and 0 on the plane.
#[test]
fn smooth_section_bends_as_its_supports_do_at_the_feet() {
    for order in ORDERS {
        let (b, s, big) = plane_and_cylinder(smooth(order));
        let c = b.section_at(&s, &mut SectionMemo::new()).unwrap();
        let bend = |u: f64, m: Vec3| {
            let [_, d1, d2] = jet2(c.curve(), u);
            let tt = d1 * (1.0 / d1.dot(d1).sqrt());
            let k = (d2 - tt * d2.dot(tt)) * (1.0 / d1.dot(d1));
            k.dot(m)
        };
        let [_, f2] = s.feet();
        let out = (f2 - Point3::new(f2.x, 0.0, big)) * (1.0 / big);
        let got = bend(1.0, out);
        assert!((got + 1.0 / big).abs() < 1e-10, "{order:?} cylinder: {got}");
        let got = bend(0.0, Vec3::new(0.0, 0.0, 1.0));
        assert!(got.abs() < 1e-10, "{order:?} floor: {got}");
    }
}

/// The middle radius: the equal-area G2 section at a square edge of radius 1 bends at its
/// middle with radius 1.38860 (61 §4.4); `MiddleRadius` of that radius gives back its
/// weight, and of any reachable radius has it at the middle.
#[test]
fn middle_radius_is_the_reference_and_is_met() {
    let (b, s) = SQUARE.station(1.0, smooth(SmoothOrder::G2), 0.0);
    let ea = b.section_at(&s, &mut SectionMemo::new()).unwrap();
    let r = middle_radius(ea.curve()).unwrap();
    assert!((r - 1.38860).abs() < 5e-6, "{r}");
    for order in ORDERS {
        for want in [r, 1.2, 2.0] {
            let fullness = Fullness::MiddleRadius(mm(want));
            let (b, s) = SQUARE.station(1.0, Section::Smooth { order, fullness }, 0.0);
            let c = b.section_at(&s, &mut SectionMemo::new()).unwrap();
            assert_eq!(c.proved_weight(), None);
            let got = middle_radius(c.curve()).unwrap();
            assert!((got - want).abs() < 1e-9, "{order:?} {want}: {got}");
        }
    }
    let fullness = Fullness::MiddleRadius(mm(r));
    let (b, s) = SQUARE.station(
        1.0,
        Section::Smooth {
            order: SmoothOrder::G2,
            fullness,
        },
        0.0,
    );
    let c = b.section_at(&s, &mut SectionMemo::new()).unwrap();
    assert!((c.weight().unwrap() - ea.weight().unwrap()).abs() < 1e-8);
    // the chord's radius is not reached, nor a radius not above zero
    for bad in [0.0, -1.0, 1e9] {
        let fullness = Fullness::MiddleRadius(mm(bad));
        let (b, s) = SQUARE.station(
            1.0,
            Section::Smooth {
                order: SmoothOrder::G2,
                fullness,
            },
            0.0,
        );
        let e = b.section_at(&s, &mut SectionMemo::new()).unwrap_err();
        assert_eq!(e.name(), "section_middle_radius_unreachable", "{bad}");
    }
}

/// A memo hit is the fresh solve's weight bit for bit, and the memo keeps one weight per
/// order and half angle.
#[test]
fn memo_hit_equals_fresh_solve() {
    let mut memo = SectionMemo::new();
    for w in WEDGES {
        let (b, s) = w.station(1.0, smooth(SmoothOrder::G3), 0.0);
        let first = b.section_at(&s, &mut memo).unwrap();
        let again = b.section_at(&s, &mut memo).unwrap();
        let fresh = b.section_at(&s, &mut SectionMemo::new()).unwrap();
        assert_eq!(first, again);
        assert_eq!(first, fresh);
        assert!(first.proved_weight().unwrap().lo <= first.weight().unwrap());
    }
    assert!(!memo.is_empty() && memo.len() <= WEDGES.len());
}

/// The section moves and scales with the model: the same section of a moved and scaled
/// wedge is the moved and scaled section.
#[test]
fn section_is_rigid_and_scale_invariant() {
    for section in [
        Section::Circle,
        Section::Conic(Rho::new(0.6).unwrap()),
        smooth(SmoothOrder::G3),
    ] {
        let w = WEDGES[2];
        let (b, s) = w.station(1.0, section, 0.0);
        let base = b.section_at(&s, &mut SectionMemo::new()).unwrap();
        let (b2, s2) = w.station(4.0, section, 0.0);
        let big = b2.section_at(&s2, &mut SectionMemo::new()).unwrap();
        let (b3, s3) = w.station(1.0, section, 7.5);
        let moved = b3.section_at(&s3, &mut SectionMemo::new()).unwrap();
        if let (Some(a), Some(b)) = (base.weight(), big.weight()) {
            assert!((a - b).abs() <= 1e-12 * a.abs(), "{a} {b}");
        }
        for k in 0..=10 {
            let u = f64::from(k) / 10.0;
            let p = at(base.curve(), u) - Point3::ORIGIN;
            assert!(at(big.curve(), u).distance(Point3::ORIGIN + p * 4.0) <= 1e-13);
            assert!(
                at(moved.curve(), u).distance(Point3::ORIGIN + p + Vec3::new(7.5, 0.0, 0.0))
                    <= 1e-13
            );
        }
    }
}

/// The refusals are typed: rho outside `(0, 1)`, and radii that make no wedge.
#[test]
fn refusals_are_typed() {
    for rho in [0.0, 1.0, -0.5, f64::NAN] {
        let e = Rho::new(rho).unwrap_err();
        assert_eq!(e.name(), "section_rho_out_of_range");
    }
    // a station whose feet coincide: the plane z = 0 twice
    let o = Point3::ORIGIN;
    let up = Vec3::new(0.0, 0.0, 1.0);
    let edge = rail(Point2::new(0.0, 1.0), Vec2::new(1.0, 0.0));
    let flat = Arc::new(plane(o, up));
    let b = Blend::new(
        [
            Support::new(flat.clone(), Side::Front, edge.clone()),
            Support::new(flat, Side::Front, edge),
        ],
        x_line(Point3::new(0.0, 1.0, 1.0)),
        Size::Constant(mm(1.0)),
        Section::Circle,
    )
    .unwrap();
    let s = Station {
        t: 0.0,
        uv: [Point2::new(0.0, 1.0); 2],
        feet: [Point3::new(0.0, 1.0, 0.0); 2],
        centre: Point3::new(0.0, 1.0, 1.0),
        radius: 1.0,
        offsets: [1.0; 2],
        proved: [Ivl::from(0.0); 4],
        bound: 0.0,
        residual: 0.0,
    };
    for section in [
        Section::Circle,
        Section::Conic(Rho::new(0.5).unwrap()),
        smooth(SmoothOrder::G2),
    ] {
        let b = Blend {
            section,
            ..b.clone()
        };
        let e = b.section_at(&s, &mut SectionMemo::new()).unwrap_err();
        assert_eq!(e.name(), "section_no_wedge", "{section:?}");
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Unsupported);
    }
}

// The pin's `tay.rs` tests.

/// The pin's `series_ring_and_functions`.
#[test]
fn series_ring_and_functions() {
    let a = Tay::<f64, 5>::of_terms(1.0, 1.0);
    let q = (a * a) / a;
    assert!((q.c[0] - 1.0).abs() < 1e-15 && (q.c[1] - 1.0).abs() < 1e-15);
    assert!(q.c[2..].iter().all(|c| c.abs() < 1e-15));
    let r = tay_sqrt(&a);
    for (c, e) in r.c.iter().zip([1.0, 0.5, -0.125, 0.0625, -5.0 / 128.0]) {
        assert!((c - e).abs() < 1e-15, "{c} {e}");
    }
    let (s, c) = tay_sin_cos(&Tay::<f64, 5>::of_terms(0.0, 1.0));
    for (x, e) in s.c.iter().zip([0.0, 1.0, 0.0, -1.0 / 6.0, 0.0]) {
        assert!((x - e).abs() < 1e-15);
    }
    for (x, e) in c.c.iter().zip([1.0, 0.0, -0.5, 0.0, 1.0 / 24.0]) {
        assert!((x - e).abs() < 1e-15);
    }
}

/// The pin's `target_is_the_cot_form`, and the enclosed target holds it, through the
/// small-angle series too.
#[test]
fn target_is_the_cot_form() {
    for a in [
        0.3_f64,
        1.0,
        core::f64::consts::FRAC_PI_2,
        2.5,
        3.0,
        3.1,
        3.13,
    ] {
        let u = 0.5 * (PI - a);
        let t = target(&Tay::<f64, 5>::lift(u)).c[0];
        let h = 0.5 * a;
        let cot = cos(h) / sin(h);
        let e = (cot - 0.5 * (PI - a)) / (cot * cos(h) * cos(h));
        let tol = if a < 3.0 { 1e-13 } else { 1e-6 };
        assert!((t - e).abs() < tol * e.abs(), "{a} {t} {e}");
        let enc = target_enclosed(u);
        assert!(
            enc.lo <= e * (1.0 + tol) && e * (1.0 - tol) <= enc.hi,
            "{a} {enc:?} {e}"
        );
        assert!(enc.hi - enc.lo <= 1e-13 * e, "{a} {enc:?}");
    }
    // the series and the closed form agree where both hold
    let below = target_enclosed(1.0 - 1e-12);
    let above = target_enclosed(1.0);
    assert!((below.mid() - above.mid()).abs() < 1e-11);
}

/// The pin's `area_sum_and_its_derivative`, on the exact integral: the series in `w`
/// agrees with a difference, falls, and the interval integral holds the point one; the
/// seed rule agrees with both, as near the poles as the weights go.
#[test]
fn area_integral_and_its_derivative() {
    for n in 2..=4 {
        let (i0, _) = integral(n, -0.3_f64, 1e-18).unwrap();
        let (s, _) = integral(n, Tay::<f64, 2>::of_terms(-0.3, 1.0), 1e-18).unwrap();
        assert!((s.c[0] - i0).abs() < 1e-15);
        let h = 1e-6;
        let fd = (integral(n, -0.3 + h, 1e-18).unwrap().0
            - integral(n, -0.3 - h, 1e-18).unwrap().0)
            / (2.0 * h);
        assert!((s.c[1] - fd).abs() < 1e-7, "{n} {} {fd}", s.c[1]);
        assert!(s.c[1] < 0.0);
        let (iv, _) = integral(n, Ivl::from(-0.3), 1e-18).unwrap();
        assert!(
            iv.lo <= i0 && i0 <= iv.hi && iv.hi - iv.lo < 1e-13,
            "{iv:?}"
        );
    } // the seed rule gives the certified integral and its slope, near the poles too
    for n in 2..=4 {
        for w in [-42.7, -6.4, -0.3, 0.0, 0.5, 0.99] {
            let (i, di) = seed(n, w).unwrap();
            let (iv, _) = integral(n, Ivl::from(w), 1e-18 * i.abs()).unwrap();
            assert!(
                (i - iv.mid()).abs() <= 1e-14 * i.abs(),
                "{n} {w}: {i} {iv:?}"
            );
            let (s, _) = integral(n, Tay::<f64, 2>::of_terms(w, 1.0), 1e-18 * i.abs()).unwrap();
            assert!(
                (di - s.c[1]).abs() <= 1e-12 * di.abs(),
                "{n} {w}: {di} {}",
                s.c[1]
            );
        }
    }
    // the certified rule holds the cells' integral, as tightly
    for n in 2..=4 {
        for w in [-42.7, -6.4, -0.3, 0.0, 0.5, 0.99] {
            let (iv, _) = integral(n, Ivl::from(w), 1e-18).unwrap();
            let (gl, panels) = certified(n, w, 1e-14 * iv.mid()).unwrap();
            assert!(
                gl.lo <= iv.hi && iv.lo <= gl.hi && gl.hi - gl.lo <= 5e-14 * iv.mid(),
                "{n} {w}: {gl:?} {iv:?}"
            );
            assert!(panels < 200, "{n} {w}: {panels}");
        }
    }
    assert_eq!(pole_gap(f64::NAN), None);
    assert_eq!(pole_gap(2.0), None);
    assert_eq!(pole_gap(0.0), Some(f64::INFINITY));
}

/// The weight's series along a station's angle (the pin's `sm_GnHalfAngle` and
/// `sm_GnInvert`): `w(x)` from the cosine `x` between the radii agrees with solves at
/// nearby angles.
#[test]
fn weight_series_follows_the_angle() {
    let n = 2;
    let x0 = 0.1;
    let u = half_angle(&Tay::<f64, 3>::of_terms(x0, 1.0));
    let w0 = equal_area_weight(n, u.c[0]).unwrap().w;
    let (d, _) = integral(n, Tay::<f64, 3>::of_terms(w0, 1.0), 1e-18).unwrap();
    let ws = invert(&target(&u), &d, w0);
    let h = 1e-4;
    let at = |x: f64| {
        equal_area_weight(n, 0.5 * scx_num::fmath::acos(x))
            .unwrap()
            .w
    };
    let fd = (at(x0 + h) - at(x0 - h)) / (2.0 * h);
    assert!((ws.c[1] - fd).abs() < 1e-6 * fd.abs(), "{} {fd}", ws.c[1]);
}

/// The pin's `GnAreaCells`: the weight's series over the proved weight encloses the point
/// series and the angle's finite-difference slope; a cell is integrated once, its hull
/// read again without a further integral.
#[test]
fn area_cells_enclose_the_weight_series() {
    const S: usize = cells::SERIES;
    let n = 2;
    let x0 = 0.1;
    let u = half_angle(&Tay::<f64, S>::of_terms(x0, 1.0));
    let weight = equal_area_weight(n, u.c[0]).unwrap();
    let (d, _) = integral(n, Tay::<f64, S>::of_terms(weight.w, 1.0), 1e-18).unwrap();
    let ws = invert(&target(&u), &d, weight.w);
    let ui = half_angle(&Tay::<Ivl, S>::of_terms(Ivl::from(x0), Ivl::from(1.0)));
    let mut area = AreaCells::new(n, -1.0, 0.0, 128);
    let wi = weight_series(&mut area, &target(&ui), weight.proved).unwrap();
    for m in 0..S {
        assert!(
            wi.c[m].lo <= ws.c[m] && ws.c[m] <= wi.c[m].hi,
            "{m}: {:?} {}",
            wi.c[m],
            ws.c[m]
        );
    }
    assert!(
        wi.c[1].hi - wi.c[1].lo < 1e-3 * ws.c[1].abs(),
        "{:?}",
        wi.c[1]
    );
    let h = 1e-4;
    let at = |x: f64| {
        equal_area_weight(n, 0.5 * scx_num::fmath::acos(x))
            .unwrap()
            .w
    };
    let fd = (at(x0 + h) - at(x0 - h)) / (2.0 * h);
    assert!(
        (wi.c[1].mid() - fd).abs() < 1e-6 * fd.abs(),
        "{:?} {fd}",
        wi.c[1]
    );
    let taken = area.integrals;
    assert!((1..=2).contains(&taken), "{taken}");
    weight_series(&mut area, &target(&ui), weight.proved).unwrap();
    assert_eq!(area.integrals, taken);
    // a run wider than a cell: the hull of the cells it meets, each integrated once
    let wide = Ivl::new(-0.505, -0.495);
    let hull = area.over(wide).unwrap();
    let inside = area.over(Ivl::from(-0.5)).unwrap();
    for m in 0..5 {
        assert!(
            hull.c[m].lo <= inside.c[m].lo && inside.c[m].hi <= hull.c[m].hi,
            "{m}"
        );
    }
    let taken = area.integrals;
    area.over(wide).unwrap();
    assert_eq!(area.integrals, taken);
    // off the grid: integrated once, memoised by its ends
    let off = Ivl::new(0.25, 0.26);
    let a = area.over(off).unwrap();
    assert_eq!(area.over(off), Some(a));
    assert_eq!(area.integrals, taken + 1);
}

/// A double-double `hi + lo`, for the rule's check: its sums and products err by about
/// `1e-32` of their size, far under the values tested.
#[derive(Clone, Copy)]
struct Dd(f64, f64);

impl Dd {
    fn add(self, b: Dd) -> Dd {
        let (s, e) = scx_num::eft::two_sum(self.0, b.0);
        let (h, l) = scx_num::eft::fast_two_sum(s, e + self.1 + b.1);
        Dd(h, l)
    }
    fn mul(self, b: Dd) -> Dd {
        let (p, e) = two_prod(self.0, b.0);
        let (h, l) = scx_num::eft::fast_two_sum(p, e + self.0 * b.1 + self.1 * b.0);
        Dd(h, l)
    }
    fn of(x: f64) -> Dd {
        Dd(x, 0.0)
    }
}

/// Legendre's `P_8(x)` and `P_8'(x)`, from `128 P_8 = 6435 y^4 - 12012 y^3 + 6930 y^2 -
/// 1260 y + 35` in `y = x^2`, by Horner in double-double.
fn legendre_8(x: Dd) -> (Dd, Dd) {
    let y = x.mul(x);
    let horner = |c: &[f64]| c.iter().fold(Dd::of(0.0), |p, &k| p.mul(y).add(Dd::of(k)));
    let p = horner(&[6435.0, -12012.0, 6930.0, -1260.0, 35.0]).mul(Dd::of(1.0 / 128.0));
    // P_8' = x (8 * 6435 y^3 - 6 * 12012 y^2 + 4 * 6930 y - 2 * 1260) / 128
    let dp = horner(&[51480.0, -72072.0, 27720.0, -2520.0])
        .mul(x)
        .mul(Dd::of(1.0 / 128.0));
    (p, dp)
}

/// The certified integral's rule: each node pair is within [`NODE_SLACK`] of a root of
/// `P_8` (a sign change across it, the values some `1e-28`, the arithmetic's error some
/// `1e-31`), and each weight pair within [`WEIGHT_SLACK`] of `2 / ((1 - x^2) P_8'(x)^2)`
/// anywhere across the node's slack (the weight is monotone there: it moves some `1e-27`).
#[test]
fn gauss_rule_intervals_hold_the_exact_rule() {
    let weight_at = |x: Dd| {
        let (_, dp) = legendre_8(x);
        let den = Dd::of(1.0).add(x.mul(x).mul(Dd::of(-1.0))).mul(dp).mul(dp);
        // 2 / den, by one Newton step on the double quotient
        let q = 2.0 / den.0;
        let r = Dd::of(2.0).add(den.mul(Dd::of(q)).mul(Dd::of(-1.0)));
        Dd::of(q).add(Dd::of((r.0 + r.1) / den.0))
    };
    for (&(xh, xl), &(gh, gl)) in GAUSS_NODES.iter().zip(GAUSS_WEIGHTS.iter()) {
        let node = Dd(xh, xl);
        let ends = [node.add(Dd::of(-NODE_SLACK)), node.add(Dd::of(NODE_SLACK))];
        let (lo, _) = legendre_8(ends[0]);
        let (hi, _) = legendre_8(ends[1]);
        assert!(
            lo.0 * hi.0 < 0.0 && lo.0.abs().min(hi.0.abs()) > 1e-30,
            "{xh}"
        );
        for end in ends {
            let off = weight_at(end).add(Dd(-gh, -gl));
            assert!(
                (off.0 + off.1).abs() < 0.5 * WEIGHT_SLACK,
                "{gh}: {:e}",
                off.0 + off.1
            );
        }
    }
}
