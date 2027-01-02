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
use crate::blend::{LeadIn, Rho, Side, Size, Support};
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
    plane_and_cylinder_along(section, Vec3::new(1.0, 0.0, 0.0))
}

/// [`plane_and_cylinder`] with its spine along `along` through the ball's centre at `x = 0`.
fn plane_and_cylinder_along(section: Section, along: Vec3) -> (Blend, Station, f64) {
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
        Curve::Line(Line::new(centre, along).unwrap()),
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

/// Row `PF5084`: the ball shrinks in the plane of its centre and feet, not in the spine's
/// normal plane, so a spine that crosses the centre's line askew at the station gives the
/// same section: a floor and a cylinder along the x axis have it whole in the plane `x = 0`,
/// for spines leaning 0.2 and 0.4 rad off the axis as for one along it.
#[test]
fn smooth_section_does_not_read_the_spines_direction() {
    for order in ORDERS {
        let (b, s, _) = plane_and_cylinder(smooth(order));
        let want = b.section_at(&s, &mut SectionMemo::new()).unwrap();
        for along in [
            Vec3::new(cos(0.2), sin(0.2), 0.0),
            Vec3::new(cos(0.4), 0.0, sin(0.4)),
        ] {
            let (b, s, _) = plane_and_cylinder_along(smooth(order), along);
            let got = b.section_at(&s, &mut SectionMemo::new()).unwrap();
            for u in [0.0, 0.1, 0.37, 0.5, 0.8, 1.0] {
                let p = at(got.curve(), u);
                let gap = p.distance(at(want.curve(), u));
                assert!(gap <= 1e-12, "{order:?} {along:?} {u}: {gap}");
                assert!(p.x.abs() <= 1e-12, "{order:?} {along:?} {u}: {p:?}");
            }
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

/// #3573: the ball of radius 10 runs outside two upright cylinders of radius 15.
/// Put t = 0 halfway up the 30 mm edge. Both rails rise with the spine.
fn between_cylinders(
    order: SmoothOrder,
    half: f64,
    want: f64,
    wall: impl Fn(Cylinder) -> Surface,
) -> Result<SectionCurve, SectionError> {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let centre = Point3::new(0.0, (625.0 - half * half).sqrt(), 15.0);
    let axes = [-half, half].map(|x| Point3::new(x, 0.0, 15.0));
    let foot = |axis: Point3| axis + (centre - axis) * (15.0 / 25.0);
    let walls = axes.map(|axis| {
        let frame = Frame::new(axis, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let cylinder = Cylinder::new(frame, mm(15.0), Sense::Forward).unwrap();
        // The rail takes the cylinder's arc parameter, not the polar angle.
        let uv = cylinder.invert(foot(axis), None).into_foot().at;
        let seed = rail(uv, Vec2::new(0.0, 1.0));
        let surface = wall(cylinder);
        let point = surface.point(uv);
        let normal = surface.normal(uv, [Approach::Above; 2]).unwrap();
        assert!(point.distance(foot(axis)) < 1e-12);
        assert!((point + normal.as_vec() * 10.0).distance(centre) < 1e-12);
        Support::new(Arc::new(surface), Side::Front, seed)
    });
    let blend = Blend::new(
        walls,
        Curve::Line(Line::new(centre, up).unwrap()),
        Size::Constant(mm(10.0)),
        Section::Smooth {
            order,
            fullness: Fullness::MiddleRadius(mm(want)),
        },
    )
    .unwrap();
    let station = blend
        .station_in(0.0, &mut crate::blend::StationCache::new())
        .unwrap();
    assert!(station.centre().distance(centre) < 1e-12);
    for (got, axis) in station.feet().into_iter().zip(axes) {
        assert!(got.distance(foot(axis)) < 1e-12);
    }
    blend.section_at(&station, &mut SectionMemo::new())
}

const LEAST: f64 = 15.328_520_185_333_032;

/// Two upright cylinders of radius 20 about (x - 15, 0) and (x + 15, 0), the ball of radius 5 beside
/// them at (x, 20): both feet, (x - 3, 16) and (x + 3, 16), and the centre are floats at every x here.
fn beside_the_origin(x: f64, want: f64) -> Result<SectionCurve, SectionError> {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let centre = Point3::new(x, 20.0, 15.0);
    let walls = [(-15.0, -3.0), (15.0, 3.0)].map(|(axis, foot)| {
        let axis = Point3::new(x + axis, 0.0, 15.0);
        let frame = Frame::new(axis, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let cylinder = Cylinder::new(frame, mm(20.0), Sense::Forward).unwrap();
        let uv = cylinder
            .invert(Point3::new(x + foot, 16.0, 15.0), None)
            .into_foot()
            .at;
        let seed = rail(uv, Vec2::new(0.0, 1.0));
        Support::new(Arc::new(Surface::Cylinder(cylinder)), Side::Front, seed)
    });
    let blend = Blend::new(
        walls,
        Curve::Line(Line::new(centre, up).unwrap()),
        Size::Constant(mm(5.0)),
        Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::MiddleRadius(mm(want)),
        },
    )
    .unwrap();
    let station = blend
        .station_in(0.0, &mut crate::blend::StationCache::new())
        .unwrap();
    blend.section_at(&station, &mut SectionMemo::new())
}

/// The left foot is (-15 + 300 / d, 20 sqrt(1 - 225 / d²)), d = 25 + 5 e: its coefficients are
/// (-2.4, 1.8) and, along the normal, (-0.135, -0.18). With u = 1 / (2 - w) the middle stands at
/// 16 - 1.8 u - 0.18 u². The smaller weight, in decimal arithmetic, gives the ordinates below; the
/// least radius is 3.504385921127889. The radius alone does not show a weight chosen by the rounding
/// far out: near its least value it hardly moves with it.
#[test]
fn middle_radius_is_the_same_section_far_from_the_origin() {
    for x in [0.0, 1e4, -1e6, 1e8] {
        for (want, middle) in [
            (3.504_385_922_127_889_2, 14.312_633_033_561_858),
            (3.505, 14.319_234_584_177_267),
            (3.6, 14.403_565_272_375_925),
        ] {
            let section = beside_the_origin(x, want).unwrap();
            let radius = middle_radius(section.curve()).unwrap();
            // drawn in place, so to the floats there
            let round = 1e-9 + 4.0 * f64::EPSILON * x.abs();
            assert!((radius - want).abs() < round, "{x} {want}: {radius}");
            let [_, got, _] = section.curve().point(0.5, Approach::Above).unwrap();
            assert!((got - middle).abs() < 1e-9, "{x} {want}: {got}");
        }
        let error = beside_the_origin(x, 3.504_385_911_127_889).unwrap_err();
        assert_eq!(error.name(), "section_middle_radius_unreachable", "{x}");
    }
}

/// For the left foot take F = (-14, 0) + 15 (14, y) / d, d = 25 + 10 e,
/// y = sqrt(d² - 14²). Keep only the normal part of the quadratic coefficient.
/// At e = -t/(1-w+wt), mix that quadratic with its reflection at 1-t in the ratio
/// (1-t)³ to t³. At t = 1/2 the radius is x'²/|y''|. Solving this in decimal
/// arithmetic gives the minimum and the smaller weights below.
#[test]
fn middle_radius_uses_the_falling_side_between_round_walls() {
    for (want, weight) in [
        (16.0, 0.575_618_186_485_931_7),
        (20.0, 0.220_198_116_276_662_4),
        (25.0, -0.142_490_419_265_559_35),
        (40.0, -1.150_552_668_132_757),
        (15.34, 0.699_735_277_398_050_4),
        (LEAST + 1e-9, 0.715_134_847_658_281_2),
        (LEAST, 0.715_139_278_276_062_5),
    ] {
        let section = between_cylinders(SmoothOrder::G2, 14.0, want, Surface::Cylinder).unwrap();
        let got = middle_radius(section.curve()).unwrap();
        assert!((got - want).abs() < 1e-9, "{want}: radius {got}");
        let w = section.weight().unwrap();
        // At the minimum a rounding of the radius moves the root by its square root.
        let tol = if want == LEAST { 1e-7 } else { 1e-10 };
        assert!((w - weight).abs() < tol, "{want}: weight {w}");
        assert_eq!(section.proved_weight(), None);
    }
}

/// The full turn and height in the cylinder's own uv, with the same seam
/// and outward normal. Both supports go through the rational surface evaluator.
fn spline_cylinder(cylinder: Cylinder) -> Surface {
    let over = scx_num::extent2d::Extent2d::from_bounds(0.0, -15.0, 30.0 * PI, 15.0).unwrap();
    let net = cylinder.to_nurbs(&over).unwrap();
    assert!(net.is_rational());
    Surface::Nurbs(Arc::new(net))
}

/// The same construction with the last coefficient projected onto the normal.
/// For G3 at 24.9 and 0.1 mm, x'² = 0.1 |y''| has four regular roots, near
/// -4.571, -2.954, -1.542 and -1.097. Both the first and the third are falling.
/// At 1e-9 mm the first pair is less than 0.00016 apart.
#[test]
fn middle_radius_takes_the_first_weight_on_cylinders_and_their_spline_copies() {
    for (order, half, want, first) in [
        (SmoothOrder::G2, 14.0, 16.0, 0.575_618_186_485_931_7),
        (SmoothOrder::G3, 24.9, 0.1, -4.570_987_060_124_066),
        (SmoothOrder::G3, 24.9, 1e-9, -3.779_621_538_164_327),
        (SmoothOrder::G4, 24.7, 0.001, -2.794_107_247_852_302),
    ] {
        let analytic = between_cylinders(order, half, want, Surface::Cylinder).unwrap();
        let spline = between_cylinders(order, half, want, spline_cylinder).unwrap();
        for section in [&analytic, &spline] {
            let w = section.weight().unwrap();
            assert!((w - first).abs() < 1e-10, "{order:?} {want}: weight {w}");
            let got = middle_radius(section.curve()).unwrap();
            assert!(
                (got - want).abs() < (1e-8 * want).min(1e-12),
                "{order:?} {want}: radius {got}"
            );
            assert!(jet2(section.curve(), 0.5)[1].x > 0.0);
        }
        let dr = (middle_radius(spline.curve()).unwrap()
            - middle_radius(analytic.curve()).unwrap())
        .abs();
        assert!(dr < 1e-12, "{order:?} {want}: radius difference {dr}");
        let dw = (spline.weight().unwrap() - analytic.weight().unwrap()).abs();
        assert!(dw < 1e-10, "{order:?} {want}: weight difference {dw}");
        for i in 0..=16 {
            let t = f64::from(i) / 16.0;
            let gap = at(analytic.curve(), t).distance(at(spline.curve(), t));
            assert!(gap < 1e-10, "{order:?} {want} at {t}: gap {gap}");
        }
    }
}

/// Two regular minima. Here x' = 1 and
/// y'' = u(1-u)(3 + 2u - 17u(2 + 3u)/8), u = 1/(2-w).
/// The first minimum is 2048/783 at u = 1/4. The next is deeper
/// (already 625/288 at u = 4/5). The first crossing is at u = 1/5.
#[test]
fn middle_radius_uses_the_first_of_two_regular_minima() {
    let foot = |x| {
        [
            Vec3::new(x, 0.0, 0.0),
            Vec3::new(0.0, 1.0 / 16.0, 0.0),
            Vec3::new(0.0, 17.0 / 256.0, 0.0),
            Vec3::splat(0.0),
            Vec3::splat(0.0),
        ]
    };
    let jets = [foot(-0.125), foot(0.125)];
    let first_min = 2048.0 / 783.0;
    for (want, first, tol) in [
        (1250.0 / 459.0, -3.0, 1e-10),
        (first_min + 1e-9, -2.000_079_284_354_174, 1e-9),
        (first_min, -2.0, 1e-7),
        (first_min - 1e-9, 0.603_616_745_541_134_3, 1e-10),
    ] {
        let w = middle_weight(3, mm(want), &jets).unwrap();
        assert!((w - first).abs() < tol, "{want}: weight {w}");
        let c = smooth_curve(3, form::Crossing::Plain, w, &jets).unwrap();
        assert!((middle_radius(&c).unwrap() - want).abs() < 1e-12);
    }
}

/// A positive first minimum followed by a deeper dip. With u=1/(2-w),
/// x' = 9/4 - 4u - 4u² + 23u³ - 18u⁴ and y'' = u(1-u)(3+2u).
/// x'² - y'' has a double root at u=1/2, then two simple roots.
#[test]
fn middle_radius_skips_the_first_minimum_only_if_too_high() {
    let foot = |s: f64| {
        [
            Vec3::new(s * 9.0 / 32.0, 0.0, 0.0),
            Vec3::new(s, 1.0 / 16.0, 0.0),
            Vec3::new(s * 17.0 / 8.0, 0.0, 0.0),
            Vec3::new(s * 1.5, 0.0, 0.0),
            Vec3::splat(0.0),
        ]
    };
    let jets = [foot(-1.0), foot(1.0)];
    for (want, first) in [
        (1.0 + 1e-9, -0.000_038_030_884_232_628_36),
        (1.0, 0.0),
        (1.0 - 1e-9, 0.777_875_633_973_36),
    ] {
        let w = middle_weight(3, mm(want), &jets).unwrap();
        let tol = if want == 1.0 { 1e-7 } else { 1e-9 };
        assert!((w - first).abs() < tol, "{want}: weight {w}");
        let c = smooth_curve(3, form::Crossing::Plain, w, &jets).unwrap();
        assert!((middle_radius(&c).unwrap() - want).abs() < 1e-12);
    }
}

/// Radii less than 3e-14 under the first minimum of the jets above. Nearest to it the weight of
/// the minimum still answers; from some ten roundings on the search ends beside it untold and
/// does not go past it. The deeper dip, at 0.7779, has them all, so no refusal may say that no
/// weight does.
#[test]
fn middle_radius_just_under_a_minimum_is_not_called_unreachable() {
    let foot = |s: f64| {
        [
            Vec3::new(s * 9.0 / 32.0, 0.0, 0.0),
            Vec3::new(s, 1.0 / 16.0, 0.0),
            Vec3::new(s * 17.0 / 8.0, 0.0, 0.0),
            Vec3::new(s * 1.5, 0.0, 0.0),
            Vec3::splat(0.0),
        ]
    };
    let jets = [foot(-1.0), foot(1.0)];
    let c = smooth_curve(3, form::Crossing::Plain, 0.777_875_633_973_36, &jets).unwrap();
    assert!((middle_radius(&c).unwrap() - 1.0).abs() < 1e-8);
    let mut untold = 0;
    for ulps in [4_u32, 40, 200] {
        let want = 1.0 - f64::from(ulps) * 0.5 * f64::EPSILON;
        match middle_weight(3, mm(want), &jets) {
            Ok(w) => {
                let c = smooth_curve(3, form::Crossing::Plain, w, &jets).unwrap();
                assert!((middle_radius(&c).unwrap() - want).abs() < 1e-12, "{w}");
            }
            Err(e) => {
                assert_eq!(e.name(), "section_middle_radius_undecided", "{ulps}");
                untold += 1;
            }
        }
    }
    assert!(untold > 0, "the search told every one: ask at other radii");
}

#[test]
fn middle_radius_outside_the_range_of_round_walls_is_refused() {
    for (half, want) in [
        (14.0, 14.0),
        (14.0, 15.0),
        (14.0, LEAST - 1e-9),
        // The separate bosses of blend_between (#610) have axes 40 apart.
        (20.0, 1e-6),
        (20.0, 1e9),
    ] {
        let error = between_cylinders(SmoothOrder::G2, half, want, Surface::Cylinder).unwrap_err();
        assert_eq!(error.name(), "section_middle_radius_unreachable", "{want}");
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

/// The pin's `cells_hold_the_series_over_their_cells`
/// (solidcore/crates/solidcore-kernel/src/blend/fillet_section/tay.rs, row PF5057 batch D3):
/// the series over `[-0.3, -0.2]` from cells of order 2 over `[-1, 0.5]` (8 cells) holds
/// the point series at -0.25, and the series over `[0.6, 0.7]`, off the grid and taken on
/// its own, holds the value at 0.65. Here an interval narrower than a cell is integrated
/// on its own, so the pin's count of cells kept has no counterpart: one integral is taken.
#[test]
fn cells_hold_the_series_over_their_cells() {
    const S: usize = cells::SERIES;
    let mut area = AreaCells::new(2, -1.0, 0.5, 8);
    let r = area.over(Ivl::new(-0.3, -0.2)).unwrap();
    let (at, _) = integral(2, Tay::<f64, S>::of_terms(-0.25, 1.0), 1e-18).unwrap();
    for m in 0..S {
        assert!(
            r.c[m].lo <= at.c[m] && at.c[m] <= r.c[m].hi,
            "{m}: {:?} {}",
            r.c[m],
            at.c[m]
        );
    }
    assert!(area.integrals >= 1, "{}", area.integrals);
    let off = area.over(Ivl::new(0.6, 0.7)).unwrap();
    let (point, _) = integral(2, 0.65_f64, 1e-18).unwrap();
    assert!(
        off.c[0].lo <= point && point <= off.c[0].hi,
        "{:?} {point}",
        off.c[0]
    );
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

// ---- lead-ins ------------------------------------------------------------------------------

/// Lead-ins at both ends of their range, the usual one, and one short enough to cross softly.
const LEAD_INS: [f64; 4] = [0.2, 0.5, 1.0, 3.0];

fn lead_in(order: SmoothOrder, length: f64) -> Section {
    Section::Smooth {
        order,
        fullness: Fullness::LeadIn(LeadIn::new(length).unwrap()),
    }
}

fn wedge_of(degrees: f64) -> Wedge {
    let a = degrees.to_radians();
    Wedge {
        cos: cos(a),
        sin: sin(a),
    }
}

/// The section of a lead-in touching a circle of radius `touched` in the wedge `w`.
fn lead_in_section(w: Wedge, order: SmoothOrder, length: f64, touched: f64) -> SectionCurve {
    let size = LeadIn::new(length).unwrap().ball(mm(touched)).mm();
    let (b, s) = w.station(size, lead_in(order, length), 0.0);
    b.section_at(&s, &mut SectionMemo::new()).unwrap()
}

/// The curvature of `c` at `u`.
fn curvature(c: &NurbsCurve<3>, u: f64) -> f64 {
    let [_, d1, d2] = jet2(c, u);
    let (k, s) = (d1.cross(d2), d1.length());
    k.length() / (s * s * s)
}

/// Between two planes at an angle `a` a lead-in `L` touching a circle of radius `r` starts
/// `(1 + 0.91 L) r cot(a/2)` from the edge on each plane, and its middle is the circle's, on the
/// bisector `r / sin(a/2) - r` from the edge: at every angle, length and order.
#[test]
fn a_lead_in_starts_where_its_length_says_and_touches_its_circle() {
    let r = 1.5;
    for degrees in [30.0_f64, 60.0, 75.0, 90.0, 120.0, 135.0, 150.0, 170.0] {
        let w = wedge_of(degrees);
        let half = 0.5 * degrees.to_radians();
        let along = [Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, w.cos, w.sin)];
        let bisector = Vec3::new(0.0, cos(half), sin(half));
        for length in LEAD_INS {
            let start = (1.0 + 0.91 * length) * r * cos(half) / sin(half);
            let middle = r / sin(half) - r;
            for order in ORDERS {
                let c = lead_in_section(w, order, length, r);
                let near = |u: f64, p: Vec3| {
                    let gap = (at(c.curve(), u) - Point3::ORIGIN - p).length();
                    assert!(
                        gap <= 1e-12 * start.max(1.0),
                        "{degrees} {length} {order:?} at {u}: {gap}"
                    );
                };
                near(0.0, along[0] * start);
                near(1.0, along[1] * start);
                near(0.5, bisector * middle);
                let (weight, proved) = (c.weight().unwrap(), c.proved_weight().unwrap());
                assert!(proved.lo <= weight && weight <= proved.hi && weight < 1.0);
                assert!(proved.hi - proved.lo <= 1e-13 * weight.abs().max(1.0));
            }
        }
    }
}

/// The section given in the plane, by its controls, is the blend's between the planes that stand on
/// the sides, point for point, on either order of the sides and about any corner; where there is
/// no corner, or no radius, there is none.
#[test]
fn a_lead_in_between_two_sides_is_the_blends_section() {
    let r = 1.5;
    let corner = Point2::new(-7.0, 3.0);
    let power = |x: f64, k: usize| (0..k).fold(1.0, |p, _| p * x);
    for degrees in [30.0_f64, 90.0, 135.0, 170.0] {
        let w = wedge_of(degrees);
        let sides = [Vec2::new(1.0, 0.0), Vec2::new(w.cos, w.sin)].map(|v| v.normalized().unwrap());
        for length in LEAD_INS {
            let lead = LeadIn::new(length).unwrap();
            let c = lead_in_section(w, SmoothOrder::G2, length, r);
            for turned in [false, true] {
                let [a, b] = sides;
                let asked = if turned { [b, a] } else { [a, b] };
                let net = lead.between(corner, asked, mm(r)).unwrap();
                for i in 0..=16 {
                    let t = f64::from(i) / 16.0;
                    let (mut sum, mut weight) = (Vec2::new(0.0, 0.0), 0.0);
                    let choose = [1.0, 6.0, 15.0, 20.0, 15.0, 6.0, 1.0];
                    for (k, ((p, w), n)) in (0_usize..).zip(net.iter().zip(choose)) {
                        let share = n * w * power(t, k) * power(1.0 - t, 6 - k);
                        sum += (*p - corner) * share;
                        weight += share;
                    }
                    let got = sum * (1.0 / weight);
                    let want = at(c.curve(), if turned { 1.0 - t } else { t });
                    let gap = (got - Vec2::new(want.y, want.z)).length();
                    assert!(
                        gap < 1e-12 * r * 40.0,
                        "{degrees} {length} {turned} {t}: {gap}"
                    );
                }
            }
        }
    }
    let (x, back) = (Vec2::new(1.0, 0.0), Vec2::new(-1.0, 0.0));
    let [x, back] = [x, back].map(|v| v.normalized().unwrap());
    let lead = LeadIn::USUAL;
    assert_eq!(lead.between(corner, [x, x], mm(r)), None);
    assert_eq!(lead.between(corner, [x, back], mm(r)), None);
    for radius in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(lead.between(corner, [x, x.perp()], mm(radius)), None);
    }
    // No corner that is not finite and no control past the largest number. A corner far off takes
    // up a small section whole, as the function's text says.
    let square = |x0: f64, radius: f64| {
        let corner = Point2::new(x0, 0.0);
        lead.between(corner, [x, x.perp()], mm(radius))
    };
    for (x0, radius) in [(f64::NAN, r), (f64::INFINITY, r), (0.0, f64::MAX)] {
        assert_eq!(square(x0, radius), None);
    }
    let far = square(1e20, r).unwrap();
    assert!(far.iter().all(|(p, _)| p.x == 1e20), "{far:?}");
}

/// The curvature of a second-order lead-in leaves both planes at zero and climbs to one peak, in
/// the middle, on edges up to a right angle. On a square edge the peak is 1.178 / r for the usual
/// length and 1.078 / r for half of it. On an edge of 150 degrees there are two faint peaks: the
/// middle's curvature is 0.966 of theirs for the usual length and 0.888 for half of it. The four
/// numbers were worked out apart from this code, from the closed form in the plane.
#[test]
fn a_lead_in_climbs_to_one_peak_up_to_a_right_angle() {
    let steps = 400;
    let read = |degrees: f64, length: f64| -> Vec<f64> {
        let c = lead_in_section(wedge_of(degrees), SmoothOrder::G2, length, 1.0);
        (0..=steps)
            .map(|i| curvature(c.curve(), f64::from(i) / f64::from(steps)))
            .collect()
    };
    let middle = steps as usize / 2;
    for degrees in [30.0, 60.0, 90.0] {
        for length in [0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0] {
            let k = read(degrees, length);
            assert!(k[0] < 1e-9 && k[2 * middle] < 1e-9, "{degrees} {length}");
            for pair in k[..=middle].windows(2) {
                assert!(
                    pair[1] >= pair[0] * (1.0 - 1e-9),
                    "{degrees} {length}: {pair:?}"
                );
            }
        }
    }
    for (length, want) in [(1.0, 1.178_331_274_9), (0.5, 1.077_707_569_7)] {
        let k = read(90.0, length)[middle];
        assert!((k - want).abs() < 1e-9, "{length}: {k}");
    }
    for (length, want) in [(1.0, 0.966_398_31), (0.5, 0.887_897_65)] {
        let k = read(150.0, length);
        let most = k.iter().copied().fold(0.0_f64, f64::max);
        let got = k[middle] / most;
        assert!((got - want).abs() < 1e-4, "{length}: {got}");
    }
}

/// The area a second-order lead-in leaves out of a square corner, over the square of the circle's
/// radius: worked out apart from this code, by quadrature of the closed form.
#[test]
fn a_lead_in_takes_its_own_area_off_a_square_corner() {
    for (length, want) in [
        (1.0, 0.233_181_799_949_913),
        (0.5, 0.223_674_334_317),
        (0.3, 0.220_487_441_498),
    ] {
        for r in [0.5, 1.0, 4.0] {
            let c = lead_in_section(SQUARE, SmoothOrder::G2, length, r);
            let got = corner_area(c.curve()) / (r * r);
            assert!((got - want).abs() < 1e-11, "{length} {r}: {got}");
        }
    }
}

/// A lead-in meets its supports as the other sections of its order do, however it crosses between
/// them: with contact of order `n + 1` at least off a cylinder, `n + 2` between two planes, and
/// bent at each foot as the support is.
#[test]
fn a_lead_in_meets_its_supports_to_its_order() {
    for order in ORDERS {
        let n = n_of(order) as f64;
        for length in LEAD_INS {
            let (b, s, big) = plane_and_cylinder(lead_in(order, length));
            let c = b.section_at(&s, &mut SectionMemo::new()).unwrap();
            let curve = c.curve();
            let k = curvature(curve, 1.0);
            assert!(
                (k - 1.0 / big).abs() < 1e-9,
                "{order:?} {length} cylinder: {k}"
            );
            let k = curvature(curve, 0.0);
            assert!(k < 1e-9, "{order:?} {length} floor: {k}");
            let got = contact_order(|h| off_cylinder(at(curve, 1.0 - h), big), 0.01);
            assert!(got > n + 0.8, "{order:?} {length} cylinder: {got}");
            let c = lead_in_section(SQUARE, order, length, 1.5);
            let got = contact_order(|h| at(c.curve(), h).z.abs(), 0.02);
            assert!(
                (got - (n + 2.0)).abs() < 0.1,
                "{order:?} {length} plane: {got}"
            );
        }
    }
}

/// The weight's series along a spine encloses the weight at each point of its span and its first
/// two derivatives, taken by differences of the closed form.
#[test]
fn a_lead_ins_weight_series_encloses_its_derivatives() {
    // x(s) = 0.1 + 0.3 s - 0.05 s^2 on s in [-0.01, 0.01]
    let s = Ivl::new(-0.01, 0.01);
    let x = [
        Ivl::from(0.1) + Ivl::from(0.3) * s - Ivl::from(0.05) * s * s,
        Ivl::from(0.3) - Ivl::from(0.1) * s,
        Ivl::from(-0.05),
        Ivl::from(0.0),
        Ivl::from(0.0),
    ];
    for length in LEAD_INS {
        let ws = lead_in::weight_series(length, x).unwrap();
        let at = |s: f64| {
            let (w, _) = lead_in::lead_in_weight(length, 0.1 + 0.3 * s - 0.05 * s * s).unwrap();
            w
        };
        let h = 1e-4;
        let slope = (at(h) - at(-h)) / (2.0 * h);
        let bend = (at(h) - 2.0 * at(0.0) + at(-h)) / (2.0 * h * h);
        for (got, want) in ws.iter().zip([at(0.0), slope, bend]) {
            assert!(
                got.lo <= want && want <= got.hi,
                "{length}: {want} in {got:?}"
            );
            assert!(got.hi - got.lo < 0.2, "{length}: {got:?}");
        }
    }
    for x0 in [-1.0, 1.0, f64::NAN] {
        let flat = [x0, 0.0, 0.0, 0.0, 0.0].map(Ivl::from);
        assert!(lead_in::weight_series(1.0, flat).is_none(), "{x0}");
        assert!(lead_in::lead_in_weight(1.0, x0).is_err(), "{x0}");
    }
}

/// A lead-in's length is 0.2 to 3, both ends with it; any other is refused by name.
#[test]
fn a_lead_in_outside_its_range_is_refused_by_name() {
    for length in [0.2, 0.2_f64.next_up(), 1.0, 3.0] {
        assert_eq!(LeadIn::new(length).unwrap().get(), length);
    }
    for length in [
        0.2_f64.next_down(),
        3.0_f64.next_up(),
        0.0,
        -1.0,
        f64::NAN,
        f64::INFINITY,
    ] {
        let e = LeadIn::new(length).unwrap_err();
        assert_eq!(e.name(), "section_lead_in_out_of_range");
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Refused);
        assert!(e.to_string().ends_with("is not between 0.2 and 3"), "{e}");
    }
    let l = LeadIn::USUAL;
    assert!((l.ball(mm(2.0)).mm() - 3.82).abs() < 1e-14);
    assert!((l.touched(mm(3.82)).mm() - 2.0).abs() < 1e-14);
}
