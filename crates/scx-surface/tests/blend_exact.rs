// Written for solidcorex. Apache-2.0.
//! The exact rounds against closed forms (research 80, BL4's truth row), and against the
//! certified stations: every station's feet lie on the exact round, and its normal there
//! agrees with support 0's.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_curve::{Circle, Circle2, Curve, Curve2, Line, Line2};
use scx_num::fmath;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{
    Blend, ExactRound, Fullness, Rho, Section, Side, Size, SmoothOrder, SpindleRound, StationCache,
    Support,
};
use scx_surface::{Closest, Cone, Cylinder, Plane, Sphere, Surface, Torus};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn plane(origin: Point3, z: Vec3) -> Surface {
    let hint = if z.x.abs() > 0.9 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    Surface::Plane(Plane::new(Frame::new(origin, z, hint).unwrap()))
}

fn cylinder(origin: Point3, z: Vec3, r: f64, sense: Sense) -> Surface {
    let hint = if z.x.abs() > 0.9 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    Surface::Cylinder(Cylinder::new(Frame::new(origin, z, hint).unwrap(), mm(r), sense).unwrap())
}

fn rail(origin: Point2, direction: Vec2) -> Curve2 {
    Curve2::Line(Line2::new(origin, direction).unwrap())
}

fn line(origin: Point3, direction: Vec3) -> Curve {
    Curve::Line(Line::new(origin, direction).unwrap())
}

fn support(s: Surface, side: Side, rail: Curve2) -> Support {
    Support::new(Arc::new(s), side, rail)
}

/// The distance from `p` to the round, and the round's normal at the nearest point.
fn on(round: &ExactRound, p: Point3) -> (f64, Option<Vec3>) {
    let s = round.surface();
    let c = match round {
        ExactRound::Plane(k) => k.closest(p),
        ExactRound::Cylinder(k) => k.closest(p),
        ExactRound::Cone(k) => k.closest(p),
        ExactRound::Sphere(k) => k.closest(p),
        ExactRound::Torus(k) => k.closest(p),
        _ => unreachable!(),
    };
    let n = match c {
        Closest::One(f) => s.normal(f.at, ABOVE).map(Vec3::from),
        _ => None,
    };
    (c.distance(), n)
}

/// Every station of `b` at `ts` has its feet on `round`, and the round's normal at foot 0
/// agrees with support 0's normal there.
fn stations_on(b: &Blend, round: &ExactRound, ts: &[f64]) {
    let mut cache = StationCache::new();
    for &t in ts {
        let s = b.station_in(t, &mut cache).unwrap();
        for f in s.feet() {
            let (d, _) = on(round, f);
            assert!(d < 1e-9, "foot {f:?} is {d} off {round:?}");
        }
        let (_, n) = on(round, s.feet()[0]);
        let n0 = Vec3::from(b.supports()[0].surface().normal(s.uv()[0], ABOVE).unwrap());
        assert!(n.unwrap().dot(n0) > 0.0, "{round:?} at t = {t}");
    }
}

/// The wedge between the plane `z = 0` (ball in front) and the plane through the x axis
/// along `(0, cos a, sin a)` (ball behind), the edge the spine: the centre is at
/// `(t, r cot(a/2), r)`.
struct Wedge {
    cos: f64,
    sin: f64,
}

const WEDGES: [Wedge; 3] = [
    Wedge { cos: 0.0, sin: 1.0 },
    Wedge { cos: 0.6, sin: 0.8 },
    Wedge {
        cos: -0.6,
        sin: 0.8,
    },
];

impl Wedge {
    fn blend(&self, size: Size, section: Section) -> Blend {
        let o = Point3::ORIGIN;
        let p1 = plane(o, Vec3::new(0.0, 0.0, 1.0));
        let p2 = Surface::Plane(Plane::new(
            Frame::new(
                o,
                Vec3::new(0.0, -self.sin, self.cos),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        let edge = rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0));
        Blend::new(
            [
                support(p1, Side::Front, edge.clone()),
                support(p2, Side::Back, edge),
            ],
            line(o, Vec3::new(1.0, 0.0, 0.0)),
            size,
            section,
        )
        .unwrap()
    }

    fn cot_half(&self) -> f64 {
        (1.0 + self.cos) / self.sin
    }
}

/// Plane-plane: a circular round is the cylinder of radius `r` about the line of centres.
#[test]
fn two_planes_give_a_cylinder_about_the_centres() {
    for w in &WEDGES {
        for r in [0.5, 2.0, 7.25] {
            let b = w.blend(Size::Constant(mm(r)), Section::Circle);
            let round = b.exact().unwrap();
            let ExactRound::Cylinder(c) = round else {
                panic!("{round:?}")
            };
            assert!((c.radius().mm() - r).abs() < 1e-12 * r);
            assert!(c.frame().z().cross(Vec3::new(1.0, 0.0, 0.0)).length() < 1e-15);
            let axis = c.frame().origin();
            assert!((axis.y - r * w.cot_half()).abs() < 1e-12 * r, "{axis:?}");
            assert!((axis.z - r).abs() < 1e-12 * r, "{axis:?}");
            // The ball is in front of support 0: the round faces its centre.
            assert_eq!(c.sense(), Sense::Reversed);
            stations_on(&b, &round, &[-3.0, 0.0, 1.5, 10.0]);
        }
    }
}

/// Plane-plane: a chord is the plane through the feet's lines, and a chord width the
/// circular round's radius `w / |m_0 - m_1|` = `w / (2 cos(a/2))`.
#[test]
fn two_planes_give_a_chord_plane_and_a_width_its_radius() {
    for w in &WEDGES {
        let b = w.blend(Size::Constant(mm(2.0)), Section::Chord);
        let round = b.exact().unwrap();
        assert!(matches!(round, ExactRound::Plane(_)), "{round:?}");
        stations_on(&b, &round, &[-1.0, 0.0, 4.0]);

        let width = 3.0;
        let b = w.blend(Size::ChordWidth(mm(width)), Section::Circle);
        let ExactRound::Cylinder(c) = b.exact().unwrap() else {
            panic!()
        };
        // The angle between the ball-ward normals is the wedge's supplement.
        let half = ((1.0 + w.cos) / 2.0).sqrt();
        let r = width / (2.0 * half);
        assert!((c.radius().mm() - r).abs() < 1e-12 * r, "{c:?}");
    }
}

/// A boss of radius `big` standing on the plane `z = 0`, or a hole of it in the plane
/// (`hole`), rounded by `r`: the spine the circle of the centres.
fn boss(big: f64, r: f64, hole: bool, size: Size, section: Section) -> Blend {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let rho = if hole { big - r } else { big + r };
    let floor = plane(Point3::ORIGIN, z);
    let wall = cylinder(Point3::ORIGIN, z, big, Sense::Forward);
    let floor_rail = Curve2::Circle(Circle2::new(Frame2::WORLD, mm(rho), Sense::Forward).unwrap());
    let wall_rail = rail(Point2::new(0.0, 0.0), Vec2::new(big, 0.0));
    let spine = Curve::Circle(
        Circle::new(
            Frame::new(Point3::new(0.0, 0.0, r), z, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
            mm(rho),
            Sense::Forward,
        )
        .unwrap(),
    );
    let wall_side = if hole { Side::Back } else { Side::Front };
    Blend::new(
        [
            support(floor, Side::Front, floor_rail),
            support(wall, wall_side, wall_rail),
        ],
        spine,
        size,
        section,
    )
    .unwrap()
}

/// Plane and a perpendicular cylinder: a torus about the axis, major `R ± r`, minor `r`.
#[test]
fn a_plane_and_a_perpendicular_cylinder_give_a_torus() {
    for (big, r, hole) in [(3.0, 1.0, false), (5.0, 1.0, true), (2.0, 0.25, false)] {
        let b = boss(big, r, hole, Size::Constant(mm(r)), Section::Circle);
        let round = b.exact().unwrap();
        let ExactRound::Torus(t) = round else {
            panic!("{round:?}")
        };
        let major = if hole { big - r } else { big + r };
        assert!((t.major().mm() - major).abs() < 1e-12 * big, "{t:?}");
        assert!((t.minor().mm() - r).abs() < 1e-12 * big, "{t:?}");
        assert!(t.frame().origin().distance(Point3::new(0.0, 0.0, r)) < 1e-12 * big);
        assert!(t.frame().z().cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-15);
        stations_on(&b, &round, &[0.0, 1.0, 2.5, 4.0]);
    }
    // A hole whose radius is twice the ball's: the centres circle the axis at `r`, a horn
    // torus; narrower, a spindle torus, which is no kind here.
    let b = boss(2.0, 1.0, true, Size::Constant(mm(1.0)), Section::Circle);
    let Some(ExactRound::Torus(t)) = b.exact() else {
        panic!()
    };
    assert!(t.pole().is_some(), "{t:?}");
    let b = boss(1.5, 1.0, true, Size::Constant(mm(1.0)), Section::Circle);
    assert!(matches!(b.exact(), Some(ExactRound::Spindle(_))));
}

/// Plane and a perpendicular cylinder whose hole is narrower than twice the ball (row
/// `PF1080b`): the centres circle the axis at `R = big - r < r`, so the balls sweep a spindle
/// torus, a band of its apple ([`ExactRound::Spindle`]),
/// about the axis at the ball's height, `R` and `r` its radii. Every station's feet lie on
/// it (the distance from the tube circle, closed form) and the apple's own normal there,
/// read off its revolution, agrees with the round's closed-form normal and with support 0's.
/// The last pocket is #23020's dome turned over: a cylinder r 11.1125 rounded r 11 into its
/// floor, its centres 0.1125 from the axis.
#[test]
fn a_hole_narrower_than_twice_the_ball_is_a_spindle_band() {
    for (big, r) in [(1.5, 1.0), (1.9, 1.0), (11.1125, 11.0)] {
        let b = boss(big, r, true, Size::Constant(mm(r)), Section::Circle);
        let k = spindle(&b).unwrap();
        let rho = big - r;
        assert!((k.major().mm() - rho).abs() < 1e-12 * big, "{k:?}");
        assert!((k.minor().mm() - r).abs() < 1e-12 * big, "{k:?}");
        assert!(k.frame().origin().distance(Point3::new(0.0, 0.0, r)) < 1e-12 * big);
        assert!(k.frame().z().cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-15);
        // a pocket's round: the ball in front of the floor, the round's normal towards it
        assert_eq!(k.sense(), Sense::Reversed);
        spindle_stations_on(&b, &k, &[0.0, 1.0, 2.5, 4.0]);
    }
    // #23020's dome itself: the cap's rim rounded r 11 on the cylinder r 11.1125, the ball
    // under the cap and inside the wall, so the round's normal points away from it
    let (big, r) = (11.1125, 11.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let cap = plane(Point3::ORIGIN, z);
    let wall = cylinder(Point3::ORIGIN, z, big, Sense::Forward);
    let cap_rail =
        Curve2::Circle(Circle2::new(Frame2::WORLD, mm(big - r), Sense::Forward).unwrap());
    let spine = Curve::Circle(
        Circle::new(
            Frame::new(Point3::new(0.0, 0.0, -r), z, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
            mm(big - r),
            Sense::Forward,
        )
        .unwrap(),
    );
    let dome = Blend::new(
        [
            support(cap, Side::Back, cap_rail),
            support(
                wall,
                Side::Back,
                rail(Point2::new(0.0, 0.0), Vec2::new(big, 0.0)),
            ),
        ],
        spine,
        Size::Constant(mm(r)),
        Section::Circle,
    )
    .unwrap();
    let k = spindle(&dome).unwrap();
    assert_eq!(k.sense(), Sense::Forward);
    assert!(k.frame().origin().distance(Point3::new(0.0, 0.0, -r)) < 1e-12 * big);
    assert!((k.major().mm() - (big - r)).abs() < 1e-12 * big, "{k:?}");
    spindle_stations_on(&dome, &k, &[0.0, 1.0, 2.5, 4.0]);
    // a ring torus, a horn torus and a hole as wide as the ball are not spindle bands
    for (big, r, hole) in [(3.0, 1.0, false), (5.0, 1.0, true), (2.0, 1.0, true)] {
        let b = boss(big, r, hole, Size::Constant(mm(r)), Section::Circle);
        assert_eq!(spindle(&b), None, "{big} {r} {hole}");
    }
    let chord = boss(1.5, 1.0, true, Size::Constant(mm(1.0)), Section::Chord);
    assert_eq!(spindle(&chord), None);
}

/// The spindle band `b` is, if any.
fn spindle(b: &Blend) -> Option<SpindleRound> {
    match b.exact() {
        Some(ExactRound::Spindle(k)) => Some(k),
        _ => None,
    }
}

/// Every station of `b` at `ts` has its feet on the spindle band `k`, and the band's surface
/// passes through each foot with its normal along the closed form's (away from the tube's
/// centre for the sense forward, towards it reversed) and agreeing with support 0's there.
fn spindle_stations_on(b: &Blend, k: &SpindleRound, ts: &[f64]) {
    let surface = k.surface();
    let (o, z) = (k.frame().origin(), k.frame().z().as_vec());
    let sign = if k.sense() == Sense::Forward {
        1.0
    } else {
        -1.0
    };
    let mut cache = StationCache::new();
    for &t in ts {
        let s = b.station_in(t, &mut cache).unwrap();
        for f in s.feet() {
            let d = k.distance(f);
            assert!(
                d < 1e-9 * k.minor().mm().max(1.0),
                "foot {f:?} is {d} off {k:?}"
            );
            // the tube's centre in the foot's meridian half-plane
            let w = f - o;
            let h = w.dot(z);
            let out = (w - z * h).normalized().unwrap();
            let centre = o + *out * k.major().mm();
            let want = *(f - centre).normalized().unwrap() * sign;
            let c = surface
                .invert(
                    f,
                    None,
                    None,
                    &mut scx_num::budget::Budget::unlimited(),
                    &scx_num::budget::Stop::new(),
                )
                .unwrap();
            let foot = c.foot();
            assert!(
                foot.point.distance(f) < 1e-9 * k.minor().mm().max(1.0),
                "{f:?} vs {foot:?}"
            );
            let n = Vec3::from(surface.normal(foot.at, ABOVE).unwrap());
            assert!(
                n.dot(want) > 1.0 - 1e-9,
                "normal {n:?} vs {want:?} at t = {t}"
            );
        }
        let n0 = Vec3::from(b.supports()[0].surface().normal(s.uv()[0], ABOVE).unwrap());
        let w = s.feet()[0] - o;
        let out = (w - z * w.dot(z)).normalized().unwrap();
        let away = (s.feet()[0] - (o + *out * k.major().mm()))
            .normalized()
            .unwrap();
        assert!(away.dot(n0) * sign > 0.0, "{k:?} at t = {t}");
    }
}

/// Plane and a perpendicular cylinder: a chord sweeps a cone, and a chord width (both
/// meridians lines) a torus of the width's radius.
#[test]
fn a_boss_chord_is_a_cone_and_its_width_a_torus() {
    let b = boss(3.0, 1.0, false, Size::Constant(mm(1.0)), Section::Chord);
    let round = b.exact().unwrap();
    let ExactRound::Cone(c) = round else {
        panic!("{round:?}")
    };
    // The feet are at (4, 0) on the floor and (3, 1) on the wall: 45 degrees.
    assert!((c.half_angle().abs() - core::f64::consts::FRAC_PI_4).abs() < 1e-12);
    stations_on(&b, &round, &[0.0, 2.0, 5.0]);

    let width = 2.0;
    let b = boss(
        3.0,
        width / 2.0_f64.sqrt(),
        false,
        Size::ChordWidth(mm(width)),
        Section::Circle,
    );
    let Some(ExactRound::Torus(t)) = b.exact() else {
        panic!()
    };
    assert!(
        (t.minor().mm() - width / 2.0_f64.sqrt()).abs() < 1e-12,
        "{t:?}"
    );
}

/// The corner of three planes, rounded edge then corner: the plane `x = 0` and the round of
/// the edge between `y = 0` and `z = 0` (the cylinder of radius `r` about `y = z = r`, the
/// ball inside): the sphere about `(r, r, r)`.
#[test]
fn three_planes_give_a_sphere_at_the_corner() {
    for r in [1.0, 2.5] {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let wall = plane(Point3::ORIGIN, x);
        let edge_round = cylinder(Point3::new(0.0, r, r), x, r, Sense::Reversed);
        let b = Blend::new(
            [
                support(
                    wall,
                    Side::Front,
                    rail(Point2::new(r, r), Vec2::new(0.0, 1.0)),
                ),
                support(
                    edge_round,
                    Side::Front,
                    rail(Point2::new(0.0, 0.0), Vec2::new(r, 0.0)),
                ),
            ],
            line(Point3::new(r, r, r), Vec3::new(0.0, 1.0, -1.0)),
            Size::Constant(mm(r)),
            Section::Circle,
        )
        .unwrap();
        let Some(ExactRound::Sphere(s)) = b.exact() else {
            panic!("{:?}", b.exact())
        };
        assert!(
            s.frame().origin().distance(Point3::new(r, r, r)) < 1e-12 * r,
            "{s:?}"
        );
        assert!((s.radius().mm() - r).abs() < 1e-12 * r);
        // The ball is in front of the wall: the round faces the centre.
        assert_eq!(s.sense(), Sense::Reversed);
    }
}

/// A ball inside a cylinder of its own radius, crossed by an oblique plane: the ball cannot
/// move, and its round is the sphere about where the axis meets the offset plane.
#[test]
fn a_collapsed_cylinder_crossed_by_a_plane_is_the_ball() {
    let r = 2.0;
    let (c, s) = (0.8, 0.6);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let tube = cylinder(Point3::ORIGIN, z, r, Sense::Forward);
    let floor = plane(Point3::new(0.0, 0.0, -5.0), Vec3::new(0.0, s, c));
    let b = Blend::new(
        [
            support(
                tube,
                Side::Back,
                rail(Point2::new(0.0, -2.0), Vec2::new(1.0, 0.0)),
            ),
            support(
                floor,
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
        ],
        line(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)),
        Size::Constant(mm(r)),
        Section::Circle,
    )
    .unwrap();
    let Some(ExactRound::Sphere(sp)) = b.exact() else {
        panic!("{:?}", b.exact())
    };
    let expected = Point3::new(0.0, 0.0, r / c - 5.0);
    assert!(sp.frame().origin().distance(expected) < 1e-12, "{sp:?}");
    // The ball behind support 0: the round faces away from the centre.
    assert_eq!(sp.sense(), Sense::Forward);
    // A chord across a ball that does not move is no surface here.
    let chord = Blend::new(
        b.supports().clone(),
        b.spine().clone(),
        b.size().clone(),
        Section::Chord,
    )
    .unwrap();
    assert_eq!(chord.exact(), None);
}

/// The frame at `o` with z along `z`.
fn at(o: Point3, z: Vec3) -> Frame {
    let hint = if z.x.abs() > 0.9 * z.length() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    Frame::new(o, z, hint).unwrap()
}

/// The support `s` touched by the ball about `c`, seeded at its nearest point to `near`.
fn touched(s: Surface, c: Point3, near: Point3) -> Support {
    let foot = match &s {
        Surface::Plane(k) => k.closest(near),
        Surface::Cylinder(k) => k.closest(near),
        Surface::Cone(k) => k.closest(near),
        Surface::Sphere(k) => k.closest(near),
        Surface::Torus(k) => k.closest(near),
        s => panic!("{s:?}"),
    };
    let Closest::One(f) = foot else {
        panic!("{foot:?}")
    };
    let n = Vec3::from(s.normal(f.at, ABOVE).unwrap());
    let side = if n.dot(c - s.point(f.at)) > 0.0 {
        Side::Front
    } else {
        Side::Back
    };
    support(s, side, rail(f.at, Vec2::new(1.0, 0.0)))
}

/// The circular round of radius `r` between two supports, over a spine only a station asks.
fn ball_between(supports: [Support; 2], r: f64) -> Blend {
    let spine = line(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0));
    Blend::new(supports, spine, Size::Constant(mm(r)), Section::Circle).unwrap()
}

/// The centre of the still balls below, and the radius.
const STILL: Point3 = Point3::new(3.0, -1.0, 2.0);
const R: f64 = 2.0;

/// The two supports as wide as the ball about [`STILL`], their axis or core circle along
/// `along` there, and a point each touches the ball at.
fn cores(along: Vec3) -> [(Surface, Point3); 2] {
    let z = *along.normalized().unwrap();
    let f = at(STILL, z);
    let (x, y) = (Vec3::from(f.x()), Vec3::from(f.y()));
    let pipe = Surface::Cylinder(Cylinder::new(f, mm(R), Sense::Forward).unwrap());
    // the core circle about the axis along y, 5 from it, so along `z` at the centre
    let ring = Torus::new(at(STILL - x * 5.0, y), mm(5.0), mm(R), Sense::Forward).unwrap();
    let on = STILL + (x + y) * (R * core::f64::consts::FRAC_1_SQRT_2);
    [(pipe, on), (Surface::Torus(ring), on)]
}

/// The other supports of the pin's pairs: a plane, and a sphere, cylinder and cone with the
/// ball outside and inside, all touching the ball about [`STILL`] at `STILL - n R`.
fn touching(n: Vec3) -> Vec<Surface> {
    let n = *n.normalized().unwrap();
    let foot = STILL - n * R;
    let across = Vec3::from(at(foot, n).x());
    let mut all = vec![plane(foot, n)];
    for (o, sense) in [(-6.0, Sense::Forward), (6.0, Sense::Reversed)] {
        let c = foot + n * o;
        all.push(Surface::Sphere(
            Sphere::new(at(c, across), mm(6.0), sense).unwrap(),
        ));
        all.push(cylinder(c, across, 6.0, sense));
        // sine 3/5 to its axis, its ruling through the foot along `across`; a reversed cone's
        // axis is its frame's z turned over
        let m = if o < 0.0 { n } else { -n };
        let (axis, out) = (across * 0.8 - m * 0.6, m * 0.8 + across * 0.6);
        let half = fmath::atan2(0.6, 0.8);
        all.push(Surface::Cone(
            Cone::new(
                at(foot - out * 6.0, axis * sense.sign()),
                mm(6.0),
                half,
                sense,
            )
            .unwrap(),
        ));
    }
    all
}

/// Every pair of the pin's `classify_ball_on_collapsed_offset`: the ball about the crossing
/// of the axis or core circle with the other support's offset, in both operand orders.
#[test]
fn a_ball_on_a_collapsed_offset_stands_still() {
    let along = Vec3::new(0.3, 0.5, 1.0);
    let n = Vec3::new(-0.2, 0.4, 1.0);
    let sine = f64::abs(along.dot(n)) / (along.length() * n.length());
    for (core, on_core) in cores(along) {
        for other in touching(n) {
            let what = format!("{core:?} {other:?}");
            let a = touched(core.clone(), STILL, on_core);
            let b = touched(other, STILL, STILL);
            for (k, pair) in [(0, [a.clone(), b.clone()]), (1, [b, a])] {
                let blend = ball_between(pair, R);
                let s = blend.still(mm(0.0)).expect(&what);
                assert!(s.centre().distance(STILL) < 1e-11, "{s:?} {what}");
                assert_eq!(s.collapsed(), k, "{what}");
                assert!(s.gap() < 1e-15 && (s.sine() - sine).abs() < 1e-11, "{s:?}");
                assert!(s.along().cross(along).length() < 1e-11, "{s:?} {what}");
                // a point of the circle is in its own direction
                let w = on_core - STILL;
                assert!((s.towards(on_core).unwrap() * R - w).length() < 1e-11);
                let Some(ExactRound::Sphere(sp)) = blend.exact() else {
                    panic!("{:?} {what}", blend.exact())
                };
                assert!(sp.frame().origin().distance(STILL) < 1e-11, "{what}");
                assert_eq!(sp.sense(), s.sense());
            }
        }
    }
}

/// The crossing is the one nearest the rails: an axis crosses a sphere's offset twice.
#[test]
fn the_still_ball_is_at_the_crossing_nearest_the_rails() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let pipe = cylinder(Point3::ORIGIN, z, R, Sense::Forward);
    let ball =
        Surface::Sphere(Sphere::new(at(Point3::ORIGIN, z), mm(6.0), Sense::Forward).unwrap());
    for h in [8.0, -8.0] {
        let c = Point3::new(0.0, 0.0, h);
        let b = ball_between(
            [
                touched(pipe.clone(), c, c + Vec3::new(R, 0.0, 0.0)),
                touched(ball.clone(), c, c + Vec3::new(0.5, 0.2, 0.0)),
            ],
            R,
        );
        let s = b.still(mm(0.0)).unwrap();
        assert!(s.centre().distance(c) < 1e-12, "{s:?}");
    }
}

/// Each condition of the pin's, alone: none is a still ball, and none an exact round.
#[test]
fn a_ball_that_is_not_held_is_not_still() {
    let along = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let [(pipe, on_pipe), (ring, on_ring)] = cores(along);
    let none = |what: &str, pair: [Support; 2], r: f64| {
        let b = ball_between(pair, r);
        assert!(b.still(mm(0.0)).is_none(), "{what}: {:?}", b.still(mm(0.0)));
        assert!(!matches!(b.exact(), Some(ExactRound::Sphere(_))), "{what}");
    };
    let a = |s: &Surface, p| touched(s.clone(), STILL, p);
    // both as wide as the ball
    let cross = cylinder(STILL, x, R, Sense::Forward);
    none(
        "two collapsed",
        [a(&ring, on_ring), a(&cross, STILL + along * R)],
        R,
    );
    // the offset runs along the axis, in it or beside it
    let side = plane(STILL - x * R, x);
    let beside = plane(STILL - x * (R + 1.0), x);
    none(
        "the axis in the offset",
        [a(&pipe, on_pipe), a(&side, STILL)],
        R,
    );
    none(
        "the axis beside it",
        [a(&pipe, on_pipe), a(&beside, STILL)],
        R,
    );
    // the core circle touches the offset plane
    none("a touch", [a(&ring, on_ring), a(&side, STILL)], R);
    // the axis passes the sphere's offset by
    let far = Sphere::new(at(STILL + x * 8.5, along), mm(6.0), Sense::Forward).unwrap();
    none(
        "no crossing",
        [a(&pipe, on_pipe), a(&Surface::Sphere(far), STILL)],
        R,
    );
    // a torus is no other support of the pin's
    let other = Torus::new(at(STILL + along * 3.0, x), mm(9.0), mm(1.0), Sense::Forward).unwrap();
    none(
        "a torus",
        [a(&pipe, on_pipe), a(&Surface::Torus(other), STILL)],
        R,
    );
    // neither is as wide as the ball, by more than rounding
    let floor = plane(STILL - along * R, along);
    let lean = plane(STILL - along * R, along + x * 0.2);
    for r in [R - 1e-9, R + 1e-9] {
        let b = ball_between([a(&ring, on_ring), a(&lean, STILL)], r);
        assert!(b.still(mm(0.0)).is_none() && b.still(mm(0.9e-9)).is_none());
        let s = b.still(mm(1.1e-9)).unwrap();
        assert!((s.gap() - 1e-9).abs() < 1e-15, "{s:?}");
        assert_eq!(b.exact(), None);
    }
    // the pipe and the plane square to it stay the circle class (a sphere too), and a
    // section that is no circle has no still ball
    let b = ball_between([a(&pipe, on_pipe), a(&floor, STILL)], R);
    assert!(matches!(b.exact(), Some(ExactRound::Sphere(_))));
    let chord = Blend::new(
        b.supports().clone(),
        b.spine().clone(),
        b.size().clone(),
        Section::Chord,
    )
    .unwrap();
    assert!(chord.still(mm(0.0)).is_none());
}

/// The blends that are no exact round.
#[test]
fn the_other_blends_are_none() {
    let w = &WEDGES[1];
    for section in [
        Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        },
        Section::Conic(Rho::new(0.5).unwrap()),
    ] {
        assert_eq!(w.blend(Size::Constant(mm(1.0)), section).exact(), None);
    }

    // A plane oblique to a cylinder: the centres sweep a conic, no kind here.
    let z = Vec3::new(0.0, 0.0, 1.0);
    let n = Vec3::new(1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let tube = cylinder(Point3::ORIGIN, z, 3.0, Sense::Forward);
    let tilted = plane(Point3::ORIGIN, n);
    let oblique = Blend::new(
        [
            support(
                tilted,
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
            support(
                tube,
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
        ],
        line(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0)),
        Size::Constant(mm(1.0)),
        Section::Circle,
    )
    .unwrap();
    assert_eq!(oblique.exact(), None);

    // A plane along a cylinder's axis, cutting it, with a chord width: the radius varies,
    // none.
    let x = Vec3::new(1.0, 0.0, 0.0);
    let along = Blend::new(
        [
            support(
                plane(Point3::new(2.0, 0.0, 0.0), x),
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
            support(
                cylinder(Point3::ORIGIN, z, 3.0, Sense::Forward),
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0)),
            ),
        ],
        line(Point3::new(3.0, 7.0_f64.sqrt(), 0.0), z),
        Size::ChordWidth(mm(1.0)),
        Section::Circle,
    )
    .unwrap();
    assert_eq!(along.exact(), None);
    // With a constant radius it is the line class's cylinder.
    let constant = Blend::new(
        along.supports().clone(),
        along.spine().clone(),
        Size::Constant(mm(1.0)),
        Section::Circle,
    )
    .unwrap();
    assert!(matches!(constant.exact(), Some(ExactRound::Cylinder(_))));

    // Coaxial cylinders: the centres fill a cylinder, no one round.
    let coaxial = Blend::new(
        [
            support(
                cylinder(Point3::ORIGIN, z, 1.0, Sense::Forward),
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
            support(
                cylinder(Point3::ORIGIN, z, 3.0, Sense::Forward),
                Side::Back,
                rail(Point2::new(0.0, 0.0), Vec2::new(3.0, 0.0)),
            ),
        ],
        line(Point3::new(2.0, 0.0, 0.0), z),
        Size::Constant(mm(1.0)),
        Section::Circle,
    )
    .unwrap();
    assert_eq!(coaxial.exact(), None);
}

/// The decision does not depend on where the blend stands: a boss along a tilted axis.
#[test]
fn a_tilted_boss_is_its_torus() {
    let a = Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0);
    let o = Point3::new(1.0, -2.0, 0.5);
    let floor = plane(o, a);
    let wall = cylinder(o, a, 3.0, Sense::Forward);
    let b = Blend::new(
        [
            support(
                floor,
                Side::Front,
                rail(Point2::new(4.0, 0.0), Vec2::new(0.0, 1.0)),
            ),
            support(
                wall,
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
        ],
        line(o, a),
        Size::Constant(mm(1.0)),
        Section::Circle,
    )
    .unwrap();
    let Some(ExactRound::Torus(t)) = b.exact() else {
        panic!("{:?}", b.exact())
    };
    assert!((t.major().mm() - 4.0).abs() < 1e-12, "{t:?}");
    assert!((t.minor().mm() - 1.0).abs() < 1e-12, "{t:?}");
    assert!(t.frame().origin().distance(o + a) < 1e-12, "{t:?}");
}

/// The pin's `the_section_is_exact_where_both_faces_share_a_turn_or_a_slide` (#25592, its
/// `exact_section`; here `sections_exact`, row `PF2094`): at a circle edge of radius 2 at
/// `z = 5`, a cylinder about z with a plane square to it, a cone or a sphere about the same
/// axis, and a sphere with any plane, share a turn; at a line edge along z at `x = 2`, the
/// cylinder and a plane along z share a slide. Not a slanted plane (an ellipse), a sphere off
/// the axis, an axis tilted by 1e-3, or a cone at a line edge.
#[test]
fn the_section_is_exact_where_both_faces_share_a_turn_or_a_slide() {
    use scx_surface::blend::sections_exact;
    let z = Vec3::new(0.0, 0.0, 1.0);
    let rim = Point3::new(2.0, 0.0, 5.0);
    let wall = cylinder(Point3::ORIGIN, z, 2.0, Sense::Forward);
    let flat = |n: Vec3| plane(rim, n * (1.0 / n.length()));
    let ball = |c: Point3| {
        Surface::Sphere(Sphere::new(at(c, z), mm((rim - c).length()), Sense::Forward).unwrap())
    };
    let cone = Surface::Cone(
        Cone::new(
            at(Point3::new(0.0, 0.0, 5.0), z),
            mm(2.0),
            0.3,
            Sense::Forward,
        )
        .unwrap(),
    );
    let exact = |a: &Surface, b: &Surface| sections_exact([a, b], [rim, rim]);
    assert!(exact(&wall, &flat(z)));
    assert!(exact(&cone, &flat(-z)));
    assert!(exact(&wall, &ball(Point3::new(0.0, 0.0, 7.0))));
    assert!(exact(
        &ball(Point3::new(1.0, 1.0, 1.0)),
        &flat(Vec3::new(1.0, 2.0, 3.0))
    ));
    assert!(!exact(&wall, &flat(Vec3::new(0.0, 0.6, 0.8))));
    assert!(!exact(&wall, &ball(Point3::new(0.1, 0.0, 7.0))));
    let tilted = cylinder(
        Point3::ORIGIN,
        Vec3::new(1e-3, 0.0, 1.0),
        2.0,
        Sense::Forward,
    );
    assert!(!exact(&wall, &tilted));
    // the line edge: the same point, along z
    assert!(exact(&wall, &flat(Vec3::new(1.0, 0.0, 0.0))));
    assert!(exact(&flat(Vec3::new(0.0, 1.0, 0.0)), &wall));
    assert!(!exact(&cone, &flat(Vec3::new(1.0, 0.0, 0.0))));
}

/// The progress of a ball rolled round a boss or in a hole, against its closed form (row
/// `PF2330`): the centres run on the circle of radius `rho` about the axis, `|c'| = rho` and
/// `c'' = -rho` along the outward radius `e`, so the progress `|c'|^2 - (p - c) . c''` at a
/// point `p` of the section is `rho^2 + rho (p - c) . e`. The section runs from the floor's
/// foot (`(p - c) . e = 0`) to the wall's (`-r` round a boss, `+r` in a hole), so its least
/// is `rho (rho - r)` round a boss and `rho^2` in a hole. [`Blend::progress_below`] bounds it
/// from above, to within the station's rounding, and [`Blend::progress`] reads it over
/// `|c'|^2`.
#[test]
fn the_progress_round_a_boss_and_in_a_hole_is_bounded_from_above() {
    for (big, r, hole) in [
        (3.0, 1.0, false),
        (2.0, 0.25, false),
        (5.0, 1.0, true),
        (1.5, 1.0, true),
    ] {
        let b = boss(big, r, hole, Size::Constant(mm(r)), Section::Circle);
        let rho = if hole { big - r } else { big + r };
        let least = if hole { rho * rho } else { rho * (rho - r) };
        let mut cache = StationCache::new();
        for t in [0.0, 1.0, 2.5, 4.0] {
            let s = b.station_in(t, &mut cache).unwrap();
            let s = s.near();
            let what = format!("{big} {r} {hole} {t}");
            let p = b.progress(&s, true).unwrap();
            assert!((p - least / (rho * rho)).abs() < 1e-9, "{what}: {p}");
            for arc in [false, true] {
                let below = b.progress_below(&s, arc).unwrap();
                assert!(
                    below >= least * (1.0 - 1e-12),
                    "{what} {arc}: {below} < {least}"
                );
                assert!(
                    below <= least * (1.0 + 1e-9),
                    "{what} {arc}: {below} > {least}"
                );
            }
        }
    }
}

/// A pocket's floor round whose ball is nearly as wide as the hole (row `PF2362`, the
/// geometry of #20176's stem foot at r 1.9 on a concave R2 corner): the wall's offset is a
/// tube of radius `big - r` about the axis, so the whole system's column along the wall's turn
/// is only `big - r` long. Started a turn of 0.6 rad (and of -1.1 rad) away on the wall, the
/// station's Newton still finds the closed form and it is proved: the centre
/// `(rho cos t, rho sin t, r)`, the feet below it on the floor and on the wall at `big` out.
/// (#20176 itself fails elsewhere: the pin's own solve in the edge's plane fails there too,
/// research 88 `blend-station-2 slice 1`.)
#[test]
fn a_ball_nearly_as_wide_as_the_hole_is_found_from_a_far_seed() {
    for (big, r) in [(2.0, 1.9), (2.0, 1.998), (11.1125, 11.0)] {
        let b = boss(big, r, true, Size::Constant(mm(r)), Section::Circle);
        let rho = big - r;
        for t in [0.0, 0.4, 2.5] {
            for off in [0.6, -1.1] {
                let floor = Point2::new(rho * fmath::cos(t), rho * fmath::sin(t));
                let wall = Point2::new(big * (t + off), 0.3 * r);
                let s = b.station_from(t, [floor, wall]).unwrap();
                let (c, sn) = (fmath::cos(t), fmath::sin(t));
                let want = [
                    Point3::new(rho * c, rho * sn, r),
                    Point3::new(rho * c, rho * sn, 0.0),
                    Point3::new(big * c, big * sn, r),
                ];
                let [f0, f1] = s.feet();
                for (got, want) in [s.centre(), f0, f1].into_iter().zip(want) {
                    assert!(
                        got.distance(want) < 1e-9 * big,
                        "big {big} r {r} t {t} off {off}: {got:?} vs {want:?}"
                    );
                }
                assert!(s.bound() < 1e-6 * big, "{}", s.bound());
            }
        }
    }
}
