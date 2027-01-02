// Written for solidcorex. Apache-2.0.
//! What [`Beside::bent_off`] leaves of a point's height within a reach, held against a dense sampling of the
//! wall there (#4242): never more than is left, and most of it where much is left.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::TAU;

use scx_num::fmath::{cos, hypot, sin, tan};
use scx_num::frame::{Frame, Sense};
use scx_surface::{Cone, Cylinder, Plane, Sphere, Torus};

use super::*;

/// Numbers in `[0, 1)`, the same ones every run.
struct Dice(u64);

impl Dice {
    fn roll(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn between(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.roll()
    }

    /// As far over the size `h` as under it, in ratio.
    fn about(&mut self, h: f64) -> f64 {
        h * fmath::exp2(self.between(-3.3, 3.3))
    }
}

/// A surface in its own axes: z its axis, with a place on it and the outward normal there.
#[derive(Debug, Clone, Copy)]
enum Kind {
    Plane,
    Cylinder(f64),
    Ball(f64),
    Ring(f64, f64),
    Cone(f64, f64),
}

impl Kind {
    /// One of the kinds, its least radius between 1 and 2.
    fn any(d: &mut Dice) -> Self {
        let r = d.between(1.0, 2.0);
        match (d.roll() * 5.0) as u8 {
            0 => Self::Plane,
            1 => Self::Cylinder(r),
            2 => Self::Ball(r),
            3 => Self::Ring(r + d.between(1.0, 3.0), r),
            _ => Self::Cone(r, d.between(0.1, 1.2)),
        }
    }

    /// A place in the half-plane `y = 0`, with the normal there.
    fn place(self, d: &mut Dice) -> (Point3, Vec3) {
        let v = d.between(0.0, TAU);
        let (c, s) = (cos(v), sin(v));
        match self {
            Self::Plane => (Point3::ORIGIN, Vec3::Z),
            Self::Cylinder(r) => (Point3::new(r, 0.0, 0.0), Vec3::X),
            Self::Ball(r) => (Point3::new(r * c, 0.0, r * s), Vec3::new(c, 0.0, s)),
            Self::Ring(big, r) => (Point3::new(big + r * c, 0.0, r * s), Vec3::new(c, 0.0, s)),
            Self::Cone(r, a) => (Point3::new(r, 0.0, 0.0), Vec3::new(cos(a), 0.0, -sin(a))),
        }
    }

    /// The distance of `p` from the surface, in its own axes, more than nothing outside.
    fn off(self, p: Point3) -> f64 {
        let rho = hypot(p.x, p.y);
        match self {
            Self::Plane => p.z,
            Self::Cylinder(r) => rho - r,
            Self::Ball(r) => hypot(rho, p.z) - r,
            Self::Ring(big, r) => hypot(rho - big, p.z) - r,
            Self::Cone(r, a) => (rho - r - p.z * tan(a)) * cos(a),
        }
    }
}

/// A surface put somewhere, with what it is in its own axes.
struct Put {
    kind: Kind,
    frame: Frame,
    on: Surface,
}

impl Put {
    /// A surface of `kind` through `at` with the normal `n` there, its own axes turned about `n` by a throw.
    fn at(kind: Kind, at: Point3, n: Vec3, d: &mut Dice) -> Self {
        let (q, m) = kind.place(d);
        // the surface's own triad at the place: the normal, the y axis and their cross
        let (own, w) = ([m, Vec3::Y, m.cross(Vec3::Y)], d.between(0.0, TAU));
        let x = n.normalized().unwrap().any_perp().as_vec();
        let t = x * cos(w) + n.cross(x) * sin(w);
        let to = [n, t, n.cross(t)];
        let turn = |v: Vec3| to[0] * own[0].dot(v) + to[1] * own[1].dot(v) + to[2] * own[2].dot(v);
        let origin = at - turn(q - Point3::ORIGIN);
        let frame = Frame::new(origin, turn(Vec3::Z), turn(Vec3::X)).unwrap();
        let mm = Length::from_mm;
        let sense = if d.roll() < 0.5 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        let on = match kind {
            Kind::Plane => Surface::Plane(Plane::new(frame)),
            Kind::Cylinder(r) => Surface::Cylinder(Cylinder::new(frame, mm(r), sense).unwrap()),
            Kind::Ball(r) => Surface::Sphere(Sphere::new(frame, mm(r), sense).unwrap()),
            Kind::Ring(big, r) => Surface::Torus(Torus::new(frame, mm(big), mm(r), sense).unwrap()),
            // a turned cone runs down its axis
            Kind::Cone(r, a) => {
                Surface::Cone(Cone::new(frame, mm(r), a * sense.sign(), sense).unwrap())
            }
        };
        Self { kind, frame, on }
    }

    fn off(&self, p: Point3) -> f64 {
        let w = p - self.frame.origin();
        let z = self.frame.z().as_vec();
        let x = self.frame.x().as_vec();
        self.kind
            .off(Point3::new(w.dot(x), w.dot(z.cross(x)), w.dot(z)))
    }

    /// `p` put on the surface, along its gradient.
    fn onto(&self, mut p: Point3) -> Point3 {
        let h = 1e-5;
        for _ in 0..4 {
            let d = |v: Vec3| (self.off(p + v * h) - self.off(p - v * h)) / (2.0 * h);
            let g = Vec3::new(d(Vec3::X), d(Vec3::Y), d(Vec3::Z));
            p = p - g * self.off(p);
        }
        p
    }
}

/// The least size of the height over `other` of the points of `wall` within `reach` of `p`, nothing where it
/// changes sign.
fn least(wall: &Put, other: &Put, p: Point3, n: Vec3, reach: f64) -> f64 {
    let x = n.normalized().unwrap().any_perp().as_vec();
    let y = n.cross(x);
    let side = other.off(p).signum();
    let mut low = f64::INFINITY;
    for i in 0..=12 {
        for k in 0..72 {
            let (r, a) = (reach * f64::from(i) / 12.0, TAU * f64::from(k) / 72.0);
            let w = wall.onto(p + x * (r * cos(a)) + y * (r * sin(a)));
            low = low.min(side * other.off(w));
        }
    }
    low.max(0.0)
}

/// A point of a wall a height over another surface, both of any kind and as large as the unit, the
/// two at a slight angle: the tilt, the bends and the height are of one size within the reach. What is
/// said to be left is at most what a sampling finds, by rounding, at a reach where the third order is
/// plain; where the bends' directions leave half the height, it is told off in nearly all.
#[test]
fn what_is_left_of_a_height_is_never_more_than_is_there() {
    let mut d = Dice(0x4242_1234_5678_9ABC);
    let (mut told, mut much) = (0, 0);
    for _ in 0..4000 {
        let reach = d.between(5e-4, 5e-3);
        let n = Vec3::new(
            d.between(-1.0, 1.0),
            d.between(-1.0, 1.0),
            d.between(0.1, 1.0),
        )
        .normalized()
        .unwrap()
        .as_vec();
        let p = Point3::new(d.between(-2.0, 2.0), 1.0, -0.5);
        let (one, two) = (Kind::any(&mut d), Kind::any(&mut d));
        let wall = Put::at(one, p, n, &mut d);
        let h = d.about(reach * reach) * if d.roll() < 0.5 { 1.0 } else { -1.0 };
        let way = n.normalized().unwrap().any_perp().as_vec();
        let a = d.between(0.0, TAU);
        let way = way * cos(a) + n.cross(way) * sin(a);
        let tilt = d.about(reach / 3.0);
        let flip = if d.roll() < 0.5 { 1.0 } else { -1.0 };
        let m = (n * cos(tilt) + way * sin(tilt)) * flip;
        let other = Put::at(two, p - m * h, m, &mut d);
        let beside = Beside::of(
            &wall.on,
            &other.on,
            p,
            0.0,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let left = beside.bent_off(reach).unwrap();
        let found = least(&wall, &other, p, n, reach);
        assert!(
            left <= found * (1.0 + 2.0 * tilt) + 1e-14,
            "{one:?} {two:?} reach {reach:e} height {h:e} tilt {tilt:e}: {left:e} of {found:e}"
        );
        if found > 0.5 * h.abs() {
            much += 1;
            told += usize::from(left > 0.0);
        }
    }
    assert!(much > 500 && told * 100 > much * 95, "{told} of {much}");
}
