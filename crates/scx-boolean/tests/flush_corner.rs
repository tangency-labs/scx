// Written for solidcorex. Apache-2.0.
//! A box cut or joined into the corner of a pocket, its sides a hair off the pocket's walls: walls
//! within the resolution are one, and the corner is where the planes kept meet, by hand.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Contacts, Document, EdgeShape};
use scx_check::{Scope, check, contract};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

const ZONE: f64 = 1e-5;
/// The block's sides, and the pocket's inner corner: the pocket is open on the other three sides.
const SIZE: [f64; 3] = [10.0, 8.0, 6.0];
const CORNER: [f64; 3] = [2.0, 2.0, 3.0];

/// The place `p` of the part, as it stands.
struct Place(Frame);

impl Place {
    fn flat() -> Self {
        Self::new(Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0))
    }

    /// Turned about a slanted axis.
    fn slanted() -> Self {
        Self::new(Vec3::new(2.0, -1.0, 2.0), Vec3::new(1.0, 2.0, 0.0))
    }

    fn new(z: Vec3, x: Vec3) -> Self {
        Self(Frame::new(Point3::new(3.0, -4.0, 5.0), z, x).unwrap())
    }

    fn at(&self, p: [f64; 3]) -> Point3 {
        let f = &self.0;
        f.origin() + f.x().as_vec() * p[0] + f.y().as_vec() * p[1] + f.z().as_vec() * p[2]
    }

    fn cuboid(&self, lo: [f64; 3], hi: [f64; 3]) -> Brep {
        let f = Frame::new(self.at(lo), self.0.z().as_vec(), self.0.x().as_vec()).unwrap();
        let size = [0, 1, 2].map(|k| Length::from_mm(hi[k] - lo[k]));
        block(&f, size, &Document::default()).unwrap().body
    }

    /// `a` and `b` made one body by `op`, which passes its checks: no edge ends off its vertex past the zone.
    fn made(a: &Brep, b: &Brep, op: BooleanOp, what: &str) -> Brep {
        let doc = Document::default();
        let body = boolean(a, b, op, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        let mut plain = PlainCx::new();
        contract(&body, &mut plain.cx(&doc), Contacts::Refused)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let found = check(&body, &mut plain.cx(&doc), Scope::Full).unwrap().list;
        assert!(found.is_empty(), "{what}: {found:?}");
        body
    }

    fn pocket(&self) -> Brep {
        let tool = self.cuboid(CORNER, [11.0, 9.0, 7.0]);
        Self::made(
            &self.cuboid([0.0; 3], SIZE),
            &tool,
            BooleanOp::Subtract,
            "pocket",
        )
    }

    /// A vertex at each of `corners` to the rounding, each straight edge ending at its vertices, and
    /// the volume `by_hand`.
    fn check(&self, body: &Brep, corners: &[[f64; 3]], by_hand: f64, what: &str) {
        let tol = 1e-12;
        for &c in corners {
            let p = self.at(c);
            let near = body.vertices().map(|v| v.point().distance(p));
            let near = near.fold(f64::INFINITY, f64::min);
            assert!(
                near < tol,
                "{what}: the nearest vertex to {c:?} is {near:e} off"
            );
        }
        for e in body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("{what}: {:?} has no curve", e.id());
            };
            for (t, v) in [(interval.min(), e.start()), (interval.max(), e.end())] {
                let off = curve.point(t).distance(v.point());
                // Past the corners asked, the box's own places on one wall stay, a hair off it.
                assert!(
                    off <= ZONE,
                    "{what}: {:?} ends {off:e} off its vertex",
                    e.id()
                );
            }
        }
        let got = volume(
            body,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (got - by_hand).abs() < 1e-8,
            "{what}: volume {got}, by hand {by_hand}"
        );
    }
}

/// The offsets of one wall, in resolutions: the box past the wall, and short of it.
const OFFSETS: [f64; 7] = [0.0, 0.2, 0.6, 0.99, -0.2, -0.6, -0.99];

/// The block less the pocket.
const POCKETED: f64 = 10.0 * 8.0 * 6.0 - 8.0 * 6.0 * 3.0;

/// The box goes 2 deeper than the pocket, one side on its wall, over half the pocket.
fn one(place: &Place) {
    let pocket = place.pocket();
    for a in OFFSETS {
        let what = format!("one wall, {a}");
        let tool = place.cuboid([2.0 - a * ZONE, 4.0, 1.0], [11.0, 9.0, 7.0]);
        let body = Place::made(&pocket, &tool, BooleanOp::Subtract, &what);
        let corners = [[2.0, 4.0, 1.0], [2.0, 4.0, 3.0]];
        place.check(&body, &corners, POCKETED - 8.0 * 4.0 * 2.0, &what);
    }
}

/// The box goes 2 deeper over all of the pocket: two sides on its walls.
fn two(place: &Place) {
    let pocket = place.pocket();
    for a in OFFSETS {
        for b in OFFSETS {
            let what = format!("two walls, {a} {b}");
            let lo = [2.0 - a * ZONE, 2.0 - b * ZONE, 1.0];
            let tool = place.cuboid(lo, [11.0, 9.0, 7.0]);
            let body = Place::made(&pocket, &tool, BooleanOp::Subtract, &what);
            place.check(&body, &[[2.0, 2.0, 1.0]], POCKETED - 8.0 * 6.0 * 2.0, &what);
        }
    }
}

/// A box of 3 stood into the pocket's corner: three sides on its walls and floor.
fn three(place: &Place) {
    let pocket = place.pocket();
    for a in OFFSETS {
        for b in OFFSETS {
            for c in OFFSETS {
                let what = format!("two walls and the floor, {a} {b} {c}");
                let lo = [2.0 - a * ZONE, 2.0 - b * ZONE, 3.0 - c * ZONE];
                let tool = place.cuboid(lo, [5.0, 5.0, 6.0 - 1.0]);
                let body = Place::made(&pocket, &tool, BooleanOp::Union, &what);
                let corners = [[2.0, 2.0, 5.0], [2.0, 5.0, 3.0], [5.0, 2.0, 3.0]];
                place.check(&body, &corners, POCKETED + 3.0 * 3.0 * 2.0, &what);
            }
        }
    }
}

#[test]
fn a_box_with_one_side_on_a_wall_ends_on_the_wall() {
    one(&Place::flat());
    one(&Place::slanted());
}

/// The corner of the two walls is `sqrt(2)` of an offset from the box's own.
#[test]
fn a_box_with_two_sides_on_walls_has_its_corner_where_the_walls_meet() {
    two(&Place::flat());
    two(&Place::slanted());
}

#[test]
fn a_box_with_three_sides_on_walls_has_its_corners_where_the_walls_meet() {
    three(&Place::flat());
    three(&Place::slanted());
}

/// Three resolutions apart the walls are two: a ledge that wide is left.
#[test]
fn a_box_past_the_resolution_keeps_its_own_corner() {
    let place = Place::flat();
    let off = 3.0 * ZONE;
    let tool = place.cuboid([2.0 + off, 2.0 + off, 1.0], [11.0, 9.0, 7.0]);
    let body = Place::made(&place.pocket(), &tool, BooleanOp::Subtract, "a ledge");
    let cut = (8.0 - off) * (6.0 - off) * 2.0;
    place.check(
        &body,
        &[[2.0 + off, 2.0 + off, 1.0]],
        POCKETED - cut,
        "a ledge",
    );
}
