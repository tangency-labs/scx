// Written for solidcorex. Apache-2.0.
//! A chamfer that ends on the round at a slope's foot (scx #3699). A block 110 x 40 x 20 with a slope from
//! `y = 10` on its top, held in at one end by a wall that leans across it. The slope's edge on the top, and
//! the one on the front, are rounded; then the wall's own edge on the top, or on the front, is chamfered.
//! One rail of the chamfer ends on that round, which is tangent to the face the rail runs on. The rail's trace
//! goes further past the edge the larger the chamfer is, and from one size on it came to the far side of its
//! face, 11 mm past the end: that was read as where the rail leaves, and the chamfer was refused.
//!
//! The volumes are integrals over slices at one `y`, made apart from the kernel. The slope is as deep under
//! the top as `depth(y)` says, at every `x`. A slice of the chamfer on the top is a triangle, of the one on
//! the front a strip between two parallel lines; what lies above the slope is taken off.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use crate::past_first_blend::{blended_as, volume_of};
use scx_blend::{EndStyle, WallFoot};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Proofs};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The block's depth and height, and where the slope starts.
const DEEP: f64 = 40.0;
const HIGH: f64 = 20.0;
const START: f64 = 10.0;

/// The slope of 30 degrees.
const THIRTY: f64 = 0.577_350_269_189_625_7;

/// A part: the slope's fall for each millimetre, the radius at its foot, and whether the wall's edge
/// on the front is the one chamfered, not the one on the top.
#[derive(Clone, Copy, Debug)]
struct Part {
    fall: f64,
    foot: f64,
    front: bool,
}

/// Where the wall meets the start of the slope.
const CORNER: Point3 = Point3::new(78.0, START, HIGH);

impl Part {
    /// The leaning wall's normal, out of the slope's room.
    fn wall(self) -> Vec3 {
        let far = Vec3::new(0.0, 35.0, -35.0 * self.fall);
        far.cross(Vec3::new(-27.0, 35.0, 0.0))
            .normalized()
            .unwrap()
            .into()
    }

    /// The block less the slope, its two edges rounded.
    fn body(self) -> Brep {
        let doc = Document::default();
        let mm = Length::from_mm;
        let prism = |p: &[[f64; 2]], x: [f64; 2]| {
            let q = |i: usize| {
                p.iter()
                    .cycle()
                    .nth(i)
                    .map(|q| Point2::new(q[0], q[1]))
                    .unwrap()
            };
            let sides = (0..p.len())
                .map(|i| Segment::line(q(i), q(i + 1)))
                .collect();
            let region = Region::new(sides, vec![], doc.resolution()).unwrap();
            let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
            made::extrude(&region, &frame, Span::new(mm(x[0]), mm(x[1])), &doc)
                .unwrap()
                .body
        };
        let of = |a: &Brep, b: &Brep, op| {
            let mut plain = PlainCx::new();
            boolean(a, b, op, &mut plain.cx(&doc)).unwrap().body
        };
        let whole = prism(
            &[[0.0, 0.0], [DEEP, 0.0], [DEEP, HIGH], [0.0, HIGH]],
            [0.0, 110.0],
        );
        let low = HIGH - 35.0 * self.fall;
        let room = prism(&[[START, HIGH], [45.0, low], [45.0, HIGH]], [40.0, 118.0]);
        let n = self.wall();
        let side = n.cross(Vec3::Z).normalized().unwrap();
        let up = n.cross(side.into());
        let at = CORNER + Vec3::from(side) * -200.0 + up * -200.0;
        let frame = Frame::new(at, n, side.into()).unwrap();
        let mut plain = PlainCx::new();
        let beyond = scx_make::block(&frame, [400.0; 3].map(mm), &mut plain.cx(&doc))
            .unwrap()
            .body;
        let room = of(&room, &beyond, BooleanOp::Intersect);
        let mut b = of(&whole, &room, BooleanOp::Subtract);
        for y in [START, DEEP] {
            let z = HIGH - (y - START) * self.fall;
            let foot = edge_at(&b, Point3::new(95.0, y, z));
            let how = (Proofs::Sample, EndStyle::AsBefore, WallFoot::Stop);
            b = blended_as(&b, foot, (self.foot, false), how).unwrap().0;
        }
        b
    }

    /// The wall's edge that is chamfered.
    fn picked(self, b: &Brep) -> EdgeId {
        let n = self.wall();
        let q = if self.front {
            Point3::new(75.0, DEEP, HIGH - (n.x * -3.0 + n.y * 30.0) / n.z)
        } else {
            Point3::new(78.0 - 27.0 * 6.0 / 35.0, 16.0, HIGH)
        };
        edge_at(b, q)
    }

    /// What a chamfer of `d` takes off: the integral of its slices.
    fn taken(self, d: f64) -> f64 {
        let (n, r, fall) = (self.wall(), self.foot, self.fall);
        let slope = fmath::atan2(fall, 1.0);
        let (sin, cos) = (fmath::sin(slope), fmath::cos(slope));
        // the two rounds' centres: the first below the top, the second inside the front
        let first = START - r * (1.0 - cos) / sin;
        let last = DEEP - r;
        let down = fall * (last - START) + r / cos;
        // one slice at `y`, the slope there `deep` under the top
        let (reach, wide, flat, tall) = (
            d * (1.0 - n.y * n.y).sqrt(),
            d * fmath::hypot(n.x, n.z) / n.x.abs(),
            d * fmath::hypot(n.x, n.y) / n.x.abs(),
            d * fmath::hypot(n.x, n.y),
        );
        let slice = |y: f64, deep: f64| {
            if self.front {
                wide * (1.0 - (DEEP - y) / reach).max(0.0) * deep
            } else {
                let left = (1.0 - deep / tall).max(0.0);
                0.5 * flat * tall * (1.0 - left * left)
            }
        };
        let (from, to) = (first + r * sin, last + r * sin);
        let bend = if self.front {
            DEEP - reach
        } else {
            START + tall / fall
        };
        let bend = bend.clamp(from, to);
        let straight = |y: f64| slice(y, fall * (y - START));
        let round = |t: f64| slice(first + r * fmath::sin(t), r * (1.0 - fmath::cos(t)));
        let end = |t: f64| slice(last + r * fmath::sin(t), down - r * fmath::cos(t));
        simpson(|t| round(t) * r * fmath::cos(t), [0.0, slope])
            + simpson(straight, [from, bend])
            + simpson(straight, [bend, to])
            + simpson(
                |t| end(t) * r * fmath::cos(t),
                [slope, core::f64::consts::FRAC_PI_2],
            )
    }

    /// Chamfers of each size: built, clean, one face more, and the right volume taken off.
    fn holds(self, sizes: &[f64], proofs: Proofs) {
        let b = self.body();
        let (whole, faces) = (volume_of(&b), b.faces().count());
        for &d in sizes {
            let how = (proofs, EndStyle::AsBefore, WallFoot::Stop);
            let (done, _) = blended_as(&b, self.picked(&b), (d, true), how)
                .unwrap_or_else(|e| panic!("{self:?} {d}: {e}"));
            let (got, want) = (whole - volume_of(&done), self.taken(d));
            assert!((got - want).abs() < 1e-7, "{self:?} {d}: {got} {want}");
            assert_eq!(done.faces().count(), faces + 1, "{self:?} {d}");
        }
    }
}

/// The one edge that `p` lies on.
fn edge_at(b: &Brep, p: Point3) -> EdgeId {
    let on = |e: &scx_brep::Edge<'_>| {
        let [s, t] = e.ends().map(|v| b.vertex(v).unwrap().point());
        let along = t - s;
        let k = (p - s).dot(along) / along.dot(along);
        (0.0..=1.0).contains(&k) && (s + along * k - p).length() < 1e-6
    };
    let found: Vec<EdgeId> = b.edges().filter(on).map(scx_brep::Edge::id).collect();
    let [only] = found[..] else {
        panic!("{} edges at {p:?}", found.len())
    };
    only
}

fn simpson(f: impl Fn(f64) -> f64, [a, b]: [f64; 2]) -> f64 {
    const N: u32 = 2000;
    let step = (b - a) / f64::from(N);
    let sum: f64 = (0..=N)
        .map(|i| {
            let weight = match i {
                0 | N => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * f(a + f64::from(i) * step)
        })
        .sum();
    sum * step / 3.0
}

/// On the top edge, on both sides of the size from which the trace comes to the block's far side.
#[test]
fn a_chamfer_past_a_slopes_foot_is_built_at_every_size() {
    let top = |fall, foot| Part {
        fall,
        foot,
        front: false,
    };
    top(0.15, 1.0).holds(&[1.13, 1.14, 2.5], Proofs::Sample);
    top(0.2, 0.5).holds(&[1.39, 1.4, 3.0], Proofs::Sample);
    top(0.3, 0.5).holds(&[0.5, 1.77, 1.78, 3.0, 5.0], Proofs::Sample);
    top(0.4, 0.5).holds(&[2.04, 2.05, 3.5], Proofs::Sample);
    top(THIRTY, 0.5).holds(&[1.0, 2.5, 5.0], Proofs::Sample);
}

/// On the front edge: 0.82 to 1.91 and from 3 on were refused, 1.92 to 2.8 built.
#[test]
fn a_chamfer_down_the_front_past_the_foot_is_built_at_every_size() {
    let front = |fall| Part {
        fall,
        foot: 0.5,
        front: true,
    };
    let sizes = [0.5, 0.81, 0.82, 1.5, 1.91, 1.92, 2.8, 3.0, 4.0, 5.0];
    front(THIRTY).holds(&sizes, Proofs::Sample);
    front(0.3).holds(&[1.5, 4.0, 5.0], Proofs::Sample);
}

/// Under Prove as in Sample.
#[test]
fn a_chamfer_past_a_slopes_foot_is_built_under_prove_too() {
    let part = |fall, front| Part {
        fall,
        foot: 0.5,
        front,
    };
    part(0.3, false).holds(&[1.77, 1.78, 3.0], Proofs::Prove);
    part(THIRTY, true).holds(&[0.81, 0.82, 1.0], Proofs::Prove);
}
