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
use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EndStyle, InsertError, Size, WallFoot, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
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

/// The outline `p` (y, z) drawn from `x[0]` to `x[1]`.
fn prism(p: &[[f64; 2]], x: [f64; 2]) -> Brep {
    let doc = Document::default();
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
    let span = Span::new(Length::from_mm(x[0]), Length::from_mm(x[1]));
    made::extrude(&region, &frame, span, &doc).unwrap().body
}

fn of(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    boolean(a, b, op, &mut plain.cx(&doc)).unwrap().body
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

/// A pocket with two slopes, down from `y = 10` and up to `y = 50`, both its rims on the top rounded, held
/// in by a wall that leans back 20 degrees and whose edge on the top runs towards `-x` by `turn` for each
/// millimetre of `y`. The blend on that edge has a round at each end. A block 110 x 60 x 30.
#[derive(Clone, Copy, Debug)]
struct Pocket {
    falls: [f64; 2],
    foot: f64,
    turn: f64,
}

/// What is made on the wall's edge.
#[derive(Clone, Copy, Debug)]
enum Cut {
    Round(f64),
    /// The distance on the top, and the one down the wall.
    Chamfer([f64; 2]),
}

impl Pocket {
    const RIMS: [f64; 2] = [10.0, 50.0];
    const LEAN: f64 = 20.0 * core::f64::consts::PI / 180.0;

    fn body(self) -> Brep {
        let [f, g] = self.falls;
        let [a, b] = Self::RIMS;
        let low = (f * a + g * b) / (f + g);
        let x = |y: f64| 60.0 - self.turn * (y - a);
        let whole = prism(
            &[[0.0, 0.0], [60.0, 0.0], [60.0, 30.0], [0.0, 30.0]],
            [0.0, 110.0],
        );
        let room = prism(
            &[[a, 30.0], [low, 30.0 - f * (low - a)], [b, 30.0]],
            [5.0, 115.0],
        );
        // the wall's plane, over all of the room
        let doc = Document::default();
        let mm = Length::from_mm;
        let along = Vec3::new(-self.turn, 1.0, 0.0).normalized().unwrap();
        let level = Vec3::from(along).cross(Vec3::Z);
        let n = level * fmath::cos(Self::LEAN) + Vec3::Z * fmath::sin(Self::LEAN);
        let corner = Point3::new(x(a), a, 30.0);
        let at = corner + Vec3::from(along) * -200.0 + n.cross(along.into()) * -200.0;
        let frame = Frame::new(at, n, along.into()).unwrap();
        let mut plain = PlainCx::new();
        let beyond = scx_make::block(&frame, [400.0; 3].map(mm), &mut plain.cx(&doc))
            .unwrap()
            .body;
        let room = of(&room, &beyond, BooleanOp::Intersect);
        let mut body = of(&whole, &room, BooleanOp::Subtract);
        for y in Self::RIMS {
            let how = (Proofs::Sample, EndStyle::AsBefore, WallFoot::Stop);
            let rim = edge_at(&body, Point3::new(108.0, y, 30.0));
            body = blended_as(&body, rim, (self.foot, false), how).unwrap().0;
        }
        body
    }

    /// The blend's body, checked in full, and the work charged; at most `limit` of it, `stopped` before
    /// it starts.
    fn cut(
        self,
        b: &Brep,
        cut: Cut,
        proofs: Proofs,
        (limit, stopped): (u64, bool),
    ) -> Result<(Brep, u64), InsertError> {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs).with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let y = 0.5 * (Self::RIMS[0] + Self::RIMS[1]);
        let edge = edge_at(b, Point3::new(60.0 - self.turn * (y - 10.0), y, 30.0));
        let top = b.edge(edge).unwrap().fins().map(|f| f.face).find(|&f| {
            let on = b.face(f).unwrap().surface();
            matches!(on, Surface::Plane(p) if Vec3::from(p.normal(Point2::ORIGIN)).z.abs() > 0.5)
        });
        let mm = Length::from_mm;
        let (size, section) = match cut {
            Cut::Round(r) => (Size::Radius(mm(r)), Section::Circle),
            Cut::Chamfer([first, second]) => {
                let (first, second, along) = (mm(first), mm(second), top.unwrap());
                let distances = Chamfer::Distances {
                    first,
                    second,
                    along,
                };
                (Size::Chamfer(distances), Section::Chord)
            }
        };
        let ask = BlendAsk {
            edges: vec![edge],
            size,
            section,
        };
        let made = blend_with(b, &[ask], &BlendOptions::default(), &mut cx)?.done;
        let checked =
            scx_check::check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(checked.is_clean(), "{self:?} {cut:?}: {checked:?}");
        Ok((made.body, scratch.charged()))
    }

    /// What `cut` takes off: at each `y` the part of its section that lies above the slopes there.
    fn taken(self, cut: Cut) -> f64 {
        let across = fmath::hypot(1.0, self.turn);
        let (sin, cos) = (fmath::sin(Self::LEAN), fmath::cos(Self::LEAN));
        // how deep it reaches, and the section's area down to `deep` under the top
        let reach = match cut {
            Cut::Chamfer([_, b]) => b * cos,
            Cut::Round(r) => r * (1.0 - sin),
        };
        let area = |deep: f64| match cut {
            Cut::Chamfer([a, _]) => {
                let left = (1.0 - deep / reach).max(0.0);
                0.5 * a * reach * (1.0 - left * left)
            }
            // between the wall and the circle, whose centre is `r` from the top and from the wall
            Cut::Round(r) => {
                let deep = deep.min(reach);
                let (u, centre) = (r - deep, r * (sin - 1.0) / cos);
                let half = (r * r - u * u).max(0.0).sqrt();
                let quarter = 0.25 * core::f64::consts::PI * r * r;
                let disc = quarter - 0.5 * (u * half + r * r * fmath::atan2(u, half));
                0.5 * deep * deep * sin / cos - centre * deep - disc
            }
        };
        let r = self.foot;
        let side = |f: f64, length: f64| {
            let slope = fmath::atan2(f, 1.0);
            let (sin, cos) = (fmath::sin(slope), fmath::cos(slope));
            let first = -r * (1.0 - cos) / sin;
            let from = first + r * sin;
            let bend = (reach / f).clamp(from, length);
            let round = |t: f64| area(r * (1.0 - fmath::cos(t))) * r * fmath::cos(t);
            simpson(round, [0.0, slope])
                + simpson(|y| area(f * y), [from, bend])
                + simpson(|y| area(f * y), [bend, length])
        };
        let [f, g] = self.falls;
        let long = Self::RIMS[1] - Self::RIMS[0];
        across * (side(f, long * g / (f + g)) + side(g, long * f / (f + g)))
    }

    fn holds(self, cuts: &[Cut], proofs: Proofs) {
        let b = self.body();
        let (whole, faces) = (volume_of(&b), b.faces().count());
        for &cut in cuts {
            let (done, _) = self
                .cut(&b, cut, proofs, (u64::MAX, false))
                .unwrap_or_else(|e| panic!("{self:?} {cut:?}: {e}"));
            let (got, want) = (whole - volume_of(&done), self.taken(cut));
            assert!((got - want).abs() < 1e-6, "{self:?} {cut:?}: {got} {want}");
            assert_eq!(done.faces().count(), faces + 1, "{self:?} {cut:?}");
        }
    }
}

/// Two slopes, the wall turned either way: the rail that comes back over the round's edge is the one at the
/// first rim or the one at the second. Chamfers of one distance and of two, and rounds.
#[test]
fn a_blend_between_two_slopes_ends_on_both_rounds() {
    let cuts = [
        Cut::Chamfer([1.0, 1.0]),
        Cut::Chamfer([3.0, 3.0]),
        Cut::Chamfer([5.0, 5.0]),
        Cut::Chamfer([5.0, 4.0]),
        Cut::Chamfer([2.0, 5.0]),
        Cut::Round(1.0),
        Cut::Round(5.0),
    ];
    let pocket = |turn| Pocket {
        falls: [0.5, 0.6],
        foot: 0.5,
        turn,
    };
    pocket(0.77).holds(&cuts, Proofs::Sample);
    pocket(-0.77).holds(&cuts, Proofs::Sample);
    pocket(0.77).holds(&[Cut::Chamfer([5.0, 5.0])], Proofs::Prove);
}

/// Shallow slopes beside a turned wall (scx #3881): the edge between a slope and the round at its foot crosses
/// the blend's round between its rails, and once more on the round carried on past the rail on the top. The
/// second is nearer to the middle of the rails' ends, and was taken for the place where the two cuts meet.
#[test]
fn a_round_between_shallow_slopes_ends_where_the_foot_crosses_it() {
    let cuts = [0.1, 0.5, 1.0, 2.0].map(Cut::Round);
    let pocket = |turn, foot| Pocket {
        falls: [0.2, 0.2],
        foot,
        turn,
    };
    for turn in [0.4, -0.4] {
        pocket(turn, 0.5).holds(&cuts, Proofs::Sample);
        pocket(turn, 2.0).holds(&cuts, Proofs::Sample);
    }
    pocket(0.4, 0.5).holds(&[Cut::Round(0.5)], Proofs::Prove);
}

/// Chamfers far wider on the top than they are deep, beside a turned wall (scx #3881).
#[test]
fn a_wide_low_chamfer_between_slopes_ends_on_both_rounds() {
    let cuts = [[5.0, 2.0], [5.0, 1.0], [2.0, 0.8]].map(Cut::Chamfer);
    let pocket = |falls, turn| Pocket {
        falls,
        foot: 0.5,
        turn,
    };
    for turn in [0.77, -0.77] {
        pocket([0.5, 0.6], turn).holds(&cuts, Proofs::Sample);
        pocket([0.5, 0.5], turn).holds(&cuts, Proofs::Sample);
    }
    pocket([0.5, 0.5], 0.77).holds(&[Cut::Chamfer([5.0, 2.0])], Proofs::Prove);
}

/// A short budget and a stop come out as themselves, wherever the budget ends.
#[test]
fn a_short_budget_is_said_at_a_slopes_foot() {
    let pocket = Pocket {
        falls: [0.5, 0.6],
        foot: 0.5,
        turn: 0.77,
    };
    let (b, cut) = (pocket.body(), Cut::Chamfer([5.0, 5.0]));
    let at = |limit, stopped| pocket.cut(&b, cut, Proofs::Sample, (limit, stopped));
    let (_, whole) = at(u64::MAX, false).unwrap();
    // the least budget it is made with; the work charged also holds what was tried on budgets of its own
    let (mut short, mut enough) = (0, whole);
    assert!(at(enough, false).is_ok());
    while enough - short > 1 {
        let mid = short + (enough - short) / 2;
        if at(mid, false).is_ok() {
            enough = mid;
        } else {
            short = mid;
        }
    }
    for k in 0..=64 {
        let e = at(short * k / 64, false).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{k}: {e}");
    }
    let e = at(u64::MAX, true).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e}");
}

/// A block 110 x 60 x 30 with a slope from `y = 10` on its top, its start rounded or chamfered, held in by
/// a wall that leans back and stands across the slope at an angle (issues 4060 and 3880).
#[derive(Clone, Copy, Debug)]
struct Slope {
    fall: f64,
    /// The size at the start of the slope, and whether that is a chamfer.
    foot: (f64, bool),
    /// How far the wall's edge goes along x for each millimetre of y, against x.
    turn: f64,
    /// The wall's lean in degrees.
    lean: f64,
}

/// The parts of the two issues.
const BEVELLED: Slope = Slope {
    fall: 0.25,
    foot: (1.0, true),
    turn: -0.5,
    lean: 15.0,
};
const ROUNDED: Slope = Slope {
    fall: 0.3,
    foot: (0.5, false),
    turn: 0.0,
    lean: 20.0,
};

impl Slope {
    const DEEP: f64 = 60.0;
    const HIGH: f64 = 30.0;

    /// The unit direction of the wall's edge on the top, and the wall's normal, out of the material.
    fn wall(self) -> [Vec3; 2] {
        let along: Vec3 = Vec3::new(-self.turn, 1.0, 0.0).normalized().unwrap().into();
        let lean = self.lean.to_radians();
        let n = along.cross(Vec3::Z) * fmath::cos(lean) + Vec3::Z * fmath::sin(lean);
        [along, n]
    }

    fn body(self) -> Brep {
        let (deep, high) = (Self::DEEP, Self::HIGH);
        let doc = Document::default();
        let whole = prism(
            &[[0.0, 0.0], [deep, 0.0], [deep, high], [0.0, high]],
            [0.0, 110.0],
        );
        let far = deep + 5.0;
        let low = high - (far - START) * self.fall;
        let room = prism(&[[START, high], [far, low], [far, high]], [-5.0, 115.0]);
        let [along, n] = self.wall();
        let at = Point3::new(60.0, START, high) + along * -200.0 + n.cross(along) * -200.0;
        let frame = Frame::new(at, n, along).unwrap();
        let beyond = scx_make::block(
            &frame,
            [400.0; 3].map(Length::from_mm),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let room = of(&room, &beyond, BooleanOp::Intersect);
        let b = of(&whole, &room, BooleanOp::Subtract);
        let foot = edge_at(&b, Point3::new(108.0, START, high));
        let how = (Proofs::Sample, EndStyle::AsBefore, WallFoot::Stop);
        blended_as(&b, foot, self.foot, how).unwrap().0
    }

    fn picked(self, b: &Brep) -> EdgeId {
        let [along, _] = self.wall();
        let t = 15.0 / along.y;
        edge_at(b, Point3::new(60.0, START, Self::HIGH) + along * t)
    }

    /// What a blend of the wall's edge takes off: the integral over `y` of its section above the slope, or
    /// above the plane of the slope's chamfer alone where it `stops` there.
    fn taken(self, (d, flat): (f64, bool), stops: bool) -> f64 {
        let [_, n] = self.wall();
        // between the two faces, through the material
        let theta = fmath::acos(-n.z);
        let (sin, cos) = (fmath::sin(theta), fmath::cos(theta));
        let reach = if flat { d * sin } else { d * (1.0 + cos) };
        // the area of the section down to `h` under the top
        let area = |h: f64| {
            let h = h.min(reach);
            if flat {
                return d * (h - h * h / (2.0 * reach));
            }
            let across = d / fmath::tan(theta / 2.0);
            let under =
                |u: f64| 0.5 * (u * (d * d - u * u).max(0.0).sqrt() + d * d * fmath::asin(u / d));
            across * h - cos / sin * h * h / 2.0 - (under(d) - under(d - h))
        };
        let slope = fmath::atan2(self.fall, 1.0);
        let (s, c) = (fmath::sin(slope), fmath::cos(slope));
        let (r, bevel) = self.foot;
        let sum = if bevel {
            let (from, to) = (START - r, START + r * c);
            let less = r * s / (to - from);
            if stops {
                let full = (from + reach / less).min(Self::DEEP);
                simpson(|y| area(less * (y - from)), [from, full])
                    + simpson(|_| area(reach), [full, Self::DEEP])
            } else {
                simpson(|y| area(less * (y - from)), [from, to]) + self.on_slope(to, reach, area)
            }
        } else {
            let from = START - r * fmath::tan(slope / 2.0);
            let round = |t: f64| area(r * (1.0 - fmath::cos(t))) * r * fmath::cos(t);
            simpson(round, [0.0, slope]) + self.on_slope(from + r * s, reach, area)
        };
        sum * fmath::hypot(1.0, self.turn)
    }

    /// The part of [`Self::taken`] over the slope itself, from `from` on.
    fn on_slope(self, from: f64, reach: f64, area: impl Fn(f64) -> f64) -> f64 {
        let full = (START + reach / self.fall).min(Self::DEEP);
        simpson(|y| area(self.fall * (y - START)), [from, full])
            + simpson(|_| area(reach), [full, Self::DEEP])
    }

    /// Every blend of `cuts` on `b`: built, clean, as many faces each time, and the right volume taken off.
    /// A round drawn as a spline comes in two faces: the copy, and the cylinder it is read as, given back.
    fn holds(self, b: &Brep, cuts: &[(f64, bool)], (proofs, ends): (Proofs, EndStyle)) {
        let e = self.picked(b);
        let copy = !self.foot.1 && b.faces().any(|f| matches!(f.surface(), Surface::Nurbs(_)));
        let (whole, faces) = (volume_of(b), b.faces().len() + usize::from(copy));
        for &cut in cuts {
            let how = (proofs, ends, WallFoot::Stop);
            let (out, stopped) =
                blended_as(b, e, cut, how).unwrap_or_else(|e| panic!("{self:?} {cut:?}: {e}"));
            let stops = ends == EndStyle::Square && self.foot.1;
            assert_eq!(stopped, usize::from(stops), "{self:?} {cut:?}");
            let (got, want) = (whole - volume_of(&out), self.taken(cut, stops));
            assert!(
                (got - want).abs() < 1e-6,
                "{self:?} {cut:?}: {got} for {want}"
            );
            assert_eq!(out.faces().len(), faces + 1, "{self:?} {cut:?}");
        }
    }
}

/// The wall is as high as the chamfer is deep at the middle of the edge at a size a little over 6. The blend ended
/// on the slope up to there, and past it left a wedge beside the slope's chamfer, 1.03 mm3 at 6.2.
#[test]
fn a_chamfer_deeper_than_the_wall_ends_on_the_slope_past_its_chamfered_foot() {
    let sizes = [6.0, 6.2, 9.0, 12.0].map(|d| (d, true));
    for turn in [-0.5, 0.5] {
        let part = Slope { turn, ..BEVELLED };
        let b = part.body();
        part.holds(&b, &sizes, (Proofs::Sample, EndStyle::AsBefore));
        part.holds(&b, &sizes[2..3], (Proofs::Prove, EndStyle::AsBefore));
    }
}

/// One that stops square at that foot stops on the chamfer's plane, on both sides of that size.
#[test]
fn a_chamfer_deeper_than_the_wall_stops_on_the_plane_of_the_slopes_chamfer() {
    let b = BEVELLED.body();
    let sizes = [6.0, 6.2, 9.0].map(|d| (d, true));
    BEVELLED.holds(&b, &sizes, (Proofs::Sample, EndStyle::Square));
}

/// Where the slope starts with a round, chamfers from 7.97 and rounds from the size that reaches as deep were
/// refused.
#[test]
fn a_blend_deeper_than_the_wall_ends_on_the_round_at_the_slopes_foot() {
    let cuts = [
        (7.9, true),
        (7.98, true),
        (12.0, true),
        (6.0, false),
        (12.0, false),
    ];
    for turn in [0.0, -0.4, 0.4] {
        let part = Slope { turn, ..ROUNDED };
        let b = part.body();
        part.holds(&b, &cuts, (Proofs::Sample, EndStyle::AsBefore));
        part.holds(&b, &cuts[2..3], (Proofs::Prove, EndStyle::AsBefore));
        part.holds(&b, &cuts[2..3], (Proofs::Sample, EndStyle::Square));
    }
}

/// The same on spline copies of the faces.
#[test]
fn a_blend_deeper_than_the_wall_ends_on_a_slope_of_splines_too() {
    for part in [BEVELLED, ROUNDED] {
        let b = scx_bodyq::nurbs_twin(&part.body(), &[]).unwrap().body;
        part.holds(&b, &[(9.0, true)], (Proofs::Sample, EndStyle::AsBefore));
    }
}
