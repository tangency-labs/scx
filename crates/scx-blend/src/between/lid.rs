// Written for solidcorex. Apache-2.0.
//! An end of the filling that is not flat and square to the walls' axes: a slanting plane, a
//! ball, a cone or a cylinder across.
//!
//! However the walls end, the rounds between them are the same cylinders, so such an end is
//! only a cut: the filling is made past it and cut by the one surface that closes it. A
//! [`Lid`] is that surface, read as its height over the seat's plane. A line along the axes
//! meets a plane once and a quadric at the two roots of a quadratic; over the whole
//! [`Ground`] a lid is one root, which keeps the walls' ends graphs over their circles.
//!
//! **Which surface closes an end** ([`closing`]). The filling runs as far as both walls stand,
//! so it ends on the surface one wall ends on, carried on over the gap, where the other wall
//! ends on the same surface or goes on past it. Two surfaces that cross in the gap would leave
//! a crease nothing asked for; that is refused with the wall's edge and the face across it.
//!
//! **Two ends that meet.** Inside the section the filling is then pierced: under a dish that goes
//! through the floor the floor shows in a ring, and what is added is the material between the
//! two. Where they come together on the outline a round, or a wall, is parted, or nearly. This
//! builder names one face for each round, the walls it made and two ends, and refuses a filling
//! it can't show to have those: once it is cut, or where the wall's own end is read. That says
//! nothing of whether such a solid exists.
//!
//! **What a comparison holds for.** Heights are compared to a zone, so a [`Form`] encloses the
//! surface as it is stored: its place in the seat is worked out in intervals, and a surface
//! stored so far away that they grow wider than the zone leaves the comparison open, which is
//! refused. The bound is one, on the whole difference, over the filling's section: the part of
//! an end the answer relies on.

use core::f64::consts::{PI, TAU};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId};
use scx_make::block;
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::jet::Jet2;
use scx_num::ring::Ring;
use scx_num::trig::Trig;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::BetweenError;
use super::profile::Free;
use super::section::{Ball, Shape};
use super::wall::{Read, Rim, Seat, Strip, between, enclosed, material, turn};
use crate::asked_rail::ivl_dot;

/// The least share of its length a plane's normal has along the axes, and a quadric's leading
/// coefficient there: below it the surface runs along the walls rather than across them.
const LEAST_RISE: f64 = 1e-3;

/// How near a search tells a height, in zones: far below what any end is compared at.
const FINE: f64 = 1e-4;

/// The boxes a search reads before it leaves a comparison open. One that is not within a
/// rounding of its bound takes some tens.
const MOST_READ: usize = 1 << 13;

/// The share a frame's directions, and the sine and cosine a surface is drawn with, may be off
/// a unit each, twice over: a stored radius is one to this.
const OFF_UNIT: f64 = 1e-15;

/// A number that takes an enclosed coefficient: its middle, or all of it.
trait Coefficient: Trig {
    fn of(c: Ivl) -> Self;
}

impl Coefficient for f64 {
    fn of(c: Ivl) -> Self {
        c.mid()
    }
}

impl Coefficient for Ivl {
    fn of(c: Ivl) -> Self {
        c
    }
}

impl Coefficient for Jet2 {
    fn of(c: Ivl) -> Self {
        Self::lift_ivl(c)
    }
}

/// What the searches spend, and what ends them.
pub(super) struct Work<'a> {
    pub(super) budget: &'a mut Budget,
    pub(super) stop: &'a Stop,
}

impl Work<'_> {
    fn read(&mut self, boxes: usize) -> Result<(), BetweenError> {
        self.pay(boxes as u64)
    }

    /// Looks at the stop, then charges `units`: before what they pay for.
    pub(super) fn pay(&mut self, units: u64) -> Result<(), BetweenError> {
        self.stop.check()?;
        self.budget.charge(units).map_err(BetweenError::Exhausted)
    }

    /// The faces of `body` in the order of their ids. The slots of its table are paid for a block
    /// at a time, before they are read: one a deleted face left empty is read as any other, and a
    /// body may hold many more of them than faces.
    pub(super) fn faces(&mut self, body: &Brep) -> Result<Vec<FaceId>, BetweenError> {
        let mut out = Vec::new();
        self.slots(body.face_slots(), |i| {
            out.extend(body.face(FaceId::from_raw(i)).map(scx_brep::Face::id));
        })?;
        Ok(out)
    }

    /// The edges of `body`, read and paid for as [`Self::faces`] are.
    pub(super) fn edges(&mut self, body: &Brep) -> Result<Vec<EdgeId>, BetweenError> {
        let mut out = Vec::new();
        self.slots(body.edge_slots(), |i| {
            out.extend(body.edge(EdgeId::from_raw(i)).map(scx_brep::Edge::id));
        })?;
        Ok(out)
    }

    /// `read` for each of the slots below `end`, a block paid for before its first is read.
    fn slots(&mut self, end: usize, mut read: impl FnMut(u32)) -> Result<(), BetweenError> {
        /// The most slots read on one payment.
        const BLOCK: u32 = 256;
        let end = u32::try_from(end).unwrap_or(u32::MAX);
        let mut from = 0;
        while from < end {
            let to = end.min(from.saturating_add(BLOCK));
            self.pay(u64::from(to - from))?;
            (from..to).for_each(&mut read);
            from = to;
        }
        Ok(())
    }
}

/// How far a search for a least value goes.
#[derive(Clone, Copy)]
enum Until {
    /// The least is known within this, or as near as `f` itself is enclosed.
    Within(f64),
    /// The least is known to lie above this, or a value is known to lie below it.
    Told(f64),
}

/// Whether `[least, some]`, the bounds [`Until::Told`] of `bar` leaves, tell that every value
/// lies above it. `false` also where that is left open: each caller then refuses the end.
fn above([least, _]: [f64; 2], bar: f64) -> bool {
    least > bar
}

/// A piece of the filling's outline: an arc, counter-clockwise about its centre, or the straight
/// piece on a flat wall.
#[derive(Debug, Clone, Copy)]
pub(super) enum Arc {
    /// An arc of a circle.
    Round {
        centre: Point2,
        radius: f64,
        /// Where it starts about the centre, and how far it turns.
        span: [f64; 2],
    },
    /// A straight piece from a point along a unit direction.
    Straight {
        from: Point2,
        along: Vec2,
        length: f64,
    },
}

impl Arc {
    fn of_strip(strip: &Strip) -> Self {
        let [start, over] = strip.span();
        match strip.shape {
            Shape::Round(radius) => Self::Round {
                centre: strip.centre,
                radius,
                span: [start, over],
            },
            Shape::Flat => Self::Straight {
                from: strip.centre + Vec2::new(0.0, start),
                along: Vec2::new(0.0, 1.0),
                length: over,
            },
        }
    }

    /// The free side beside `ball`: its arc, or the chord. A curve between the feet stands there as
    /// its chord: it lies on the filling's side of that, and an end that is not square is refused
    /// beside it.
    fn of_free(ball: &Ball, free: &Free) -> Option<Self> {
        let [from, to] = ball.feet;
        if matches!(free, Free::Arc) {
            return Some(Self::of_ball(ball));
        }
        let (length, along) = (to - from).length_and_unit()?;
        Some(Self::Straight {
            from,
            along: along.as_vec(),
            length,
        })
    }

    /// The part of `ball` between its feet that faces the gap: the shorter arc.
    fn of_ball(ball: &Ball) -> Self {
        let [a, b] = ball.feet.map(|f| {
            let d = f - ball.centre;
            fmath::atan2(d.y, d.x)
        });
        let there = turn(a, b);
        Self::Round {
            centre: ball.centre,
            radius: ball.radius,
            span: if there <= PI {
                [a, there]
            } else {
                [b, TAU - there]
            },
        }
    }

    /// How far it goes: the angle it turns, or its length.
    const fn over(&self) -> f64 {
        match self {
            Self::Round { span, .. } => span[1],
            Self::Straight { length, .. } => *length,
        }
    }

    /// Bounds of the least value of `f` along the arc: a number no value of it is below, and
    /// one some value of it is not above. The arc is halved where it is not told yet; each part
    /// is bounded by its two ends where `f` only rises or falls over it, and by its second-order
    /// expansion otherwise. The first is below every number where `f` has no value somewhere.
    fn least(
        &self,
        f: &dyn Fn([Jet2; 2]) -> Jet2,
        until: Until,
        work: &mut Work<'_>,
    ) -> Result<[f64; 2], BetweenError> {
        let over = self.over();
        let at = |t: Ivl| match *self {
            Self::Round {
                centre,
                radius,
                span: [start, _],
            } => {
                let (sin, cos) = Jet2::variable(Ivl::from(start) + t).sin_cos();
                let [x, y, r] = [centre.x, centre.y, radius].map(Jet2::lift);
                f([x + r * cos, y + r * sin])
            }
            Self::Straight { from, along, .. } => {
                let t = Jet2::variable(t);
                f([[from.x, along.x], [from.y, along.y]]
                    .map(|[from, along]| Jet2::lift(from) + Jet2::lift(along) * t))
            }
        };
        let (mut least, mut some) = (f64::INFINITY, f64::INFINITY);
        // the widest value at one place: no halving tells the least nearer than that
        let mut wide = 0.0_f64;
        let (mut open, mut read) = (vec![[0.0, over]], 0);
        while !open.is_empty() {
            work.read(open.len())?;
            read += open.len();
            let mut left = Vec::new();
            for [a, b] in open {
                let mid = f64::midpoint(a, b);
                let [first, middle, last] = [a, mid, b].map(|t| at(Ivl::from(t)));
                let ends = [first.f, middle.f, last.f];
                if ends.iter().any(|v| !v.is_finite()) {
                    return Ok([f64::NEG_INFINITY, some]);
                }
                some = ends.iter().fold(some, |s, v| s.min(v.hi));
                wide = ends.iter().fold(wide, |w, v| w.max(v.hi - v.lo));
                // a value that is not told to lie above the bar leaves the comparison open
                if let Until::Told(bar) = until
                    && ends.iter().any(|v| v.lo <= bar)
                {
                    return Ok([f64::NEG_INFINITY, some]);
                }
                let whole = at(Ivl::new(a, b));
                let off = Ivl::new(a, b) - Ivl::from(mid);
                let low = if whole.d1.lo >= 0.0 {
                    first.f.lo
                } else if whole.d1.hi <= 0.0 {
                    last.f.lo
                } else {
                    let half = Ivl::from(0.5) * whole.d2 * off.square();
                    let second = middle.f + middle.d1 * off + half;
                    // `max` passes over what is not a number
                    whole.f.lo.max(second.lo)
                };
                left.push(([a, b], low));
            }
            let enough = match until {
                Until::Within(width) => some - width - 2.0 * wide,
                Until::Told(bar) => bar,
            };
            open = Vec::new();
            for ([a, b], low) in left {
                let mid = f64::midpoint(a, b);
                if low > enough || read >= MOST_READ || mid <= a || mid >= b {
                    least = least.min(low);
                } else {
                    open.extend([[a, mid], [mid, b]]);
                }
            }
        }
        Ok([least, some])
    }

    /// The least and the greatest value of `f` along the arc, each moved out by no more than
    /// `width`, or by no more than `f` is enclosed to.
    fn range(
        &self,
        f: &dyn Fn([Jet2; 2]) -> Jet2,
        width: f64,
        work: &mut Work<'_>,
    ) -> Result<[f64; 2], BetweenError> {
        let [least, _] = self.least(f, Until::Within(width), work)?;
        let [most, _] = self.least(&|p| -f(p), Until::Within(width), work)?;
        Ok([least, -most])
    }

    /// The point `t` past its start.
    fn at(&self, t: f64) -> Point2 {
        match self {
            Self::Round {
                centre,
                radius,
                span,
            } => {
                let angle = span[0] + t;
                *centre + Vec2::new(fmath::cos(angle), fmath::sin(angle)) * *radius
            }
            Self::Straight { from, along, .. } => *from + *along * t,
        }
    }
}

/// What the filling covers of the seat's plane.
#[derive(Debug, Clone, Copy)]
pub(super) struct Ground {
    /// A point of its section, on its edge where the walls touch: heights are compared there.
    pub(super) middle: Point2,
    /// A box round both walls, a flat one between its contacts, so round the section.
    extent: Extent2d,
    /// The four contacts: every piece of the outline bows into the section, which so lies within
    /// their hull.
    feet: [Point2; 4],
    /// The section's outline: along the two walls, and the rounds in front and behind.
    outline: [[Arc; 2]; 2],
}

impl Ground {
    pub(super) fn new(strips: &[Strip; 2], balls: &[Ball; 2], frees: &[Free; 2]) -> Option<Self> {
        let [front, behind] = balls;
        let [on_front, on_behind] = frees;
        let outline = [
            strips.each_ref().map(Arc::of_strip),
            [
                Arc::of_free(front, on_front)?,
                Arc::of_free(behind, on_behind)?,
            ],
        ];
        let corners = strips.iter().flat_map(|s| match s.shape {
            Shape::Round(radius) => {
                let r = Vec2::new(radius, radius);
                [s.centre - r, s.centre + r]
            }
            Shape::Flat => s.contacts,
        });
        let [[wall, _], _] = &outline;
        let [first, second] = strips;
        let across = behind.centre - front.centre;
        // halfway across the waist, unless that lies in a wall: beside unlike walls that nearly
        // touch the balls come nearest to each other over the lesser one
        let waist = across.length_and_unit().and_then(|(_, to)| {
            let [f, b] = [
                front.centre + to.as_vec() * front.radius,
                behind.centre - to.as_vec() * behind.radius,
            ];
            let at = f + (b - f) * 0.5;
            let free = strips.iter().all(|s| s.before(at) > 0.0);
            (free && front.faces(across) && behind.faces(-across)).then_some(at)
        });
        // beside another section than two arcs, halfway between the middles of the two
        let waist = if frees.iter().all(|f| matches!(f, Free::Arc)) {
            waist
        } else {
            let (f, b) = (on_front.middle(front), on_behind.middle(behind));
            let at = f + (b - f) * 0.5;
            strips.iter().all(|s| s.before(at) > 0.0).then_some(at)
        };
        let middle = waist.unwrap_or_else(|| {
            // out from the middle of the first wall, halfway to what is nearest
            let at = wall.at(wall.over() / 2.0);
            let free = [front, behind]
                .map(|ball| (at - ball.centre).length() - ball.radius)
                .into_iter()
                .fold(second.before(at), f64::min);
            let out = match first.shape {
                Shape::Round(radius) => (at - first.centre) * (1.0 / radius),
                Shape::Flat => Vec2::new(first.toward, 0.0),
            };
            at + out * (free.max(0.0) / 2.0)
        });
        Some(Self {
            middle,
            extent: Extent2d::hull(corners)?,
            feet: [front.feet[0], front.feet[1], behind.feet[0], behind.feet[1]],
            outline,
        })
    }

    /// A block over the ground from the height `at` to beyond `to`.
    pub(super) fn slab(
        &self,
        seat: &Seat,
        [at, to]: [f64; 2],
        cx: &mut Cx<'_>,
    ) -> Result<Brep, BetweenError> {
        let more = self.extent.max_dimension() / 8.0;
        let margin = Vec2::new(more, more);
        let (lo, size) = (
            self.extent.min() - margin,
            self.extent.size() + margin * 2.0,
        );
        let (from, to) = if at < to {
            (at, to + more)
        } else {
            (to - more, at)
        };
        let frame =
            Frame::new(seat.at(lo, from), seat.z, seat.x).ok_or(BetweenError::Definition)?;
        let size = [size.x, size.y, to - from].map(Length::from_mm);
        block(&frame, size, cx)
            .map(|b| b.body)
            .map_err(BetweenError::make)
    }

    /// The most a linear `f` is off zero over the section.
    fn most(&self, f: impl Fn([Ivl; 2]) -> Ivl) -> f64 {
        most_over(&self.feet, f)
    }

    /// The four contacts, whose hull holds the section.
    pub(super) const fn feet(&self) -> &[Point2; 4] {
        &self.feet
    }

    /// A point amid the contacts, and the ways from it to every point of a box round them.
    fn about(&self) -> (Point2, [Ivl; 2]) {
        let [a, b, c, d] = self.feet;
        let at = Point2::new((a.x + b.x + c.x + d.x) / 4.0, (a.y + b.y + c.y + d.y) / 4.0);
        let ways = [|p: Point2| p.x, |p: Point2| p.y].map(|of| {
            let way = |p| Ivl::difference(of(p), of(at));
            way(a).hull(way(b)).hull(way(c)).hull(way(d))
        });
        (at, ways)
    }

    fn arcs(&self) -> impl Iterator<Item = &Arc> {
        self.outline.iter().flatten()
    }
}

/// A quadric `|w|^2 - bend (w.axis)^2 = level`, `w` from its centre: a ball (`bend` 0), a
/// cylinder (1 for a unit axis) or a cone about its apex (`1 / cos^2` of its half-angle, `level`
/// 0), in the seat's coordinates, each number enclosed.
#[derive(Debug, Clone, Copy)]
struct Quadric {
    centre: [Ivl; 3],
    axis: [Ivl; 3],
    bend: Ivl,
    level: Ivl,
    /// The factor of the height's square, `1 - bend axis.z^2`: not zero.
    lead: Ivl,
    /// Whether this is the root whose height over the middle of both has the sign of `lead`.
    plus: bool,
}

impl Quadric {
    /// The way from the centre to `p`, in the seat's plane.
    fn off<T: Coefficient>(&self, [x, y]: [T; 2]) -> [T; 2] {
        let [a, b, _] = self.centre;
        [x - T::of(a), y - T::of(b)]
    }

    /// The middle of the two roots at `p`.
    fn middle<T: Coefficient>(&self, p: [T; 2]) -> T {
        let ([x, y], [a, b, c]) = (self.off(p), self.axis);
        let [_, _, height] = self.centre;
        T::of(height) + T::of(self.bend * c / self.lead) * (x * T::of(a) + y * T::of(b))
    }

    /// The square of the distance from the middle of the roots at `p` to either, times `lead^2`:
    /// the discriminant, a quadratic form in the offset from the centre.
    fn square<T: Coefficient>(&self, p: [T; 2]) -> T {
        let ([x, y], [a, b, _]) = (self.off(p), self.axis);
        T::of(self.lead * self.level)
            + T::of(self.bend * a.square() - self.lead) * x.sqr()
            + T::of(Ivl::from(2.0) * self.bend * a * b) * (x * y)
            + T::of(self.bend * b.square() - self.lead) * y.sqr()
    }

    /// The height of this root at `p`, no number where there is none.
    fn value<T: Coefficient>(&self, p: [T; 2]) -> T {
        let half = self.square(p).sqrt() / T::of(self.lead);
        if self.plus {
            self.middle(p) + half
        } else {
            self.middle(p) - half
        }
    }

    fn height(&self, p: Point2) -> Option<f64> {
        let p = [p.x, p.y];
        let square: f64 = self.square(p);
        let half = square.max(0.0).sqrt() / self.lead.mid();
        let half = if self.plus { half } else { -half };
        (square > 0.0 || self.one_root()).then_some(self.middle(p) + half)
    }

    /// Whether this root is the greater.
    const fn upper(&self) -> bool {
        self.plus == (self.lead.lo > 0.0)
    }

    /// Whether every line along the axes meets the surface once: a cone they run within the
    /// angle of. The other root is on its other nappe, which is no part of the surface.
    const fn one_root(&self) -> bool {
        self.lead.hi < 0.0
    }

    /// The square of the distance from the middle of the roots to either, about `p` of the seat's
    /// plane: the factors of `1, x, y, x^2, x y, y^2`.
    fn square_about(&self, p: Point2) -> [Ivl; 6] {
        let ([x, y], [a, b, _]) = (self.off([p.x, p.y].map(Ivl::from)), self.axis);
        let (two, lead2) = (Ivl::from(2.0), self.lead.square());
        let xx = (self.bend * a.square() - self.lead) / lead2;
        let xy = two * self.bend * a * b / lead2;
        let yy = (self.bend * b.square() - self.lead) / lead2;
        [
            self.level / self.lead + xx * x.square() + xy * x * y + yy * y.square(),
            two * xx * x + xy * y,
            two * yy * y + xy * x,
            xx,
            xy,
            yy,
        ]
    }

    /// The most the like root of `other` is off this one over the section of `ground`. The
    /// middles are linear. Of the distances `s` and `t` from them to the roots the squares differ
    /// by a quadratic, whose factors are small where the surfaces are alike; by no more than `n`,
    /// and then `|s - t|` is at most `n / (s + t)` and at most the root of `n`.
    fn off_by(&self, other: &Self, ground: &Ground) -> f64 {
        if self.plus != other.plus || self.upper() != other.upper() {
            return f64::INFINITY;
        }
        let middle = ground.most(|p| self.middle(p) - other.middle(p));
        let (at, [x, y]) = ground.about();
        let [one, two] = [self, other].map(|q| q.square_about(at));
        let ways = [Ivl::from(1.0), x, y, x.square(), x * y, y.square()];
        let mut squares = Ivl::from(0.0);
        for ((a, b), way) in one.into_iter().zip(two).zip(ways) {
            squares = squares + (a - b) * way;
        }
        let [a, b, c, d, e, f] = one;
        let least = a + b * x + c * y + d * x.square() + e * x * y + f * y.square();
        let n = Ivl::from(squares.mag());
        let root = n.sqrt().hi;
        // the least `s`, and the least `t` beside it
        let (s2, t2) = (least.lo.max(0.0), (least - n).lo.max(0.0));
        let both = Ivl::from(s2).sqrt() + Ivl::from(t2).sqrt();
        let apart = if both.lo > 0.0 { (n / both).hi } else { root };
        (Ivl::from(middle) + Ivl::from(apart.min(root))).hi
    }

    /// Whether `p`, a point of the surface known to `give` along each axis of the space, is
    /// proved on this root; `None` where it is not told which root it is on.
    fn holds_point(&self, seat: &Seat, (p, give): (Point3, f64)) -> Option<bool> {
        let grown = Ivl::new(-give, give);
        let to = between(seat.origin, p).map(|c| c + grown);
        let [x, y, z] = seat.axes().map(|axis| ivl_dot(&to, &axis));
        let over = (z - self.middle([x, y])) * self.lead;
        (over.mig() > 0.0).then_some((over.lo > 0.0) == self.plus)
    }

    /// The least and greatest middle of the roots over the section of `ground`, and of the
    /// distance from it to either; `None` where a line along the axes there misses the quadric.
    /// The surface may end short of the section elsewhere: only the filling is cut by it.
    fn spread(
        &self,
        ground: &Ground,
        fine: f64,
        work: &mut Work<'_>,
    ) -> Result<Option<[[f64; 2]; 2]>, BetweenError> {
        // the middle is linear, so least and greatest on the outline; and so is the discriminant,
        // a quadratic form, or at its centre, taken in wherever that may be in the section
        let size = ground.extent.max_dimension();
        let far = size * size + self.level.mag();
        let mut middle = [f64::INFINITY, f64::NEG_INFINITY];
        let [mut least, mut most] = middle;
        for arc in ground.arcs() {
            let [l, h] = arc.range(&|p| self.middle(p), fine, work)?;
            middle = [middle[0].min(l), middle[1].max(h)];
            let [l, h] = arc.range(&|p| self.square(p), far * 1e-9, work)?;
            (least, most) = (least.min(l), most.max(h));
        }
        let [x, y, _] = self.centre;
        let near = (x.hi - x.lo).max(y.hi - y.lo);
        if (ground.extent).contains_point(Point2::new(x.mid(), y.mid()), near) {
            let there = self.lead * self.level;
            (least, most) = (least.min(there.lo), most.max(there.hi));
        }
        let covers = (least > 0.0 || self.one_root()) && most.is_finite();
        Ok(covers.then(|| {
            [
                middle,
                [least, most].map(|s| s.max(0.0).sqrt() / self.lead.mig()),
            ]
        }))
    }
}

/// A lid's height over the seat's plane, enclosed.
#[derive(Debug, Clone, Copy)]
enum Form {
    /// `at + slope . p`.
    Flat { at: Ivl, slope: [Ivl; 2] },
    /// A root of a quadric.
    Round(Quadric),
}

/// `v . (to - from)`, enclosed to the last bit: far from the origin the products are large and
/// nearly cancel.
pub(super) fn along(v: Vec3, from: Point3, to: Point3) -> Ivl {
    let by = |v: f64, from: f64, to: f64| Expansion::of(v).mul(&Expansion::difference(to, from));
    by(v.x, from.x, to.x)
        .add(&by(v.y, from.y, to.y))
        .add(&by(v.z, from.z, to.z))
        .enclosure()
}

impl Form {
    /// The plane square to the axes at the height `at`.
    fn level(at: Ivl) -> Self {
        let zero = Ivl::from(0.0);
        Self::Flat {
            at,
            slope: [zero, zero],
        }
    }

    /// The height of `surface` over the plane of `seat`, a quadric's at the root the points `on`
    /// it are proved to lie on, each known to the length beside it, or without them at the root
    /// `plus`; and whether the surface's normal points up along the axes. `None` for another
    /// kind, for one that runs along the walls and where the root is not told.
    fn of(surface: &Surface, seat: &Seat, on: Option<&[(Point3, f64)]>) -> Option<(Self, bool)> {
        let axes = seat.axes();
        let here = |v: &[Ivl; 3]| axes.map(|axis| ivl_dot(v, &axis));
        let one = Ivl::from(1.0);
        let round = |r: f64| (Ivl::from(r) * (one + Ivl::new(-OFF_UNIT, OFF_UNIT))).square();
        let zero = Ivl::from(0.0);
        let (origin, axis, sense) = match surface {
            Surface::Plane(p) => {
                let n = Vec3::from(p.frame().z());
                let [x, y, z] = here(&enclosed(n));
                if z.mig() < LEAST_RISE {
                    return None;
                }
                let at = along(n, seat.origin, p.frame().origin()) / z;
                let slope = [-(x / z), -(y / z)];
                return Some((Self::Flat { at, slope }, z.lo > 0.0));
            }
            Surface::Sphere(s) => (s.frame().origin(), s.frame().z(), s.sense()),
            Surface::Cylinder(c) => (c.frame().origin(), c.frame().z(), c.sense()),
            Surface::Cone(c) => (c.frame().origin(), c.frame().z(), c.sense()),
            _ => return None,
        };
        let axis = enclosed(axis.into());
        let mut centre = here(&between(seat.origin, origin));
        let (bend, level) = match surface {
            Surface::Sphere(s) => (zero, round(s.radius().mm())),
            Surface::Cylinder(c) => (one / ivl_dot(&axis, &axis), round(c.radius().mm())),
            Surface::Cone(c) => {
                // the apex
                let back = Ivl::from(c.radius().mm()) / Ivl::from(c.slope_along_z());
                for (o, a) in centre.iter_mut().zip(here(&axis)) {
                    *o = *o - a * back;
                }
                let long = ivl_dot(&axis, &axis);
                ((one + round(c.slope()) / long) / long, zero)
            }
            _ => return None,
        };
        let axis = here(&axis);
        let [_, _, rise] = axis;
        let lead = one - bend * rise.square();
        if lead.mig() < LEAST_RISE {
            return None;
        }
        let mut quadric = Quadric {
            centre,
            axis,
            bend,
            level,
            lead,
            plus: true,
        };
        if let Some(on) = on {
            let first = quadric.holds_point(seat, *on.first()?)?;
            quadric.plus = first;
            if on
                .iter()
                .any(|&p| quadric.holds_point(seat, p) != Some(true))
            {
                return None;
            }
        }
        // away from the axis the quadric's own function rises along the walls' as its root's sign
        let up = quadric.plus == (sense == Sense::Forward);
        Some((Self::Round(quadric), up))
    }

    /// The height at `p`, enclosed where `p` is; no number where a quadric has none.
    fn value<T: Coefficient>(&self, [x, y]: [T; 2]) -> T {
        match self {
            Self::Flat {
                at,
                slope: [along, across],
            } => T::of(*at) + T::of(*along) * x + T::of(*across) * y,
            Self::Round(q) => q.value([x, y]),
        }
    }

    fn height(&self, p: Point2) -> Option<f64> {
        match self {
            Self::Flat { .. } => Some(self.value([p.x, p.y])),
            Self::Round(q) => q.height(p),
        }
    }

    /// The most `other` is off this height anywhere over the ground's section, one bound on the
    /// whole difference; infinite where it is a height of another kind.
    fn off(&self, other: &Self, ground: &Ground) -> f64 {
        match (self, other) {
            (Self::Flat { .. }, Self::Flat { .. }) => {
                ground.most(|p| self.value(p) - other.value(p))
            }
            (Self::Round(q), Self::Round(r)) => q.off_by(r, ground),
            _ => f64::INFINITY,
        }
    }

    /// Whether this height is nowhere along `arc` more than `zone` under `other`, proved.
    fn stays_over(
        &self,
        other: &Self,
        arc: &Arc,
        zone: f64,
        work: &mut Work<'_>,
    ) -> Result<bool, BetweenError> {
        let over = |p: [Jet2; 2]| self.value(p) - other.value(p);
        Ok(above(arc.least(&over, Until::Told(-zone), work)?, -zone))
    }
}

/// The most a linear `f` is off zero over the hull of `corners`.
fn most_over(corners: &[Point2; 4], f: impl Fn([Ivl; 2]) -> Ivl) -> f64 {
    let all = corners.map(|p| f([p.x, p.y].map(Ivl::from)).mag());
    all.into_iter().fold(0.0, f64::max)
}

/// Whether `face` lies on the plane square to the axes at `height`, within the resolution over
/// the hull of `corners`, which holds the filling's section there, and faces `up` along them.
pub(super) fn on_level(
    body: &Brep,
    face: FaceId,
    (height, up): (f64, bool),
    (seat, corners): (&Seat, &[Point2; 4]),
) -> bool {
    let Some((f, (front, _))) = body.face(face).zip(material(body, face)) else {
        return false;
    };
    let Some((form, normal_up)) = Form::of(f.surface(), seat, None) else {
        return false;
    };
    let level = Form::level(Ivl::from(height));
    let zone = body.resolution().zone().mm();
    let flat = matches!(form, Form::Flat { .. });
    flat && (normal_up != front) == up
        && most_over(corners, |p| level.value(p) - form.value(p)) <= zone
}

/// How far the filling is made past a lid it is cut by.
#[derive(Debug, Clone, Copy)]
pub(super) struct Past {
    /// The height the filling is made to: past the lid all over its section.
    pub(super) to: f64,
    /// Where a quadric's other root lies on the filling's side of this one: the height it comes
    /// nearest to, and one that parts the two roots, where one does.
    pub(super) other: Option<(f64, Option<f64>)>,
}

/// A surface that closes an end of the filling, from the wall that ends on it.
#[derive(Debug, Clone)]
pub(super) struct Lid {
    /// The wall's edge on it, and the face across that edge.
    pub(super) edge: EdgeId,
    pub(super) face: FaceId,
    /// The face's surface.
    pub(super) by: Surface,
    /// Whether the surface's normal points up along the axes.
    normal_up: bool,
    /// Whether the face faces up, away from its material.
    pub(super) faces_up: bool,
    form: Form,
    /// The least and greatest height along each arc of the ground's outline.
    along: [[[f64; 2]; 2]; 2],
    /// A quadric's [`Quadric::spread`].
    spread: Option<[[f64; 2]; 2]>,
}

impl Lid {
    /// The surface of `face`, across the wall's `edge` through the points `on`, as a lid; `None`
    /// where it is no plane or quadric that lies across the walls all over the section of
    /// `ground`, and where the points do not tell one root of it.
    pub(super) fn read(
        body: &Brep,
        seat: &Seat,
        ground: &Ground,
        (edge, face): (EdgeId, FaceId),
        on: &[(Point3, f64)],
        work: &mut Work<'_>,
    ) -> Result<Option<Self>, BetweenError> {
        let Some((by, (front, _))) = body.face(face).zip(material(body, face)) else {
            return Ok(None);
        };
        let by = by.surface();
        let Some((form, normal_up)) = Form::of(by, seat, Some(on)) else {
            return Ok(None);
        };
        let fine = body.resolution().zone().mm() * FINE;
        let spread = match &form {
            Form::Flat { .. } => None,
            Form::Round(q) => {
                let Some(spread) = q.spread(ground, fine, work)? else {
                    return Ok(None);
                };
                Some(spread)
            }
        };
        let mut along = [[[0.0; 2]; 2]; 2];
        for (pair, arcs) in along.iter_mut().zip(&ground.outline) {
            for (out, arc) in pair.iter_mut().zip(arcs) {
                *out = arc.range(&|p| form.value(p), fine, work)?;
            }
        }
        Ok(Some(Self {
            edge,
            face,
            by: by.clone(),
            normal_up,
            faces_up: normal_up != front,
            form,
            along,
            spread,
        }))
    }

    /// The same lid, from another wall's `edge` on the `face` across it.
    pub(super) fn at(&self, (edge, face): (EdgeId, FaceId)) -> Self {
        Self {
            edge,
            face,
            ..self.clone()
        }
    }

    /// Its height at `p`: within the ground it has one.
    pub(super) fn height(&self, p: Point2) -> f64 {
        self.form.height(p).unwrap_or(f64::NAN)
    }

    /// The least and greatest height along the round in front, or along the one `behind`.
    pub(super) const fn along_round(&self, behind: bool) -> [f64; 2] {
        let [_, [front, back]] = self.along;
        if behind { back } else { front }
    }

    /// The least and greatest height along the whole outline.
    pub(super) fn over(&self) -> [f64; 2] {
        let all = self.along.iter().flatten();
        all.fold([f64::INFINITY, f64::NEG_INFINITY], |[l, h], [a, b]| {
            [l.min(*a), h.max(*b)]
        })
    }

    /// Whether the filling, below this lid where `upper` and above it otherwise, is in front of
    /// the surface.
    pub(super) fn filling_in_front(&self, upper: bool) -> bool {
        self.normal_up != upper
    }

    /// How far to make the filling past this lid at its `upper` end or the lower one, `None`
    /// where the quadric comes back over the filling before it is all past it.
    pub(super) fn past(&self, ground: &Ground, upper: bool) -> Option<Past> {
        let over = &ground.extent;
        let margin = over.max_dimension();
        let away = if upper { 1.0 } else { -1.0 };
        let q = match &self.form {
            Form::Flat { at, slope } => {
                let (c, half) = (over.mid(), over.size() * 0.5);
                let ([x, y], at) = (slope.map(Ivl::mid), at.mid());
                let slope = Vec2::new(x, y);
                let most = slope.x.abs() * half.x + slope.y.abs() * half.y;
                let to = at + slope.x * c.x + slope.y * c.y + away * (most + margin);
                return Some(Past { to, other: None });
            }
            Form::Round(q) => q,
        };
        let [[low, high], [least, most]] = self.spread?;
        if q.one_root() {
            let to = if upper { high + most } else { low - most };
            return Some(Past {
                to: to + away * margin,
                other: None,
            });
        }
        // a height every greater root is above and every lesser one below
        let parts = (high - low < 1.9 * least).then_some((low + high) / 2.0);
        if q.upper() == upper {
            let (to, other) = if upper {
                (high + most, high - least)
            } else {
                (low - most, low + least)
            };
            Some(Past {
                to: to + away * margin,
                other: Some((other, parts)),
            })
        } else {
            parts.map(|to| Past { to, other: None })
        }
    }

    /// Whether each of the points `on` this lid's surface is proved to lie on its root: a ball
    /// that ends both ends of a wall is one surface, and an end of it says nothing of the other.
    pub(super) fn has(&self, seat: &Seat, on: &[(Point3, f64)]) -> bool {
        match &self.form {
            Form::Flat { .. } => true,
            Form::Round(q) => {
                !on.is_empty() && on.iter().all(|&p| q.holds_point(seat, p) == Some(true))
            }
        }
    }

    /// Whether `face` lies on this lid's surface, within the resolution over the ground, and
    /// faces the same way along the axes. A quadric's face is read at the lid's own root: that
    /// it is there is for [`Self::has`] to tell.
    pub(super) fn holds(
        &self,
        body: &Brep,
        face: FaceId,
        (seat, ground): (&Seat, &Ground),
    ) -> bool {
        let zone = body.resolution().zone().mm();
        let Some(f) = body.face(face) else {
            return false;
        };
        let Some((mut form, normal_up)) = Form::of(f.surface(), seat, None) else {
            return false;
        };
        // the root the lid is at; the surface's own normal is read there
        let up = match (&mut form, &self.form) {
            (Form::Round(q), Form::Round(own)) => {
                q.plus = own.plus;
                own.plus == normal_up
            }
            _ => normal_up,
        };
        let faces = material(body, face).map(|(front, _)| up != front);
        faces == Some(self.faces_up) && self.agrees((&form, Some(f.surface())), ground, zone)
    }

    /// Whether `other` has this lid's heights over the ground, within `zone`, proved. One stored
    /// surface agrees with itself, however far away it is stored.
    fn agrees(&self, (other, by): (&Form, Option<&Surface>), ground: &Ground, zone: f64) -> bool {
        let root = |form: &Form| match form {
            Form::Flat { .. } => true,
            Form::Round(q) => q.plus,
        };
        by == Some(&self.by) && root(other) == root(&self.form)
            || self.form.off(other, ground) <= zone
    }

    /// The refusal of this end.
    pub(super) const fn refused(&self) -> BetweenError {
        BetweenError::EndNotSquare {
            edge: self.edge,
            face: self.face,
        }
    }
}

/// How a face leaves a square rim of a wall, away from it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Leaves {
    /// It faces up along the axes, or down.
    Faces {
        /// Up.
        up: bool,
    },
    /// It goes on along the wall and draws in from it: a rounded rim.
    In,
}

/// How `face`, across a rim of radius `radius` about the axis through `centre` (at the rim's
/// height), leaves the rim: a ball, a cone or a ring about the same axis. `None` for any other
/// face, and for one that goes on along the wall and spreads from it.
pub(super) fn leaves(
    body: &Brep,
    face: FaceId,
    seat: &Seat,
    (centre, radius): (Point3, f64),
) -> Option<Leaves> {
    let (front, _) = material(body, face)?;
    let zone = body.resolution().zone().mm();
    // the way out of the quadric's or the ring's own inside at the rim, out from the axis and up
    let ([out, up], sense) = match body.face(face)?.surface() {
        Surface::Sphere(s) => {
            let up = seat.height(centre) - seat.height(s.frame().origin());
            ([radius, up], s.sense())
        }
        Surface::Cone(c) => {
            let k = c.slope_along_z();
            let along = Vec3::from(c.frame().z()).dot(seat.z);
            // its radius grows by `k` along the frame's axis, whichever way its own runs
            ([1.0, -k * along], c.sense())
        }
        Surface::Torus(t) => {
            let o = t.frame().origin();
            let lean = Vec3::from(t.frame().z()).cross(seat.z).length();
            let up = seat.height(centre) - seat.height(o);
            let off = (centre - seat.z * up - o).length();
            if lean * (t.major().mm() + radius) > zone || off > zone {
                return None;
            }
            ([radius - t.major().mm(), up], t.sense())
        }
        _ => return None,
    };
    // the surface's normal points out of its inside where its sense is forward; the material is
    // on its front or behind it
    let away = if (sense == Sense::Forward) == front {
        -1.0
    } else {
        1.0
    };
    if up.abs() > 1e-9 * out.abs() {
        Some(Leaves::Faces {
            up: up * away > 0.0,
        })
    } else {
        // tangent to the wall: it draws in where the material is inside the ball or the ring, and
        // spreads from the wall as a rounded foot does where it is outside
        (out > 0.0 && away > 0.0).then_some(Leaves::In)
    }
}

/// How `face`, across a level rim of a flat wall that runs through `on` and faces `out`, leaves
/// the rim: a plane, or a cylinder along the rim. `None` for any other face, and for one that
/// goes on along the wall and does not draw in from it.
pub(super) fn leaves_flat(
    body: &Brep,
    face: FaceId,
    seat: &Seat,
    (on, out): (Point3, Vec3),
) -> Option<Leaves> {
    let (front, _) = material(body, face)?;
    // the direction out of the material, and whether the material is inside a cylinder
    let (n, inside) = match body.face(face)?.surface() {
        Surface::Plane(p) => {
            let n = Vec3::from(p.frame().z());
            (if front { -n } else { n }, false)
        }
        Surface::Cylinder(c) => {
            let axis = Vec3::from(c.frame().z());
            let d = on - c.frame().origin();
            let away = (d - axis * d.dot(axis)) * (1.0 / c.radius().mm());
            let inside = super::wall::turned_out(c) != front;
            (if inside { away } else { -away }, inside)
        }
        _ => return None,
    };
    let up = n.dot(seat.z);
    if up.abs() > 1e-9 {
        Some(Leaves::Faces { up: up > 0.0 })
    } else {
        (inside && n.dot(out) > 0.0).then_some(Leaves::In)
    }
}

/// The rims `read`'s wall ends on past the height `from` of the filling's `upper` end or its
/// lower one, at the ground's middle: the nearest, with every one at its height there.
fn ending(read: &Read, from: f64, upper: bool, zone: f64) -> Vec<&Rim> {
    let beyond = |r: &&Rim| {
        if upper {
            r.height >= from - zone
        } else {
            r.height <= from + zone
        }
    };
    let past = |r: &Rim| (r.height - from).abs();
    let nearest = read
        .rims()
        .iter()
        .filter(beyond)
        .map(past)
        .fold(f64::INFINITY, f64::min);
    read.rims()
        .iter()
        .filter(beyond)
        .filter(|r| past(r) <= nearest + zone)
        .collect()
}

/// The heights an edge must keep clear of for the filling between the ends `heights` (at the
/// ground's middle): as far as the lids there reach along the outline.
pub(super) fn window(reads: [&Read; 2], heights: [f64; 2], zone: f64) -> [f64; 2] {
    let [mut lower, mut upper] = heights;
    for read in reads {
        for (h, top) in heights.into_iter().zip([false, true]) {
            for lid in ending(read, h, top, zone)
                .iter()
                .filter_map(|r| r.lid.as_ref())
            {
                let [l, u] = lid.over();
                if top {
                    upper = upper.max(u);
                } else {
                    lower = lower.min(l);
                }
            }
        }
    }
    [lower, upper]
}

/// What closes an end of the filling.
#[derive(Debug, Clone)]
pub(super) struct Closing {
    /// The height at the ground's middle.
    pub(super) height: f64,
    /// The surface, `None` for a plane square to the axes.
    pub(super) lid: Option<Lid>,
    /// The faces the walls end on that lean and lie along it over the gap, to the resolution.
    pub(super) on: Vec<FaceId>,
}

/// What closes the filling's `upper` end or its lower one, about `height` at the ground's
/// middle (module docs).
///
/// # Errors
///
/// [`BetweenError::EndNotSquare`] where a wall ends on two surfaces across the gap, or the two
/// walls end on surfaces that cross in it.
pub(super) fn closing(
    reads: [&Read; 2],
    strips: &[Strip; 2],
    ground: &Ground,
    (height, upper): (f64, bool),
    zone: f64,
    work: &mut Work<'_>,
) -> Result<Closing, BetweenError> {
    let [a, b] = reads.map(|r| ending(r, height, upper, zone));
    let lean = |rims: &[&Rim]| rims.iter().find_map(|r| r.lid.clone());
    let Some(first) = lean(&a).or_else(|| lean(&b)) else {
        return Ok(Closing {
            height,
            lid: None,
            on: Vec::new(),
        });
    };
    // each wall's end is one surface, all across its strip
    let one = |rims: &[&Rim], strip: &Strip| -> Result<Ending, BetweenError> {
        let Some(start) = rims.first() else {
            return Err(first.refused());
        };
        let lid = start.lid.clone();
        let mut same = true;
        for r in rims {
            same = same
                && match (&lid, &r.lid) {
                    (Some(l), Some(m)) => l.agrees((&m.form, Some(&m.by)), ground, zone),
                    (None, None) => true,
                    _ => false,
                };
        }
        let [_, across] = strip.span();
        let covered: f64 = rims.iter().map(|r| r.within(strip)).sum();
        if same && strip.length(across - covered) <= 4.0 * zone + strip.unrimmed(zone) {
            Ok(Ending {
                height: start.height,
                form: (lid.as_ref()).map_or_else(|| Form::level(start.level), |l| l.form),
                lid,
            })
        } else {
            Err(lean(rims).unwrap_or_else(|| first.clone()).refused())
        }
    };
    let [strip_a, strip_b] = strips;
    let (end_a, end_b) = (one(&a, strip_a)?, one(&b, strip_b)?);
    let mut same = false;
    for (one, two) in [(&end_a, &end_b), (&end_b, &end_a)] {
        if let Some(lid) = &one.lid {
            let by = two.lid.as_ref().map(|l| &l.by);
            same = same || lid.agrees((&two.form, by), ground, zone);
        }
    }
    // whether the wall that ends on `wall` along `arc` stands wherever `lid` ends the filling
    let mut stands = |lid: &Ending, wall: &Ending, arc: &Arc| {
        let [over, under] = if upper { [wall, lid] } else { [lid, wall] };
        over.form.stays_over(&under.form, arc, zone, work)
    };
    let [[arc_a, arc_b], _] = &ground.outline;
    let (a_closes, b_closes) = (
        stands(&end_a, &end_b, arc_b)?,
        stands(&end_b, &end_a, arc_a)?,
    );
    let closing = |end: Ending, on: &[&[&Rim]]| {
        // each is held to the surface that closes the filling, not to another rim beside it
        let by = end.lid.as_ref().map(|l| &l.by);
        let lids = on
            .iter()
            .flat_map(|rims| rims.iter())
            .filter_map(|r| r.lid.as_ref());
        let on = lids
            .filter(|l| l.agrees((&end.form, by), ground, zone))
            .map(|l| l.face)
            .collect();
        Closing {
            height: end.height,
            lid: end.lid,
            on,
        }
    };
    match (a_closes, b_closes) {
        // a square end within the zone of a leaning one stays the plane it is
        _ if same => {
            let end = if end_b.lid.is_none() { end_b } else { end_a };
            Ok(closing(end, &[&a, &b]))
        }
        (true, false) => Ok(closing(end_a, &[&a])),
        (false, true) => Ok(closing(end_b, &[&b])),
        _ => Err(first.refused()),
    }
}

/// What one wall ends on across its strip.
struct Ending {
    /// The height at the ground's middle.
    height: f64,
    /// The height all over the ground.
    form: Form,
    /// The surface, `None` for a plane square to the axes.
    lid: Option<Lid>,
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::trig::Ranged;
    use scx_num::vector3d::UnitVec3;
    use scx_surface::{Cone, Plane};

    use super::super::section::Pair;
    use super::super::strips;
    use super::*;

    /// The faces and edges of a body are the same whatever slots lie empty before or after them,
    /// each slot costs a unit, a block of them is paid for before it is read, and a stop is heard
    /// among them.
    #[test]
    fn empty_slots_are_paid_for_before_they_are_read() {
        use scx_brep::{Draft, EntityKind};

        let doc = Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mm = Length::from_mm;
        let body = block(
            &Frame::WORLD,
            [mm(3.0), mm(2.0), mm(1.0)],
            &mut plain.cx(&doc),
        );
        let body = body.unwrap().body;
        let holes = 65_536;
        for first in [false, true] {
            let mut draft = if first { Draft::new() } else { body.edit() };
            for kind in [EntityKind::Face, EntityKind::Edge] {
                draft.skip(kind, holes).unwrap();
            }
            if first {
                draft.append(&body).unwrap();
            }
            let sparse = draft.finish(&doc).unwrap().0;
            let cost = crate::touching_rims::tests::paid_and_polled(&|budget, stop| {
                let mut work = Work { budget, stop };
                let faces = work.faces(&sparse).map_err(|e| e.kind())?;
                let edges = work.edges(&sparse).map_err(|e| e.kind())?;
                assert_eq!((faces.len(), edges.len()), (6, 12));
                Ok(())
            });
            assert_eq!(cost, u64::from(holes) * 2 + 18, "{first}");
            let mut budget = Budget::new(1000);
            let mut work = Work {
                budget: &mut budget,
                stop: &Stop::new(),
            };
            assert!(work.faces(&sparse).is_err());
            // no more than the block that is not paid for
            assert!(budget.used() <= 1000 + 256, "{first}: {}", budget.used());
        }
    }

    /// The resolution the tests compare heights at.
    const ZONE: f64 = 1e-5;

    /// The gap between walls of radius 15 about the z axis and the line 40 along x, balls 10,
    /// read from the first wall and from the second.
    fn orders() -> [(Seat, Ground); 2] {
        let pair = Pair {
            shapes: [Shape::Round(15.0); 2],
            apart: 40.0,
        };
        let balls = [false, true].map(|behind| pair.ball(10.0, behind).unwrap());
        let ground = Ground::new(
            &strips(pair.shapes, 40.0, &balls),
            &balls,
            &[Free::Arc, Free::Arc],
        )
        .unwrap();
        [(0.0, 1.0), (40.0, -1.0)].map(|(at, way)| {
            let seat = Seat {
                origin: Point3::new(at, 0.0, 0.0),
                x: Vec3::X * way,
                y: Vec3::Y * way,
                z: Vec3::Z,
            };
            (seat, ground)
        })
    }

    /// Whether the end `lid` is told to close under the end `other` at both walls, a zone allowed.
    fn closes(ground: &Ground, lid: &Form, other: &Form) -> bool {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = Work {
            budget: &mut budget,
            stop: &stop,
        };
        let [walls, _] = &ground.outline;
        walls
            .iter()
            .all(|arc| other.stays_over(lid, arc, ZONE, &mut work).unwrap())
    }

    fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
        Vec3::new(x, y, z).normalized().unwrap()
    }

    /// Two planes of one normal stored 2^40 apart. The first one's height over the origin is
    /// `10 + H (3/4 - 0.6/0.8)` in the stored doubles, 10.0000762939453125 and not the 10 of the
    /// decimals: it closes under a second plane more than a zone higher, never the other way
    /// round, and the two are one only within a zone.
    #[test]
    fn planes_stored_far_away_keep_their_order() {
        let h = 1_099_511_627_776.0;
        let plane = |x: f64, z: f64| {
            let normal = Vec3::new(-0.6, 0.0, 0.8);
            let p = Plane::new(Frame::new(Point3::new(x, 0.0, z), normal, Vec3::Y).unwrap());
            assert_eq!(
                Vec3::from(p.frame().z()),
                normal,
                "the normal as it is stored"
            );
            Surface::Plane(p)
        };
        let far = plane(h, 0.75 * h + 10.0);
        let at = 10.000_076_293_945_312;
        for (seat, ground) in orders() {
            let of = |s: &Surface| Form::of(s, &seat, None).unwrap().0;
            let far = of(&far);
            for (height, one, first, second) in [
                (10.0001, false, true, false),
                (10.000_122_070_312_5, false, true, false),
                (at + 5e-6, true, true, true),
                (at - 5e-6, true, true, true),
                (10.000_05, false, false, true),
            ] {
                let near = of(&plane(0.0, height));
                assert_eq!(far.off(&near, &ground) <= ZONE, one, "{height}");
                assert_eq!(near.off(&far, &ground) <= ZONE, one, "{height}");
                assert_eq!(closes(&ground, &far, &near), first, "{height}");
                assert_eq!(closes(&ground, &near, &far), second, "{height}");
            }
        }
    }

    /// Cones about an axis through the gap, stored at a level `h` under their apex, the second one
    /// 2^-12 higher. Near by they are told apart; at 2^40, where that is the last digit, the
    /// place of the apex is known to no better, so nothing is told, neither an order nor that
    /// they are one.
    #[test]
    fn a_cone_whose_apex_is_far_from_its_origin_is_not_told_wrong() {
        for (h, known) in [(8.0, true), (1024.0, true), (1_099_511_627_776.0, false)] {
            let cone = |up: f64| {
                let o = Point3::new(20.0, 0.0, 50.0 - h + up);
                let frame = Frame::new(o, -Vec3::Z, Vec3::X).unwrap();
                // it opens along its own axis, down: the radius `h` at the origin puts
                // the apex as far above it
                let radius = Length::from_mm(h);
                Cone::new(frame, radius, core::f64::consts::FRAC_PI_4, Sense::Forward)
                    .map(Surface::Cone)
                    .unwrap()
            };
            for (seat, ground) in orders() {
                let on = [(Point3::new(12.0, 9.0, 0.0), ZONE)];
                let of = |s: &Surface| Form::of(s, &seat, Some(&on)).unwrap().0;
                let (low, high) = (of(&cone(0.0)), of(&cone(1.0 / 4096.0)));
                assert_eq!(closes(&ground, &low, &high), known, "{h}");
                assert!(!closes(&ground, &high, &low), "{h}");
                assert!(low.off(&high, &ground) > ZONE, "{h}");
                assert_eq!(low.off(&low, &ground) <= ZONE, known, "{h}");
            }
        }
    }

    /// Two balls that end the gap: one a little larger about a lower centre meets the first in a
    /// circle and leaves it between, so one bound covers the inside of the section too.
    #[test]
    fn balls_are_one_only_where_one_bound_holds_them() {
        let ball = |z: f64, r: f64| {
            let frame = Frame::new(Point3::new(20.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            Surface::Sphere(
                scx_surface::Sphere::new(frame, Length::from_mm(r), Sense::Forward).unwrap(),
            )
        };
        for (seat, ground) in orders() {
            let of = |s: &Surface| {
                let on = [(Point3::new(12.0, 9.0, 40.0), ZONE)];
                Form::of(s, &seat, Some(&on)).unwrap().0
            };
            let one = of(&ball(0.0, 30.0));
            for (z, r, same) in [
                (0.0, 30.0, true),
                (5e-6, 30.0, true),
                (0.0, 30.0 + 5e-6, true),
                (2e-5, 30.0, false),
                (0.0, 30.0 + 2e-5, false),
                (6e-6, 30.0 + 6e-6, false),
                (-1e-3, 30.0 + 1e-3, false),
            ] {
                let two = of(&ball(z, r));
                assert_eq!(one.off(&two, &ground) <= ZONE, same, "{z} {r}");
                assert_eq!(two.off(&one, &ground) <= ZONE, same, "{z} {r}");
            }
        }
    }

    /// A point tells the root of a ball it lies on where it is farther from the middle of the two
    /// than it is known, and otherwise neither.
    #[test]
    fn a_point_tells_its_root_or_none() {
        let frame = Frame::new(Point3::new(20.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let ball = scx_surface::Sphere::new(frame, Length::from_mm(30.0), Sense::Forward);
        let ball = Surface::Sphere(ball.unwrap());
        let point = |z: f64| Point3::new(20.0 + (900.0 - z * z).sqrt(), 0.0, z);
        for (seat, _) in orders() {
            for z in [28.0, 1.0, 2e-5, -2e-5, -28.0] {
                let on = [(point(z), ZONE)];
                let (Form::Round(q), _) = Form::of(&ball, &seat, Some(&on)).unwrap() else {
                    panic!("a ball")
                };
                assert_eq!(q.upper(), z > 0.0);
                assert_eq!(q.holds_point(&seat, (point(-z), ZONE)), Some(false));
                // two points on two roots tell none
                let both = [on[0], (point(-z), ZONE)];
                assert!(Form::of(&ball, &seat, Some(&both)).is_none());
            }
            for z in [5e-6, 0.0, -5e-6] {
                let on = [(point(z), ZONE)];
                assert!(Form::of(&ball, &seat, Some(&on)).is_none(), "{z}");
            }
        }
    }

    /// A face is on an end where the whole of what it is off, its height and its lean together,
    /// is within the zone over the section: nine tenths of one alone pass, and both do not. A
    /// round face with its one vertex near the axis is not told by that vertex.
    #[test]
    fn a_face_spends_the_zone_once() {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        assert!((doc.resolution().zone().mm() - ZONE).abs() < 1e-20);
        // the face up of a body whose top is the plane `z = 10 + up + (0.2 + lean) x`, a block or
        // a disc of radius 28 whose vertex lies over the origin
        let mut top = |up: f64, lean: f64, level: bool, disc: bool| {
            let slope = lean + if level { 0.0 } else { 0.2 };
            let n = unit(-slope, 0.0, 1.0);
            let x = unit(1.0, 0.0, slope);
            let (n, x) = (Vec3::from(n), Vec3::from(x));
            let o = Point3::new(0.0, 0.0, 10.0 + up);
            let body = if disc {
                let frame = Frame::new(o + x * 28.0 - n * 5.0, n, -x).unwrap();
                let [r, h] = [28.0, 5.0].map(Length::from_mm);
                scx_make::cylinder(&frame, r, h, &mut cx).unwrap().body
            } else {
                let frame = Frame::new(o - n * 5.0 - x * 2.0 - Vec3::Y * 12.0, n, x).unwrap();
                let size = [32.0, 24.0, 5.0].map(Length::from_mm);
                block(&frame, size, &mut cx).unwrap().body
            };
            let up = |f: &scx_brep::Face<'_>| match f.surface() {
                Surface::Plane(p) => {
                    let to = Vec3::from(p.frame().z()).dot(n);
                    let front = material(&body, f.id()).unwrap().0;
                    (if front { -to } else { to }) > 0.9
                }
                _ => false,
            };
            let face = body.faces().find(up).unwrap().id();
            (body, face)
        };
        let mut budget = Budget::unlimited();
        let mut work = Work {
            budget: &mut budget,
            stop: &stop,
        };
        let part = 0.9 * ZONE;
        // the contacts lie from x = 12 to 28 from either wall
        let lean = part / 28.0;
        for (seat, ground) in orders() {
            // read from the second wall the lean is off by the most at its other end
            for (up, lean, disc, on) in [
                (0.0, 0.0, false, true),
                (part, 0.0, false, true),
                (0.0, lean, false, true),
                (part, lean, false, false),
                (-part, -lean, false, false),
                (0.0, 0.0, true, true),
                (part, 0.0, true, true),
                (0.0, lean, true, true),
                (part, lean, true, false),
                (0.0, part, true, false),
            ] {
                let what = format!("{up} {lean} {disc}");
                let (body, face) = top(up, lean, true, disc);
                let told = on_level(&body, face, (10.0, true), (&seat, ground.feet()));
                assert_eq!(told, on, "level: {what}");
                assert!(!on_level(
                    &body,
                    face,
                    (10.0, false),
                    (&seat, ground.feet())
                ));
                let (own, by) = top(0.0, 0.0, false, false);
                let edge = own.face(by).unwrap().uses().next().unwrap().edge().id();
                let at = [(Point3::new(20.0, 0.0, 14.0), ZONE)];
                let lid = Lid::read(&own, &seat, &ground, (edge, by), &at, &mut work);
                let (body, face) = top(up, lean, false, disc);
                let told = lid.unwrap().unwrap().holds(&body, face, (&seat, &ground));
                assert_eq!(told, on, "slanting: {what}");
            }
        }
    }

    /// The least of a height that rises one way lies where the arc is farthest the other way,
    /// or at an end the arc stops at before; a height with no value somewhere has none.
    #[test]
    fn the_least_along_an_arc() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = Work {
            budget: &mut budget,
            stop: &stop,
        };
        let arc = |span| Arc::Round {
            centre: Point2::new(2.0, 1.0),
            radius: 5.0,
            span,
        };
        for (span, far) in [([2.0, 3.0], PI), ([-1.0, 2.5], 1.5), ([3.5, 1.0], 3.5)] {
            let want = 2.0 + 5.0 * fmath::cos(far);
            let [least, some] = arc(span)
                .least(&|[x, _]| x, Until::Within(1e-9), &mut work)
                .unwrap();
            assert!(least <= want && want <= some + 1e-14 && some - least <= 1e-9);
            // a bar on either side of it is told
            for (bar, over) in [(want - 1e-9, true), (want + 1e-9, false)] {
                let told = arc(span).least(&|[x, _]| x, Until::Told(bar), &mut work);
                assert_eq!(above(told.unwrap(), bar), over);
            }
        }
        // along a straight piece the same
        let straight = Arc::Straight {
            from: Point2::new(3.0, -4.0),
            along: Vec2::new(0.0, 1.0),
            length: 6.0,
        };
        for (f, want) in [
            (
                &(|[_, y]: [Jet2; 2]| -y) as &dyn Fn([Jet2; 2]) -> Jet2,
                -2.0,
            ),
            (&|[_, y]: [Jet2; 2]| (y - Jet2::lift(0.7)).sqr(), 0.0),
        ] {
            let [least, some] = straight.least(f, Until::Within(1e-9), &mut work).unwrap();
            assert!(least <= want && want <= some + 1e-14 && some - least <= 1e-9);
        }
        let root = |[_, y]: [Jet2; 2]| (Jet2::lift(3.0) - y).sqrt();
        let hole = arc([0.0, 1.0]).least(&root, Until::Within(1e-9), &mut work);
        assert!(hole.unwrap()[0] < f64::MIN);
    }

    /// Two equal heights are never told to lie above each other, and the search ends.
    #[test]
    fn a_comparison_left_open_ends() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = Work {
            budget: &mut budget,
            stop: &stop,
        };
        let arc = Arc::Round {
            centre: Point2::new(0.0, 0.0),
            radius: 15.0,
            span: [-1.0, 2.0],
        };
        let zero = |[x, y]: [Jet2; 2]| x.sqr() + y.sqr() - Jet2::lift(225.0);
        let told = arc.least(&zero, Until::Told(0.0), &mut work).unwrap();
        assert!(!above(told, 0.0));
        assert!(budget.used() < 1 << 15);
    }
}
