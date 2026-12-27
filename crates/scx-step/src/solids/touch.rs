// Written for solidcorex. Apache-2.0.
//! Whether an area that is turned meets its axis at a point, or only comes nearer to it than the
//! document tells apart.
//!
//! The constructor makes one point of both, and joining the area's curves moves an end by as much, so
//! the body and the region say nothing of it. What does is a *witness*: numbers the file itself
//! writes. That is the point of a trim or of a vertex, a point of a polyline or a spline that is on
//! the curve, and a circle's centre with its radius. A point that is only computed, from a parameter or by
//! a replica's operator, is none.
//!
//! - **Differences first.** A witness less the axis's point is exact, coordinate by coordinate, and
//!   only then taken along the direction away from the axis, which is formed exactly from the two the
//!   file has. Where the part stands along its axis or across its plane has no share in it. Of a circle
//!   that leans out of the plane only what it reaches in it counts.
//! - **A touch is proved** where that is zero, or no more than the rounding of those same
//!   numbers can make it ([`Axis::digits`]), where these are rounded apart from one another: of a
//!   part that stands turned, in a unit that is scaled to millimetres, and of a circle's centre
//!   against its radius. That rounding is no more than [`FINEST`] of the document's zone then: far enough
//!   out it is, and a touch there is not known to be one.
//! - **Only by a witness of its own.** The ends that are joined to one corner speak for that corner, and
//!   one of them that is beside the axis, or that is not where the curve ends, speaks against it.
//! - **The price** is that a hole of up to twice that, two millionths of the zone, may be read as a touch
//!   by one of those three, and not by a polyline of a part that stands straight, in millimetres.
//! - **All else is refused,** a place without a witness too. What the file says of its own accuracy is not
//!   asked: that may tell why a hole is there, and not that there is none.

use std::cmp::Ordering;
use std::f64::consts::TAU;

use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::{UNIT, gamma};
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::atan2;
use scx_num::frame::Frame;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{CurveRegion, PieceEnd, Segment, join};

use crate::geom::bounded::Drawn;
use crate::import::BuildError;
use crate::solids::area::Area;

/// The most of the document's zone that the rounding of a witness may be, for it to prove a touch.
const FINEST: f64 = 1e-6;
/// How near (radians) to an end of an arc its point nearest the axis is not known to be one of it, or
/// not to be.
const PAST: f64 = 1e-8;

/// How an area lies to its axis at one place, or a witness of it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Touch {
    /// It is on the axis, as the file writes it.
    Proved,
    /// It is not known to be: it is this far (mm) from it, where that is known.
    Open(Option<f64>),
}

impl Touch {
    /// What this and `other` say of one place: a touch where both do, else the least hole known.
    fn and(self, other: Self) -> Self {
        match (self, other) {
            (Self::Proved, of) | (of, Self::Proved) => of,
            (Self::Open(a), Self::Open(b)) => {
                Self::Open(a.map_or(b, |a| Some(b.map_or(a, |b| a.min(b)))))
            }
        }
    }
}

/// A place at which an area is near its axis, and that the file tells something of.
#[derive(Clone, Copy, Debug)]
struct Place {
    /// How far along the axis (mm).
    height: f64,
    /// How far from that, by rounding, the body's own point may be.
    slack: f64,
    touch: Touch,
}

/// The places at which an area is near its axis.
#[derive(Debug)]
pub(super) struct Near {
    places: Vec<Place>,
    zone: f64,
}

impl Near {
    /// Those of `pieces`, the curves round the area turned about `axis`, which lies along the y axis of
    /// `frame`; each piece and each place is a unit of `work`.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] past the budget, and [`BuildError::Cancelled`] once `stop` is set.
    pub(super) fn of(
        pieces: &[Drawn],
        axis: &Axis,
        frame: &Frame,
        res: Resolution,
        (work, stop): (&mut Budget, &Stop),
    ) -> Result<Self, BuildError> {
        let mut places = Vec::new();
        for piece in pieces {
            stop.check().map_err(|_| BuildError::Cancelled)?;
            let count = places.len();
            axis.within(piece, frame, &mut places);
            let more = places.len() - count;
            work.charge(more as u64 + 1)
                .map_err(BuildError::Exhausted)?;
        }
        work.charge(pieces.len() as u64)
            .map_err(BuildError::Exhausted)?;
        axis.corners(pieces, frame, res, &mut places);
        Ok(Self {
            places,
            zone: axis.zone,
        })
    }

    /// How the area lies to the axis at `heights[of]`, one of those at which the body it is turned to
    /// touches itself. Its own place proves the touch, and none within the zone of it may be beside the
    /// axis. Two so near one another are not told apart.
    ///
    /// # Errors
    ///
    /// As [`of`](Self::of): each place and each height is a unit of `work` here too.
    pub(super) fn at(
        &self,
        heights: &[f64],
        of: usize,
        work: &mut Budget,
    ) -> Result<Touch, BuildError> {
        work.charge((self.places.len() + heights.len()) as u64)
            .map_err(BuildError::Exhausted)?;
        let Some(&height) = heights.get(of) else {
            return Ok(Touch::Open(None));
        };
        let off = |at: f64| (at - height).abs();
        let mut own = false;
        let mut all = Touch::Proved;
        for place in self.places.iter().filter(|p| off(p.height) <= self.zone) {
            all = all.and(place.touch);
            // Not as far as halfway to another.
            own |= place.touch == Touch::Proved
                && off(place.height) <= place.slack.min(0.25 * self.zone);
        }
        let others = heights.iter().enumerate();
        let alone = !others
            .into_iter()
            .any(|(k, h)| k != of && off(*h) <= self.zone);
        Ok(if own && alone {
            all
        } else {
            all.and(Touch::Open(None))
        })
    }
}

/// The axis an area is turned about.
#[derive(Clone, Debug)]
pub(super) struct Axis {
    /// Its point, as the file writes it.
    at: Point3,
    /// Square to it in the area's plane, to the side the area is on: as near as doubles have it.
    out: Vec3,
    /// The same, and how long that is squared: exactly, of the directions the file writes.
    exact: [Expansion; 3],
    square: Expansion,
    /// Whether `out` is along a coordinate, for the directions it is made of are: no number is
    /// added to another then.
    straight: bool,
    /// Whether the file's lengths are scaled to millimetres.
    scaled: bool,
    zone: f64,
}

impl Axis {
    /// That of `area`, made into `region`, at a document's `zone` (mm).
    pub(super) fn new(area: &Area, region: &CurveRegion, scaled: bool, zone: f64) -> Self {
        let out = area.frame.x().as_vec() * side(region);
        Self::along(area.axis, area.turns, out, scaled, zone)
    }

    /// That through `at` along `turns[0]`, in the plane square to `turns[1]`, `out` the way out of it
    /// but for rounding.
    fn along(at: Point3, turns: [Vec3; 2], out: Vec3, scaled: bool, zone: f64) -> Self {
        let [a, n] = turns;
        let one = |v: Vec3| v.to_array().iter().filter(|c| **c == 0.0).count() == 2;
        let straight = one(a) && one(n);
        // `a x n`.
        let of = |x: [f64; 2], y: [f64; 2]| {
            let [p, q] = [x, y].map(|[s, t]| Expansion::of(s).mul(&Expansion::of(t)));
            p.sub(&q)
        };
        let mut exact = [
            of([a.y, n.z], [a.z, n.y]),
            of([a.z, n.x], [a.x, n.z]),
            of([a.x, n.y], [a.y, n.x]),
        ];
        if straight {
            // Its length does not matter, so let it be one.
            exact = exact.map(|c| Expansion::of(f64::from(c.sign())));
        }
        if dot(&exact, &out.to_array().map(Expansion::of)).sign() < 0 {
            exact = exact.map(|c| c.neg());
        }
        Self {
            at,
            out,
            square: dot(&exact, &exact),
            exact,
            straight,
            scaled,
            zone,
        }
    }

    /// Adds to `to` what `piece` tells of the places between its ends at which an area it bounds can meet the
    /// axis alone. At any other at which a curve comes near it and leaves again the constructor
    /// refuses the area, or the body has no point that it touches itself in.
    fn within(&self, piece: &Drawn, frame: &Frame, to: &mut Vec<Place>) {
        if !piece.written.curve {
            return;
        }
        let range = piece.piece.range;
        match &piece.piece.curve {
            Curve::Nurbs(n) => {
                let (knots, degree) = (n.knot_vector().knots(), n.knot_vector().degree());
                for (i, p) in n.points().iter().enumerate() {
                    // A point of the curve itself: as many knots as its degree are one.
                    let (Some(&a), Some(&b)) = (knots.get(i + 1), knots.get(i + degree)) else {
                        continue;
                    };
                    let p = Point3::from_array(*p);
                    if a == b && range.min() < a && a < range.max() && self.is_near(p, None) {
                        to.push(self.place(frame, p, 0.0, self.touch(p, None)));
                    }
                }
            }
            Curve::Circle(c) if self.is_near(c.frame().origin(), Some(c)) => {
                let (at, r) = (c.frame().origin(), c.radius().mm());
                let touch = self.touch(at, Some(c));
                let known = match self.comes_by(c, range) {
                    Some(comes) => comes,
                    // A touch is one of the arc's end then, or none: that is for the end to say.
                    None => touch != Touch::Proved,
                };
                if known {
                    // The point nearest the axis.
                    let m = c.frame().z().as_vec();
                    let towards = m * m.dot(self.out) - self.out;
                    let nearest = at + towards * (r / towards.length());
                    to.push(self.place(frame, nearest, r, touch));
                }
            }
            _ => {}
        }
    }

    /// Adds to `to` the corners at which two of `pieces` are joined near the axis, as
    /// [`regions_in_frame`](scx_planar::regions_in_frame) joins them, by what the file tells of those
    /// two ends. One it has no point for tells nothing.
    fn corners(&self, pieces: &[Drawn], frame: &Frame, res: Resolution, to: &mut Vec<Place>) {
        let flat = |p: Point3| {
            let p = frame.to_local(p);
            Point2::new(p.x, p.y)
        };
        // A piece that closes by itself is not joined to another.
        let (mut sides, mut of, mut met) = (Vec::new(), Vec::new(), Vec::new());
        for (k, piece) in pieces.iter().enumerate() {
            let [start, end] = piece.piece.ends().map(flat);
            let apart = end - start;
            if apart.x.abs().max(apart.y.abs()) <= self.zone {
                met.push(([(k, 0), (k, 1)], start + apart * 0.5));
            } else {
                sides.push(Segment::Line { start, end });
                of.push(k);
            }
        }
        if let Ok(joined) = join(&sides, res) {
            for j in joined.joins {
                let which = |e: PieceEnd| usize::from(e == PieceEnd::End);
                if let (Some(&a), Some(&b)) = (of.get(j.a.piece), of.get(j.b.piece)) {
                    met.push(([(a, which(j.a.end)), (b, which(j.b.end))], j.at));
                }
            }
        }
        for (ends, at) in met {
            // The zone twice: by it an end is moved to the one it is joined to, and that to the axis.
            if at.x.abs() > 2.0 * self.zone {
                continue;
            }
            let said = ends
                .into_iter()
                .filter_map(|(k, end)| self.end(pieces.get(k)?, end))
                .reduce(Touch::and);
            if let Some(touch) = said {
                let at = frame.to_world(Point3::new(at.x, at.y, 0.0));
                to.push(self.place(frame, at, 0.0, touch));
            }
        }
    }

    /// What the file tells of the end `k` of `piece`; `None` where it has no point for it.
    fn end(&self, piece: &Drawn, k: usize) -> Option<Touch> {
        let p = (*piece.written.ends.get(k)?).or_else(|| knot(piece, k))?;
        Some(if self.is_at(p, piece, k) {
            self.touch(p, None)
        } else {
            Touch::Open(None)
        })
    }

    fn place(&self, frame: &Frame, p: Point3, size: f64, touch: Touch) -> Place {
        let sum = |p: Point3| p.x.abs() + p.y.abs() + p.z.abs();
        Place {
            height: frame.to_local(p).y,
            slack: gamma(64) * (sum(p) + sum(self.at) + size),
            touch,
        }
    }

    /// Whether the end `k` of `of`, as the numbers of its curve have it, is known to be the point `p` the
    /// file writes for it: as far from the axis, and `p` on the curve, both to within [`FINEST`] of the
    /// zone. A witness is no farther from the axis than that either, so that the curve is within
    /// twice that of it.
    ///
    /// The curve is taken from `p`, its numbers less those of `p` first. Where the part stands has no share in
    /// it but for what its own numbers are rounded by, and where that is more the end is not known
    /// to be the point.
    fn is_at(&self, p: Point3, of: &Drawn, k: usize) -> bool {
        // The very number, at a knot of its spline.
        if knot(of, k) == Some(p) {
            return true;
        }
        let (curve, range) = (&of.piece.curve, of.piece.range);
        let t = if k == 0 { range.min() } else { range.max() };
        let off = curve.point_about(Ivl::from(t), p);
        let [first] = curve.jet::<1>(t, Approach::Above).d;
        let along = first.normalized().map_or(Vec3::ZERO, UnitVec3::as_vec);
        let share =
            |v: Vec3| off.x * Ivl::from(v.x) + off.y * Ivl::from(v.y) + off.z * Ivl::from(v.z);
        let (out, slid) = (share(self.out), share(along));
        // What is left of it is square to the curve: a point beside one that leaves its axis nearly
        // square is as far from it, and hardly nearer to it.
        let beside = [(off.x, along.x), (off.y, along.y), (off.z, along.z)]
            .map(|(off, along)| (off - slid * Ivl::from(along)).mag());
        // The two directions are rounded.
        let more = gamma(16) * norm3_upper([off.x, off.y, off.z].map(Ivl::mag));
        out.mag().max(norm3_upper(beside)) + more <= FINEST * self.zone
    }

    /// Whether `p`, or the point of the circle `round` it that is nearest, may be near the axis.
    fn is_near(&self, p: Point3, round: Option<&Circle>) -> bool {
        let r = round.map_or(0.0, |c| c.radius().mm());
        let lean = round.map_or(0.0, |c| c.frame().z().as_vec().dot(self.out));
        let w = p - self.at;
        let off = w.dot(self.out) - r * (1.0 - lean * lean).max(0.0).sqrt();
        // What is no number is not far from it.
        let far = 2.0 * self.zone + gamma(64) * (w.length() + r);
        off.abs().partial_cmp(&far) != Some(Ordering::Greater)
    }

    /// How `p` lies to the axis, or the point of the circle `round` it that is nearest.
    fn touch(&self, p: Point3, round: Option<&Circle>) -> Touch {
        let of = [(p.x, self.at.x), (p.y, self.at.y), (p.z, self.at.z)];
        let w = of.map(|(p, o)| Expansion::difference(p, o));
        let same = w.iter().all(|c| c.sign() == 0);
        let along = dot(&w, &self.exact);
        let (off, zero) = if let Some(c) = round {
            if along.sign() <= 0 {
                return Touch::Open(None);
            }
            self.beside(&along, c)
        } else {
            let zero = same || (self.straight && along.sign() == 0);
            let off = along.enclosure();
            // One that is along a coordinate is as long as one.
            if self.straight {
                (off, zero)
            } else {
                (off / self.square.enclosure().sqrt(), zero)
            }
        };
        // One number of the file against one other: they are one, or not.
        let plain = self.straight && !self.scaled && round.is_none();
        let digits = if plain { 0.0 } else { self.digits(p, round) };
        if (zero && !self.scaled) || (off.mag() <= digits && digits <= FINEST * self.zone) {
            Touch::Proved
        } else {
            Touch::Open((off.lo > digits).then(|| off.mid()))
        }
    }

    /// How far (mm) the circle `c` stays from the axis, its centre `along` from it by
    /// [`exact`](Self::exact): negative where it is across it; and whether that is zero.
    ///
    /// It reaches less far than its radius by the root of `1 - (m . e)^2 / m^2 e^2`, `m` its normal and
    /// `e` the way out. The difference of the two squares is exact, so that what is left of two like
    /// numbers is as well known as they are.
    fn beside(&self, along: &Expansion, c: &Circle) -> (Ivl, bool) {
        let m = c.frame().z().as_vec().to_array().map(Expansion::of);
        let r = Expansion::of(c.radius().mm());
        let (lean, long) = (dot(&m, &self.exact), dot(&m, &m));
        let reach = self.square.mul(&long).sub(&lean.mul(&lean));
        let left = along.mul(along).mul(&long);
        let left = left.sub(&r.mul(&r).mul(&reach));
        let long = long.enclosure();
        let sum = along.enclosure() + r.enclosure() * (reach.enclosure() / long).sqrt();
        let off = left.enclosure() / (long * self.square.enclosure().sqrt() * sum);
        (off, self.straight && left.sign() == 0)
    }

    /// The most (mm) that the rounding of the numbers of `p`, of the circle `round` it and of the
    /// axis's point can put `p` out: half a unit in the last place of each, and as much of it again as
    /// the number the file has before it is scaled. Of a turned direction, that of its own
    /// numbers and of a few operations by which `p` is made of them.
    fn digits(&self, p: Point3, round: Option<&Circle>) -> f64 {
        let half = |x: f64| {
            if x == 0.0 {
                return 0.0;
            }
            let x = x.abs();
            let before = if self.scaled { UNIT * x } else { 0.0 };
            0.5 * (x.next_up() - x) + before
        };
        let (a, o, out) = (p.to_array(), self.at.to_array(), self.out.to_array());
        let of = a.iter().zip(o).zip(out);
        let mut all: f64 = of
            .map(|((a, o), out)| out.abs() * (half(*a) + half(o)))
            .sum();
        if let Some(c) = round {
            all += half(c.radius().mm());
        }
        if !self.straight {
            all += 8.0 * UNIT * (p - self.at).length();
        }
        all
    }

    /// Whether the point of `c` nearest the axis is one of `range`; `None` where that is not known, the
    /// point being at an end of it.
    fn comes_by(&self, c: &Circle, range: Extent1d) -> Option<bool> {
        let (lo, hi) = (range.min(), range.max());
        if hi - lo >= TAU {
            return Some(true);
        }
        let f = c.frame();
        let towards = |d: Vec3| -d.dot(self.out);
        let angle = atan2(towards(f.y().as_vec()), towards(f.x().as_vec())) * c.sense().sign();
        // An end is put on it as well as its numbers say.
        let far = (f.origin() - Point3::ORIGIN).length() / c.radius().mm();
        let near = PAST + gamma(64) * (1.0 + far);
        // The first at or after an end, and the last before it.
        let after = |end: f64| (angle - end) - ((angle - end) / TAU).floor() * TAU;
        let by_end = |end: f64| {
            let past = after(end);
            past.min(TAU - past) <= near
        };
        if by_end(lo) || by_end(hi) {
            return None;
        }
        Some(after(lo) < hi - lo)
    }
}

/// `a . b`, exactly.
fn dot(a: &[Expansion; 3], b: &[Expansion; 3]) -> Expansion {
    let each = a.iter().zip(b).map(|(a, b)| a.mul(b));
    each.fold(Expansion::default(), |sum, of| sum.add(&of))
}

/// The point the file gives a spline where the end `k` of `piece` is one of its knots.
fn knot(piece: &Drawn, k: usize) -> Option<Point3> {
    let Curve::Nurbs(n) = &piece.piece.curve else {
        return None;
    };
    if !piece.written.curve {
        return None;
    }
    let at = if k == 0 {
        piece.piece.range.min()
    } else {
        piece.piece.range.max()
    };
    let (knots, degree) = (n.knot_vector().knots(), n.knot_vector().degree());
    let is_on = |i: usize| knots.get(i + 1) == Some(&at) && knots.get(i + degree) == Some(&at);
    let i = (0..n.points().len()).find(|i| is_on(*i))?;
    n.points().get(i).map(|p| Point3::from_array(*p))
}

/// The side of the axis the area is on: that of the point farthest from it.
fn side(region: &CurveRegion) -> f64 {
    let ends = region.region.outer().segments().iter().flat_map(|s| {
        let of = s.bounds().map(|b| [b.min().x, b.max().x]);
        of.unwrap_or_else(|| [s.start().x, s.end().x])
    });
    let farthest = ends.fold(0.0_f64, |a, b| if b.abs() > a.abs() { b } else { a });
    if farthest < 0.0 { -1.0 } else { 1.0 }
}

#[cfg(test)]
mod tests {
    use scx_num::error::ErrorKind;
    use scx_num::frame::Sense;
    use scx_num::units::Length;

    use super::*;

    const ZONE: f64 = 1e-5;

    fn near(of: &[(Touch, f64)]) -> Near {
        let place = |&(touch, height): &(Touch, f64)| Place {
            height,
            slack: 1e-14,
            touch,
        };
        Near {
            places: of.iter().map(place).collect(),
            zone: ZONE,
        }
    }

    /// A place is a touch where its own witness proves it and none by it is beside the axis, on
    /// either side.
    #[test]
    fn a_touch_has_a_witness() {
        let at = |of: &[(Touch, f64)], heights: &[f64]| {
            let mut work = Budget::unlimited();
            near(of).at(heights, 0, &mut work).unwrap()
        };
        let (yes, hole, none) = (Touch::Proved, Touch::Open(Some(1e-7)), Touch::Open(None));
        assert_eq!(at(&[], &[3.0]), none);
        assert_eq!(at(&[(none, 3.0)], &[3.0]), none);
        assert_eq!(at(&[(yes, 3.0), (none, 3.1), (hole, 3.1)], &[3.0]), yes);
        assert_eq!(at(&[(yes, 3.0), (none, 3.0)], &[3.0]), none);
        assert_eq!(at(&[(yes, 3.0), (hole, 3.0)], &[3.0]), hole);
        // One near by speaks against it, and not for it.
        assert_eq!(at(&[(yes, 3.0), (hole, 3.0 + 5e-6)], &[3.0]), hole);
        assert_eq!(at(&[(yes, 3.0 + 1e-6)], &[3.0]), none);
        // One end is not that of two touches.
        assert_eq!(at(&[(yes, 3.0)], &[3.0, 4.0]), yes);
        assert_eq!(at(&[(yes, 3.0)], &[3.0, 3.0 + 5e-6]), none);
        let both = [(Touch::Open(Some(5e-6)), 3.0), (hole, 3.0), (none, 3.0)];
        assert_eq!(at(&both, &[3.0]), hole);
        // Each is a unit of the work.
        let why = near(&both).at(&[3.0], 0, &mut Budget::new(3)).unwrap_err();
        assert_eq!(why.kind(), ErrorKind::Exhausted);
        assert!(near(&both).at(&[3.0], 0, &mut Budget::new(4)).is_ok());
    }

    /// The axis along y at `at`, or one that leans, the area to its right.
    fn axis(at: Point3, turned: bool, scaled: bool, zone: f64) -> Axis {
        let third = |x: f64, y: f64, z: f64| Vec3::new(x / 3.0, y / 3.0, z / 3.0);
        let (turns, out) = if turned {
            let n = third(1.0, 2.0, 2.0);
            ([third(-2.0, 2.0, -1.0), n], third(2.0, 1.0, -2.0))
        } else {
            ([Vec3::Y, Vec3::Z], Vec3::X)
        };
        Axis::along(at, turns, out, scaled, zone)
    }

    /// The circle about `at`, its normal leaning by `lean` towards x.
    fn leaning(at: Point3, radius: f64, lean: f64) -> Circle {
        let frame = Frame::new(at, Vec3::new(lean, 0.0, 1.0), Vec3::X).unwrap();
        Circle::new(frame, Length::from_mm(radius), Sense::Forward).unwrap()
    }

    fn circle(at: Point3, radius: f64) -> Circle {
        leaning(at, radius, 0.0)
    }

    /// The rounding of a body's numbers is far below what may be taken for a touch: a seventh of it a
    /// metre from the origin in every coordinate and as large, a fifth where they are scaled.
    #[test]
    fn a_body_near_the_origin_has_digits_to_spare() {
        for (turned, scaled, most) in [
            (false, false, 0.14),
            (true, false, 0.14),
            (false, true, 0.2),
            (true, true, 0.2),
        ] {
            let at = |c: f64| Point3::new(c, c, c);
            let of = axis(at(999.9), turned, scaled, ZONE);
            let c = circle(at(424.7), 995.9);
            let digits = of.digits(at(424.7), Some(&c));
            assert!(digits <= most * FINEST * ZONE, "{digits:e}");
        }
    }

    /// Decimals that are one another's difference, and that are not to the last digit, on either side: a
    /// touch by a circle, as closely as the document's zone lets it be, and a hole where the radius is a
    /// little less.
    #[test]
    fn a_circle_in_decimals() {
        let last = 1.0 / (1_u64 << 55) as f64;
        for (centre, at, left) in [
            (100.1, 90.1, 0.0),
            (12.3, 2.3, 32.0 * last),
            (10.1, 0.1, -13.0 * last),
        ] {
            let (o, p) = (Point3::new(at, 0.0, 0.0), Point3::new(centre, 7.0, 0.0));
            let exact = Expansion::difference(centre, at).sub(&Expansion::of(10.0));
            assert_eq!(exact.sub(&Expansion::of(left)).sign(), 0, "{centre}");
            let touch = |radius: f64, zone: f64| {
                let c = circle(p, radius);
                axis(o, false, false, zone).touch(p, Some(&c))
            };
            assert_eq!(touch(10.0, ZONE), Touch::Proved, "{centre}");
            let fine = touch(10.0, 1e-5 * ZONE);
            assert_eq!(fine == Touch::Proved, left == 0.0, "{centre}: {fine:?}");
            let Touch::Open(Some(hole)) = touch(10.0 - 1e-10, ZONE) else {
                panic!("a hole");
            };
            assert!((hole - 1e-10).abs() < 1e-14, "{hole:e}");
            assert_eq!(touch(10.0 + 1e-10, ZONE), Touch::Open(None));
        }
    }

    /// A circle that leans out of the plane towards the axis does not reach as far as its radius.
    #[test]
    fn a_circle_that_leans() {
        let p = Point3::new(10.0, 7.0, 0.0);
        let of = axis(Point3::ORIGIN, false, false, ZONE);
        for (lean, short) in [(1e-6, 5e-12), (1e-5, 5e-10)] {
            let Touch::Open(Some(hole)) = of.touch(p, Some(&leaning(p, 10.0, lean))) else {
                panic!("{lean:e}");
            };
            assert!((hole - short).abs() < 1e-3 * short, "{hole:e}");
            let long = leaning(p, 10.0 + short, lean);
            assert_eq!(of.touch(p, Some(&long)), Touch::Proved, "{lean:e}");
        }
    }

    /// Whether an arc has its point nearest the axis is known but at its ends.
    #[test]
    fn an_arc_comes_by_or_not() {
        use std::f64::consts::PI;
        let c = circle(Point3::new(10.0, 7.0, 0.0), 10.0);
        let of = axis(Point3::ORIGIN, false, false, ZONE);
        let by = |lo: f64, hi: f64| of.comes_by(&c, Extent1d::new(lo, hi).unwrap());
        assert_eq!(by(0.0, TAU), Some(true));
        assert_eq!(by(PI, PI + TAU), Some(true));
        assert_eq!(by(3.0, 4.0), Some(true));
        assert_eq!(by(3.0 + TAU, 4.0 + TAU), Some(true));
        assert_eq!(by(0.0, 3.0), Some(false));
        assert_eq!(by(4.0, 9.0), Some(false));
        assert_eq!(by(0.0, PI), None);
        assert_eq!(by(PI + 1e-9, 4.0), None);
        assert_eq!(by(PI + 1e-7, 4.0), Some(false));
        assert_eq!(by(PI - 1e-7, 4.0), Some(true));
    }

    /// A point against the axis's: one number each, so nothing is let pass, however near.
    #[test]
    fn a_point_is_on_the_axis_or_not() {
        let o = Point3::new(0.1, 1e6, 1e6);
        let of = axis(o, false, false, ZONE);
        let at = |x: f64| of.touch(Point3::new(x, 5.0, 1e6), None);
        assert_eq!(at(0.1), Touch::Proved);
        assert!(matches!(at(0.1f64.next_up()), Touch::Open(Some(_))));
        assert_eq!(at(0.1f64.next_down()), Touch::Open(None));
        // The way out is exact, not as long as it is written.
        let long = [Vec3::new(0.0, 0.3, 0.0), Vec3::new(0.0, 0.0, 7.0)];
        let of = Axis::along(o, long, Vec3::X, false, ZONE);
        assert!(of.straight);
        let hole = of.touch(Point3::new(0.1 + 1e-7, 5.0, 1e6), None);
        assert!(matches!(hole, Touch::Open(Some(by)) if (by - 1e-7).abs() < 1e-15));
    }
}
