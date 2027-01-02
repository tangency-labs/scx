// Written for solidcorex. Apache-2.0.
//! The foot of a point on the part of a surface that a trim lies on (row `PF9496`).
//!
//! A net continued past its face may turn back over itself: it passes a point twice, the second
//! time facing the other way. The nearest point is either place, and Newton's step from the right
//! one may leap to the other and end there with nothing left over. So the walk from the trim's
//! place goes by steps whose whole box has its normal proved within a quarter turn of the normal at
//! that place: the path is connected, crosses no line the surface turns back at and does not roll
//! round a curl to face the other way. A step not proved so is halved; a walk that comes to no foot
//! that way says so.

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::eft::{fma, two_prod, two_sum};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, NurbsSurfaceError, ParamAxis, PoleFactor};

use crate::procedural::Definition;
use crate::{Surface, SurfaceError};

/// The most steps of a walk, and the most halvings of one step.
const STEPS: usize = 64;

const SIDES: [Approach; 2] = [Approach::Above; 2];

/// The most halvings of a piece of a way or a curve that is proved to turn back nowhere
/// ([`Parts::clear`]).
const HALVINGS: usize = 24;

/// Where one coordinate may go: its ends, and whether the surface goes on from one at the other.
#[derive(Clone, Copy)]
struct Span {
    lo: f64,
    hi: f64,
    turns: bool,
    /// The period as stated: `hi` is `lo` and this, rounded. 0 where it does not turn.
    period: f64,
}

/// Where a coordinate is in the one turn: `at`, the place the surface's points are read at for it, and
/// where taking the turns off rounded, here or there, a range that place and the true one are in,
/// which may run past an end. `None` where `at` is both.
#[derive(Clone, Copy)]
struct Seat {
    at: f64,
    off: Option<Ivl>,
}

impl Seat {
    fn ends(self) -> (f64, f64) {
        self.off.map_or((self.at, self.at), |r| {
            (r.lo.min(self.at), r.hi.max(self.at))
        })
    }
}

impl Span {
    fn of(d: ParamDomain) -> Self {
        let (lo, hi, turns) = match d {
            ParamDomain::Bounded(e) => (e.min(), e.max(), false),
            ParamDomain::Periodic { period, base, .. } => (base, base + period, true),
            ParamDomain::AtLeast { from, .. } => (from, f64::INFINITY, false),
            ParamDomain::AtMost { to, .. } => (f64::NEG_INFINITY, to, false),
            ParamDomain::Unbounded => (f64::NEG_INFINITY, f64::INFINITY, false),
        };
        let period = d.period().unwrap_or(0.0);
        Self {
            lo,
            hi,
            turns,
            period,
        }
    }

    /// This span ended at `lo` and `hi`, where they lie in it: short of a whole turn it no longer goes
    /// round.
    fn ending(self, lo: f64, hi: f64) -> Self {
        if lo < self.lo || hi > self.hi || (lo == self.lo && hi == self.hi) {
            return self;
        }
        Self {
            lo,
            hi,
            turns: false,
            period: 0.0,
        }
    }

    /// `x` by whole turns. Past an end the surface does not go on across, as it is: another place
    /// than that end, on the surface continued ([`Parts::inside`]).
    fn home(self, x: f64) -> Seat {
        let as_is = Seat { at: x, off: None };
        if !self.turns || (self.lo..=self.hi).contains(&x) || !x.is_finite() {
            return as_is;
        }
        let p = self.period;
        // the quotient is rounded: the turn may be the next one
        let mut k = ((x - self.lo) / p).floor();
        if fma(-k, p, x) < self.lo {
            k -= 1.0;
        } else if fma(-k, p, x) > self.hi {
            k += 1.0;
        }
        let (turns, lost) = two_prod(k, p);
        let (there, short) = two_sum(x, -turns);
        let exact = lost == 0.0 && short == 0.0 && two_sum(self.lo, p).1 == 0.0;
        if exact && (self.lo..=self.hi).contains(&there) {
            return Seat {
                at: there,
                off: None,
            };
        }
        let off = Ivl::from(x) - Ivl::from(k) * Ivl::from(p);
        Seat {
            at: fma(-k, p, x).clamp(self.lo, self.hi),
            off: Some(off),
        }
    }

    /// The place `read` the surface's own points are read at for a coordinate that is truly at `seat`,
    /// in a range that holds both: the two are taken home by different sums, and either may round.
    fn read_at(self, read: f64, seat: Seat) -> Seat {
        if read == seat.at || !read.is_finite() {
            return seat;
        }
        let there = self.near(read, seat.at);
        if there.off.is_none() && there.at == seat.at {
            return seat;
        }
        let (lo, hi) = seat.ends();
        // the true place on the copy nearest the one read
        let k = ((read - seat.at) / self.period).round();
        let own = Ivl::new(lo, hi) + Ivl::from(k) * Ivl::from(self.period);
        Seat {
            at: read,
            off: Some(Ivl::new(own.lo.min(read), own.hi.max(read))),
        }
    }

    /// Whether `x` is on the cut, where the surface goes on from one end at the other.
    fn at_cut(self, x: f64) -> bool {
        self.turns && (x == self.lo || x == self.hi)
    }

    /// The place `x` is read at from the side `from`: on the cut, the end that side is at.
    fn seen(self, x: f64, from: Approach) -> f64 {
        match from {
            _ if !self.at_cut(x) => x,
            Approach::Below => self.hi,
            Approach::Above => self.lo,
        }
    }

    /// `x`, a place of the one turn, on the copy nearest `to`, another; a cut stays a cut. With a range
    /// that holds it there, where the move rounds ([`Seat`]).
    fn near(self, x: f64, to: f64) -> Seat {
        let k = if self.turns {
            ((to - x) / self.period).round()
        } else {
            0.0
        };
        let (at, off) = if k == 0.0 {
            (x, None)
        } else if k == 1.0 && x == self.lo {
            (self.hi, None)
        } else if k == -1.0 && x == self.hi {
            (self.lo, None)
        } else {
            let (at, short) = two_sum(x, self.period * k);
            let there = Ivl::from(x) + Ivl::from(self.period) * Ivl::from(k);
            (at, (short != 0.0).then_some(there))
        };
        Seat { at, off }
    }

    /// `[lo, hi]` with an end on a knot line taken a rounding past it: a box with no width there is
    /// read on one side alone, and the other may face back. The cut is such a line, at either end of the
    /// turn; an end the surface stops at is none.
    fn wide(self, lo: f64, hi: f64) -> (f64, f64) {
        let inner = |x: f64| self.turns || (self.lo < x && x < self.hi);
        (
            if inner(lo) { lo.next_down() } else { lo },
            if inner(hi) { hi.next_up() } else { hi },
        )
    }

    /// `[lo, hi]` by whole turns, as the pieces of one turn it covers there, rounded outward; as it is
    /// where the surface does not go round, or it lies in that turn. The whole turn for more than one.
    fn at_home(self, lo: f64, hi: f64) -> Vec<Ivl> {
        if !self.turns || (self.lo <= lo && hi <= self.hi) {
            return vec![Ivl::new(lo, hi)];
        }
        let (period, wide) = (Ivl::from(self.period), hi - lo);
        // a box with an end that is no number is read as it is, and proves nothing
        if !wide.is_finite() {
            return vec![Ivl::new(lo, hi)];
        }
        if wide >= period.lo {
            return vec![Ivl::new(self.lo, self.hi)];
        }
        let k = ((lo - self.lo) / period.lo).floor();
        [k - 1.0, k, k + 1.0]
            .into_iter()
            .filter_map(|k| {
                let moved = Ivl::new(lo, hi) - Ivl::from(k) * period;
                // `hi` is off the true end by its rounding
                let (lo, hi) = (moved.lo.next_down(), moved.hi.next_up());
                let (a, b) = (lo.max(self.lo), hi.min(self.hi));
                (a <= b).then(|| Ivl::new(a, b))
            })
            .collect()
    }

    /// Whether a step by `d` from `x` leaves at an end.
    fn leaves(self, x: f64, d: f64) -> bool {
        (x <= self.lo && d < 0.0) || (x >= self.hi && d > 0.0)
    }

    /// The other end, where the surface goes on there.
    fn across(self, x: f64) -> f64 {
        if x <= self.lo { self.hi } else { self.lo }
    }
}

/// The side of a place that a step by `d` goes to.
fn side(d: f64) -> Approach {
    if d < 0.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The normal at `uv` where its four sides have one each, all within a quarter turn of the first:
/// a place on a line the surface turns back at has none.
fn facing_at(s: &Surface, uv: Point2) -> Option<Vec3> {
    let n = s.normal(uv, SIDES)?.as_vec();
    let alike = |u, v| {
        s.normal(uv, [u, v])
            .is_some_and(|m| m.as_vec().dot(n) > 0.0)
    };
    let (lo, hi) = (Approach::Below, Approach::Above);
    (alike(lo, lo) && alike(lo, hi) && alike(hi, lo)).then_some(n)
}

/// Newton's step (the residual's curvature left out) at `at` toward `p` in the pieces `sides` picks,
/// and its two steps along one coordinate alone.
fn newton(s: &Surface, at: Point2, p: Point3, sides: [Approach; 2]) -> Option<(Point2, Point2)> {
    let j = s.jet::<1>(at, sides);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    let r = p - s.point(at);
    let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (gu, gv) = (su.dot(r), sv.dot(r));
    let det = a * c - b * b;
    (det > f64::EPSILON * a * c).then(|| {
        (
            Point2::new((c * gu - b * gv) / det, (a * gv - b * gu) / det),
            Point2::new(gu / a, gv / c),
        )
    })
}

/// How far `p` is from where `step` leads on the plane that touches `s` at `at`, in the pieces `sides` picks.
fn off_plane(
    s: &Surface,
    at: Point2,
    p: Point3,
    sides: [Approach; 2],
    step: Point2,
) -> Option<f64> {
    let j = s.jet::<1>(at, sides);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    Some((p - s.point(at) - su * step.x - sv * step.y).length())
}

/// A surface and what is read of it to tell its parts: its real poles, each with the factor its normals
/// are read by beside it.
pub(crate) struct Parts<'a> {
    s: &'a Surface,
    poles: Vec<PoleFactor>,
    /// Where a walk ends short of the surface's domain ([`Self::ending_at`]).
    ends: Option<Extent2d>,
}

impl<'a> Parts<'a> {
    /// `s` with no pole read: a way that ends at one is not proved.
    pub(crate) const fn new(s: &'a Surface) -> Self {
        let poles = Vec::new();
        let ends = None;
        Self { s, poles, ends }
    }

    /// These parts, for a walk from `at`: an offset is proved over the box it was made over and
    /// nowhere past it, where its domain, its base's, goes on. A walk that starts in that box ends at its
    /// sides, as at an open end of a net. One rounding past them nothing is proved, so a walk from
    /// a corner of the box, where a face's own corner lies, would else come to no foot (PF11780).
    fn ending_at(self, at: Point2) -> Self {
        let made_over = match self.s {
            Surface::Procedural(p) => match p.definition() {
                Definition::Offset(o) => Some(o.over()),
                _ => None,
            },
            _ => None,
        };
        let ends = made_over.filter(|b| b.contains_point(at, 0.0));
        Self { ends, ..self }
    }

    /// `s`, whose points are its net `n`'s, with its smooth poles, by the one rule of which sides are
    /// points ([`NurbsSurface::pole_factors`]): by their own numbers, also where only the products with
    /// the weights are rounded, as a turned ball's are, or known to be one. A side that is short and no more
    /// is no pole: its places keep their own normals.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Exhausted`] when `budget` runs out: the search of a pole's fan goes over every pair
    /// of its directions, and is paid before it is made ([`NurbsSurface::pole_factors_within`]).
    /// [`SurfaceError::Stopped`] when `stop` is set.
    // perf: the points of each side are read once; a factor is worked out only for a side that is a point
    pub(crate) fn with_poles(
        s: &'a Surface,
        n: &NurbsSurface<3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SurfaceError> {
        let poles = n.pole_factors_within(budget, stop).map_err(|e| match e {
            NurbsSurfaceError::Exhausted(e) => SurfaceError::Exhausted(e),
            NurbsSurfaceError::Stopped(_) => SurfaceError::Stopped,
            e => e.into(),
        })?;
        let ends = None;
        Ok(Self { s, poles, ends })
    }

    fn spans(&self) -> [Span; 2] {
        let d = self.s.domain();
        let [u, v] = [Span::of(d.u), Span::of(d.v)];
        self.ends.map_or([u, v], |b| {
            let (lo, hi) = (b.min(), b.max());
            [u.ending(lo.x, hi.x), v.ending(lo.y, hi.y)]
        })
    }

    /// Where the coordinates of `uv` are in the one turn, each at the place its net is read at for it
    /// ([`NurbsSurface::home`], the evaluator's own): a place is handed on as it is, and the
    /// points and normals its user gets are those. Its true place is in the range beside.
    fn seats(&self, uv: Point2) -> [Seat; 2] {
        let net = match self.s {
            Surface::Nurbs(n) => Some(&**n),
            Surface::Procedural(p) => p.exact_net(),
            _ => None,
        };
        let [u, v] = self.spans();
        [(u, ParamAxis::U, uv.x), (v, ParamAxis::V, uv.y)].map(|(span, axis, x)| {
            let seat = span.home(x);
            // from below only the cut is read at its other end, which is the same line
            net.filter(|_| span.turns).map_or(seat, |n| {
                span.read_at(n.home(axis, x, Approach::Above).0, seat)
            })
        })
    }

    /// The pole `uv` is on.
    fn pole(&self, uv: Point2) -> Option<&PoleFactor> {
        self.poles.iter().find(|p| {
            p.end()
                == match p.across() {
                    ParamAxis::U => uv.x,
                    ParamAxis::V => uv.y,
                }
        })
    }

    /// The pole `uv` is on, or in the band beside: from the pole's side up to the first knot line.
    fn band(&self, uv: Point2) -> Option<&PoleFactor> {
        self.poles.iter().find(|p| {
            let x = match p.across() {
                ParamAxis::U => uv.x,
                ParamAxis::V => uv.y,
            };
            let (lo, hi) = p.band();
            x == p.end() || (lo < x && x < hi)
        })
    }

    /// The direction the surface faces at `uv` ([`facing_at`]). On a pole it is the limit of the normals
    /// along the line across it there, where its two sides along the pole are alike. In the band
    /// beside one it is read from the pole's factor too, which is the normal there and keeps it up to
    /// the pole: a hair beside it the net's own partial along the pole is all rounding. A factor holds one
    /// turn of the net and nothing past its ends, so on the cut each side is read at the end it is
    /// at, and either spelling of the cut faces the same way or none.
    ///
    /// Turns away, taking them off may round, here or where the net is read ([`Self::seats`]): the place is
    /// then only known to lie in a range ([`Seat`]), which may hold the cut or a line the surface turns back at. It faces the way
    /// it is read to, where the whole range is proved within a quarter turn of that ([`Self::one_way`]).
    fn facing(&self, uv: Point2) -> Option<Vec3> {
        let [x, y] = self.seats(uv);
        let n = self.facing_home(Point2::new(x.at, y.at))?;
        let known = x.off.is_none() && y.off.is_none();
        (known || self.one_way_about(x, y, n)).then_some(n)
    }

    /// Whether the surface is proved to face within a quarter turn of `n` all over the ranges of two
    /// coordinates.
    fn one_way_about(&self, x: Seat, y: Seat, n: Vec3) -> bool {
        let ((x0, x1), (y0, y1)) = (x.ends(), y.ends());
        Extent2d::from_bounds(x0, y0, x1, y1).is_some_and(|r| self.one_way(r, n))
    }

    /// [`Self::facing`] at a place of the one turn.
    fn facing_home(&self, uv: Point2) -> Option<Vec3> {
        let [u, v] = self.spans();
        if self.band(uv).is_none() {
            return facing_at(self.s, uv);
        }
        let mut held: Option<Vec3> = None;
        let (above, below) = (Approach::Above, Approach::Below);
        for [a, b] in [
            [above, above],
            [above, below],
            [below, above],
            [below, below],
        ] {
            let at = Point2::new(u.seen(uv.x, a), v.seen(uv.y, b));
            let n = if let Some(p) = self.band(at) {
                let (across, x) = match p.across() {
                    ParamAxis::U => (a, u.at_cut(uv.x)),
                    ParamAxis::V => (b, v.at_cut(uv.y)),
                };
                // perf: no knot line runs along the pole in its band: the two sides across are one
                if across == below && !x {
                    continue;
                }
                let inward = if p.end() == p.band().0 { above } else { below };
                let side = match p.across() {
                    ParamAxis::U => [inward, b],
                    ParamAxis::V => [a, inward],
                };
                let [x, y, z] = p.normal_at(at.to_array(), side)?;
                Vec3::new(x, y, z).normalized()?.as_vec()
            } else {
                self.s.normal(at, [a, b])?.as_vec()
            };
            match held {
                None => held = Some(n),
                Some(first) if first.dot(n) > 0.0 => {}
                Some(_) => return None,
            }
        }
        held
    }

    /// The place `at` ([`Span::home`]'s) itself where it is in the domain. Past an open end the
    /// nearest place in it, where the surface continued there is proved to turn back nowhere between
    /// the two; `None` where that is not proved. The continuation may turn over just past the end and
    /// pass the end's own points again, facing the other way.
    fn inside(
        &self,
        at: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point2>, SurfaceError> {
        let [u, v] = self.spans();
        let end = Point2::new(at.x.clamp(u.lo, u.hi), at.y.clamp(v.lo, v.hi));
        if end == at {
            return Ok(Some(at));
        }
        let Some(facing) = self.facing(at) else {
            return Ok(None);
        };
        let clear = self.way_clear((at, end), facing, (budget, stop))?;
        Ok(clear.then_some(end))
    }

    /// Whether the surface faces within a quarter turn of itself at `a` and `b`.
    pub(crate) fn alike(&self, a: Point2, b: Point2) -> bool {
        self.facing(a)
            .zip(self.facing(b))
            .is_some_and(|(a, b)| a.dot(b) > 0.0)
    }

    /// Whether the surface's normal is proved within a quarter turn of `n` over the box `over`,
    /// an end of it on a knot line or on the cut read on both sides ([`Span::wide`]): a path may touch
    /// the line there and turn back. Over the cut the box is read as the pieces it is in the one turn,
    /// each by the surface, or in the band beside a pole, up to the pole, by that pole's factor.
    fn one_way(&self, over: Extent2d, n: Vec3) -> bool {
        let [u, v] = self.spans();
        let (u0, u1) = u.wide(over.min().x, over.max().x);
        let (v0, v1) = v.wide(over.min().y, over.max().y);
        let along = |m: Vec3<Ivl>| {
            let along = m.x * Ivl::from(n.x) + m.y * Ivl::from(n.y) + m.z * Ivl::from(n.z);
            along.lo > 0.0
        };
        let proved = |u: Ivl, v: Ivl| {
            Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)
                .and_then(|r| self.s.normal_direction_over(r))
                .is_some_and(along)
                || self.poles.iter().any(|p| {
                    p.reduced_over([u, v], SIDES).is_some_and(|m| {
                        let [x, y, z] = p.world(m);
                        along(Vec3::new(x, y, z))
                    })
                })
        };
        let [us, vs] = [u.at_home(u0, u1), v.at_home(v0, v1)];
        !(us.is_empty() || vs.is_empty()) && us.iter().all(|&u| vs.iter().all(|&v| proved(u, v)))
    }

    /// Whether the surface is proved to turn back nowhere on a path over `[t0, t1]`, `at` its
    /// places and `over` a box that holds a piece of it: cut into pieces, the normal over each within a
    /// quarter turn of `facing`, or with none given of the one at the piece's own middle, and at
    /// each joint and both ends one way on all its sides. What is not proved in [`HALVINGS`] is not
    /// taken, however short.
    fn clear(
        &self,
        ends: (f64, f64),
        at: &dyn Fn(f64) -> Point2,
        over: &dyn Fn(f64, f64) -> Option<Extent2d>,
        facing: Option<Vec3>,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<bool, SurfaceError> {
        if self.facing(at(ends.0)).is_none() || self.facing(at(ends.1)).is_none() {
            return Ok(false);
        }
        let mut pieces = vec![(ends.0, ends.1, 0)];
        while let Some((t0, t1, depth)) = pieces.pop() {
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            budget.charge(1).map_err(SurfaceError::Exhausted)?;
            let mid = 0.5 * (t0 + t1);
            let held = facing.or_else(|| self.facing(at(mid)));
            if let (Some(n), Some(r)) = (held, over(t0, t1))
                && self.one_way(r, n)
            {
                if t1 < ends.1 && self.facing(at(t1)).is_none() {
                    return Ok(false);
                }
                continue;
            }
            if depth >= HALVINGS || !(t0 < mid && mid < t1) {
                return Ok(false);
            }
            pieces.push((mid, t1, depth + 1));
            pieces.push((t0, mid, depth + 1));
        }
        Ok(true)
    }

    /// Whether the straight way in uv from `a` to `b` is proved to face within a quarter turn of
    /// `facing` throughout ([`Self::clear`]).
    fn way_clear(
        &self,
        (a, b): (Point2, Point2),
        facing: Vec3,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<bool, SurfaceError> {
        if a == b {
            return Ok(self.facing(b).is_some_and(|m| m.dot(facing) > 0.0));
        }
        let at = |t: f64| match t {
            0.0 => a,
            1.0 => b,
            t => a + (b - a) * t,
        };
        let over = |t0: f64, t1: f64| {
            let (a, b) = (at(t0), at(t1));
            Extent2d::from_bounds(a.x.min(b.x), a.y.min(b.y), a.x.max(b.x), a.y.max(b.y))
        };
        self.clear((0.0, 1.0), &at, &over, Some(facing), (budget, stop))
    }

    /// Whether the surface is proved to turn back nowhere along the whole of `curve` over
    /// `[t0, t1]`: a long turn is followed piece by piece, each by its own middle's normal
    /// ([`Self::clear`]).
    ///
    /// # Errors
    ///
    /// As [`part_foot`].
    pub(crate) fn unturned(
        &self,
        curve: &Curve2,
        ends: (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SurfaceError> {
        let at = |t: f64| curve.point(t);
        let over = |t0: f64, t1: f64| {
            let p = curve.enclose_over(t0, t1);
            Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)
        };
        self.clear(ends, &at, &over, None, (budget, stop))
    }

    /// The place `b` where it is proved to lie on `a`'s part of the surface, which faces one way
    /// between them, within a quarter turn of `a`'s; `None` where that is not proved. `n` is the net
    /// whose points are the surface's. The way is straight between the places as they are, by the
    /// shorter way round a direction with a period, or across the seam of one that closes on itself within
    /// `tol` without one: there the two sides are seen to meet and to face alike at the place crossed,
    /// which does not say that the two boundaries close.
    ///
    /// Every place along a pole ([`Self::with_poles`]) is one point. `b` there comes back on the line
    /// `a` is on, by which it is reached; `a` there is left on `b`'s line, held to the way it faces on
    /// its own. No other place is moved: a row narrower than `tol` has a normal at each of its places, and may
    /// have two of them for one point, on parts that face opposite ways. A place past an open end is one of
    /// its own too, and joined to the domain only by a proved way ([`Self::inside`]), all of it held to the way `a`
    /// faces as well.
    ///
    /// # Errors
    ///
    /// As [`part_foot`].
    pub(crate) fn same_part(
        &self,
        (a, b): (Point2, Point2),
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point2>, SurfaceError> {
        let spans = self.spans();
        let [u, v] = spans;
        let ([ax, ay], [bx, by]) = (self.seats(a), self.seats(b));
        let known = |x: Seat, y: Seat| x.off.is_none() && y.off.is_none();
        // the numbers after rounding are the same for two places a turn of the surface may lie between
        let told = known(ax, ay) && known(bx, by);
        let (start, own) = (Point2::new(ax.at, ay.at), Point2::new(bx.at, by.at));
        if a == b || (told && start == own) {
            return Ok(Some(b));
        }
        // each is asked over all its range: from here on the place in it stands for it
        let Some(facing) = self.facing(a) else {
            return Ok(None);
        };
        let far = self.facing(b);
        if !known(bx, by) && far.is_none() {
            return Ok(None);
        }
        // `b` as it is read, and all its range, held to the way `a` faces: each within a quarter turn
        // of a place between them does not say so
        let faced = far.is_some_and(|n| n.dot(facing) > 0.0)
            && (known(bx, by) || self.one_way_about(bx, by, facing));
        let a = start;
        let Some(a) = self.inside(a, budget, stop)? else {
            return Ok(None);
        };
        let there = own;
        let Some(own) = self.inside(there, budget, stop)? else {
            return Ok(None);
        };
        // the way out to `b` past an open end is a part of the way from `a`: it may turn off from the way
        // `a` faces and back again before it is at `b`
        if there != own && !self.way_clear((own, there), facing, (budget, stop))? {
            return Ok(None);
        }
        if a == own {
            return Ok(faced.then_some(b));
        }
        let (x, y) = (u.near(own.x, a.x), v.near(own.y, a.y));
        let to = Point2::new(x.at, y.at);
        // the copy may be a rounding off the place itself: nothing turns back between the two
        let copied = faced && (known(x, y) || self.one_way_about(x, y, facing));
        if copied && self.way_clear((a, to), facing, (budget, stop))? {
            return Ok(Some(b));
        }
        // `at` with its coordinate along the pole `p` taken from `line`
        let on_line = |p: &PoleFactor, at: Point2, line: Point2| match p.across() {
            ParamAxis::U => Point2::new(at.x, line.y),
            ParamAxis::V => Point2::new(line.x, at.y),
        };
        if let Some(p) = self.pole(own) {
            let end = on_line(p, own, a);
            if self.way_clear((a, end), facing, (budget, stop))? {
                return Ok(Some(end));
            }
        }
        if let Some(p) = self.pole(a) {
            let from = on_line(p, a, to);
            if copied && self.way_clear((from, to), facing, (budget, stop))? {
                return Ok(Some(b));
            }
        }
        if !faced {
            return Ok(None);
        }
        for (k, span) in spans.into_iter().enumerate() {
            if span.turns || !(span.lo.is_finite() && span.hi.is_finite()) {
                continue;
            }
            let (from, other) = if k == 0 {
                ([a.x, a.y], [own.x, own.y])
            } else {
                ([a.y, a.x], [own.y, own.x])
            };
            let (end, far) = if from[0] - span.lo < span.hi - from[0] {
                (span.lo, span.hi)
            } else {
                (span.hi, span.lo)
            };
            let (da, db) = ((from[0] - end).abs(), (other[0] - far).abs());
            let part = if da + db > 0.0 { da / (da + db) } else { 0.0 };
            let across = from[1] + part * (other[1] - from[1]);
            let place = |x: f64| {
                if k == 0 {
                    Point2::new(x, across)
                } else {
                    Point2::new(across, x)
                }
            };
            let (p, q) = (place(end), place(far));
            if self.s.point(p).distance(self.s.point(q)) > tol {
                continue;
            }
            let (Some(np), Some(nq)) = (self.facing(p), self.facing(q)) else {
                continue;
            };
            if np.dot(nq) > 0.0
                && self.way_clear((a, p), facing, (budget, stop))?
                && self.way_clear((q, own), facing, (budget, stop))?
            {
                return Ok(Some(b));
            }
        }
        Ok(None)
    }
}

/// The foot of `p` in the domain on the part of `s` that holds `uv`, and its distance (module docs).
/// `None` where the walk is not proved to stay on that part, or `s` has no normal at `uv`; from a
/// `uv` past an open end, also where the way into the domain is not ([`Parts::inside`]).
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` (one unit per step tried) runs out,
/// [`SurfaceError::Stopped`] when `stop` is set.
pub(crate) fn part_foot(
    s: &Surface,
    p: Point3,
    uv: Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point2, f64)>, SurfaceError> {
    let parts = Parts::new(s);
    // over all the range the place may be in, where taking its turns off rounds
    let [x, y] = parts.seats(uv);
    let known = Point2::new(x.at, y.at);
    let Some(facing) = parts.facing(uv) else {
        return Ok(None);
    };
    let parts = parts.ending_at(known);
    let [u, v] = parts.spans();
    let Some(mut at) = parts.inside(known, budget, stop)? else {
        return Ok(None);
    };
    let mut off = s.point(at).distance(p);
    // How far the rounding alone moves the surface's point, from the numbers it is worked out from: a step that
    // brings `p` no nearer than that only follows its last digits, and such steps can go on past `STEPS` (#4777).
    let rounding = Extent2d::from_point(at)
        .and_then(|here| s.box_over(here))
        .map_or(0.0, |b| b.size().length());
    for _ in 0..STEPS {
        let Some((mut step, mut alone)) = newton(s, at, p, SIDES) else {
            return Ok(None);
        };
        // On a knot line the step is the piece's it goes into.
        let sides = [side(step.x), side(step.y)];
        if sides != SIDES {
            let Some(there) = newton(s, at, p, sides) else {
                return Ok(None);
            };
            (step, alone) = there;
        }
        // At an end the surface goes on across; else the coordinate is held there, as it is on a
        // crease each side of which leads back to it, and the other goes alone.
        let mut held = [side(step.x) != sides[0], side(step.y) != sides[1]];
        // `at` and `off` stay the pair measured together: the step alone goes from the far copy.
        let mut from = at;
        if u.leaves(at.x, step.x) {
            let to = Point2::new(u.across(from.x), from.y);
            if u.turns && facing_at(s, to).is_some_and(|n| n.dot(facing) > 0.0) {
                from = to;
            } else {
                held[0] = true;
            }
        }
        if v.leaves(at.y, step.y) {
            let to = Point2::new(from.x, v.across(from.y));
            if v.turns && facing_at(s, to).is_some_and(|n| n.dot(facing) > 0.0) {
                from = to;
            } else {
                held[1] = true;
            }
        }
        step = match held {
            [false, false] => step,
            [true, false] => Point2::new(0.0, alone.y),
            [false, true] => Point2::new(alone.x, 0.0),
            [true, true] => Point2::new(0.0, 0.0),
        };
        // the whole step, as no shorter one promises more
        let last = off_plane(s, at, p, sides, step).is_some_and(|left| off - left <= rounding);
        let (mut next, mut proved) = (None, true);
        for _ in 0..STEPS {
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            budget.charge(1).map_err(SurfaceError::Exhausted)?;
            let to = Point2::new(
                (from.x + step.x).clamp(u.lo, u.hi),
                (from.y + step.y).clamp(v.lo, v.hi),
            );
            if to == from {
                break;
            }
            let there = s.point(to).distance(p);
            if there < off {
                proved = Extent2d::from_bounds(
                    from.x.min(to.x),
                    from.y.min(to.y),
                    from.x.max(to.x),
                    from.y.max(to.y),
                )
                .is_some_and(|r| parts.one_way(r, facing));
                if proved {
                    next = Some((to, there));
                    break;
                }
            }
            step = Point2::new(0.5 * step.x, 0.5 * step.y);
        }
        let Some((to, there)) = next else {
            // no place beside this one is nearer, or none is proved on this part
            return Ok(proved.then_some((at, off)));
        };
        if facing_at(s, to).is_none() {
            return Ok(None);
        }
        (at, off) = (to, there);
        if last {
            return Ok(Some((at, off)));
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::{Circle, Curve, Curve2, Line};
    use scx_num::cert::Proofs;
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;
    use crate::{
        Offset, PcurveAim, PcurveFitError, PcurveStart, Procedural, Sphere, pcurve_standing_from,
        spline_pcurve,
    };

    /// A flat strip whose x runs forward to u = 0.5 and back again.
    fn turned(d: f64) -> Surface {
        let x = [-1.0, 0.25 * d, 0.4375 * d, d, 0.75 * d, 0.0];
        let points = x.iter().flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]]);
        let u = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.4375, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(6, 2, points.collect()).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// Row PF9496, t2's net: Newton's first step from the start leaps the turn at u = 0.5 and ends
    /// at u = 0.75 with nothing left over, where the strip faces down. The foot on the start's own
    /// part is a span on, and faces up. From past the turn it is the other one.
    #[test]
    fn a_foot_stays_on_its_side_of_a_turn() {
        let d = 1.0 / 2_097_152.0;
        let s = turned(d);
        let p = Point3::new(0.75 * d, 0.5, 0.0);
        let foot = |u: f64| {
            let tol = Length::from_mm(1e-5);
            let near = (Point2::new(u, 0.5), tol);
            s.foot_by(p, near, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
        };
        let up = |at: Point2| s.normal(at, SIDES).unwrap().as_vec().z;
        for from in [0.3, 0.375, 0.4375, 0.49] {
            let at = foot(from).unwrap();
            assert!(
                (at.x - (0.4375 + 0.3125 / 9.0)).abs() < 1e-9,
                "{from}: {at:?}"
            );
            assert!(
                up(at) > 0.0 && s.point(at).distance(p) < 1e-15,
                "{from}: {at:?}"
            );
        }
        let past = foot(0.6).unwrap();
        assert!((past.x - 0.75).abs() < 1e-9 && up(past) < 0.0, "{past:?}");
        // on the turn itself neither part is told
        assert_eq!(foot(0.5), None);
    }

    /// The ruled net of #4777, moved by `far` along each axis.
    fn ruled(far: f64) -> Surface {
        let low = [
            [12.496089815379731, 11.61081846417533, 0.0],
            [12.585292841455965, 10.374350896642262, -5.70256366639567],
            [12.674495867532197, 9.137883329109197, -11.40512733279134],
            [12.763698893608431, 7.90141576157613, -17.10769099918701],
        ];
        let high = [
            [-19.23736495765292, 4.701999806772769, 0.0],
            [-18.095447193348384, 5.578050696746255, -6.119265971692109],
            [-16.953529429043847, 6.454101586719741, -12.238531943384219],
            [-15.81161166473931, 7.330152476693226, -18.35779791507633],
        ];
        net_of(low, high, far)
    }

    /// The net ruled from the cubic with the control points `low` to that with `high`, moved by `far` along each
    /// axis.
    fn net_of(low: [[f64; 3]; 4], high: [[f64; 3]; 4], far: f64) -> Surface {
        let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = low.into_iter().zip(high).flat_map(|(a, b)| [a, b]);
        let points = points.map(|p| p.map(|x| x + far)).collect();
        let net = Net::new(4, 2, points).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// #4777: a place on a ruled net asked from a few roundings beside it. Every step toward it came
    /// nearer by the rounding of the surface's point alone, until the steps were used up, and a place
    /// the walk was at from the start had no foot.
    #[test]
    fn a_place_a_few_roundings_from_the_start_has_its_foot() {
        let s = ruled(0.0);
        let tol = Length::from_mm(1e-5);
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let mut held = |v: f64, from: f64| {
            let (p, start) = (s.point(Point2::new(0.0, v)), Point2::new(0.0, from));
            let at = s.foot_by(p, (start, tol), budget, &stop).unwrap();
            let at = at.unwrap_or_else(|| panic!("{v} from {from}"));
            // no further off than two copies of one place, this far from the origin
            let off = s.point(at).distance(p);
            assert!(off < 1e-13, "{v} from {from}: {off}");
        };
        held(0.0006805888884683579, 0.0006805888884686101);
        for i in 1..400 {
            let v = f64::from(i) / 401.0;
            for by in [3, 10, 100, 1000] {
                held(v, f64::from_bits(v.to_bits() - by));
                held(v, f64::from_bits(v.to_bits() + by));
            }
        }
    }

    /// #4777: a place off the surface is never come to, and the steps that follow the last digits of its distance
    /// went on there too, each with many tries. The walk ends at the foot, near the origin and far from it.
    #[test]
    fn a_place_off_the_surface_has_its_foot_in_a_few_tries() {
        const ENOUGH: u64 = 1 << 20;
        let stop = Stop::new();
        let mut most = 0;
        for far in [0.0, 1e4, 1e6] {
            let s = ruled(far);
            for lift in [1e-11, 1e-9, 1e-7, 1e-5, 1e-3] {
                for i in 1..100_u32 {
                    let uv = Point2::new(f64::from(i * 37 % 101) / 101.0, f64::from(i) / 101.0);
                    let p = s.point(uv) + s.normal(uv, SIDES).unwrap().as_vec() * lift;
                    for by in [1e-15, 1e-10, 1e-5, 1e-2] {
                        let start = Point2::new(uv.x + by, uv.y - by);
                        let mut budget = Budget::new(ENOUGH);
                        let (at, off) = part_foot(&s, p, start, &mut budget, &stop)
                            .unwrap()
                            .unwrap_or_else(|| panic!("{far} {lift} {i} {by}"));
                        let (wide, beside) = (off - lift, s.point(at).distance(s.point(uv)));
                        let rounding = 1e-14 * (100.0 + far);
                        assert!(wide.abs() <= rounding, "{far} {lift} {i} {by}: {wide:e}");
                        assert!(beside <= 1e-6, "{far} {lift} {i} {by}: {beside:e}");
                        most = most.max(ENOUGH - budget.remaining());
                    }
                }
            }
        }
        // 31, and 100 where it went on after the last digits
        assert!(most <= 50, "{most} tries");
    }

    /// A walk that is not there after its steps still says so: toward a place near the middle of a round each step goes
    /// a small part of the way, and none of them is as short as a rounding.
    #[test]
    fn a_walk_that_runs_out_of_steps_has_no_foot() {
        let arc = [[10.0, 0.0], [10.0, 5.5], [5.5, 10.0], [0.0, 10.0]];
        let at = |z: f64| arc.map(|[x, y]| [x, y, z]);
        let s = net_of(at(0.0), at(30.0), 0.0);
        let mid = Point2::new(0.5, 0.5);
        let inward = s.normal(mid, SIDES).unwrap().as_vec();
        let inward = if inward.x < 0.0 { inward } else { -inward };
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        for (deep, there) in [(5.0, true), (9.9, false)] {
            let p = s.point(mid) + inward * deep;
            let foot = part_foot(&s, p, Point2::new(0.3, 0.5), budget, &stop).unwrap();
            assert_eq!(foot.is_some(), there, "{deep}: {foot:?}");
        }
    }

    /// Row PF11780: an offset over a part of its base's domain, as a cropped face's is. At each corner
    /// of its box a point a hair in or out along the surface has its foot, a point off by more than
    /// the zone past the box has none, and the walk never ends outside the box.
    #[test]
    fn a_foot_at_the_corner_of_an_offset_s_box_is_found() {
        let row = |x: f64| [[x, 0.0, x * x], [x, 1.0, x * x + 0.3], [x, 2.0, x * x]];
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = [0.0, 0.4, 1.1, 1.5].iter().flat_map(|&x| row(x)).collect();
        let net = Net::new(4, 3, points).unwrap();
        let base = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
        let over = Extent2d::from_bounds(0.21, 0.13, 0.77, 0.61).unwrap();
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let made = Offset::new(base, Length::from_mm(0.1), over, 1e-7, budget, &stop).unwrap();
        let s = Surface::Procedural(Arc::new(Procedural::new(made).unwrap()));
        let tol = Length::from_mm(1e-5);
        for (x, y) in [(0.21, 0.13), (0.77, 0.13), (0.77, 0.61), (0.21, 0.61)] {
            let corner = Point2::new(x, y);
            for by in [0.0, 1e-15, -1e-15, 1e-9, -1e-9] {
                for (a, b) in [(1.0, 0.0), (0.0, 1.0), (1.0, 1.0), (1.0, -1.0)] {
                    let p = s.point(Point2::new(x + a * by, y + b * by));
                    let at = s.foot_by(p, (corner, tol), budget, &stop).unwrap();
                    let at = at.unwrap_or_else(|| panic!("{corner:?} {by} {a} {b}"));
                    assert!(over.contains_point(at, 0.0), "{at:?}");
                    assert!(s.point(at).distance(p) < 1e-8, "{at:?}");
                }
            }
            let out = Point2::new(x + (x - 0.49).signum() * 1e-3, y);
            let far = s.foot_by(s.point(out), (corner, tol), budget, &stop);
            assert_eq!(far.unwrap(), None, "{corner:?}");
        }
    }

    /// A point only the other part passes has no foot on the start's.
    #[test]
    fn a_point_of_the_other_part_alone_has_no_foot() {
        let s = turned(1.0);
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let p = Point3::new(1.0 + 1e-3, 0.5, 0.0);
        let near = (Point2::new(0.45, 0.5), Length::from_mm(1e-5));
        assert_eq!(s.foot_by(p, near, budget, &stop).unwrap(), None);
        assert!(s.invert(p, None, None, budget, &stop).is_ok());
    }

    /// A line on t2's strip (review 1319W): a spike a hair wide at u = 0.453 stands between the
    /// known place and the line's image at u = 0.479, and past the turn at u = 0.5 the strip
    /// passes the line again, facing down. The pcurve is up or there is none, never down: in
    /// the fit in either mode and in the exact forms.
    #[test]
    fn a_pcurve_from_a_known_place_is_not_on_the_part_that_turned_back() {
        let d = 1.0 / 2_097_152.0;
        let x = [-1.0, 0.25, 0.4375, 0.4375, 0.625, 1.0, 0.75, 0.5];
        let points = x.iter().enumerate().flat_map(|(i, &x)| {
            let x = if i == 0 { x } else { x * d };
            let z = if i == 3 { d } else { 0.0 };
            [[x, 0.0, z], [x, 1.0, z]]
        });
        let u = vec![
            0.0, 0.0, 0.25, 0.4375, 0.453_125, 0.468_75, 0.5, 0.75, 1.0, 1.0,
        ];
        let u = KnotVector::new(1, u).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(8, 2, points.collect()).unwrap();
        let s = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
        let from = Point3::new(0.75 * d, 0.25, 0.0);
        let line = Curve::Line(Line::new(from, Vec3::new(0.0, 1.0, 0.0)).unwrap());
        let ways = |u: f64| {
            let start = (0.0, Point2::new(u, 0.25));
            ways_up(followed(&line, &s, (0.0, 0.5), start).to_vec(), &s)
        };
        // over the spike: no part is told
        assert_eq!(ways(0.375), [None; 3]);
        // past it, before the turn: up; past the turn: down
        assert_eq!(ways(0.48), [Some(true); 3]);
        assert_eq!(ways(0.7), [Some(false); 3]);
    }

    /// Whether each curve runs where the strip faces up.
    fn ways_up(curves: Vec<Option<Curve2>>, s: &Surface) -> Vec<Option<bool>> {
        let up = |c: Curve2| {
            let ts = [0.0, 0.25, 0.5];
            let ways = ts.map(|t| s.normal(c.point(t), SIDES).unwrap().as_vec().z > 0.0);
            assert!(ways.iter().all(|w| *w == ways[0]));
            ways[0]
        };
        curves.into_iter().map(|c| c.map(up)).collect()
    }

    /// The fits of `line` over `over` from the place `start`, in Prove and in Sample, and its exact form.
    fn followed(
        line: &Curve,
        s: &Surface,
        over: (f64, f64),
        (at, uv): (f64, Point2),
    ) -> [Option<Curve2>; 3] {
        let over = Extent1d::new(over.0, over.1).unwrap();
        let res = Resolution::default();
        let start = Some(PcurveStart { at, uv });
        let fit = |proofs| {
            let aim = PcurveAim {
                start,
                ..PcurveAim::within(5e-6).with_proofs(proofs)
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let fit = spline_pcurve(line, s, over, aim, res, &mut budget, &stop);
            fit.ok().map(|f| f.curve())
        };
        let exact = pcurve_standing_from(line, s, over, start, res);
        [
            fit(Proofs::Prove),
            fit(Proofs::Sample),
            exact.ok().map(|f| f.0),
        ]
    }

    /// Only the row the line starts on is narrow (review 1324K): each of its places is one point to the
    /// tolerance, and it has two feet with a normal of their own, at u = 0.4722 facing up and
    /// past the turn at u = 0.5 facing down. The way to the coordinate the start has says nothing of
    /// either. From a start on each side of the narrow row, and on each side of the turn, the pcurve is
    /// on the start's own part.
    #[test]
    fn a_narrow_row_does_not_lend_its_place_to_the_other_part() {
        let d = 1.0 / 2_097_152.0;
        for wide in [d, 2.0 * d] {
            let y = 0.25 + wide;
            let v = [0.0, 0.25, y, 1.0];
            let x = [-1.0, 0.25 * d, 0.4375 * d, d, 0.75 * d, 0.5 * d];
            let points = x.iter().enumerate().flat_map(|(i, &x)| {
                v.iter()
                    .enumerate()
                    .map(move |(j, &v)| [if i == 0 && j > 1 { 0.0 } else { x }, v, 0.0])
            });
            let u = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.4375, 0.5, 0.75, 1.0, 1.0]).unwrap();
            let kv = KnotVector::new(1, vec![0.0, 0.0, 0.25, y, 1.0, 1.0]).unwrap();
            let net = Net::new(6, 4, points.collect()).unwrap();
            let s = Surface::Nurbs(Arc::new(NurbsSurface::new(u, kv, net, None).unwrap()));
            let from = Point3::new(0.75 * d, y, 0.0);
            let line = Curve::Line(Line::new(from, Vec3::new(0.0, 1.0, 0.0)).unwrap());
            for (u, up) in [(0.375, true), (0.48, true), (0.7, false)] {
                for v in [0.25, y] {
                    let start = (0.0, Point2::new(u, v));
                    let ways = followed(&line, &s, (0.0, 0.5), start);
                    assert_eq!(ways_up(ways.to_vec(), &s), [Some(up); 3], "{u} {v}");
                }
            }
        }
    }

    /// A line of the net itself may run over a turn of the net and back (review 1324K): the row
    /// v = 0 is the straight line at its own pace, facing up at both ends and down between. No form or
    /// fit runs over that, wherever it starts. The same net with no turn has all three.
    #[test]
    fn a_line_of_the_net_that_turns_over_and_back_is_no_pcurve() {
        let strip = |h: f64| {
            let u = [0.0, 0.4375, 0.5, 0.5625, 1.0];
            let points = u.iter().flat_map(|&u| {
                let y = if u == 0.5 { h } else { 0.25 };
                [[u, 0.0, 0.0], [u, y, 0.0], [u, 1.0, 0.0]]
            });
            let net = Net::new(5, 3, points.collect()).unwrap();
            let u = KnotVector::new(1, vec![0.0, 0.0, 0.4375, 0.5, 0.5625, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 0.25, 1.0, 1.0]).unwrap();
            Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
        };
        let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let line = Curve::Line(line);
        for at in [0.0, 0.25, 0.5, 1.0] {
            let start = (at, Point2::new(at, 0.0));
            for h in [-0.25, -1e-6] {
                let ways = followed(&line, &strip(h), (0.0, 1.0), start);
                assert_eq!(ways, [None, None, None], "{h} from {at}");
            }
            for way in followed(&line, &strip(0.25), (0.0, 1.0), start) {
                let way = way.unwrap();
                for t in [0.0, 0.3, 0.5, 1.0] {
                    assert!((way.point(t) - Point2::new(t, 0.0)).length() < 1e-9);
                }
            }
        }
    }

    /// The same along a knot line inside the net, whichever of its two sides turns over: the net's
    /// own piece there is one side's alone.
    #[test]
    fn a_line_inside_the_net_is_held_on_both_its_sides() {
        let strip = |low: f64, high: f64| {
            let u = [0.0, 0.4375, 0.5, 0.5625, 1.0];
            let points = u.iter().flat_map(|&u| {
                let (a, b) = if u == 0.5 { (low, high) } else { (-0.25, 0.25) };
                [[u, a, 0.0], [u, 0.0, 0.0], [u, b, 0.0]]
            });
            let net = Net::new(5, 3, points.collect()).unwrap();
            let u = KnotVector::new(1, vec![0.0, 0.0, 0.4375, 0.5, 0.5625, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
            Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
        };
        let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let line = Curve::Line(line);
        for at in [0.0, 0.25, 1.0] {
            let start = (at, Point2::new(at, 0.5));
            for (low, high) in [(0.25, 0.25), (-0.25, -0.25)] {
                let ways = followed(&line, &strip(low, high), (0.0, 1.0), start);
                assert_eq!(ways, [None, None, None], "{low} {high} from {at}");
            }
            let ways = followed(&line, &strip(-0.25, 0.25), (0.0, 1.0), start);
            assert!(ways.iter().all(Option::is_some), "from {at}");
        }
    }

    /// Three quarters of a ring of eight flat walls: its rim is a line of the net that turns
    /// further than a quarter from where it starts and never back. It keeps its exact form.
    #[test]
    fn a_line_of_the_net_that_turns_far_and_never_back_keeps_its_form() {
        let q = std::f64::consts::FRAC_1_SQRT_2;
        let ring = [
            [1.0, 0.0],
            [q, q],
            [0.0, 1.0],
            [-q, q],
            [-1.0, 0.0],
            [-q, -q],
            [0.0, -1.0],
        ];
        let points = ring
            .iter()
            .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 1.0]]);
        let inner = (1..6).map(f64::from);
        let u = [0.0, 0.0].into_iter().chain(inner).chain([6.0, 6.0]);
        let u = KnotVector::new(1, u.collect()).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = NurbsSurface::new(u, v, Net::new(7, 2, points.collect()).unwrap(), None).unwrap();
        let rim = Curve::Nurbs(Arc::new(n.iso(ParamAxis::V, 1.0).unwrap()));
        let s = Surface::Nurbs(Arc::new(n));
        for at in [0.0, 3.5, 6.0] {
            let [.., exact] = followed(&rim, &s, (0.0, 6.0), (at, Point2::new(at, 1.0)));
            let exact = exact.unwrap();
            for t in [0.0, 2.5, 6.0] {
                assert!((exact.point(t) - Point2::new(t, 1.0)).length() < 1e-12);
            }
        }
    }

    /// Past an open end the net goes on as its last piece does, and may turn over there and pass the end's
    /// points again (review 1337L): `S(u, v) = (u, v (v + d), 0)` turns back at `v = -d/2`, and its side
    /// `v = 0` is passed again at `v = -d`, facing down. A known place there is not the side's: no form
    /// and no fit is told by it, and no foot. From the side itself, and from a place past the end
    /// before the turn, all are. At either end, along either direction.
    #[test]
    fn a_place_past_an_open_end_is_not_the_end_s_own() {
        let strip = |d: f64, far: bool, across: bool| {
            let mut y = [0.0, 0.5 * d, 1.0 + d];
            if far {
                y.reverse();
            }
            let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let bend = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let net = if across {
                let points = y.iter().flat_map(|&y| [[0.0, y, 0.0], [1.0, y, 0.0]]);
                let net = Net::new(3, 2, points.collect()).unwrap();
                NurbsSurface::new(bend, line, net, None)
            } else {
                let points = [0.0, 1.0]
                    .iter()
                    .flat_map(|&x| y.map(|y| [x, y, 0.0]))
                    .collect();
                NurbsSurface::new(line, bend, Net::new(2, 3, points).unwrap(), None)
            };
            Surface::Nurbs(Arc::new(net.unwrap()))
        };
        let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let line = Curve::Line(line);
        let p = line.point(0.5);
        for d in [0.125, 1.0 / 4096.0, 1.0 / 262_144.0] {
            for (far, across) in [(false, false), (true, false), (false, true), (true, true)] {
                let s = strip(d, far, across);
                let place = |past: f64| {
                    let v = if far { 1.0 + past } else { -past };
                    if across {
                        Point2::new(v, 0.5)
                    } else {
                        Point2::new(0.5, v)
                    }
                };
                let up = |at: Point2| s.normal(at, SIDES).unwrap().as_vec().z > 0.0;
                let foot = |at: Point2| {
                    let near = (at, Length::from_mm(1e-5));
                    s.foot_by(p, near, &mut Budget::unlimited(), &Stop::new())
                        .unwrap()
                };
                let end = up(place(0.0));
                let on = place(d);
                assert!(s.point(on).distance(p) < 1e-15 && up(on) != end);
                let ways = followed(&line, &s, (0.0, 1.0), (0.5, on));
                assert_eq!(ways, [None, None, None], "{d} {far} {across}");
                assert_eq!(foot(on), None, "{d} {far} {across}");
                for past in [0.0, 1e-3 * d] {
                    let ways = followed(&line, &s, (0.0, 1.0), (0.5, place(past)));
                    for way in ways {
                        let way = way.unwrap();
                        for t in [0.0, 0.5, 1.0] {
                            let at = way.point(t);
                            assert!(s.point(at).distance(line.point(t)) < 1e-5);
                            assert_eq!(up(at), end, "{d} {far} {across} {past}");
                        }
                    }
                    let at = foot(place(past)).unwrap();
                    assert!((at - place(0.0)).length() < 1e-9, "{at:?}");
                }
            }
        }
    }

    /// Every place along a real pole is one point: a place on it is reached on the line across it,
    /// and left on another, where the net faces alike all round it. A side 1e-7 long is no pole: its
    /// places are held to their own coordinates.
    #[test]
    fn a_pole_is_reached_on_its_own_line_and_a_short_side_is_none() {
        let fan = |wide: f64| {
            let rim = [[1.0, 0.0], [0.8, 0.6], [0.0, 1.0]];
            let points = rim
                .iter()
                .enumerate()
                .flat_map(|(i, p)| [[wide * [0.0, 1.0, 0.2][i], 0.0, 0.0], [p[0], p[1], 0.0]]);
            let u = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            NurbsSurface::new(u, v, Net::new(3, 2, points.collect()).unwrap(), None).unwrap()
        };
        let way = |n: &NurbsSurface<3>, a: [f64; 2], b: [f64; 2]| {
            let s = Surface::Nurbs(Arc::new(n.clone()));
            let way = (Point2::new(a[0], a[1]), Point2::new(b[0], b[1]));
            Parts::with_poles(&s, n, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .same_part(way, 1e-5, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
        };
        let pole = fan(0.0);
        assert!(way(&pole, [0.1, 0.5], [0.9, 0.0]).is_some());
        assert!(way(&pole, [0.9, 0.5], [0.1, 0.0]).is_some());
        assert_eq!(
            way(&pole, [0.9, 0.0], [0.1, 0.5]),
            Some(Point2::new(0.1, 0.5))
        );
        // along the side x runs on to u = 0.5 and then back, and across it y grows: there
        // `S_u x S_v` points up before u = 0.5, and down after it as the rest of the net does
        let short = fan(1e-7);
        assert_eq!(way(&short, [0.9, 0.5], [0.1, 0.0]), None);
        assert_eq!(way(&short, [0.1, 0.0], [0.9, 0.5]), None);
        let kept = Some(Point2::new(0.9, 0.0));
        assert_eq!(way(&short, [0.1, 0.5], [0.9, 0.0]), kept);
    }

    /// Row PF9496, the ball pocket of row PF10223: a turned ball's pole is one point in the net's control
    /// points, but their products with the weights are rounded, so the stored points are not in
    /// proportion. It is a pole all the same: a meridian known half way up is followed to it, on its own
    /// line. Newton ends on any line at the pole, or a hair beside it, where the net's own normal is lost.
    #[test]
    fn a_turned_ball_s_pole_is_reached_from_a_known_place() {
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let (mm, turn) = (Length::from_mm, std::f64::consts::FRAC_PI_2);
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let (mut rounded, mut hairs) = (0, 0);
        let (mut crossed, mut bad) = (Vec::new(), Vec::new());
        for i in 0..64 {
            let a = |k: f64| fmath::sin(k * f64::from(i) + k);
            let middle = Point3::new(12.0 * a(1.3), 9.0 * a(2.1), 7.0 * a(3.7));
            let (z, x) = (
                Vec3::new(a(1.1), a(2.3), a(0.7)),
                Vec3::new(a(2.9), a(1.7), a(3.1)),
            );
            let at = Frame::new(middle, z, x).unwrap();
            let ball = Sphere::new(at, mm(3.0), Sense::Forward).unwrap();
            let n = ball.to_nurbs(&whole).unwrap();
            rounded += u32::from(!n.one_point_exactly(ParamAxis::U, 0.0));
            // as it is, and with the period a face all round has
            let n = if i % 2 == 0 { n } else { n.with_periods() };
            let s = Surface::Nurbs(Arc::new(n.clone()));
            let parts = Parts::with_poles(&s, &n, budget, stop).unwrap();
            assert_eq!(parts.poles.len(), 2, "{i}");
            let hair = Point2::new(0.03, 5.5e-17);
            hairs += u32::from(facing_at(&s, hair).is_none());
            let there = parts.same_part((Point2::new(0.0, 0.007), hair), 5e-6, budget, stop);
            assert_eq!(there, Ok(Some(hair)), "{i}");
            // and beside the pole at the high end
            let hair = Point2::new(0.03, 1.0_f64.next_down());
            let there = parts.same_part((Point2::new(0.0, 0.993), hair), 5e-6, budget, stop);
            assert_eq!(there, Ok(Some(hair)), "{i}");
            // from the pole's place on the cut to a foot a hair on its other side, and back
            let (cut, over_it) = (Point2::new(0.0, 0.0), Point2::new(1.0 - 7e-16, 0.005));
            let there = parts.same_part((cut, over_it), 5e-6, budget, stop);
            crossed.extend((there != Ok(Some(over_it))).then_some(i));
            let back = parts.same_part((over_it, cut), 5e-6, budget, stop);
            crossed.extend((!matches!(back, Ok(Some(_)))).then_some(i));
            // the net's first line, by the angle from the pole at v = 0, and from the one at v = 1
            let (ax, az) = (Vec3::from(at.x()), Vec3::from(at.z()));
            for end in [-1.0, 1.0] {
                let arc = Frame::new(middle, az.cross(ax) * end, az * end).unwrap();
                let arc = Curve::Circle(Circle::new(arc, mm(3.0), Sense::Forward).unwrap());
                let over = Extent1d::new(0.0, 1.29).unwrap();
                let known = ball.from_step(Point2::new(0.0, end * (turn - 1.2)));
                let aim = PcurveAim::within(5e-6).from_known(1.2, known);
                match spline_pcurve(&arc, &s, over, aim, Resolution::default(), budget, stop) {
                    Err(e) => bad.push((i, end, format!("{e:?}"))),
                    Ok(fit) => {
                        for k in 0..=8 {
                            let t = 1.29 * f64::from(k) / 8.0;
                            let uv = fit.curve().point(t);
                            // either copy of the cut
                            assert!((uv.x - uv.x.round()).abs() < 1e-6, "{i} {t}: {uv:?}");
                            assert!(s.point(uv).distance(arc.point(t)) <= 5e-6, "{i} {t}");
                        }
                    }
                }
            }
        }
        assert!(rounded > 0 && hairs > 0, "{rounded} {hairs}");
        assert!(bad.is_empty() && crossed.is_empty(), "{bad:?} {crossed:?}");
    }

    /// A fan of straight rows about one point, closed after one turn of `knots`' domain, with that period.
    /// The pole is at the `high` or low end of the direction across, and the way round runs along v
    /// where `swapped`.
    fn closed_fan(rim: &[[f64; 2]], knots: &[f64], high: bool, swapped: bool) -> NurbsSurface<3> {
        let round = KnotVector::new(1, knots.to_vec()).unwrap();
        let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let row = |j: usize| {
            rim.iter().map(move |p| {
                if j == usize::from(high) {
                    [0.0; 3]
                } else {
                    [p[0], p[1], 0.0]
                }
            })
        };
        let net = if swapped {
            let points = row(0).chain(row(1)).collect();
            NurbsSurface::new(line, round, Net::new(2, rim.len(), points).unwrap(), None)
        } else {
            let points = row(0).zip(row(1)).flat_map(|(a, b)| [a, b]).collect();
            NurbsSurface::new(round, line, Net::new(rim.len(), 2, points).unwrap(), None)
        };
        net.unwrap().with_periods()
    }

    /// Row PF9496, t2's net (review 1353N): a flat fan that turns back over itself at its cut, up before it
    /// and down after it. The two spellings of the cut are one line the net turns back at, beside
    /// the pole as anywhere, and neither is on a part. The pole's factor holds one turn and says
    /// up at one spelling and down at the other. With the second row moved the fan goes on round.
    #[test]
    fn a_cut_a_fan_turns_back_at_is_on_no_part() {
        let folded = [
            [1.0, 0.0],
            [0.0, -0.5],
            [-1.0, 0.0],
            [0.0, -1.0],
            [1.0, 0.0],
        ];
        let mut open = folded;
        open[1] = [0.0, 1.0];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for (base, period) in [(0.0, 1.0), (0.3, 0.7), (100.0, 1.1)] {
            let knots = [0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0].map(|k| base + period * k);
            for (high, swapped) in [(false, false), (true, false), (false, true), (true, true)] {
                for (rim, turns_back) in [(&folded, true), (&open, false)] {
                    let n = closed_fan(rim, &knots, high, swapped);
                    let s = Surface::Nurbs(Arc::new(n.clone()));
                    let parts = Parts::with_poles(&s, &n, &mut budget, &stop).unwrap();
                    assert_eq!(parts.poles.len(), 1);
                    let around = parts.spans()[usize::from(swapped)];
                    assert!(around.turns);
                    let place = |k: f64, c: f64| {
                        // the ends as they are stored
                        let x = match k {
                            0.0 => around.lo,
                            1.0 => around.hi,
                            k => base + period * k,
                        };
                        let c = if high { 1.0 - c } else { c };
                        if swapped {
                            Point2::new(c, x)
                        } else {
                            Point2::new(x, c)
                        }
                    };
                    // The number stored for turn `k` of the cut may be a rounding before it or past it:
                    // a place on that side, and on its part. Exact, as the numbers taken off are near.
                    let beside = |from: f64, k: f64| {
                        let (turns, lost) = two_prod(k, around.period);
                        let at = place(k, 0.1);
                        let x = if swapped { at.y } else { at.x };
                        let past = (x - around.lo - turns) - lost;
                        let on_a_copy = k.fract() == 0.0 && k != 0.0 && k != 1.0;
                        on_a_copy
                            && if from.rem_euclid(1.0) < 0.5 {
                                past > 0.0
                            } else {
                                past < 0.0
                            }
                    };
                    let what = format!("{base} {high} {swapped} {turns_back}");
                    // told of the place alone, on the pole and beside it
                    for (cut, c) in [(0.0, 0.0), (1.0, 0.0), (0.0, 0.1), (1.0, 0.1)] {
                        let none = parts.facing(place(cut, c)).is_none();
                        assert_eq!(none, turns_back, "{what} {cut} {c}");
                    }
                    for (a, b) in [
                        (0.99, 1.0),
                        (0.99, 0.0),
                        (0.01, 0.0),
                        (0.01, 1.0),
                        (0.99, 1.00001),
                        (0.01, -0.00001),
                        (2.99, 3.0),
                        (-1.99, -2.0),
                        (0.01, 3.0),
                    ] {
                        let doubt = turns_back && beside(a, b);
                        let (a, b) = (place(a, 0.1), place(b, 0.1));
                        for (a, b) in [(a, b), (b, a)] {
                            let there = parts.same_part((a, b), 5e-6, &mut budget, &stop);
                            // so near the cut the place may be declined, or told on its true side
                            if doubt && there == Ok(Some(b)) {
                                continue;
                            }
                            let wanted = (!turns_back).then_some(b);
                            assert_eq!(there, Ok(wanted), "{what} {a:?} {b:?}");
                        }
                    }
                    // a path that touches the cut and turns back, on three copies of it, from both sides
                    for (from, cut) in [(0.98, 1.0), (0.02, 0.0), (2.98, 3.0), (-1.98, -2.0)] {
                        let ends = [place(from, 0.1), place(cut, 0.15), place(from, 0.2)];
                        // the touch is at no middle of a piece
                        let at = KnotVector::new(1, vec![0.0, 0.0, 0.3, 1.0, 1.0]).unwrap();
                        let path = NurbsCurve::new(at, ends.map(Point2::to_array).to_vec(), None);
                        let path = Curve2::Nurbs(Arc::new(path.unwrap()));
                        let there = parts.unturned(&path, (0.0, 1.0), &mut budget, &stop);
                        // one that ends short of the cut may be told or not
                        if turns_back && beside(from, cut) {
                            assert!(there.is_ok(), "{what} {from} {there:?}");
                        } else {
                            assert_eq!(there, Ok(!turns_back), "{what} {from}");
                        }
                    }
                    // clear of the cut the parts are told on both
                    let way = (place(0.8, 0.1), place(0.99, 0.1));
                    assert_eq!(
                        parts.same_part(way, 5e-6, &mut budget, &stop),
                        Ok(Some(way.1))
                    );
                }
            }
        }
    }

    /// Row PF9496, t2's nets (review 1357E): the surface turns back between two places a rounding apart,
    /// or a turn of 2^49 away between two far apart, and they are the same point. Taken home they are the
    /// places they were, one on each part. On a fan that goes on round both pairs are on one part.
    #[test]
    fn a_turn_away_a_place_keeps_its_side_of_a_fold() {
        let h = f64::EPSILON;
        let near = [0.0, 0.0, 1.5 * h, 3.0 * h, 0.75, 1.0, 1.0];
        let far = [0.0, 0.0, 0.09375, 0.1875, 0.75, 1.0, 1.0];
        let back = [[1.0, 0.0], [0.0, 1.0], [1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
        let folded = [
            [1.0, 0.0],
            [0.0, -0.5],
            [-1.0, 0.0],
            [0.0, -1.0],
            [1.0, 0.0],
        ];
        let open = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
        let shift = 562_949_953_421_312.0;
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for swapped in [false, true] {
            for (rim, knots, pair, turns, turns_back) in [
                (&back, &near, [h, 2.0 * h], [0.0, 1.0], true),
                (&open, &near, [h, 2.0 * h], [0.0, 1.0], false),
                (&folded, &far, [0.125, 0.25], [0.0, shift], true),
                (&open, &far, [0.125, 0.25], [0.0, shift], false),
            ] {
                let n = closed_fan(rim, knots, false, swapped);
                let s = Surface::Nurbs(Arc::new(n.clone()));
                let parts = Parts::with_poles(&s, &n, &mut budget, &stop).unwrap();
                for turn in turns {
                    let [a, b] = pair.map(|k| {
                        let x = k + turn;
                        assert_eq!(x - turn, k);
                        if swapped {
                            Point2::new(0.1, x)
                        } else {
                            Point2::new(x, 0.1)
                        }
                    });
                    let what = format!("{swapped} {turn} {turns_back} {pair:?}");
                    for (a, b) in [(a, b), (b, a)] {
                        let there = parts.same_part((a, b), 5e-6, &mut budget, &stop);
                        assert_eq!(there, Ok((!turns_back).then_some(b)), "{what}");
                    }
                    assert_eq!(parts.alike(a, b), !turns_back, "{what}");
                    // the walk to a foot starts on the place's own side
                    for at in [a, b] {
                        let foot = part_foot(&s, s.point(at), at, &mut budget, &stop).unwrap();
                        if let Some((foot, _)) = foot {
                            assert!(parts.alike(foot, at), "{what} {at:?} {foot:?}");
                        }
                    }
                }
            }
        }
        // a base whose turns round: the place is in a range that holds the fold
        let knots = far.map(|k| 0.3 + 0.7 * k);
        for (rim, turns_back) in [(&folded, true), (&open, false)] {
            let n = closed_fan(rim, &knots, false, false);
            let s = Surface::Nurbs(Arc::new(n.clone()));
            let parts = Parts::with_poles(&s, &n, &mut budget, &stop).unwrap();
            // about a fold at the third knot, some turns on: the way it faces is that of its true side,
            // or it has none
            let up = |at: Point2| parts.facing(at).map(|n| n.z > 0.0);
            let before = up(Point2::new(knots[3] - 0.01, 0.1)).unwrap();
            let after = up(Point2::new(knots[3] + 0.01, 0.1)).unwrap();
            assert_eq!(before != after, turns_back);
            let mut none = 0;
            for k in [1.0, 2.0, 3.0, 5.0, -4.0] {
                let (turns, lost) = two_prod(k, parts.spans()[0].period);
                let mut x = knots[3] + turns;
                for _ in 0..6 {
                    x = x.next_down();
                }
                for _ in 0..13 {
                    // exact: the numbers taken off are near
                    let past = (x - turns - knots[3]) - lost;
                    match up(Point2::new(x, 0.1)) {
                        None => none += 1,
                        Some(n) => {
                            assert_eq!(n, if past < 0.0 { before } else { after }, "{k} {x}");
                        }
                    }
                    x = x.next_up();
                }
            }
            assert_eq!(none > 0, turns_back);
        }
    }

    /// Row PF9496, t2's nets (review 1372P): the turn taken off here is exact, and the net's own
    /// reading of the place rounds past the fold. The places are one point and the normals the
    /// surface gives for the two numbers are opposite, so neither is on the other's part.
    #[test]
    fn a_turn_away_a_place_is_where_the_net_reads_it() {
        let h = f64::EPSILON;
        let (low, high) = (-0.5 * h, 1.0 - 0.5 * h);
        let near = [low, low, 1.75 * h, 4.0 * h, 0.75, high, high];
        let far = [0.0625, 0.0625, 0.28125, 0.5, 0.75, 1.0625, 1.0625];
        let back = [[1.0, 0.0], [0.0, 1.0], [1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
        let open = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
        let shift = 562_949_953_421_312.0;
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for swapped in [false, true] {
            for (knots, a, turn) in [(&near, 2.0 * h, 1.0), (&far, 0.25, shift)] {
                for (rim, turns_back) in [(&back, true), (&open, false)] {
                    let n = closed_fan(rim, knots, false, swapped);
                    let s = Surface::Nurbs(Arc::new(n.clone()));
                    let parts = Parts::with_poles(&s, &n, &mut budget, &stop).unwrap();
                    let [a, b] = [a, a + turn].map(|x| {
                        if swapped {
                            Point2::new(0.1, x)
                        } else {
                            Point2::new(x, 0.1)
                        }
                    });
                    let what = format!("{swapped} {turn} {turns_back}");
                    let up = |at: Point2| s.normal(at, SIDES).unwrap().as_vec().z > 0.0;
                    assert_eq!(up(a) != up(b), turns_back, "{what}");
                    for (a, b) in [(a, b), (b, a)] {
                        let there = parts.same_part((a, b), 5e-6, &mut budget, &stop);
                        assert_eq!(there, Ok((!turns_back).then_some(b)), "{what}");
                    }
                    assert_eq!(parts.alike(a, b), !turns_back, "{what}");
                    // a walk from either place ends on the side the net is read at for it, or nowhere
                    for at in [a, b] {
                        let foot = part_foot(&s, s.point(at), at, &mut budget, &stop).unwrap();
                        assert!(turns_back || foot.is_some(), "{what} {at:?}");
                        if let Some((foot, _)) = foot {
                            assert_eq!(up(foot), up(at), "{what} {at:?} {foot:?}");
                        }
                    }
                }
            }
        }
    }

    /// Row PF9496, t2's nets (review 1373I): two places truly in one panel are read in the panels on
    /// either side of it. Each of those is within a quarter turn of the middle one, and on the steep
    /// net not of the other. What counts is the way the surface faces at the two numbers.
    #[test]
    fn two_places_read_either_side_of_one_are_held_to_each_other() {
        let knots = [
            0.078_125,
            0.078_125,
            0.234_375,
            0.257_812_5,
            0.75,
            1.078_125,
            1.078_125,
        ];
        let turns = [562_949_953_421_312.0, 281_474_976_710_656.0];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for (depth, steep) in [(-2.0, true), (-0.5, false)] {
            let rim = [[0.0, 0.0], [1.0, depth], [2.0, depth], [3.0, 0.0], [0.0; 2]];
            for swapped in [false, true] {
                let round = KnotVector::new(1, knots.to_vec()).unwrap();
                let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let row = |z: f64| rim.iter().map(move |p| [p[0], p[1], z]);
                let n = if swapped {
                    let points = row(0.0).chain(row(1.0)).collect();
                    NurbsSurface::new(line, round, Net::new(2, 5, points).unwrap(), None)
                } else {
                    let points = row(0.0).zip(row(1.0)).flat_map(|(a, b)| [a, b]).collect();
                    NurbsSurface::new(round, line, Net::new(5, 2, points).unwrap(), None)
                };
                let n = n.unwrap().with_periods();
                let s = Surface::Nurbs(Arc::new(n.clone()));
                let parts = Parts::with_poles(&s, &n, &mut budget, &stop).unwrap();
                let [a, b] = turns.map(|turn| {
                    if swapped {
                        Point2::new(0.5, turn + 0.25)
                    } else {
                        Point2::new(turn + 0.25, 0.5)
                    }
                });
                let what = format!("{depth} {swapped}");
                let way = |at: Point2| s.normal(at, SIDES).unwrap().as_vec();
                assert_eq!(way(a).dot(way(b)) < 0.0, steep, "{what}");
                for (a, b) in [(a, b), (b, a)] {
                    let there = parts.same_part((a, b), 5e-6, &mut budget, &stop);
                    assert_eq!(there, Ok((!steep).then_some(b)), "{what}");
                    assert_eq!(parts.alike(a, b), !steep, "{what}");
                    let foot = part_foot(&s, s.point(a), a, &mut budget, &stop).unwrap();
                    assert!(way(foot.unwrap().0).dot(way(a)) > 0.0, "{what}");
                }
            }
        }
    }

    /// Row PF9496: a place past an open end is held to the way the start faces as well, not only to
    /// that of the end between them. The wall over y = x^2, `x` from -0.2 to 1, goes on past -0.2.
    #[test]
    fn a_place_past_an_open_end_faces_as_the_start_does() {
        let along = KnotVector::new(2, vec![-0.2, -0.2, -0.2, 1.0, 1.0, 1.0]).unwrap();
        let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [[-0.2, 0.04], [0.4, -0.2], [1.0, 1.0]]
            .into_iter()
            .flat_map(|[x, y]| [[x, y, 0.0], [x, y, 1.0]])
            .collect();
        let n = NurbsSurface::new(along, line, Net::new(3, 2, points).unwrap(), None).unwrap();
        let s = Surface::Nurbs(Arc::new(n));
        let parts = Parts::new(&s);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let way = |at: Point2| s.normal(at, SIDES).unwrap().as_vec();
        let a = Point2::new(1.0, 0.5);
        for (x, alike) in [(-1.0, false), (-0.24, true)] {
            let b = Point2::new(x, 0.5);
            assert_eq!(way(a).dot(way(b)) > 0.0, alike, "{x}");
            for (a, b) in [(a, b), (b, a)] {
                let there = parts.same_part((a, b), 5e-6, &mut budget, &stop);
                assert_eq!(there, Ok(alike.then_some(b)), "{x}");
            }
        }
    }

    /// Row PF9496, t2's net (review 1374A): past its open end the wall over (3u, 3u^2 + 4u^3) turns
    /// more than a quarter turn from the way it faces at `u` = 1, and at -1/2 it is back within one. Out to
    /// -1/16 it is so all the way. Every place of it is within a quarter turn of the way it faces at -1/2.
    #[test]
    fn the_way_out_past_an_open_end_faces_as_the_start_does() {
        let along = KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
        let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let rim = [[0.0, 0.0], [1.0, 0.0], [2.0, 1.0], [3.0, 7.0]];
        let row = |z: f64| rim.iter().map(move |p| [p[0], p[1], z]);
        let stop = Stop::new();
        for swapped in [false, true] {
            let n = if swapped {
                let points = row(0.0).chain(row(1.0)).collect();
                let net = Net::new(2, 4, points).unwrap();
                NurbsSurface::new(line.clone(), along.clone(), net, None)
            } else {
                let points = row(0.0).zip(row(1.0)).flat_map(|(a, b)| [a, b]).collect();
                let net = Net::new(4, 2, points).unwrap();
                NurbsSurface::new(along.clone(), line.clone(), net, None)
            };
            let s = Surface::Nurbs(Arc::new(n.unwrap()));
            let parts = Parts::new(&s);
            let way = |at: Point2| s.normal(at, SIDES).unwrap().as_vec();
            for (from, to, middle, held) in [
                (1.0, -0.5, -0.25, false),
                (1.0, -0.0625, -0.03125, true),
                (-0.5, 1.0, -0.25, true),
            ] {
                let [a, b, middle] = [from, to, middle].map(|x| {
                    if swapped {
                        Point2::new(0.5, x)
                    } else {
                        Point2::new(x, 0.5)
                    }
                });
                let what = format!("{swapped} {from} {to}");
                assert!(way(a).dot(way(b)) > 0.0, "{what}");
                assert_eq!(way(a).dot(way(middle)) > 0.0, held, "{what}");
                let mut budget = Budget::unlimited();
                let there = parts.same_part((a, b), 5e-6, &mut budget, &stop);
                assert_eq!(there, Ok(held.then_some(b)), "{what}");
                // the way out is on the caller's work
                for short in 0..budget.used() {
                    let there = parts.same_part((a, b), 5e-6, &mut Budget::new(short), &stop);
                    assert!(matches!(there, Err(SurfaceError::Exhausted(_))), "{what}");
                }
            }
        }
    }

    /// A fan of `n` rows about one point whose products with the weights are rounded: the search of
    /// its plane compares every two rows.
    fn long_fan(n: usize) -> NurbsSurface<3> {
        #[allow(clippy::cast_precision_loss)] // a few thousand rows
        let u: Vec<f64> = (0..n).map(|k| k as f64 / (n - 1) as f64).collect();
        let points = u.iter().flat_map(|&u| {
            [
                [0.1, 0.2, 0.3],
                [0.1 + fmath::cos(u), 0.2 + fmath::sin(u), 0.3],
            ]
        });
        let weights = u.iter().flat_map(|&u| [1.0 + 0.1 * u; 2]).collect();
        let knots = [0.0]
            .into_iter()
            .chain(u.iter().copied())
            .chain([1.0])
            .collect();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(n, 2, points.collect()).unwrap();
        let weights = Net::new(n, 2, weights).unwrap();
        NurbsSurface::new(KnotVector::new(1, knots).unwrap(), v, net, Some(weights)).unwrap()
    }

    /// The poles a followed fit reads are found on the caller's work and stop (review 1353N): a fan of
    /// 4,096 rows on little work ends as exhausted, with the work on the caller's budget, a set stop ends it, and the exact form gives up a fan
    /// past its own bound and leaves it to the fit.
    #[test]
    fn the_poles_of_a_followed_pcurve_are_on_the_caller_s_work() {
        let (a, mm) = (Point3::new(0.1, 0.2, 0.3), Length::from_mm);
        let line = Curve::Line(Line::new(a, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let over = Extent1d::new(0.1, 0.9).unwrap();
        let start = PcurveStart {
            at: 0.5,
            uv: Point2::new(0.0, 0.5),
        };
        let res = Resolution::default();
        assert!(res.approx() <= mm(1e-5));
        let fit = |n: usize, budget: &mut Budget, stop: &Stop| {
            let s = Surface::Nurbs(Arc::new(long_fan(n)));
            let aim = PcurveAim::within(5e-6).from_known(start.at, start.uv);
            spline_pcurve(&line, &s, over, aim, res, budget, stop).map(|_| ())
        };
        let little = || Budget::new(20_000);
        assert_eq!(fit(64, &mut little(), &Stop::new()), Ok(()));
        let mut lent = little();
        let short = fit(4096, &mut lent, &Stop::new());
        assert!(lent.used() > 20_000 && lent.remaining() == 0, "{lent:?}");
        // a walk that runs out after the poles are found, and a fit that has a fault
        let mut whole = Budget::unlimited();
        assert_eq!(fit(64, &mut whole, &Stop::new()), Ok(()));
        for part in 1..16 {
            let mut lent = Budget::new(whole.used() * part / 16);
            let short = fit(64, &mut lent, &Stop::new());
            assert!(
                matches!(short, Err(PcurveFitError::Exhausted(_))),
                "{part}: {short:?}"
            );
            assert_eq!(lent.remaining(), 0, "{part}: {lent:?}");
        }
        assert!(
            matches!(short, Err(PcurveFitError::Exhausted(_))),
            "{short:?}"
        );
        assert_eq!(fit(4096, &mut Budget::unlimited(), &Stop::new()), Ok(()));
        let set = Stop::new();
        set.set();
        let stopped = fit(4096, &mut Budget::unlimited(), &set);
        assert_eq!(stopped, Err(PcurveFitError::Stopped));
        for (n, held) in [(64, true), (4096, true), (32_768, false)] {
            let s = Surface::Nurbs(Arc::new(long_fan(n)));
            let form = pcurve_standing_from(&line, &s, over, Some(start), res);
            assert_eq!(form.is_ok(), held, "{n}: {form:?}");
        }
    }

    /// On a strip narrower than the resolution, every row across it one point to that, the part that
    /// turned back is still not the known place's.
    #[test]
    fn a_strip_narrower_than_the_resolution_keeps_its_part() {
        let x = [0.0, 0.25, 0.4375, 1.0, 0.75, 0.0].map(|x| x * 1e-6);
        let points = x.iter().flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]]);
        let u = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.4375, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = NurbsSurface::new(u, v, Net::new(6, 2, points.collect()).unwrap(), None).unwrap();
        let s = Surface::Nurbs(Arc::new(n.clone()));
        let same = |a: f64, b: f64| {
            let way = (Point2::new(a, 0.5), Point2::new(b, 0.5));
            let mut budget = Budget::unlimited();
            let parts = Parts::with_poles(&s, &n, &mut budget, &Stop::new()).unwrap();
            parts
                .same_part(way, 5e-6, &mut budget, &Stop::new())
                .unwrap()
                .is_some()
        };
        assert!(same(0.3, 0.45) && same(0.6, 0.8));
        assert!(!same(0.45, 0.6) && !same(0.8, 0.3));
    }

    /// Across the cut of a closed net the foot and its distance stay the pair read together, and
    /// both copies of the cut are one part.
    #[test]
    fn a_walk_over_the_cut_keeps_its_distance() {
        let q = std::f64::consts::FRAC_1_SQRT_2;
        let ring = [
            [1.0, 0.0],
            [q, q],
            [0.0, 1.0],
            [-q, q],
            [-1.0, 0.0],
            [-q, -q],
            [0.0, -1.0],
            [q, -q],
            [1.0, 0.0],
        ];
        let points = ring
            .iter()
            .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 1.0]]);
        let inner = (1..8).map(|k| f64::from(k) / 8.0);
        let u = [0.0, 0.0]
            .into_iter()
            .chain(inner)
            .chain([1.0, 1.0])
            .collect();
        let u = KnotVector::new(1, u).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let open =
            NurbsSurface::new(u, v, Net::new(9, 2, points.collect()).unwrap(), None).unwrap();
        let round = Surface::Nurbs(Arc::new(open.clone().with_periods()));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for (from, to) in [(0.02, 0.97), (0.98, 0.03), (0.0, 0.97), (1.0, 0.03)] {
            let p = round.point(Point2::new(to, 0.5));
            let start = Point2::new(from, 0.5);
            let (at, off) = part_foot(&round, p, start, &mut budget, &stop)
                .unwrap()
                .unwrap();
            assert!((at.x - to).abs() < 1e-9, "{from}: {at:?}");
            assert_eq!(off, round.point(at).distance(p));
            for s in [&round, &Surface::Nurbs(Arc::new(open.clone()))] {
                let way = (start, Point2::new(to, 0.5));
                let parts = Parts::with_poles(s, &open, &mut budget, &stop).unwrap();
                assert!(
                    parts
                        .same_part(way, 1e-5, &mut budget, &stop)
                        .unwrap()
                        .is_some()
                );
            }
        }
        // a point off the ring beside the cut: whichever copy is given, its own distance
        for p in [Point3::new(1.1, 0.0, 0.5), Point3::new(0.9, 1e-3, 0.5)] {
            for from in [0.0, 1.0] {
                let start = Point2::new(from, 0.5);
                if let Some((at, off)) = part_foot(&round, p, start, &mut budget, &stop).unwrap() {
                    assert_eq!(off, round.point(at).distance(p));
                }
            }
        }
    }
}
