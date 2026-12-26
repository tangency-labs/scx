// Written for solidcorex. Apache-2.0.
//! The least distance from a ray to a stretch of a curve, enclosed, and the first place along the
//! ray that has it.
//!
//! Branch and bound over the curve's parameter. The least distance met at a point is the
//! attained upper bound; a piece of the stretch is ruled out only where a proved lower bound of
//! its distances lies above that. Half the squared distance to the ray, `f`, has the slope
//! `r . c'` (`r` from the ray's nearest point to the curve's), and `f''` is at least
//! `|c' x d|^2 + r . c''`, where the ray's nearest point is one of its ends too. Over a piece with
//! no knot inside, the lower bound is the best of:
//!
//! - the distance of the piece's box;
//! - where `r . c'` keeps one sign, the distance at the end the distance falls to;
//! - the distance at a place `s` less the most `f` can fall from there by its slope at `s` and
//!   the least `f''` over the piece. Where `f` is convex, `s` is its own least, found by
//!   Newton's method; what that leaves is in the slope, so no comparison of rounded distances
//!   enters the bound.
//!
//! The piece of the least bound is halved next, until that bound is within the rounding of the
//! least distance met. That gives the distance, not yet the place: a piece not looked into may
//! hold another as near. So every piece whose bound is not above the least distance is then
//! taken in the order of its least depth, until none left can hold a place before the first one
//! found. A piece is settled where it is known to have a single least (the slope keeps one sign,
//! or `f''` is positive): only that place of it counts, and not where the curve goes on falling
//! past the piece's end. A piece all along which the distance may be the same is halved until
//! its depths are within the zone of the first place's.

use core::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs::span_tree::span_box;

use super::{Place, Ray};
use crate::error::BodyqError;
use crate::geom::offset_distance;

/// The nearest place of a stretch of a curve to a ray.
pub(super) struct Least {
    /// Its parameter.
    pub(super) s: f64,
    pub(super) place: Place,
    /// Where the place's own distance and the least of the whole stretch lie.
    pub(super) within: Ivl,
}

/// The pieces looked into before a bound within the zone of the least distance met will do: as
/// many as a golden-section search takes distances. Only a stretch whose distance is all but
/// constant, or flatter than a parabola at its least, comes to it.
const REFINE: u64 = 64;

/// The pieces looked into, over one for each span, before a stretch is given up.
const MOST: u64 = 4096;

/// The steps of [`Search::foot`] at the most: enough to halve a piece to neighbouring floats
/// where Newton's steps do not serve.
const STEPS: usize = 60;

/// Roundings of a distance between a bound and a place met that no halving will part: one each
/// for the two enclosures, doubled for the ones the bound adds.
const ROUNDINGS: f64 = 4.0;

/// Spans boxed for one unit of work, as [`crate::geom::may_reach`]'s.
const SPANS_PER_UNIT: u64 = 32;

/// A place met: its distance, enclosed.
#[derive(Debug, Clone, Copy)]
struct Met {
    s: f64,
    gap: Ivl,
}

/// A piece of the stretch and a lower bound of its distances.
struct Piece {
    low: f64,
    p: f64,
    q: f64,
    /// Whether `low` is the piece's own bound, not only its box's or its parent's.
    bounded: bool,
    /// The rounding of a distance in the piece.
    rounding: f64,
    /// Where the depths of its places lie.
    depth: Ivl,
    /// Whether its one least is among [`Search::dips`], or is not one of the stretch.
    settled: bool,
}

impl Piece {
    /// Its two halves; `None` where its ends are neighbouring floats.
    fn halves(&self) -> Option<[Self; 2]> {
        let mid = 0.5 * self.p + 0.5 * self.q;
        let half = |p, q| Self {
            p,
            q,
            bounded: false,
            ..*self
        };
        (self.p < mid && mid < self.q).then(|| [half(self.p, mid), half(mid, self.q)])
    }
}

/// The least bound is the greatest in the heap, then the first along the curve.
impl Ord for Piece {
    fn cmp(&self, o: &Self) -> Ordering {
        o.low.total_cmp(&self.low).then(o.p.total_cmp(&self.p))
    }
}
impl PartialOrd for Piece {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl PartialEq for Piece {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o).is_eq()
    }
}
impl Eq for Piece {}

/// The nearest place of `curve` over `[a, b]` to `ray`: of those not known apart, the first along
/// the ray, to the zone where the distance is the same along a stretch, and there an end
/// of `[a, b]` before a place inside. `None` where the bound
/// could not be brought within `zone` of a place met, or where it is not known which place is the
/// first of the nearest.
///
/// One unit of work is charged for each piece bounded, and `stop` checked before it.
pub(super) fn least(
    ray: &Ray,
    curve: &Curve,
    [a, b]: [f64; 2],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Least>, BodyqError> {
    let mut search = Search::new(ray, curve, [a, b], zone);
    search.meet(a);
    search.meet(b);
    let mut pieces = search.spans(budget)?;
    let most = MOST + pieces.len() as u64;
    let mut bounded = 0_u64;
    let mut low = search.top.gap.lo;
    if pieces.is_empty() {
        search.dips.push(search.top);
    }
    // The greatest distance taken to be as near as the least.
    let mut level = search.top.gap.hi;
    while let Some(piece) = pieces.pop() {
        let short = search.top.gap.hi - piece.low;
        let rounding = ROUNDINGS * width(search.top.gap).max(piece.rounding);
        let rounded = short <= rounding;
        let in_zone = bounded >= REFINE && short <= zone - rounding;
        let halves = piece.halves();
        if rounded || in_zone || (piece.bounded && halves.is_none()) {
            // Every piece left has a bound no lower.
            low = piece.low;
            level = search.top.gap.hi;
            if in_zone && !rounded {
                // Not told apart within the zone: all of it is as near.
                level = level.max(low + zone - rounding);
            }
            pieces.push(piece);
            break;
        }
        if bounded >= most {
            return Ok(None);
        }
        if let (true, Some(halves)) = (piece.bounded, halves) {
            pieces.extend(halves);
            continue;
        }
        stop.check()?;
        budget.charge(1)?;
        bounded += 1;
        pieces.push(search.bound(&piece));
    }
    // perf: nothing more is bounded where one settled piece is left, the usual pick. A stretch as
    // near all along whose first place is inside it (a rim cut aslant, seen down its cylinder's
    // axis) halves its way to that place, each piece charged as above.
    // The first place along the ray: the pieces that may hold one as near, the shallowest first.
    let mut tied = Tied::new(low, level, zone);
    for m in core::mem::take(&mut search.dips) {
        tied.add(&search, m);
    }
    let may_hold = |p: &Piece| !p.settled && p.low <= level;
    let mut open: BinaryHeap<Shallowest> = pieces
        .into_iter()
        .filter(may_hold)
        .map(Shallowest)
        .collect();
    // Whether a stretch as near all along is among them.
    let mut flat = false;
    while let Some(Shallowest(piece)) = open.pop() {
        if tied.unclear() {
            return Ok(None);
        }
        if tied.settles(&piece) {
            continue;
        }
        if !piece.bounded {
            if bounded >= most {
                return Ok(None);
            }
            stop.check()?;
            budget.charge(1)?;
            bounded += 1;
            let piece = search.bound(&piece);
            for m in core::mem::take(&mut search.dips) {
                tied.add(&search, m);
            }
            if may_hold(&piece) {
                open.push(Shallowest(piece));
            }
            continue;
        }
        for s in [piece.p, piece.q] {
            let gap = search.meet(s);
            tied.add(&search, Met { s, gap });
        }
        flat = true;
        if tied.settles(&piece) {
            continue;
        }
        let Some(halves) = piece.halves() else {
            return Ok(None);
        };
        open.extend(halves.map(Shallowest));
    }
    if flat {
        tied.prefer_ends(&search);
    }
    Ok(if tied.unclear() { None } else { tied.first })
}

/// A piece in the order of its least depth, then along the curve; the first is the greatest in
/// the heap.
struct Shallowest(Piece);

impl Ord for Shallowest {
    fn cmp(&self, o: &Self) -> Ordering {
        let depths = o.0.depth.lo.total_cmp(&self.0.depth.lo);
        depths.then(o.0.p.total_cmp(&self.0.p))
    }
}
impl PartialOrd for Shallowest {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl PartialEq for Shallowest {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o).is_eq()
    }
}
impl Eq for Shallowest {}

/// The places as near as the least, of which the first along the ray is wanted.
struct Tied {
    /// The least distance of the stretch is no lower.
    low: f64,
    /// A place whose distance is known to be above this is farther.
    level: f64,
    zone: f64,
    first: Option<Least>,
    /// The greatest depth of them.
    last: f64,
    /// Whether the distance of one of them is not known to the zone.
    loose: bool,
}

impl Tied {
    fn new(low: f64, level: f64, zone: f64) -> Self {
        Self {
            low,
            level,
            zone,
            first: None,
            last: f64::NEG_INFINITY,
            loose: false,
        }
    }

    /// Takes `m` where it is not known to be farther, with its own distance's enclosure.
    fn add(&mut self, search: &Search<'_>, m: Met) {
        if m.gap.lo > self.level {
            return;
        }
        let within = Ivl::new(self.low.min(m.gap.lo), m.gap.hi);
        self.loose |= width(within) > self.zone;
        let place = search.place(m.s);
        self.last = self.last.max(place.depth);
        let before = |f: &Least| place.along(&f.place).is_lt();
        if self.first.as_ref().is_none_or(before) {
            self.first = Some(Least {
                s: m.s,
                place,
                within,
            });
        }
    }

    /// Of a stretch as near all along and as deep, to the zone, the first of the stretch's ends
    /// that is one of its places: two brackets that share an end then name the same place of it.
    fn prefer_ends(&mut self, search: &Search<'_>) {
        for s in search.ends {
            let gap = search.gap(s);
            let place = search.place(s);
            let as_deep = |f: &Least| (place.depth - f.place.depth).abs() <= self.zone;
            if gap.lo <= self.level && self.first.as_ref().is_some_and(as_deep) {
                let within = Ivl::new(self.low.min(gap.lo), gap.hi);
                self.loose |= width(within) > self.zone;
                self.first = Some(Least { s, place, within });
                return;
            }
        }
    }

    /// Whether two places are apart along the ray, and which is nearer is not known to the zone.
    fn unclear(&self) -> bool {
        let first = self.first.as_ref().map_or(self.last, |f| f.place.depth);
        self.loose && self.last - first > self.zone
    }

    /// Whether no place of `piece` can change the answer: none is before the first, and where a
    /// distance is not known to the zone, none is after it either.
    fn settles(&self, piece: &Piece) -> bool {
        self.first.as_ref().is_some_and(|f| {
            let (depth, at) = (piece.depth, f.place.depth);
            depth.lo >= at - self.zone && (!self.loose || depth.hi <= at + self.zone)
        })
    }
}

fn width(x: Ivl) -> f64 {
    x.hi - x.lo
}

struct Search<'a> {
    ray: &'a Ray,
    curve: &'a Curve,
    ellipse: Option<Ellipse>,
    /// The ends of the stretch.
    ends: [f64; 2],
    zone: f64,
    /// How far at most the curve as stored lies from the curve of its control points
    /// ([`scx_nurbs::NurbsCurve::numerators_off`]); zero but for a rational curve. The slopes and
    /// the pieces' jets were of the latter before PF9132. They are of the stored curve now, and
    /// this only widens their bounds.
    off: f64,
    /// The place met whose distance has the least upper end.
    top: Met,
    /// The leasts of the settled pieces.
    dips: Vec<Met>,
}

impl<'a> Search<'a> {
    fn new(ray: &'a Ray, curve: &'a Curve, ends: [f64; 2], zone: f64) -> Self {
        Self {
            ray,
            curve,
            ellipse: Ellipse::of(ray, curve),
            ends,
            zone,
            off: match curve {
                Curve::Nurbs(n) => n.numerators_off(ends[0], ends[1]),
                _ => 0.0,
            },
            top: Met {
                s: f64::NAN,
                gap: Ivl::from(f64::INFINITY),
            },
            dips: Vec::new(),
        }
    }

    /// `w`, a point of the curve in one reading, with the point there in the other
    /// ([`Search::off`]).
    fn both(&self, w: Vec3<Ivl>) -> Vec3<Ivl> {
        if self.off == 0.0 {
            return w;
        }
        w.map(|x| x + Ivl::new(-self.off, self.off))
    }

    /// The point at `s` from the ray's start, enclosed in both readings.
    fn about(&self, s: f64) -> Vec3<Ivl> {
        self.both(self.curve.point_about(Ivl::from(s), self.ray.p))
    }

    /// The distance at `s`, enclosed.
    fn gap(&self, s: f64) -> Ivl {
        self.ray.gap(self.about(s))
    }

    /// The distance at `s`, enclosed, and kept where it is the least met.
    fn meet(&mut self, s: f64) -> Ivl {
        let gap = self.gap(s);
        if gap.hi < self.top.gap.hi {
            self.top = Met { s, gap };
        }
        gap
    }

    /// The pieces of the stretch between the curve's breaks, a NURBS curve's each with the
    /// distance and the depths of its span's control points' box.
    fn spans(&self, budget: &mut Budget) -> Result<BinaryHeap<Piece>, BodyqError> {
        let [a, b] = self.ends;
        let cuts = self
            .curve
            .hull_breaks(a, b)
            .unwrap_or_else(|| Vec::from([a, b]));
        budget.charge(cuts.len() as u64 / SPANS_PER_UNIT)?;
        let boxed = |p: f64| {
            let unknown = (0.0, Ivl::new(0.0, self.ray.len));
            let Curve::Nurbs(n) = self.curve else {
                return unknown;
            };
            let Ok(span) = n.knot_vector().span(p, Approach::Above) else {
                return unknown;
            };
            let at = span_box(n, span);
            let [x, y, z] = [0, 1, 2].map(|i| match (at.lo.get(i), at.hi.get(i)) {
                (Some(&lo), Some(&hi)) => Ivl::new(lo, hi),
                _ => Ivl::whole(),
            });
            let w = Vec3::new(x, y, z) - self.ray.p.to_vec().map(Ivl::from);
            (self.ray.gap(w).lo.max(0.0), self.depths(w))
        };
        let piece = |p: f64, q: f64| {
            let (low, depth) = boxed(p);
            Piece {
                low,
                p,
                q,
                bounded: false,
                rounding: 0.0,
                depth,
                settled: false,
            }
        };
        Ok(cuts
            .windows(2)
            .filter_map(|w| match *w {
                [p, q] if p < q => Some(piece(p, q)),
                _ => None,
            })
            .collect())
    }

    /// The depths of the ray's nearest points to points `w` from its start.
    fn depths(&self, w: Vec3<Ivl>) -> Ivl {
        let t = w.dot(self.ray.enclosed_direction());
        let len = self.ray.len;
        Ivl::new(t.lo.clamp(0.0, len), t.hi.clamp(0.0, len))
    }

    /// The slope of `f` at `s`, enclosed, from `side` at a knot.
    fn slope(&self, s: f64, side: Approach) -> Ivl {
        let [at] = self.curve.jet_over::<Ivl, 1>(Ivl::from(s), side).d;
        self.ray.off(self.about(s)).dot(at)
    }

    /// Keeps the least of the piece `[p, q]`, at `s`, among the dips: not where `s` is an end of
    /// the piece inside the stretch and the distance still falls past it. The neighbour holds a
    /// nearer place then.
    fn settle(&mut self, [p, q]: [f64; 2], s: f64, gap: Ivl) {
        if gap.lo > self.top.gap.hi + self.zone {
            return;
        }
        let [a, b] = self.ends;
        let falls_on = (s == p && a < p && self.slope(s, Approach::Below).lo > 0.0)
            || (s == q && q < b && self.slope(s, Approach::Above).hi < 0.0);
        if !falls_on {
            self.dips.push(Met { s, gap });
        }
    }

    /// Whether the places of the stored curve as near as its place at `s` are all about as deep, to
    /// the zone, where the control points' curve has its one least at `s`, `gap` off. Between the
    /// two curves ([`Search::off`]) a slope or a bend says nothing of the stored one, but a place
    /// of it no farther than `s` is at most twice `off` farther on the control points' curve:
    /// `far` bounds how far along that is from the rise of `f`, and `d1` how deep.
    fn one_place(&self, gap: Ivl, d1: Vec3<Ivl>, far: impl Fn(Ivl) -> Ivl) -> bool {
        if self.off == 0.0 {
            return true;
        }
        let twice = Ivl::from(2.0) * Ivl::from(self.off);
        let rise = twice * (Ivl::from(gap.hi) + Ivl::from(self.off));
        let deep = Ivl::from(d1.dot(self.ray.enclosed_direction()).mag());
        (deep * Ivl::from(far(rise).hi) + twice).hi <= self.zone
    }

    /// `piece`, no knot inside, with its own lower bound of the distances, the rounding of one,
    /// and whether it is settled; its depths where it is not.
    fn bound(&mut self, piece: &Piece) -> Piece {
        let (p, q) = (piece.p, piece.q);
        let over = Ivl::new(p, q);
        let j = self.curve.enclose_jet2_hull_centred(over);
        let [d1, d2] = j.d;
        let w = match self.curve {
            Curve::Nurbs(_) => j.point.to_vec() - self.ray.p.to_vec().map(Ivl::from),
            _ => self.curve.point_about(over, self.ray.p),
        };
        let r = self.ray.off(w);
        // Slopes and bends are of the control points' curve: a bound by them is `off` less for
        // the stored one.
        let seen = self.both(w);
        let boxed = piece.low.max(self.ray.gap(seen).lo);
        let off = self.off;
        let stored = |low: f64| {
            if off == 0.0 {
                low
            } else {
                (low - off).next_down()
            }
        };
        let slope = r.dot(d1);
        // The end the distance falls to all along, and whether it is known to fall.
        let falls_to = if slope.lo >= 0.0 {
            Some(p)
        } else if slope.hi <= 0.0 {
            Some(q)
        } else {
            None
        };
        if let Some(s) = falls_to.filter(|_| slope.lo > 0.0 || slope.hi < 0.0) {
            let gap = self.meet(s);
            if !self.one_place(gap, d1, |rise| rise / Ivl::from(slope.mig())) {
                // As near all along, for all that is known of the stored curve.
                let depths = self.depths(seen);
                return Piece {
                    low: boxed.max(stored(gap.lo)),
                    bounded: true,
                    rounding: width(gap) + self.off,
                    depth: Ivl::new(piece.depth.lo.max(depths.lo), piece.depth.hi.min(depths.hi)),
                    settled: false,
                    ..*piece
                };
            }
            self.settle([p, q], s, gap);
            return Piece {
                low: boxed.max(stored(gap.lo)),
                bounded: true,
                rounding: width(gap) + self.off,
                settled: true,
                ..*piece
            };
        }
        let across = Ivl::from(d1.cross(self.ray.enclosed_direction()).norm().lo);
        let mut bend = (across * across + r.dot(d2)).lo;
        if let Some(e) = &self.ellipse {
            bend = bend.max(e.bend(self.ray, over, w));
        }
        let mid = 0.5 * p + 0.5 * q;
        let s = falls_to.unwrap_or_else(|| if bend >= 0.0 { self.foot(p, q) } else { mid });
        let gap = self.meet(s);
        let own = if falls_to.is_some() {
            gap.lo
        } else {
            self.taylor([p, q], s, gap, bend)
        };
        // A foot found badly leaves the piece open. One rounding short of what ends the search, so
        // a settled piece is not halved.
        // `f` rises by no less than `bend x^2 / 2 - g x` at `x` from `s`, `g` the slope there.
        let far = |rise: Ivl| {
            let side = if s < q {
                Approach::Above
            } else {
                Approach::Below
            };
            let (g, m) = (Ivl::from(self.slope(s, side).mag()), Ivl::from(bend));
            (g + (g * g + Ivl::from(2.0) * m * rise).sqrt()) / m
        };
        let settled = bend > 0.0
            && own >= gap.lo - (ROUNDINGS - 1.0) * width(gap)
            && self.one_place(gap, d1, far);
        let mut depth = piece.depth;
        if settled {
            self.settle([p, q], s, gap);
        } else {
            // The box's depths, and those by the slope of the depth from the middle.
            let by_slope = self.both(self.about(mid) + d1 * (over - Ivl::from(mid)));
            for own in [self.depths(seen), self.depths(by_slope)] {
                depth = Ivl::new(depth.lo.max(own.lo), depth.hi.min(own.hi));
            }
        }
        Piece {
            low: boxed.max(stored(own)),
            bounded: true,
            rounding: width(gap) + self.off,
            depth,
            settled,
            ..*piece
        }
    }

    /// A lower bound of the distances over `[p, q]` from the one at `s`, `gap`, by the slope
    /// there and the least `f''` over the piece, `bend`.
    fn taylor(&self, [p, q]: [f64; 2], s: f64, gap: Ivl, bend: f64) -> f64 {
        // The piece's own side of a knot at its end.
        let side = if s < q {
            Approach::Above
        } else {
            Approach::Below
        };
        let slope = Ivl::from(self.slope(s, side).mag());
        let far = Ivl::from(s);
        let far = (far - Ivl::from(p)).hull(Ivl::from(q) - far);
        let far = Ivl::from(far.mag());
        // Twice the most `f` falls from `s`: `2 g x - m x^2` at its greatest.
        let two = Ivl::from(2.0);
        let sag = Ivl::from((-bend).max(0.0));
        let mut fall = (two * slope * far + sag * far * far).hi;
        if bend > 0.0 {
            fall = fall.min((slope * slope / Ivl::from(bend)).hi);
        }
        let least = Ivl::from(gap.lo) * Ivl::from(gap.lo) - Ivl::from(fall);
        least.sqrt().lo
    }

    /// The slope of `f` at `s`, its bend and the squared distance, from `side` at a knot.
    fn rates(&self, s: f64, side: Approach) -> [f64; 3] {
        let (d, len) = (self.ray.d, self.ray.len);
        let w = self.ray.displacement(self.curve, s);
        let t = w.dot(d);
        let r = w - d * t.clamp(0.0, len);
        let [d1, d2] = self.curve.jet::<2>(s, side).d;
        let along = if 0.0 < t && t < len { d1.dot(d) } else { 0.0 };
        [r.dot(d1), d1.dot(d1) - along * along + r.dot(d2), r.dot(r)]
    }

    /// The place in `[p, q]` where the distance is least, taking it as convex there: an end the
    /// distance falls to, else Newton's method on the slope, halving where a step leaves the
    /// bracket. A place to bound from; the bound does not rest on it.
    fn foot(&self, p: f64, q: f64) -> f64 {
        let [at_p, ..] = self.rates(p, Approach::Above);
        if at_p >= 0.0 {
            return p;
        }
        let [at_q, ..] = self.rates(q, Approach::Below);
        if at_q <= 0.0 {
            return q;
        }
        let (mut lo, mut hi) = (p, q);
        let mut s = 0.5 * p + 0.5 * q;
        for _ in 0..STEPS {
            let [slope, bend, square] = self.rates(s, Approach::Above);
            if slope > 0.0 {
                hi = s;
            } else if slope < 0.0 {
                lo = s;
            } else {
                break;
            }
            let step = s - slope / bend;
            if lo < step && step < hi {
                // What the step gains is less than the square's rounding.
                let done = (slope * (step - s)).abs() <= f64::EPSILON * square;
                s = step;
                if done {
                    break;
                }
            } else {
                s = 0.5 * lo + 0.5 * hi;
            }
        }
        s
    }

    /// The place at `s`.
    fn place(&self, s: f64) -> Place {
        let w = self.ray.displacement(self.curve, s);
        let (distance, depth) = offset_distance(w, self.ray.d, self.ray.len);
        Place {
            depth,
            distance,
            at: self.curve.point(s),
        }
    }
}

/// A circle or ellipse `c + x cos t + y sin t`, from the ray's start. Its `f''` in these terms
/// has no term that grows with the piece where the ray runs down its axis, or near it: the
/// distance is then all but constant, which boxes of `c'` and `c''` do not show.
struct Ellipse {
    centre: Vec3<Ivl>,
    x: Vec3<Ivl>,
    y: Vec3<Ivl>,
}

impl Ellipse {
    fn of(ray: &Ray, curve: &Curve) -> Option<Self> {
        if !matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
            return None;
        }
        let start = Ivl::from(0.0);
        let [y, inward] = curve.jet_over::<Ivl, 2>(start, Approach::Above).d;
        Some(Self {
            centre: curve.point_about(start, ray.p) + inward,
            x: inward.map(|v| -v),
            y,
        })
    }

    /// The least `f''` over `t`, where the curve's points lie `w` from the ray's start.
    fn bend(&self, ray: &Ray, t: Ivl, w: Vec3<Ivl>) -> f64 {
        let d = ray.enclosed_direction();
        let depth = w.dot(d);
        let (sin, cos) = t.sin_cos();
        let two = Ivl::from(2.0);
        let (sin2, cos2) = (two * t).sin_cos();
        // `|u'|^2 - |u|^2 - centre . u` with `u = x cos t + y sin t`.
        let bend = |centre: Vec3<Ivl>, x: Vec3<Ivl>, y: Vec3<Ivl>| {
            let u = x * cos + y * sin;
            ((y.dot(y) - x.dot(x)) * cos2 - two * x.dot(y) * sin2 - centre.dot(u)).lo
        };
        let square = |v: Vec3<Ivl>| v - d * v.dot(d);
        let mut least = f64::INFINITY;
        if depth.hi >= 0.0 && depth.lo <= ray.len {
            least = least.min(bend(square(self.centre), square(self.x), square(self.y)));
        }
        for (end, past) in [(0.0, depth.lo <= 0.0), (ray.len, depth.hi >= ray.len)] {
            if past {
                least = least.min(bend(self.centre - d * Ivl::from(end), self.x, self.y));
            }
        }
        least
    }
}
