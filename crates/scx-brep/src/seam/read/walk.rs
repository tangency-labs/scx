// Written for solidcorex. Apache-2.0.
//! One curve read against one copy of a seam's line ([`super`]).
//!
//! The curve is cut into [`Arc`]s: off the line, running one way, on it, or too near and too
//! short to say. What the curve and its pcurve are known to agree to makes a band about the line;
//! the stretches inside it are the [`Near`]s, and the curve may meet the seam in those and nowhere
//! else. Each is then one place, an end's own, a run along the line, off the piece, or undecided.

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::{
    CLOSE, COPIES, CUTS, Contacts, EndOn, Event, FLAT, Halt, Line, MORE, OnWall, ROUGH_CUTS, RUN,
    STEPS, SWEEP, SeamPiece, Speeds, Stand, Turn, part, part_over, root, rounding, sign, spread,
    turned_back,
};

mod gaps;
mod grazes;

pub(super) use gaps::Gaps;

/// Parts a stretch is measured in.
const PARTS: u32 = 16;
/// Times the stretches in the band are measured: each more than halves the gap over one.
const ROUNDS: u32 = 64;
/// Pairs of boxes the curve and the piece are told apart with in space.
const PARTED: u32 = 256;

/// How a stretch of the curve stands to the line.
#[derive(Debug, Clone, Copy)]
enum Kind {
    /// Off it by more than the band, on this side and at least this far.
    Off(f64, f64),
    /// `d` runs one way.
    Runs,
    /// On it all along.
    Flat,
    /// In the band all along and never 0: the curve may meet the seam, its pcurve does not.
    Beside,
    /// Within the reach of one point and in the band; no more is known.
    Lost,
    /// Not decided, and off the piece.
    Past,
}

/// One stretch of the curve.
#[derive(Debug, Clone, Copy)]
struct Arc {
    a: f64,
    b: f64,
    kind: Kind,
    /// Half the width of the band there, in `c`.
    band: f64,
}

/// How far a point of the seam may be from the curve's in the wall's coordinates ([`Walk::band`]).
#[derive(Debug, Clone, Copy)]
struct Band {
    c: f64,
    w: f64,
    /// Whether the wall's speed varies too much there for it to be a fair one.
    rough: bool,
}

/// What lies beside a [`Near`].
#[derive(Debug, Clone, Copy, PartialEq)]
enum Beside {
    /// The curve, off the line on this side.
    Side(f64),
    /// The curve's end.
    End,
    /// The curve, off the piece, on a side not known.
    Past,
}

/// A stretch all in the band, as long as it goes.
#[derive(Debug, Clone)]
struct Near {
    over: [f64; 2],
    beside: [Beside; 2],
    /// Where `d` is 0, in order.
    hits: Vec<f64>,
    /// The stretches on the line.
    flats: Vec<[f64; 2]>,
    /// Whether it holds a stretch of which no more is known.
    lost: bool,
    /// The lowest place seen: its parameter and `|d|`.
    low: [f64; 2],
    band: f64,
    /// Whether it is known to be one place however far its hits are apart ([`Walk::grazes`]).
    one: bool,
}

/// One curve read against one copy of a seam's line.
pub(super) struct Walk<'a> {
    pub piece: &'a SeamPiece,
    pub line: Line,
    /// The line's value of `c` in this copy.
    pub at: f64,
    pub rail: &'a OnWall<'a>,
    /// How far the curve may stand from its pcurve: 0 to read the pcurve as the curve.
    pub gap: f64,
    /// How far the seam may stand from its own pcurves: 0 to read them as the seam.
    pub own: f64,
    /// Whether the pcurves are read in the chart alone: only what rounding leaves counts as on the line.
    pub chart: bool,
    /// Stretches with a closer bound of their own ([`Walk::measured`]).
    pub tight: Gaps,
    /// The wall's speeds shared by all copies of the line in this reading.
    pub speeds: &'a Speeds<'a>,
}

/// `pcurve`'s knot strictly inside `[a, b]` nearest its middle.
pub(super) fn knot_in(pcurve: &Curve2, a: f64, b: f64) -> Option<f64> {
    let mid = 0.5 * (a + b);
    let near = |knots: &[f64]| {
        let i = knots.partition_point(|&k| k < mid);
        [i.checked_sub(1), Some(i)]
            .into_iter()
            .flatten()
            .filter_map(|i| knots.get(i).copied())
            // A knot met several times: the next other one too.
            .chain(knots.iter().copied().find(|&k| k > a))
            .chain(knots.iter().rev().copied().find(|&k| k < b))
            .filter(|&k| a < k && k < b)
            .min_by(|x, y| (x - mid).abs().total_cmp(&(y - mid).abs()))
    };
    match pcurve {
        Curve2::Nurbs(n) => near(n.knots()),
        Curve2::OnChart(c) => c.knots().and_then(|(k, _)| near(&k)),
        _ => None,
    }
}

impl Walk<'_> {
    fn d(&self, t: f64) -> f64 {
        part(self.rail.pcurve.point(t), self.line.across) - self.at
    }

    /// The slope of `d` at `t`, from this side of it.
    fn slope(&self, t: f64, from: Approach) -> f64 {
        let d = self.rail.pcurve.jet::<1>(t, from).d[0];
        if self.line.across == 0 { d.x } else { d.y }
    }

    fn w(&self, t: f64) -> f64 {
        part(self.rail.pcurve.point(t), 1 - self.line.across)
    }

    fn point(&self, t: f64) -> Point3 {
        self.rail.curve.point(t)
    }

    /// [`SeamPiece::step`], in this reading.
    fn step(&self, k: usize, x: Ivl) -> f64 {
        self.piece.step(k, x, self.speeds.sampled)
    }

    /// The rounding of `d`.
    fn rounding(&self) -> f64 {
        rounding(self.at)
    }

    /// The share of `c` over a stretch, `c` and `w` ranging so, that counts as on the line.
    fn flat(&self, c: Ivl, w: Ivl) -> f64 {
        if self.chart {
            return self.rounding();
        }
        let c = c.hull(Ivl::from(self.at));
        let whole = self.speeds.over(c, w).whole;
        let flat = if whole > 0.0 {
            self.piece.reach * FLAT / whole
        } else {
            0.0
        };
        flat + self.rounding()
    }

    /// How far the curve may stand from its pcurve over `[a, b]`: the least bound known.
    fn gap_over(&self, a: f64, b: f64) -> f64 {
        self.tight.least(a, b, self.gap)
    }

    /// A proved bound on how far the curve stands from its pcurve's point on the wall over
    /// `[a, b]`, in [`PARTS`]: in each its distance at the middle, and as fast as the two
    /// can part from there. Infinite where the wall has no enclosure.
    fn measured(&self, a: f64, b: f64) -> f64 {
        let step = (b - a) / f64::from(PARTS);
        let size = |d: Vec3<Ivl>| (d.x.square() + d.y.square() + d.z.square()).sqrt().hi;
        let on = self.over(a, b);
        // What the wall's point steps by where the pcurve passes a cut, its partials do not show.
        let jump = Ivl::from(self.step(0, on.x)) + Ivl::from(self.step(1, on.y));
        let mut most = 0.0_f64;
        let mut from = a;
        for i in 1..=PARTS {
            let to = if i == PARTS {
                b
            } else {
                a + step * f64::from(i)
            };
            let m = 0.5 * (from + to);
            if m <= from || m >= to {
                return f64::INFINITY;
            }
            let p = self.rail.pcurve.enclose_over(m, m.next_up());
            let q = self.rail.curve.enclose_over(m, m.next_up());
            let (on, along) = (
                self.rail.pcurve.enclose_jet_over(from, to),
                self.rail.curve.enclose_jet_over(from, to),
            );
            let (Some(s), Some(j)) = (self.piece.jet(p), self.piece.jet(on.point)) else {
                return f64::INFINITY;
            };
            let (du, dv, dc) = (on.d[0].x, on.d[0].y, along.d[0]);
            let part = Vec3::new(
                j.su.x * du + j.sv.x * dv - dc.x,
                j.su.y * du + j.sv.y * dv - dc.y,
                j.su.z * du + j.sv.z * dv - dc.z,
            );
            let at = Vec3::new(s.p.x - q.x, s.p.y - q.y, s.p.z - q.z);
            let half = (m - from).max(to - m).next_up();
            let off = (Ivl::from(size(part)) * Ivl::from(half) + Ivl::from(size(at)) + jump).hi;
            if !off.is_finite() {
                return f64::INFINITY;
            }
            most = most.max(off);
            from = to;
        }
        most
    }

    /// The band over `[a, b]`, where the wall's coordinates range so: a point of the seam within the
    /// curve's gap and its own of a point of the curve is no farther from it than this in `c` and `w`.
    ///
    /// Let `p` be the curve's place in the chart and `q` the seam's, `G` the two gaps' sum. The chart's
    /// step `(C, W)` from `q` to `p` moves the wall's point by `C X + W Y`, `X` and `Y` the means of
    /// the two partials along that segment. They lie in the partials' hull over a box that holds the
    /// segment, and `|C X + W Y| >= |C| |X x Y| / |Y|`, so `|C| <= G / off` whatever `W` is, and `W` alike.
    /// The box is the ranges widened by twice what they themselves give. Where the bounds then read
    /// over it are less than that, no such `q` stands between the two: every one in the box is in the
    /// band. (Past the box the wall comes back near itself at another place of its chart.)
    ///
    /// Where that segment passes a cut of the wall its ends' step is in the sum too, and no partial:
    /// `|C X + W Y| <= G + J`, `J` the most the wall steps there ([`SeamPiece::steps`]). The box is found
    /// with every step the wall has, so that it holds a cut they reach, and only those in it count.
    /// A curve read as its pcurve has that band too; one read in the chart alone has not.
    fn band(&self, [a, b]: [f64; 2], c: Ivl, w: Ivl) -> Band {
        // Sums that are 0 where every part is: a gap of nothing is no gap, however little more.
        let gap = Ivl::from(self.gap_over(a, b)).add_ulp(Ivl::from(self.own));
        let known = self.line.loose + self.rounding();
        let exact = Band {
            c: known,
            w: 0.0,
            rough: false,
        };
        let steps = if self.chart {
            0.0
        } else {
            let [u, v] = self.piece.steps(self.speeds.sampled);
            Ivl::from(u).add_ulp(Ivl::from(v)).hi
        };
        // However small a step is, a curve as near the line as that may cross at the cut unseen.
        if gap.hi <= 0.0 && steps <= 0.0 {
            return exact;
        }
        let k = self.line.across;
        let far = |sum: Ivl, least: f64| {
            if least > 0.0 {
                (sum / Ivl::from(least)).hi
            } else {
                f64::INFINITY
            }
        };
        let first = self.speeds.over(c, w);
        let most = gap.add_ulp(Ivl::from(steps));
        let (dc, dw) = (2.0 * far(most, first.off.lo), 2.0 * far(most, first.along));
        let mut out = Band {
            c: f64::INFINITY,
            w: f64::INFINITY,
            rough: first.off.lo < CLOSE * first.off.hi,
        };
        if !(dc.is_finite() && dw.is_finite()) {
            return out;
        }
        let wide = |x: Ivl, by: f64| Ivl::new((x.lo - by).next_down(), (x.hi + by).next_up());
        let (c, w) = (wide(c, dc), wide(w, dw));
        let sum = gap
            .add_ulp(Ivl::from(self.step(k, c)))
            .add_ulp(Ivl::from(self.step(1 - k, w)));
        if sum.hi <= 0.0 {
            return exact;
        }
        let held = self.speeds.over(c, w);
        let (bc, bw) = (far(sum, held.off.lo), far(sum, held.along));
        if bc < dc && bw < dw {
            (out.c, out.w) = (bc + known, bw);
        }
        out
    }

    /// What the stretch `[a, b]` is, in one or two parts; `None` where it must be cut.
    fn kind(&self, a: f64, b: f64, depth: u32) -> Option<(Arc, Option<Arc>)> {
        let j = self.rail.pcurve.enclose_jet_over(a, b);
        let k = self.line.across;
        let (c, w) = (part_over(j.point, k), part_over(j.point, 1 - k));
        let d = c - Ivl::from(self.at);
        if !d.is_finite() {
            return None;
        }
        let arc = |a: f64, b: f64, kind: Kind, band: f64| Arc { a, b, kind, band };
        let Band { c: band, rough, .. } = self.band([a, b], c, w);
        if band < d.mig() {
            return Some((arc(a, b, Kind::Off(sign(d.lo), d.mig()), band), None));
        }
        let long = spread(self.rail.curve, a, b) > self.piece.reach;
        let flat = d.mag() <= self.flat(c, w);
        if flat && (depth == 0 || long) {
            return Some((arc(a, b, Kind::Flat, band), None));
        }
        // perf: past those cuts only where its box still goes round by more than [`SWEEP`] of a turn. That
        // refines, it bounds nothing: how often it comes to that hangs on how much the curve goes to and
        // fro and how wide its boxes are, not on its turns alone. Each stretch is paid for, and none is
        // cut more than [`CUTS`] times.
        let period = self.piece.domain(k).period();
        let sweeps = period.is_some_and(|p| c.hi - c.lo > SWEEP * p);
        if rough && long && (depth < ROUGH_CUTS || sweeps) {
            return None;
        }
        let slope = part_over_vec(j.d[0], k);
        if slope.is_finite() && slope.mig() > 0.0 {
            return Some((arc(a, b, Kind::Runs, band), None));
        }
        let bend = part_over_vec(
            self.rail.pcurve.enclose_derivs_over::<2>(Ivl::new(a, b)).d[1],
            k,
        );
        if knot_in(self.rail.pcurve, a, b).is_none() && bend.is_finite() && bend.mig() > 0.0 {
            // It bends one way: it runs one way on each side of its one turn.
            let ends = [
                self.slope(a, Approach::Above),
                self.slope(b, Approach::Below),
            ];
            if ends[0] * ends[1] >= 0.0 {
                return Some((arc(a, b, Kind::Runs, band), None));
            }
            let turn = root(|t| self.slope(t, Approach::Above), a, b);
            // The turn is a double beside the true one. On so short a range that `d` goes far within
            // one step of the parameter, neither side of it runs one way.
            let [x, y] = [turn.next_down().max(a), turn.next_up().min(b)];
            let beside = part_over_vec(self.rail.pcurve.enclose_jet_over(x, y).d[0], k);
            let goes = Ivl::from(beside.mag()) * (Ivl::from(y) - Ivl::from(x));
            if goes.hi.is_nan() || goes.hi > self.flat(c, w) {
                return None;
            }
            return Some(if a < turn && turn < b {
                (
                    arc(a, turn, Kind::Runs, band),
                    Some(arc(turn, b, Kind::Runs, band)),
                )
            } else {
                (arc(a, b, Kind::Runs, band), None)
            });
        }
        if flat && depth > 8 {
            return Some((arc(a, b, Kind::Flat, band), None));
        }
        if d.mag() > band {
            return None;
        }
        if d.mig() > 0.0 {
            // However long: cut finer it would say no more.
            return Some((arc(a, b, Kind::Beside, band), None));
        }
        // Short and on the line all along is no less known than long.
        let kind = if flat { Kind::Flat } else { Kind::Lost };
        (!long).then_some((arc(a, b, kind, band), None))
    }

    /// The curve cut into stretches, in order.
    fn arcs(&self, budget: &mut Budget, stop: &Stop) -> Result<Vec<Arc>, Halt> {
        let over = self.rail.over;
        let mut cuts: Vec<f64> = self.tight.all().iter().flat_map(|(s, _)| *s).collect();
        cuts.retain(|t| over.min() < *t && *t < over.max());
        cuts.push(over.min());
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let mut left: Vec<(f64, f64, u32)> = Vec::new();
        let mut to = over.max();
        for t in cuts.into_iter().rev() {
            left.push((t, to, 0));
            to = t;
        }
        let mut out: Vec<Arc> = Vec::new();
        while let Some((a, b, depth)) = left.pop() {
            Halt::charge(budget, stop)?;
            if let Some((first, second)) = self.kind(a, b, depth) {
                out.push(first);
                out.extend(second);
                continue;
            }
            if !part_over(self.rail.pcurve.enclose_over(a, b), self.line.across).is_finite()
                && self.rail.closes(a, b, self.piece.reach)
            {
                out.push(Arc {
                    a,
                    b,
                    kind: Kind::Lost,
                    band: f64::INFINITY,
                });
                continue;
            }
            let m = knot_in(self.rail.pcurve, a, b).unwrap_or(0.5 * (a + b));
            if depth >= CUTS || m <= a || m >= b {
                if !self.clear(a, b) {
                    return Err(Halt::Undecided(self.point(a)));
                }
                out.push(Arc {
                    a,
                    b,
                    kind: Kind::Past,
                    band: 0.0,
                });
                continue;
            }
            left.push((m, b, depth + 1));
            left.push((a, m, depth + 1));
        }
        Ok(out)
    }

    /// The stretches in the band, in order.
    fn nears(&self, arcs: &[Arc]) -> Vec<Near> {
        let from = self.rail.over.min();
        let zero = self.rounding();
        let mut out: Vec<Near> = Vec::new();
        let mut open: Option<Near> = None;
        let mut before = Beside::End;
        for arc in arcs {
            let (a, b) = (arc.a, arc.b);
            let (da, db) = (self.d(a), self.d(b));
            let mut close = |open: &mut Option<Near>, t: f64, beside: Beside| {
                if let Some(mut n) = open.take() {
                    n.over[1] = n.over[1].max(t);
                    n.beside[1] = beside;
                    out.push(n);
                }
            };
            // One that starts at `a`: beside it is what came before.
            let start = if a <= from {
                Beside::End
            } else if before == Beside::Past {
                before
            } else {
                Beside::Side(sign(da))
            };
            let fresh = |t: f64, beside: Beside| Near {
                over: [t, t],
                beside: [beside, Beside::End],
                hits: Vec::new(),
                flats: Vec::new(),
                lost: false,
                low: [t, f64::INFINITY],
                band: 0.0,
                one: false,
            };
            before = Beside::Side(sign(db));
            match arc.kind {
                Kind::Off(side, _) => close(&mut open, a, Beside::Side(side)),
                Kind::Past => {
                    close(&mut open, a, Beside::Past);
                    before = Beside::Past;
                }
                Kind::Flat | Kind::Lost | Kind::Beside => {
                    let n = open.get_or_insert_with(|| fresh(a, start));
                    n.over[1] = b;
                    n.band = n.band.max(arc.band);
                    if matches!(arc.kind, Kind::Flat) {
                        n.sees(0.5 * (a + b), 0.0);
                        match n.flats.last_mut() {
                            Some(f) if f[1] >= a => f[1] = b,
                            _ => n.flats.push([a, b]),
                        }
                    } else if matches!(arc.kind, Kind::Beside) {
                        n.sees(a, da.abs());
                        n.sees(b, db.abs());
                    } else {
                        n.lost = true;
                    }
                }
                Kind::Runs => {
                    let (ia, ib) = (da.abs() <= arc.band, db.abs() <= arc.band);
                    let across = da < 0.0 && db > 0.0 || da > 0.0 && db < 0.0;
                    if !ia {
                        close(&mut open, a, Beside::Side(sign(da)));
                    }
                    if !(ia || ib || across) {
                        continue;
                    }
                    let level = |x: f64| root(|t| self.d(t) - x, a, b);
                    let n = open.get_or_insert_with(|| {
                        if ia {
                            fresh(a, start)
                        } else {
                            fresh(level(sign(da) * arc.band), Beside::Side(sign(da)))
                        }
                    });
                    n.band = n.band.max(arc.band);
                    if ia {
                        n.sees(a, da.abs());
                        if da.abs() <= zero {
                            n.hit(a);
                        }
                    }
                    if across && da.abs() > zero && db.abs() > zero {
                        let t = level(0.0);
                        n.hit(t);
                        n.sees(t, 0.0);
                    }
                    if ib {
                        n.sees(b, db.abs());
                        if db.abs() <= zero {
                            n.hit(b);
                        }
                        n.over[1] = b;
                    } else {
                        close(
                            &mut open,
                            level(sign(db) * arc.band),
                            Beside::Side(sign(db)),
                        );
                    }
                }
            }
        }
        out.extend(open);
        out
    }

    /// `[a, b]`, a double wide where it is a point: an enclosure is over a stretch.
    fn wide(&self, a: f64, b: f64) -> (f64, f64) {
        if a < b {
            (a, b)
        } else if a < self.rail.over.max() {
            (a, a.next_up())
        } else {
            (a.next_down(), a)
        }
    }

    /// The pcurve's box over `[a, b]`.
    fn over(&self, a: f64, b: f64) -> Point2<Ivl> {
        let (a, b) = self.wide(a, b);
        self.rail.pcurve.enclose_over(a, b)
    }

    /// Whether the curve over `[a, b]` is proved past the piece's ends along the line.
    fn past(&self, a: f64, b: f64) -> bool {
        let k = 1 - self.line.across;
        let w = part_over(self.over(a, b), k);
        let [s, e] = self.line.ends();
        let (s, e) = (
            (s - self.line.ends_loose).next_down(),
            (e + self.line.ends_loose).next_up(),
        );
        match self.piece.domain(k).period() {
            None => w.hi < s || w.lo > e,
            Some(p) => {
                if rounding(w.mag()) >= 1e-3 * p {
                    return false;
                }
                let k = ((s - w.lo) / p).floor();
                // The copy that ends before the piece starts, and the next, past its end.
                turned_back(w, -k, Some(p)).hi < s && turned_back(w, -(k + 1.0), Some(p)).lo > e
            }
        }
    }

    /// Whether the curve over `[a, b]`, near the line, is proved clear of the piece: past its ends
    /// along the line, and in space farther from all of it than its reach and the gaps. `false` where
    /// the pairs run out: nothing is then said of it, and no caller takes it for a miss.
    // perf: at most `PARTED` pairs of boxes, only for a stretch past the piece's ends.
    fn clear(&self, a: f64, b: f64) -> bool {
        if !self.past(a, b) {
            return false;
        }
        // The least the boxes are apart, against the most that is allowed.
        let ivl = |x: f64| Ivl::from(x);
        let far = (ivl(self.piece.reach) + ivl(self.gap) + ivl(self.own))
            .square()
            .hi;
        let iv = self.piece.interval;
        let mut left = vec![(self.wide(a, b), (iv.min(), iv.max()))];
        for _ in 0..PARTED {
            let Some(((a, b), (s, e))) = left.pop() else {
                return true;
            };
            let p = self.rail.curve.enclose_over(a, b);
            let q = self.piece.curve.enclose_over(s, e);
            let d = [p.x - q.x, p.y - q.y, p.z - q.z].map(Ivl::square);
            if (d[0] + d[1] + d[2]).lo > far {
                continue;
            }
            let (m, n) = (0.5 * (a + b), 0.5 * (s + e));
            let of = |c: &Curve, a: f64, b: f64| spread(c, a, b);
            if of(&self.piece.curve, s, e) >= of(self.rail.curve, a, b) && s < n && n < e {
                left.extend([((a, b), (s, n)), ((a, b), (n, e))]);
            } else if a < m && m < b {
                left.extend([((a, m), (s, e)), ((m, b), (s, e))]);
            } else {
                return false;
            }
        }
        false
    }

    /// Whether the curve over `[a, b]` is proved beside the piece's inside.
    fn inside(&self, a: f64, b: f64) -> bool {
        self.inside_box([a, b], self.over(a, b))
    }

    /// [`Walk::inside`], the pcurve there in `p`.
    fn inside_box(&self, [a, b]: [f64; 2], p: Point2<Ivl>) -> bool {
        let k = 1 - self.line.across;
        let w = part_over(p, k);
        let [s, e] = self.line.ends();
        let period = self.piece.domain(k).period();
        let turns = period.map_or(0.0, |p| ((w.mid() - 0.5 * (s + e)) / p).round());
        let here = turned_back(w, turns, period);
        let more = self.line.ends_loose + self.band([a, b], part_over(p, self.line.across), w).w;
        (s + more).next_up() < here.lo && here.hi < (e - more).next_down()
    }

    /// The stretches of `[a, b]`, on the line, that are beside the piece: `w` between both its
    /// ends, in every copy of it the curve comes to.
    fn beside(
        &self,
        run: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<[f64; 2]>, Halt> {
        let k = 1 - self.line.across;
        let [s, e] = self.line.ends();
        let period = self.piece.domain(k).period();
        let mut left = vec![(run[0], run[1], 0_u32)];
        // Each with its copy.
        let mut out: Vec<([f64; 2], i64)> = Vec::new();
        while let Some((a, b, depth)) = left.pop() {
            Halt::charge(budget, stop)?;
            let undecided = Halt::Undecided(self.point(a));
            let j = self.rail.pcurve.enclose_jet_over(a, b);
            let (w, slope) = (part_over(j.point, k), part_over_vec(j.d[0], k));
            let copies = match period {
                _ if !w.is_finite() => None,
                None => Some((0, 0)),
                Some(p) => copies((w.lo - e) / p, (w.hi - s) / p),
            };
            if let (Some((first, last)), Some(p)) = (copies, period.or(Some(0.0))) {
                let turn = |n: i64| n as f64 * p;
                if slope.is_finite() && slope.mig() > 0.0 {
                    let ends = [self.w(a), self.w(b)];
                    let (lo, hi) = (ends[0].min(ends[1]), ends[0].max(ends[1]));
                    let to = |w: f64| {
                        if w <= lo || w >= hi {
                            if (w <= lo) == (ends[0] <= ends[1]) {
                                a
                            } else {
                                b
                            }
                        } else {
                            root(|t| self.w(t) - w, a, b)
                        }
                    };
                    let mut found = Vec::new();
                    for n in first..=last {
                        Halt::charge(budget, stop)?;
                        let (x, y) = (s + turn(n), e + turn(n));
                        if x <= hi && y >= lo {
                            let (x, y) = (to(x), to(y));
                            found.push(([x.min(y), x.max(y)], n));
                        }
                    }
                    if ends[0] > ends[1] {
                        found.reverse();
                    }
                    for (x, n) in found {
                        match out.last_mut() {
                            Some((last, m)) if *m == n && last[1] >= x[0] => last[1] = x[1],
                            _ => out.push((x, n)),
                        }
                    }
                    continue;
                }
                if first > last {
                    continue;
                }
                if first == last && s + turn(first) <= w.lo && w.hi <= e + turn(first) {
                    match out.last_mut() {
                        Some((last, m)) if *m == first && last[1] >= a => last[1] = b,
                        _ => out.push(([a, b], first)),
                    }
                    continue;
                }
            }
            let m = 0.5 * (a + b);
            if depth >= CUTS || m <= a || m >= b {
                return Err(undecided);
            }
            left.push((m, b, depth + 1));
            left.push((a, m, depth + 1));
        }
        Ok(out.into_iter().map(|(x, _)| x).collect())
    }

    /// Whether the curve over `[a, b]` stays within the piece's reach in all.
    fn short(&self, a: f64, b: f64) -> bool {
        let (a, b) = (a.min(b), a.max(b));
        a >= b || spread(self.rail.curve, a, b) <= self.piece.reach
    }

    /// Whether the curve over `[a, b]` stays within the reach of one point, its box's middle.
    fn one_place(&self, a: f64, b: f64) -> bool {
        a >= b || spread(self.rail.curve, a, b) <= 2.0 * self.piece.reach
    }

    /// The curve's stretches, and those in the band. A bound over the whole curve can be far
    /// looser than the curve is where it comes to the line: a long stretch in the band is
    /// measured by itself, and read again in the band that leaves, while that closes.
    // perf: a jet of the wall for each of 32 boxes a round, only where the curve runs in the
    // band for longer than the reach; a round leaves less than half the gap.
    fn closer(&mut self, budget: &mut Budget, stop: &Stop) -> Result<(Vec<Arc>, Vec<Near>), Halt> {
        for _ in 0..ROUNDS {
            let mut arcs = self.arcs(budget, stop)?;
            let mut nears = self.nears(&arcs);
            // The seam's own gap closes by itself: no closer fit of the curve lessens it.
            if !nears.is_empty()
                && self.own > self.piece.reach * FLAT
                && let Some(own) = self.piece.own_gap(budget, stop)?
                && own < self.own
            {
                self.own = own;
                arcs = self.arcs(budget, stop)?;
                nears = self.nears(&arcs);
            }
            let mut new = Vec::new();
            // Those of them that go on past the stretch at hand. Each is measured a sixteenth of its
            // length past its end, so each is that much shorter than the one before: a few at most.
            let mut on: Vec<([f64; 2], f64)> = Vec::new();
            for n in &nears {
                let [a, b] = n.over;
                on.retain(|([_, y], _)| b <= *y);
                let gap = on
                    .iter()
                    .filter(|([x, _], _)| *x <= a)
                    .fold(self.gap_over(a, b), |g, (_, own)| g.min(*own));
                if gap <= 0.0 || self.one_place(a, b) {
                    continue;
                }
                Halt::charge(budget, stop)?;
                // A little past both ends, where the curve is out of the band as it was, and out
                // of the one the stretch beside is read in ([`CLOSE`]): what is left there would else
                // be a touch of its own.
                let more = MORE * (b - a);
                let over = self.rail.over;
                let wide = [(a - more).max(over.min()), (b + more).min(over.max())];
                let own = self.measured(wide[0], wide[1]);
                if own < 0.5 * gap {
                    new.push((wide, own));
                    on.push((wide, own));
                }
            }
            if new.is_empty() {
                return Ok((arcs, nears));
            }
            self.tight.add(new, budget, stop)?;
        }
        let arcs = self.arcs(budget, stop)?;
        let nears = self.nears(&arcs);
        Ok((arcs, nears))
    }

    /// Reads the curve into `met`.
    pub(super) fn read(
        mut self,
        met: &mut Contacts,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Halt> {
        let (arcs, nears) = self.closer(budget, stop)?;
        let mut lined: Vec<Near> = Vec::new();
        let mut places: Vec<Near> = Vec::new();
        for mut n in self.grazes(nears, budget, stop)? {
            let runs = self.runs(&n, budget, stop)?;
            if runs.is_empty() {
                places.push(n);
                continue;
            }
            n.flats = runs;
            self.along(&n, met, budget, stop)?;
            lined.push(n);
        }
        #[cfg(test)]
        super::looks::entries(stop, &self.tight.seen);
        let mut nears = places;
        self.ends(met, &mut nears, &lined, &arcs)?;
        for n in &nears {
            if let Some(event) = self.event(n)? {
                met.events.push(event);
            }
        }
        Ok(())
    }

    /// `n`, that runs along the line over its flats: what it shares with the piece into `met`.
    fn along(
        &self,
        n: &Near,
        met: &mut Contacts,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Halt> {
        let over = self.rail.over;
        let on_piece = |t: f64| self.stand(t).is_some();
        let edge = |t: f64| n.flats.iter().flatten().any(|&r| r == t);
        for run in &n.flats {
            let shared = self.beside(*run, budget, stop)?;
            let mut kept: Vec<[f64; 2]> = Vec::new();
            for [a, b] in shared {
                // The piece's end alone, at the run's.
                let point =
                    self.short(a, b) && !self.short(run[0], run[1]) && (a <= run[0] || b >= run[1]);
                if !point {
                    met.along.extend(Extent1d::new(a, b));
                    kept.push([a, b]);
                }
            }
            // A run that comes to the piece's end and no farther meets it in a point: the curve's
            // own end, or a place whose sides are not known.
            for t in *run {
                let shares = kept.iter().any(|&[a, b]| self.short(t.clamp(a, b), t));
                if !shares && on_piece(t) && t > over.min() && t < over.max() {
                    return Err(Halt::Undecided(self.point(t)));
                }
            }
        }
        // Beside the runs the curve is in the band yet: there it may come to the piece's end, or
        // cross, where the run it goes on from does neither.
        let mut tails = Vec::new();
        let mut from = n.over[0];
        for run in &n.flats {
            tails.push(([from, run[0]], [None, Some(run[0])]));
            from = run[1];
        }
        for (i, tail) in tails.iter_mut().enumerate().skip(1) {
            tail.1[0] = n.flats.get(i - 1).map(|r| r[1]);
        }
        tails.push(([from, n.over[1]], [Some(from), None]));
        for ([a, b], runs) in tails {
            if self.clear(a, b) || a == b && edge(a) && on_piece(a) {
                continue;
            }
            let apart = |h: &&f64| {
                a <= **h && **h <= b && !runs.iter().flatten().any(|&r| self.short(r, **h))
            };
            if n.lost
                || n.hits.iter().any(|h| apart(&h))
                || !runs.iter().flatten().any(|&r| on_piece(r))
            {
                return Err(Halt::Undecided(self.point(0.5 * (a + b))));
            }
        }
        Ok(())
    }

    /// The place `n`, between the curve's ends, is; `None` where it is off the piece.
    fn event(&self, n: &Near) -> Result<Option<Event>, Halt> {
        // The band's edges are doubles beside the true ones: a step farther out on each side holds them.
        let over = self.rail.over;
        let a = n.over[0].next_down().max(over.min());
        let b = n.over[1].next_up().min(over.max());
        let undecided = Halt::Undecided(self.point(n.low[0]));
        // One made of a few zones is known to be beside the piece's inside.
        if !n.one && self.clear(a, b) {
            return Ok(None);
        }
        let ([Beside::Side(before), Beside::Side(after)], false) =
            (n.beside, self.any_turn(n.band))
        else {
            return Err(undecided);
        };
        let turn = if before == after {
            Turn::Touch {
                side: after * self.line.sign,
            }
        } else {
            Turn::Cross {
                ahead: after * self.line.sign > 0.0,
            }
        };
        let hits = n.hits.first().copied().zip(n.hits.last().copied());
        // On one side before and after, the curve need not come to the seam, and may cross it twice,
        // so far apart: only a pcurve that is the curve tells them from a touch.
        // Nor need they be told apart where all of it is on the seam to the tolerance.
        let one = n.one
            || self.one_place(a, b)
            || before == after && self.touches(a, b) && self.inside(a, b);
        if before == after && !one && !self.exact() {
            return Err(undecided);
        }
        let t = if one {
            hits.map_or(n.low[0], |(p, q)| 0.5 * (p + q))
        } else {
            // It may meet the seam anywhere along this: one place only where the pcurve has
            // one, and all of it is beside the piece.
            match hits {
                Some((p, q)) if !n.lost && self.one_place(p, q) && self.inside(a, b) => {
                    0.5 * (p + q)
                }
                _ => return Err(undecided),
            }
        };
        let stand = self.stand(t).ok_or(undecided)?;
        if let Stand::Inside(s) = stand {
            let apart = (self.piece.curve.point(s) - self.point(t)).length();
            if apart > self.piece.reach + self.gap + self.own {
                return Err(undecided);
            }
        }
        let within = Extent1d::new(n.over[0], n.over[1]).ok_or(undecided)?;
        Ok(Some(Event {
            t,
            within,
            stand,
            turn,
        }))
    }

    /// Whether the curve over `[a, b]`, off the line on one side before and after, is a touch however it
    /// runs in there (row PF9561): all of it is proved within the reach of the seam. The pcurve is as
    /// far from the line as its enclosure there says, never as the band says that found the stretch:
    /// between two doubles it may go past the band. The seam's pcurves are within what they are loose
    /// of the line, the wall may step at its cut, and the curve and the seam are each within its gap of
    /// its own. So a miss there is a touch, and two crossings are one, the lens between them no deeper
    /// than the reach. A rail that comes down to a seam and turns back is in the band for a stretch as
    /// long as the square root of its gap, `4e-5` for `1e-10`, so [`Walk::one_place`] took one for a
    /// touch and the next, of a fit a little looser, for no answer. A stretch longer than an arc keeps
    /// to its tangent ([`RUN`]) is not read so.
    // perf: at most `2 PARTS` boxes of the pcurve and of the wall's partials, one for most.
    fn touches(&self, a: f64, b: f64) -> bool {
        if spread(self.rail.curve, a, b) > RUN * self.piece.reach {
            return false;
        }
        let mut left = vec![(a, b)];
        let mut cuts = 0;
        while let Some((a, b)) = left.pop() {
            if self.farthest([a, b], self.over(a, b)) <= self.piece.reach {
                continue;
            }
            let m = 0.5 * (a + b);
            cuts += 1;
            if cuts > PARTS || m <= a || m >= b {
                return false;
            }
            left.extend([(m, b), (a, m)]);
        }
        true
    }

    /// Whether a band this wide holds the line's next copy too, as at a pole.
    fn any_turn(&self, band: f64) -> bool {
        !band.is_finite() || self.half().is_some_and(|half| band >= half)
    }

    /// Whether the pcurve is the curve, and the seam's its line, to a rounding ([`FLAT`]), on a wall
    /// whose ends meet exactly.
    fn exact(&self) -> bool {
        let flat = self.piece.reach * FLAT;
        self.gap <= 0.0
            && self.own <= flat
            && self.line.loose <= self.rounding()
            && (self.chart || self.piece.steps(self.speeds.sampled) == [0.0; 2])
    }

    /// Half the period of `c`.
    fn half(&self) -> Option<f64> {
        let p = self.piece.domain(self.line.across).period();
        p.map(|p| 0.5 * p)
    }

    /// The curve's ends on the piece into `met`, each with the `nears` that are its own taken
    /// from them. `lined` are those that run along the line.
    fn ends(
        &self,
        met: &mut Contacts,
        nears: &mut Vec<Near>,
        lined: &[Near],
        arcs: &[Arc],
    ) -> Result<(), Halt> {
        let over = self.rail.over;
        // All of the curve in the band: both ends'.
        let whole = nears.first().is_some_and(|n| n.beside == [Beside::End; 2]);
        let whole = whole.then(|| nears.remove(0));
        for (k, end) in [over.min(), over.max()].into_iter().enumerate() {
            let undecided = Halt::Undecided(self.point(end));
            let off = self.d(end).abs();
            let held = self.rail.held.get(k).copied().flatten();
            // In this copy, not the next one.
            let here = self.half().is_none_or(|half| off <= half);
            let stand = if here {
                held.or_else(|| self.near(end))
            } else {
                None
            };
            // The band about the end itself.
            let own = whole.clone().or_else(|| {
                let i = if k == 0 {
                    0
                } else {
                    nears.len().checked_sub(1)?
                };
                nears
                    .get(i)
                    .is_some_and(|n| n.beside.get(k) == Some(&Beside::End))
                    .then(|| nears.remove(i))
            });
            let run = lined
                .iter()
                .find(|n| n.beside.get(k) == Some(&Beside::End))
                .and_then(|n| {
                    let run = if k == 0 {
                        n.flats.first()
                    } else {
                        n.flats.last()
                    }?;
                    Some((n, *run.get(k)?))
                });
            let Some(stand) = stand else {
                // Beyond the next copy it is that one's, but not what is farther along.
                let rest = |n: Near| {
                    let [a, b] = n.over;
                    !self.clear(a, b) && (here || !self.one_place(a, b))
                };
                if own.is_some_and(rest) {
                    return Err(undecided);
                }
                continue;
            };
            let mut on = held.is_some();
            let mut side = sign(self.d(end));
            if let Some((_, edge)) = run {
                // Along the line from the end, or in the band up to a run farther on.
                if !self.short(end, edge) {
                    return Err(undecided);
                }
                (on, side) = (true, 0.0);
            } else {
                if let Some(n) = own {
                    on = true;
                    side = self.beyond(&n, k, end)?;
                }
                while let Some(i) = if k == 0 {
                    (!nears.is_empty()).then_some(0)
                } else {
                    nears.len().checked_sub(1)
                } {
                    let Some(n) = nears.get(i) else { break };
                    let [first, last] = if k == 0 {
                        n.over
                    } else {
                        [n.over[1], n.over[0]]
                    };
                    let inner = n.beside.get(1 - k).copied();
                    if !self.short(end, last) {
                        if self.short(end, first) && !self.clear(n.over[0], n.over[1]) {
                            return Err(undecided);
                        }
                        break;
                    }
                    let Some(Beside::Side(s)) = inner else { break };
                    (on, side) = (true, s);
                    nears.remove(i);
                }
                // One recorded off the line may be all there is to a place the curve
                // reaches without going farther off than that.
                let next = if k == 0 { nears.first() } else { nears.last() };
                if held.is_some()
                    && let Some(n) = next
                    && !n.hits.is_empty()
                    && !self.clear(n.over[0], n.over[1])
                    && self.rise(arcs, end, if k == 0 { n.over[0] } else { n.over[1] })
                        <= off + self.rounding()
                {
                    return Err(undecided);
                }
            }
            // Where the wall closes to a point, the copies stand within its reach of each other.
            let pole = self.half().is_some_and(|half| {
                let (c, w) = (Ivl::from(self.at), Ivl::from(self.w(end)));
                let speed = self.speeds.over(c, w);
                speed.whole * half <= self.piece.reach
            });
            if pole {
                (on, side) = (true, 0.0);
            }
            if let Some(e) = met.ends.get_mut(k)
                && e.is_none()
            {
                *e = Some(EndOn {
                    stand,
                    side: side * self.line.sign,
                    on,
                });
            }
        }
        Ok(())
    }

    /// The side the curve goes to past `n`, that holds its end `k` at `end`.
    fn beyond(&self, n: &Near, k: usize, end: f64) -> Result<f64, Halt> {
        let [a, b] = n.over;
        let far = if k == 0 { b } else { a };
        let undecided = Halt::Undecided(self.point(end));
        if !self.one_place(a, b) {
            // A place in the band too far from the end to be the end's: known to be one, or
            // none, only where that is off the piece.
            let apart = if n.lost {
                Some(end)
            } else {
                let mut hits: Vec<f64> = n.hits.clone();
                if k == 1 {
                    hits.reverse();
                }
                hits.into_iter().find(|&h| !self.short(end, h))
            };
            if apart.is_some_and(|h| !self.clear(h.min(far), h.max(far))) {
                return Err(undecided);
            }
            // Nor does the pcurve's one root say that the curve does not cross again out there.
            if !self.exact() {
                let (mut near, mut rest) = (end, far);
                for _ in 0..STEPS {
                    let m = 0.5 * (near + rest);
                    if m == near || m == rest {
                        break;
                    }
                    if self.one_place(near.min(end).min(m), near.max(end).max(m)) {
                        near = m;
                    } else {
                        rest = m;
                    }
                }
                if !self.clear(rest.min(far), rest.max(far)) {
                    return Err(undecided);
                }
            }
        }
        match n.beside.get(1 - k) {
            Some(Beside::Side(s)) => Ok(*s),
            _ => Err(undecided),
        }
    }

    /// How far off the line the curve goes at least between `end` and `to`.
    fn rise(&self, arcs: &[Arc], end: f64, to: f64) -> f64 {
        let (a, b) = (end.min(to), end.max(to));
        arcs.iter()
            .filter(|x| x.a < b && a < x.b)
            .map(|x| {
                if let Kind::Off(_, least) = x.kind {
                    least
                } else {
                    let at = |t: f64| self.d(t.clamp(a, b)).abs();
                    at(x.a).max(at(x.b))
                }
            })
            .fold(0.0, f64::max)
    }

    /// Where the curve's end at `t` stands on the piece, if within its reach of it in space.
    fn near(&self, t: f64) -> Option<Stand> {
        let p = self.point(t);
        if let Some(k) = self.piece.near_end(p, self.piece.reach) {
            return Some(Stand::End(k));
        }
        let (iv, curve) = (self.piece.interval, &self.piece.curve);
        let mut s = self.piece.along(&self.line, self.w(t)).unwrap_or_else(|| {
            let [a, b] = [iv.min(), iv.max()].map(|s| (curve.point(s) - p).length());
            if a <= b { iv.min() } else { iv.max() }
        });
        // To the foot from the point across from it: on a slanted chart that one is farther.
        for _ in 0..4 {
            let off = p - curve.point(s);
            if off.length() <= self.piece.reach {
                return (iv.min() < s && s < iv.max()).then_some(Stand::Inside(s));
            }
            let along = curve.jet::<1>(s, Approach::Above).d[0];
            let size = along.dot(along);
            if size <= 0.0 {
                break;
            }
            s = iv.clamp_value(s + off.dot(along) / size);
        }
        None
    }

    /// Where the curve's point at `t`, on the line, stands on the piece.
    fn stand(&self, t: f64) -> Option<Stand> {
        let p = self.point(t);
        self.piece.near_end(p, self.piece.reach).map_or_else(
            || self.piece.along(&self.line, self.w(t)).map(Stand::Inside),
            |k| Some(Stand::End(k)),
        )
    }
}

impl Near {
    fn sees(&mut self, t: f64, off: f64) {
        if off < self.low[1] {
            self.low = [t, off];
        }
    }

    fn hit(&mut self, t: f64) {
        if self.hits.last() != Some(&t) {
            self.hits.push(t);
        }
    }
}

/// The whole numbers from `lo` to `hi`; `None` where they are not finite, not all told apart
/// in a double, or more than [`COPIES`].
pub(super) fn copies(lo: f64, hi: f64) -> Option<(i64, i64)> {
    /// Past this a whole number and the next are one double, or nearly.
    const TOLD_APART: f64 = 4_503_599_627_370_496.0;
    let (first, last) = (lo.ceil(), hi.floor());
    let told = first.abs() < TOLD_APART && last.abs() < TOLD_APART;
    (told && last - first < COPIES).then_some((first as i64, last as i64))
}

const fn part_over_vec(v: Vec2<Ivl>, k: usize) -> Ivl {
    if k == 0 { v.x } else { v.y }
}
