// Written for solidcorex. Apache-2.0.
//! The pin's combining phases after its curve-curve solve (`global_curve_intersect_body`,
//! "sort through the intersections looking for cases to combine, split, or convert"), on the
//! meetings of the seeded route sorted by their first parameter:
//!
//! 1. **Combine** (`decide_combine`): each meeting against the last kept one of its kind.
//!    Points at one parameter of either curve are one (unless the other curve goes away
//!    between them: two passes), and so are points whose first curve's points lie within the
//!    reach (unless across a seam); ranges touching at an end or overlapping are one, and so
//!    are ranges whose opening is short or within the reach at the pin's samples
//!    ([`sampled_curve_curve_gap`]).
//! 2. **Ranges near points** (`cull_ranges_near_points`): a range meeting a point's leaves
//!    goes when short, a point inside a range (or just past its end and twice worse) goes;
//!    a range that goes gives its exact ends as points.
//! 3. **Spurious points** (`cull_spurious_points`): of two points close on both curves, one
//!    a hundred times nearer, the worse goes where the gap falls from it to the better.
//! 4. **Ranges** (`classify_ranges`): a range longer than a place is an overlap, as on the
//!    certified route; a shorter one is a point. The pin's test for a tangency's gap
//!    (`ClassifyIntersectingRangeSolution`) is not taken: it gives an overlap up for a point.
//!
//! The pin's drops of the opening's middles in (1) are left out: they are `Minimize` drops,
//! which find a nearest point whenever they run, and their results are read only for a curve
//! met with itself, which meetings never ask. The pin's range refinement
//! (`sm_RefineCCSolutions`) and its later passes not of the upstream solver (tangency flanks,
//! contacts moved to the curve ends, an ellipse's touch, contacts seen through the tolerance)
//! are left to later slices.

use scx_num::cert::Licence;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQRT};
use scx_num::tol::{are_same, scaled_zero};
use scx_nurbs::Approach;

use super::super::{Pair, Search};
use crate::places::LEAF;
use crate::proximity::foot_on;
use crate::sampled_gap::{CurveGapSamples, sampled_curve_curve_gap};
use crate::{Curve, CurveError};

/// A meeting of the pin's solve: a point with the leaves of each curve it was found in
/// (`None` where no leaf found it: its own parameters), or a range from its start to its end.
#[derive(Clone, Copy, Debug)]
pub(super) enum Sol {
    Point(Pair, Option<[Extent1d; 2]>),
    Range(Pair, Pair),
}

impl Sol {
    /// A point the coincidence check found: no leaves.
    pub(super) fn bare(x: Pair) -> Self {
        Self::Point(x, None)
    }

    fn start(&self) -> Pair {
        match *self {
            Self::Point(x, _) | Self::Range(x, _) => x,
        }
    }

    fn end(&self) -> Pair {
        match *self {
            Self::Point(x, _) | Self::Range(_, x) => x,
        }
    }

    fn is_range(&self) -> bool {
        matches!(self, Self::Range(..))
    }
}

/// The pin's `natural_interval`: a bounded curve's domain, a closed curve's period; `None`
/// for a curve without ends.
pub(super) fn natural(curve: &Curve) -> Option<Extent1d> {
    match curve.domain() {
        ParamDomain::Bounded(e) => Some(e),
        ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
        _ => None,
    }
}

/// `SM_IS_BETWEEN(c, a, b)`: `c` strictly inside the interval between `a` and `b` shrunk by
/// their scaled zero.
fn is_between(c: f64, a: f64, b: f64) -> bool {
    let z = scaled_zero([a, b]);
    ((a + z) < c && c < (b - z)) || ((b + z) < c && c < (a - z))
}

/// The pin's `ApproximateLength`: the polygon through `samples + 1` even parameters of `over`.
fn polygon_length(curve: &Curve, over: Extent1d, samples: usize) -> f64 {
    let mut at = curve.point(over.min());
    let mut sum = 0.0;
    for i in 1..=samples {
        let next = curve.point(over.evaluate(i as f64 / samples as f64));
        sum += next.distance(at);
        at = next;
    }
    sum
}

/// The pin's `goes_away_between`: whether `curve` lies farther than twice the reach from its
/// points at `a` and `b` at half, or at `0.456789`, of the way between them (a loop away and
/// back: two passes); never for the two ends of its whole domain `whole` (a seam).
fn goes_away_between(curve: &Curve, whole: Option<Extent1d>, a: f64, b: f64, tol: f64) -> bool {
    if whole.is_some_and(|w| are_same(a.min(b), w.min()) && are_same(a.max(b), w.max())) {
        return false;
    }
    let (at_a, at_b) = (curve.point(a), curve.point(b));
    let far = 2.0 * tol + EFF_ZERO * (1.0 + at_a.max_dimension());
    [0.5, 0.456_789].into_iter().any(|f| {
        let p = curve.point(a + (b - a) * f);
        p.distance(at_a) > far && p.distance(at_b) > far
    })
}

/// What the combining phases read of the search besides the curves: their ranges.
pub(super) struct Frame {
    pub(super) whole: [Extent1d; 2],
}

impl Search<'_, '_> {
    /// The four phases (module docs) over `sols`, sorted here by their first parameter.
    pub(super) fn combined(
        &mut self,
        licence: &Licence<'_>,
        mut sols: Vec<Sol>,
        frame: &Frame,
    ) -> Result<(Vec<Pair>, Vec<[Pair; 2]>), CurveError> {
        sols.sort_by(|x, y| {
            let (x, y) = (x.start(), y.start());
            x.t[0].total_cmp(&y.t[0]).then(x.t[1].total_cmp(&y.t[1]))
        });
        let sols = self.phase_combine(licence, sols, frame)?;
        let sols = self.part_ranges(sols)?;
        let sols = self.cull_ranges_near_points(sols, frame.whole[0])?;
        let sols = self.cull_spurious_points(sols)?;
        let sols = self.classify_ranges(sols, frame);
        let (mut points, mut ranges) = (Vec::new(), Vec::new());
        for s in sols {
            match s {
                Sol::Point(x, _) => points.push(x),
                Sol::Range(x, y) => ranges.push([x, y]),
            }
        }
        Ok((points, ranges))
    }

    /// Phase 1: each meeting combined with the last kept one of its kind, or kept.
    fn phase_combine(
        &mut self,
        licence: &Licence<'_>,
        sols: Vec<Sol>,
        frame: &Frame,
    ) -> Result<Vec<Sol>, CurveError> {
        let mut out: Vec<Sol> = Vec::with_capacity(sols.len());
        let (mut last_range, mut last_point) = (None, None);
        for curr in sols {
            self.stop.check()?;
            let last_at = if curr.is_range() {
                last_range
            } else {
                last_point
            };
            let combine = match last_at.and_then(|i| out.get(i).map(|s| (i, *s))) {
                Some((i, last)) => self
                    .decide_combine(licence, frame, &last, &curr)?
                    .then_some(i),
                None => None,
            };
            if let Some(last) = combine.and_then(|i| out.get_mut(i)) {
                match (last, curr) {
                    (Sol::Range(_, e), Sol::Range(_, ce)) if e.t[0] < ce.t[0] => *e = ce,
                    (last @ Sol::Point(..), Sol::Point(c, _)) if c.gap < last.end().gap => {
                        *last = curr;
                    }
                    _ => {}
                }
                continue;
            }
            if curr.is_range() {
                last_range = Some(out.len());
            } else {
                last_point = Some(out.len());
            }
            out.push(curr);
        }
        Ok(out)
    }

    /// The pin's `decide_combine` for `curr` against `last`, the last kept meeting of its kind
    /// (a curve met with another, never with itself).
    fn decide_combine(
        &mut self,
        licence: &Licence<'_>,
        frame: &Frame,
        last: &Sol,
        curr: &Sol,
    ) -> Result<bool, CurveError> {
        let [a, b] = [self.c[0].curve, self.c[1].curve];
        let tol = self.reach;
        let [ivl, o_ivl] = frame.whole;
        let le = last.end().t;
        let cs = curr.start().t;
        // the ends of a closed curve
        if (le[0] - cs[0]).abs() < EFF_ZERO_SQRT && (le[1] - cs[1]).abs() * 10.0 > o_ivl.length() {
            return Ok(false);
        }
        if (le[1] - cs[1]).abs() < EFF_ZERO_SQRT && (le[0] - cs[0]).abs() * 10.0 > ivl.length() {
            return Ok(false);
        }
        // two passes of one curve through a point of the other (the pin's, not upstream)
        if !curr.is_range() && !last.is_range() {
            if (le[1] - cs[1]).abs() < EFF_ZERO_SQRT
                && goes_away_between(a, natural(a), le[0], cs[0], tol)
            {
                return Ok(false);
            }
            if (le[0] - cs[0]).abs() < EFF_ZERO_SQRT
                && goes_away_between(b, natural(b), le[1], cs[1], tol)
            {
                return Ok(false);
            }
        }
        // ends touching on either curve
        if are_same(le[0], cs[0]) || are_same(le[1], cs[1]) {
            let (Sol::Range(ls, lend), Sol::Range(cst, cend)) = (*last, *curr) else {
                return Ok(true);
            };
            let mut combine = true;
            // not where one end is far better than the other
            if ls.gap > EFF_ZERO && ls.gap > lend.gap * 100_000.0 {
                combine = false;
            }
            if cend.gap > EFF_ZERO && cend.gap > cst.gap * 100_000.0 {
                combine = false;
            }
            // unless one is under a thousandth of the other
            let last_len = EFF_ZERO.max(lend.t[0] - ls.t[0]);
            let curr_len = EFF_ZERO.max(cend.t[0] - cst.t[0]);
            if last_len > curr_len * 1000.0 || curr_len > last_len * 1000.0 {
                combine = true;
            }
            return Ok(combine);
        }
        let Sol::Range(ls, lend) = *last else {
            // points whose first curve's points lie within the reach, not across a seam
            if a.point(cs[0]).distance_squared(a.point(le[0])) < tol * tol {
                let seam = |c: &Curve, d: f64| natural(c).is_some_and(|w| d > 0.9 * w.length());
                if !seam(a, (cs[0] - le[0]).abs()) && !seam(b, (cs[1] - le[1]).abs()) {
                    return Ok(true);
                }
            }
            return Ok(false);
        };
        if !curr.is_range() {
            return Ok(false);
        }
        // overlapping on both curves
        if le[0] >= cs[0] {
            return Ok(is_between(cs[1], ls.t[1], lend.t[1]));
        }
        // an opening: short on both curves, or within the reach at the pin's samples
        let (Some(i1), Some(i2)) = (
            Extent1d::new(le[0].min(cs[0]), le[0].max(cs[0])),
            Extent1d::new(le[1].min(cs[1]), le[1].max(cs[1])),
        ) else {
            return Ok(false);
        };
        if i1.length() < ivl.length() / 1000.0 && i2.length() < o_ivl.length() / 1000.0 {
            return Ok(true);
        }
        let gap = sampled_curve_curve_gap(
            licence,
            (b, &i2),
            (a, &i1),
            CurveGapSamples::coincidence(a, b),
            Some(tol),
            self.budget,
            self.stop,
        )?;
        Ok(gap.is_some_and(|g| g.mm() < tol))
    }

    /// Phase 2: the pin's `cull_ranges_near_points`; `ivl` the first curve's range. A range shorter
    /// than a thousandth of `ivl` goes for any point before that whose leaves meet it. A longer one
    /// takes the points on it and the worse ones just past its ends, but no solved root that lies off
    /// it on the second curve, or goes for the solved roots on it
    /// ([`Self::leaves_roots`]).
    ///
    /// Each point looked at is paid: for a longer range those on it or within a thousandth of `ivl`
    /// of it on the first curve, for a shorter one those as far back as the longest leaf reaches too.
    fn cull_ranges_near_points(
        &mut self,
        mut sols: Vec<Sol>,
        ivl: Extent1d,
    ) -> Result<Vec<Sol>, CurveError> {
        let n = sols.len();
        self.pay(n)?;
        let point = |s: &Sol| match *s {
            Sol::Point(p, leaves) => Some((p, leaves)),
            Sol::Range(..) => None,
        };
        let (at, points): (Vec<usize>, Vec<_>) = (sols.iter().enumerate())
            .filter_map(|(j, s)| Some((j, point(s)?)))
            .unzip();
        if points.is_empty() || points.len() == n {
            return Ok(sols);
        }
        let pairs: Vec<Pair> = points.iter().map(|x| x.0).collect();
        let by = Sorted::new(&pairs, |p| p.t[0]);
        // how far past its point a leaf reaches, at most
        let reach = points.iter().fold(0.0_f64, |far, (p, leaves)| {
            leaves.map_or(far, |[l, _]| far.max(l.max() - p.t[0]))
        });
        let mut cull = vec![false; n];
        // the ends that a range which goes leaves as points: its exact ones
        let mut ends: Vec<[bool; 2]> = vec![[true; 2]; n];
        let close = ivl.length() / 1000.0;
        for (i, s) in sols.iter().enumerate() {
            self.pay(1)?;
            let &Sol::Range(rs, re) = s else {
                continue;
            };
            let (Some(span1), Some(span2)) = (between(&rs, &re, 0), between(&rs, &re, 1)) else {
                continue;
            };
            let short = span1.length() < close;
            let back = if short { close.max(reach) } else { close };
            // the points a longer range takes, by their places in `points`, and those beside it
            let mut on: Vec<(usize, bool)> = Vec::new();
            for &(t, k) in by.within(span1.min() - back, span1.max() + close) {
                self.pay(1)?;
                let Some(&(p, leaves)) = points.get(k) else {
                    continue;
                };
                let Some([l1, l2]) = leaves.or_else(|| {
                    Some([
                        Extent1d::new(p.t[0], p.t[0])?,
                        Extent1d::new(p.t[1], p.t[1])?,
                    ])
                }) else {
                    continue;
                };
                // the point's leaves meet the range on both curves
                if l1.intersect(span1).is_none() || l2.intersect(span2).is_none() {
                    continue;
                }
                if short {
                    if let Some(c) = cull.get_mut(i) {
                        *c = true;
                    }
                    break;
                }
                let drop_point = if t < span1.min() {
                    span1.min() - t < close && p.gap > 2.0 * rs.gap
                } else if t > span1.max() {
                    t - span1.max() < close && p.gap > 2.0 * re.gap
                } else {
                    true
                };
                on.push((k, drop_point));
            }
            if on.is_empty() {
                continue;
            }
            let leaves_roots = self.leaves_roots(&rs, &re)?;
            // the solved roots that a range of doubt goes for
            let mut roots: Vec<Pair> = Vec::new();
            for (k, taken) in on {
                let (Some(p), Some(&j)) = (pairs.get(k), at.get(k)) else {
                    continue;
                };
                // a leaf of it meets the range, but on the second curve the point itself may be off it
                let off = !span2.contains_value(p.t[1], 0.0);
                if leaves_roots || (taken && off) {
                    self.pay(1)?;
                    if p.gap <= self.rounding(p.t) {
                        let on_it = taken && !off || self.same(*p, rs) || self.same(*p, re);
                        if on_it && leaves_roots {
                            roots.push(*p);
                        }
                        if !on_it || leaves_roots {
                            continue;
                        }
                    }
                }
                if let (true, Some(c)) = (taken, cull.get_mut(j)) {
                    *c = true;
                }
            }
            if let (false, Some(c), Some(e)) = (roots.is_empty(), cull.get_mut(i), ends.get_mut(i))
            {
                *c = true;
                self.pay(roots.len())?;
                *e = [rs, re].map(|x| !roots.iter().any(|r| self.same(*r, x)));
            }
        }
        if !cull.contains(&true) {
            return Ok(sols);
        }
        let mut out = Vec::with_capacity(sols.len());
        for ((s, c), [start, end]) in sols.drain(..).zip(cull).zip(ends) {
            match (s, c) {
                (s, false) => out.push(s),
                // a range that goes gives its exact ends (the pin's order: its end, then its
                // start)
                (Sol::Range(x, y), true) => {
                    if end && y.gap < EFF_ZERO {
                        out.push(Sol::bare(y));
                    }
                    if start && x.gap < EFF_ZERO {
                        out.push(Sol::bare(x));
                    }
                }
                (Sol::Point(..), true) => {}
            }
        }
        Ok(out)
    }

    /// Whether the range from `x` to `y` goes for the solved roots on it or at its ends: where it is no longer than a
    /// place ([`LEAF`] reaches), so one point in the end and worth no more than a root, and a gap over
    /// half the reach was read on it, as the curves may part between the readings.
    fn leaves_roots(&mut self, x: &Pair, y: &Pair) -> Result<bool, CurveError> {
        let place = between(x, y, 0)
            .is_none_or(|over| polygon_length(self.c[0].curve, over, 5) <= LEAF * self.reach);
        Ok(place && self.widest(x, y)? > 0.5 * self.reach)
    }

    /// Each range cut down to where the curves lie along each other. The coincidence check that finds
    /// ranges reads one curve at a few even places, and curves that cross back and forth can pass it;
    /// such a range would take the crossings on it, or hide one at its end. So the curves are read
    /// again ([`Self::widest`]), and a range within which they part gives its runs ([`Self::runs`])
    /// and its exact ends as points.
    /// Nothing is read where there is no point to take.
    fn part_ranges(&mut self, sols: Vec<Sol>) -> Result<Vec<Sol>, CurveError> {
        self.pay(sols.len())?;
        if sols.iter().all(Sol::is_range) {
            return Ok(sols);
        }
        let mut out = Vec::with_capacity(sols.len());
        for s in sols {
            match s {
                Sol::Range(x, y) if self.widest(&x, &y)? > self.reach => {
                    // one no longer than a place is no more than the points found there
                    let runs = self.runs(&x, &y)?;
                    out.extend(runs.into_iter().filter(|s| self.is_long(s)));
                    out.extend(
                        [x, y]
                            .into_iter()
                            .filter(|e| e.gap < EFF_ZERO)
                            .map(Sol::bare),
                    );
                }
                s => out.push(s),
            }
        }
        Ok(out)
    }

    /// Whether a range is longer than a place ([`LEAF`] reaches).
    fn is_long(&self, s: &Sol) -> bool {
        between(&s.start(), &s.end(), 0)
            .is_some_and(|over| polygon_length(self.c[0].curve, over, 5) > LEAF * self.reach)
    }

    /// The runs of the range from `x` to `y`: the stretches along which the curve with more knots
    /// there is read within the reach of the other, its feet moving on from one end of the range to
    /// the other and not back, each as far as the gap stays within the reach.
    fn runs(&mut self, x: &Pair, y: &Pair) -> Result<Vec<Sol>, CurveError> {
        let (Some(o0), Some(o1)) = (between(x, y, 0), between(x, y, 1)) else {
            return Ok(Vec::new());
        };
        let [a, b] = [self.c[0].curve, self.c[1].curve];
        let first = knots_within(a, o0).count() > knots_within(b, o1).count();
        let (walk, over, on, along) = if first {
            (a, o0, b, o1)
        } else {
            (b, o1, a, o0)
        };
        let pair = |s: f64, foot: f64, gap: f64| Pair {
            t: if first { [s, foot] } else { [foot, s] },
            gap,
        };
        let (at, foot) = if first { (0, 1) } else { (1, 0) };
        // a run may go on past where the ends of the range have their feet
        let across = if first {
            self.c[1].over
        } else {
            self.c[0].over
        };
        let part = |p: &Pair, k: usize| p.t.get(k).copied().unwrap_or_default();
        let mut read = |cx: &mut Self, s: f64| -> Result<Option<Pair>, CurveError> {
            cx.pay(1)?;
            let found = foot_on(on, &across, walk.point(s), cx.budget, cx.stop)?;
            Ok(found.map(|(t, gap)| pair(s, t, gap)))
        };
        // where the walked curve is read, and the other's knots by their feet on it
        let mut stations: Vec<Pair> = Vec::new();
        stations.extend(read(self, over.min())?);
        let mut from = over.min();
        for to in knots_within(walk, over).chain([over.max()]) {
            if to <= from {
                continue;
            }
            for f in APPROACH {
                stations.extend(read(self, from + (to - from) * f)?);
            }
            from = to;
        }
        for t in knots_within(on, along) {
            self.pay(1)?;
            if let Some((s, gap)) = foot_on(walk, &over, on.point(t), self.budget, self.stop)? {
                stations.push(pair(s, t, gap));
            }
        }
        stations.sort_by(|p, q| part(p, at).total_cmp(&part(q, at)));
        // the way the feet go
        let (low, high) = if part(x, at) <= part(y, at) {
            (x, y)
        } else {
            (y, x)
        };
        let ahead = part(high, foot) >= part(low, foot);
        let mut out = Vec::new();
        let mut run: Option<[Pair; 2]> = None;
        let mut before: Option<Pair> = None;
        for p in stations {
            let near = p.gap <= self.reach;
            let goes_on = run.is_some_and(|[_, last]| {
                (part(&p, foot) >= part(&last, foot)) == ahead
                    || on
                        .point(part(&p, foot))
                        .distance(on.point(part(&last, foot)))
                        <= self.reach
            });
            if near && goes_on {
                run = run.map(|[start, _]| [start, p]);
            } else {
                if let Some([start, mut last]) = run.take() {
                    if !near {
                        last = self.edge(last, p, at, &mut read)?;
                    }
                    out.push([start, last]);
                }
                if near {
                    let start = match before.filter(|q| q.gap > self.reach) {
                        Some(q) => self.edge(p, q, at, &mut read)?,
                        None => p,
                    };
                    run = Some([start, p]);
                }
            }
            before = Some(p);
        }
        out.extend(run);
        Ok(out
            .into_iter()
            .map(|[p, q]| {
                if p.t[0] <= q.t[0] {
                    Sol::Range(p, q)
                } else {
                    Sol::Range(q, p)
                }
            })
            .collect())
    }

    /// The last place within the reach on the way from `near`, within it, to `far`, past it, by
    /// halving the parameter `at` that `read` takes.
    fn edge(
        &mut self,
        mut near: Pair,
        far: Pair,
        at: usize,
        read: &mut impl FnMut(&mut Self, f64) -> Result<Option<Pair>, CurveError>,
    ) -> Result<Pair, CurveError> {
        let part = |p: &Pair| p.t.get(at).copied().unwrap_or_default();
        let mut off = part(&far);
        for _ in 0..EDGE_STEPS {
            let mid = 0.5 * (part(&near) + off);
            match read(self, mid)? {
                Some(p) if p.gap <= self.reach => near = p,
                _ => off = mid,
            }
        }
        Ok(near)
    }

    /// The farthest that either curve is read from the other's stretch between the ends `x` and `y`
    /// of a range: at its knots there, where a corner is farthest out, and at uneven places between
    /// them. Infinite, with no more read, once that is past the reach by more than rounding.
    fn widest(&mut self, x: &Pair, y: &Pair) -> Result<f64, CurveError> {
        let mut widest = 0.0_f64;
        for (k, other) in [(0, 1), (1, 0)] {
            let (Some(over), Some(across)) = (between(x, y, k), between(x, y, other)) else {
                continue;
            };
            let [a, b] = [self.c[0].curve, self.c[1].curve];
            let (curve, on) = if k == 0 { (a, b) } else { (b, a) };
            let mut from = over.min();
            for to in knots_within(curve, over).chain([over.max()]) {
                if to <= from {
                    continue;
                }
                let whole = from <= over.min() && to >= over.max();
                let places: &[f64] = if whole { &APPROACH } else { &PIECE };
                for f in places {
                    self.pay(1)?;
                    let t = from + (to - from) * f;
                    let foot = foot_on(on, &across, curve.point(t), self.budget, self.stop)?;
                    let Some((s, gap)) = foot else {
                        continue;
                    };
                    let at = if k == 0 { [t, s] } else { [s, t] };
                    if gap > self.reach && gap > self.reach + self.rounding(at) {
                        return Ok(f64::INFINITY);
                    }
                    widest = widest.max(gap.min(self.reach));
                }
                from = to;
            }
        }
        Ok(widest)
    }

    /// Phase 3: after the pin's `cull_spurious_points`: a point goes where another near it on both
    /// curves has a gap a hundred times smaller and is the end of the same approach
    /// ([`Self::leads_to`]). A point whose gap is no more than rounding is a meeting of its own and
    /// always stays, so two crossings never cost each other a place. Each point is judged on the
    /// list as it came: neither the order of the points nor that of the curves matters.
    ///
    /// The pin asks for the middle between the two alone, stops at the first point past the window
    /// on the second curve, and may drop a crossing for another.
    fn cull_spurious_points(&mut self, mut sols: Vec<Sol>) -> Result<Vec<Sol>, CurveError> {
        let room = [self.c[0].curve, self.c[1].curve]
            .map(|c| natural(c).map_or(f64::INFINITY, |w| w.length() / 100.0));
        self.pay(sols.len())?;
        let point = |s: &Sol| match *s {
            Sol::Point(p, _) => Some(p),
            Sol::Range(..) => None,
        };
        let points: Vec<Pair> = sols.iter().filter_map(point).collect();
        if points.len() < 2 || points.iter().all(|p| p.gap <= 0.0) {
            return Ok(sols);
        }
        let by_a = Sorted::new(&points, |p| p.t[0]);
        let by_b = Sorted::new(&points, |p| p.t[1]);
        let mut gone = vec![false; points.len()];
        for (k, (p, gone)) in points.iter().zip(&mut gone).enumerate() {
            self.pay(1)?;
            if p.gap <= 0.0 {
                continue;
            }
            // of the two curves' windows, the one with fewer points in it
            let [on_a, on_b] = [(&by_a, p.t[0], room[0]), (&by_b, p.t[1], room[1])]
                .map(|(by, t, room)| by.within(t - room, t + room));
            let near = if on_a.len() <= on_b.len() { on_a } else { on_b };
            let mut doubtful = false;
            for &(_, m) in near {
                self.pay(1)?;
                let Some(better) = points.get(m).filter(|_| m != k) else {
                    continue;
                };
                let close =
                    (p.t.iter().zip(&better.t).zip(&room)).all(|((x, y), r)| (x - y).abs() <= *r);
                if !close || p.gap < better.gap * 100.0 {
                    continue;
                }
                // read only for a point with a better one near it
                if !doubtful {
                    self.pay(1)?;
                    if p.gap <= self.rounding(p.t) {
                        break;
                    }
                    doubtful = true;
                }
                if self.leads_to(p, better)? {
                    *gone = true;
                    break;
                }
            }
        }
        let mut gone = gone.into_iter();
        sols.retain(|s| s.is_range() || !gone.next().unwrap_or(false));
        Ok(sols)
    }

    /// `n` units of work, asked for before they are done.
    fn pay(&mut self, n: usize) -> Result<(), CurveError> {
        self.stop.check()?;
        Ok(self.budget.charge(n as u64)?)
    }

    /// The gap at `t` that is no more than rounding: a few last digits of the two points, and of the
    /// parameters times how fast the curves run there, as a crossing far along a curve's parameter
    /// is met no closer than that.
    fn rounding(&self, t: [f64; 2]) -> f64 {
        let size = [(&self.c[0], t[0]), (&self.c[1], t[1])].map(|(c, t)| {
            let at = c.curve.jet::<1>(t, Approach::Above);
            at.point.max_dimension() + t.abs() * at.d[0].max_dimension()
        });
        4.0 * f64::EPSILON * (1.0 + size[0] + size[1])
    }

    /// Whether the gap falls all the way from `worse` to `better`, both parameters moved alike, so
    /// that the first is no nearest place of its own: read at [`APPROACH`], where it may rise by
    /// rounding only. A place between them where the curves part, or a rise beside `worse`, says no.
    fn leads_to(&mut self, worse: &Pair, better: &Pair) -> Result<bool, CurveError> {
        let mut last = self.gap(worse.t);
        for f in APPROACH {
            self.pay(1)?;
            let part = |x: f64, y: f64| x + (y - x) * f;
            let t = [part(worse.t[0], better.t[0]), part(worse.t[1], better.t[1])];
            let gap = self.gap(t);
            if gap > last + self.rounding(t) {
                return Ok(false);
            }
            last = gap;
        }
        Ok(true)
    }

    /// Phase 4: which ranges are overlaps, by the rule of the certified route
    /// ([`Curve::meetings`]): the curves lie within the reach along all of a range, so one longer
    /// than a place ([`LEAF`] reaches) is an overlap, whether or not the gap has a zero or a
    /// tangency's growth in it. A shorter one is a point, the curves' nearest approach there,
    /// but where its ends are exact and further apart than the rounding: that stays.
    ///
    /// The pin's `classify_ranges` makes a point of a range of any length whose gap grows from its
    /// better end as a tangency's does (`ClassifyIntersectingRangeSolution`): two edges that lie
    /// within 1e-5 of each other over 8 mm then share one point.
    fn classify_ranges(&self, mut sols: Vec<Sol>, frame: &Frame) -> Vec<Sol> {
        let a = self.c[0].curve;
        let [ivl, o_ivl] = frame.whole;
        for s in &mut sols {
            let Sol::Range(start, end) = *s else {
                continue;
            };
            let (Some(r1), Some(r2)) = (
                Extent1d::new(start.t[0].min(end.t[0]), start.t[0].max(end.t[0])),
                Extent1d::new(start.t[1].min(end.t[1]), start.t[1].max(end.t[1])),
            ) else {
                continue;
            };
            if polygon_length(a, r1, 5) > LEAF * self.reach {
                continue;
            }
            let zero = EFF_ZERO * (1.0 + a.point(start.t[0]).max_dimension());
            if start.gap < zero && end.gap < zero {
                let apart = |r: Extent1d, whole: Extent1d| {
                    r.length() > 10_000.0 * EFF_ZERO * (1.0 + whole.max_dimension())
                };
                if apart(r1, ivl) && apart(r2, o_ivl) {
                    continue;
                }
                // of two exact ends, one at an end of a curve is the point
                let use_end = start.t[0] - ivl.min() >= EFF_ZERO
                    && [(end.t[0], ivl), (end.t[1], o_ivl)]
                        .into_iter()
                        .any(|(t, whole)| whole.is_value_on_boundary(t, EFF_ZERO).0);
                *s = Sol::bare(if use_end { end } else { start });
                continue;
            }
            let t = [r1.mid(), r2.mid()];
            let mid = Pair {
                t,
                gap: self.gap(t),
            };
            let best = [end, mid]
                .into_iter()
                .fold(start, |x, y| if y.gap < x.gap { y } else { x });
            *s = Sol::bare(self.polished(best, [r1, r2]));
        }
        sols
    }
}

/// How far along from one point to the other [`Search::leads_to`] reads the gap: close by the
/// first, and at no even steps between, so that evenly spaced meetings do not pass for one approach.
const APPROACH: [f64; 16] = [
    0.001, 0.004, 0.013, 0.037, 0.083, 0.146, 0.219, 0.307, 0.389, 0.456_789, 0.541, 0.632, 0.727,
    0.829, 0.921, 1.0,
];

/// The places [`Search::widest`] reads between two knots: uneven, and the far one itself.
const PIECE: [f64; 5] = [0.146, 0.389, 0.632, 0.829, 1.0];

/// The halvings that find the end of a run ([`Search::edge`]): to a millionth of a reading's step.
const EDGE_STEPS: usize = 20;

/// The stretch of curve `k` between the ends `x` and `y` of a range.
fn between(x: &Pair, y: &Pair, k: usize) -> Option<Extent1d> {
    let (s, t) = (*x.t.get(k)?, *y.t.get(k)?);
    Extent1d::new(s.min(t), s.max(t))
}

/// The knots of `curve` strictly inside `over`, ascending, a repeated one as often as it is there.
fn knots_within(curve: &Curve, over: Extent1d) -> impl Iterator<Item = f64> + '_ {
    let knots = match curve {
        Curve::Nurbs(n) => n.knots(),
        _ => &[],
    };
    let from = knots.partition_point(|&t| t <= over.min());
    let to = knots.partition_point(|&t| t < over.max());
    knots.get(from..to).unwrap_or(&[]).iter().copied()
}

/// Points by a number of theirs, ascending.
struct Sorted(Vec<(f64, usize)>);

impl Sorted {
    fn new(points: &[Pair], key: impl Fn(&Pair) -> f64) -> Self {
        let mut by: Vec<_> = points
            .iter()
            .enumerate()
            .map(|(i, p)| (key(p), i))
            .collect();
        by.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        Self(by)
    }

    /// Those from `lo` to `hi`, both included.
    fn within(&self, lo: f64, hi: f64) -> &[(f64, usize)] {
        let from = self.0.partition_point(|x| x.0 < lo);
        let to = self.0.partition_point(|x| x.0 <= hi);
        self.0.get(from..to).unwrap_or(&[])
    }
}

#[cfg(test)]
mod tests {
    use crate::CurveError;
    use std::sync::Arc;

    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::{Frame, Pair, Sol};
    use crate::Curve;
    use crate::meetings::{Ranged, Search};

    fn e(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    fn at(t: [f64; 2], gap: f64) -> Pair {
        Pair { t, gap }
    }

    fn bezier(points: &[[f64; 3]]) -> Curve {
        let n = points.len();
        let mut knots = vec![0.0; n];
        knots.extend(vec![1.0; n]);
        let kv = KnotVector::new(n - 1, knots).unwrap();
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(kv, points.to_vec(), None).unwrap(),
        ))
    }

    fn polyline(knots: Vec<f64>, points: Vec<[f64; 3]>) -> Curve {
        let kv = KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(kv, points, None).unwrap()))
    }

    #[test]
    fn a_point_inside_a_range_goes_and_a_short_range_by_a_point_gives_its_exact_ends() {
        // a long range holding a point's leaves: the point goes, the range stays
        let long = Sol::Range(at([1.0, 1.0], 0.0), at([3.0, 3.0], 0.0));
        let inside = Sol::Point(at([2.0, 2.0], 1e-9), Some([e(1.5, 2.5), e(1.5, 2.5)]));
        let kept = near_points(vec![long, inside], e(0.0, 4.0));
        assert!(matches!(kept[..], [Sol::Range(..)]), "{kept:?}");
        // a range shorter than a thousandth of the range: it goes, its exact start stays
        let short = Sol::Range(at([2.0, 2.0], 0.0), at([2.001, 2.001], 1e-3));
        let near = Sol::Point(at([2.002, 2.002], 0.0), Some([e(1.9, 2.1), e(1.9, 2.1)]));
        let kept = near_points(vec![short, near], e(0.0, 4.0));
        let starts: Vec<f64> = kept.iter().map(|s| s.start().t[0]).collect();
        assert_eq!(starts, [2.0, 2.002], "{kept:?}");
        assert!(kept.iter().all(|s| !s.is_range()));
    }

    #[test]
    fn cull_spurious_points_stops_using_a_culled_point_and_does_not_break_on_second_param() {
        let dom = e(0.0, 100.0);
        let a = polyline(
            vec![0.0, 0.0, 100.0, 100.0],
            vec![[0.0, 0.0, 0.0], [100.0, 0.0, 0.0]],
        );
        // Bug 2A: sols[1] (t=0.2, gap=0) culls sols[0] (t=0.0, gap=1e-4).
        // Between 0.2 and 0.4 there is a ridge of height 3e-4 at 0.3, so sols[2] (t=0.4, gap=1.5e-4)
        // is a distinct local minimum that sols[1] must keep — and culled sols[0] must not poison it.
        let b = polyline(
            vec![0.0, 0.0, 0.2, 0.3, 0.4, 100.0, 100.0],
            vec![
                [0.0, 1e-4, 0.0],
                [0.2, 0.0, 0.0],
                [0.3, 3e-4, 0.0],
                [0.4, 1.5e-4, 0.0],
                [100.0, 10.0, 0.0],
            ],
        );
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut search = Search {
            c: [Ranged::new(&a, dom, 1e-3), Ranged::new(&b, dom, 1e-3)],
            reach: 1e-3,
            budget: &mut budget,
            stop: &stop,
        };
        let kept = search.cull_spurious_points(vec![
            Sol::bare(at([0.0, 0.0], 1e-4)),
            Sol::bare(at([0.2, 0.2], 0.0)),
            Sol::bare(at([0.4, 0.4], 1.5e-4)),
        ]);
        let kept = kept.unwrap();
        let ts: Vec<f64> = kept.iter().map(|s| s.start().t[0]).collect();
        assert_eq!(
            ts,
            [0.2, 0.4],
            "culled sols[0] must not poison sols[2]: {kept:?}"
        );

        // Bug 2B: non-monotonic t[1] between sols[0] and its spurious neighbor sols[2].
        let b2 = polyline(
            vec![0.0, 0.0, 10.0, 10.1, 80.0, 100.0, 100.0],
            vec![
                [0.0, 1.0, 0.0],
                [0.500, 0.0, 0.0],
                [0.510, 1e-4, 0.0],
                [0.505, 0.0, 0.0],
                [100.0, 1.0, 0.0],
            ],
        );
        let mut search2 = Search {
            c: [Ranged::new(&a, dom, 1e-3), Ranged::new(&b2, dom, 1e-3)],
            reach: 1e-3,
            budget: &mut budget,
            stop: &stop,
        };
        let kept2 = search2.cull_spurious_points(vec![
            Sol::bare(at([0.500, 10.0], 0.0)),
            Sol::bare(at([0.505, 80.0], 0.0)),
            Sol::bare(at([0.510, 10.1], 1e-4)),
        ]);
        let kept2 = kept2.unwrap();
        let ts2: Vec<[f64; 2]> = kept2.iter().map(|s| s.start().t).collect();
        assert_eq!(ts2, [[0.500, 10.0], [0.505, 80.0]], "{kept2:?}");
    }

    fn near_points(sols: Vec<Sol>, ivl: Extent1d) -> Vec<Sol> {
        paid_near_points(sols, ivl, u64::MAX).0.unwrap()
    }

    /// The second phase over one line of `ivl` against itself, with a reach that holds all of it,
    /// and the units spent.
    fn paid_near_points(
        sols: Vec<Sol>,
        ivl: Extent1d,
        grant: u64,
    ) -> (Result<Vec<Sol>, CurveError>, u64) {
        let line = polyline(
            vec![ivl.min(), ivl.min(), ivl.max(), ivl.max()],
            vec![[ivl.min(), 0.0, 0.0], [ivl.max(), 0.0, 0.0]],
        );
        let reach = 10.0 * ivl.length();
        let (mut budget, stop) = (Budget::new(grant), Stop::new());
        let mut search = Search {
            c: [
                Ranged::new(&line, ivl, reach),
                Ranged::new(&line, ivl, reach),
            ],
            reach,
            budget: &mut budget,
            stop: &stop,
        };
        let kept = search.cull_ranges_near_points(sols, ivl);
        (kept, budget.used())
    }

    /// `(i, (-1)^i, 0)` for `i` to `n`, one unit of parameter apart, against the line `y = 0`: a
    /// crossing at every half. Every other one is given a gap of 1e-6, so it is no sure crossing,
    /// and between any two the curve goes away. All stay, each looked at against those within a
    /// hundredth of the curve's parameters alone, and each look is paid: a spent budget or a stop
    /// ends it.
    #[test]
    fn a_long_zigzag_loses_no_point_and_pays_for_each_look() {
        let work = |n: u32, limit: u64, stopped: bool| {
            let whole = e(0.0, f64::from(n));
            let line = polyline(
                vec![0.0, 0.0, f64::from(n), f64::from(n)],
                vec![[0.0, 0.0, 0.0], [f64::from(n), 0.0, 0.0]],
            );
            let mut knots = vec![0.0];
            knots.extend((0..=n).map(f64::from));
            knots.push(f64::from(n));
            let side = |i: u32| if i.is_multiple_of(2) { 1.0 } else { -1.0 };
            let zigzag = polyline(
                knots,
                (0..=n).map(|i| [f64::from(i), side(i), 0.0]).collect(),
            );
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            if stopped {
                stop.set();
            }
            let mut search = Search {
                c: [
                    Ranged::new(&line, whole, 1e-5),
                    Ranged::new(&zigzag, whole, 1e-5),
                ],
                reach: 1e-5,
                budget: &mut budget,
                stop: &stop,
            };
            let sols: Vec<Sol> = (0..n)
                .map(|i| {
                    let t = f64::from(i) + 0.5;
                    Sol::bare(at([t, t], if i % 2 == 0 { 0.0 } else { 1e-6 }))
                })
                .collect();
            let kept = search.cull_spurious_points(sols);
            (kept.map(|k| k.len()), budget.used())
        };
        for n in [64_u32, 256, 1024] {
            let (kept, used) = work(n, u64::MAX, false);
            assert_eq!(kept.unwrap(), n as usize);
            let looks = u64::from(n / 50 + 2);
            assert!(used <= u64::from(n) * (2 + 2 * looks), "{n}: {used}");
            let short = work(n, used - 1, false).0;
            assert!(matches!(short, Err(CurveError::Exhausted(_))), "{short:?}");
            assert!(work(n, used, false).0.is_ok());
            assert!(work(n, u64::MAX, true).0.is_err());
        }
    }

    /// A range noted from 0.5 to 4.5, both ends exact, with points at each half between, on a zigzag
    /// across the line. Steep, its five crossings are points and the range goes. Flat, the curve is
    /// within the reach for a twentieth of a unit at each: five runs, each with the crossing on it.
    /// Flatter than the reach all along, it is one range that takes them all.
    #[test]
    fn a_range_the_curves_part_within_takes_no_crossing() {
        let whole = e(0.0, 5.0);
        let line = polyline(
            vec![0.0, 0.0, 5.0, 5.0],
            vec![[0.0, 0.0, 0.0], [5.0, 0.0, 0.0]],
        );
        for (height, left) in [(1.0, 5), (2e-4, 5), (5e-6, 1)] {
            let zigzag = polyline(
                vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0],
                [1.0, -1.0, 1.0, -1.0, 1.0, -1.0]
                    .into_iter()
                    .zip(0..)
                    .map(|(s, i)| [f64::from(i), s * height, 0.0])
                    .collect(),
            );
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut search = Search {
                c: [
                    Ranged::new(&line, whole, 1e-5),
                    Ranged::new(&zigzag, whole, 1e-5),
                ],
                reach: 1e-5,
                budget: &mut budget,
                stop: &stop,
            };
            let mut sols = vec![Sol::Range(at([0.5, 0.5], 0.0), at([4.5, 4.5], 0.0))];
            sols.extend([1.5, 2.5, 3.5].map(|t| Sol::bare(at([t, t], 0.0))));
            let sols = search.part_ranges(sols).unwrap();
            let kept = search.cull_ranges_near_points(sols, whole);
            assert_eq!(kept.unwrap().len(), left, "{height}");
        }
    }

    /// A thousand points on one curve with a hundred ranges between them: each range looks at the
    /// points on it and next to it alone, each look is paid, and the first look not granted ends it.
    #[test]
    fn ranges_look_at_the_points_near_them_alone() {
        let mut sols: Vec<Sol> = Vec::new();
        for i in 0..1000 {
            let t = f64::from(i);
            sols.push(Sol::bare(at([t, t], 1e-6)));
            if i % 10 == 0 {
                sols.push(Sol::Range(
                    at([t + 0.2, t + 0.2], 0.0),
                    at([t + 1.5, t + 1.5], 0.0),
                ));
            }
        }
        let run = |grant: u64| {
            let (kept, paid) = paid_near_points(sols.clone(), e(0.0, 1000.0), grant);
            (kept.map(|k| k.len()), paid)
        };
        let (kept, paid) = run(u64::MAX);
        // each range takes the one point on it, and is read at 16 places from either curve
        assert_eq!(kept.unwrap(), 1000);
        assert!(paid <= 1100 + 1100 + 300 + 100 * 2 * 16 * 4, "{paid}");
        for grant in [paid - 1, 1100] {
            let short = run(grant).0;
            assert!(matches!(short, Err(CurveError::Exhausted(_))), "{short:?}");
        }
    }

    #[test]
    fn cull_ranges_near_points_does_not_break_early_on_second_parameter() {
        let range = Sol::Range(at([1.0, 1.0], 1e-4), at([3.0, 2.0], 1e-4));
        // Point before span1.min() with t[1] > span2.max() whose leaves overlap the range
        let before_high_t1 = Sol::Point(at([0.999, 2.01], 0.0), Some([e(0.9, 1.1), e(1.9, 2.1)]));
        // Point strictly inside the range that must still be culled
        let inside = Sol::Point(at([2.0, 1.5], 1e-6), Some([e(1.5, 2.5), e(1.2, 1.8)]));
        let kept = near_points(vec![range, before_high_t1, inside], e(0.0, 4.0));
        assert_eq!(kept.len(), 2, "point inside range must be culled: {kept:?}");
        assert!(matches!(kept[0], Sol::Range(..)));
        assert_eq!(kept[1].start().t, [0.999, 2.01]);
    }

    #[test]
    fn decide_combine_handles_points_seams_and_loops() {
        use scx_num::cert::{DecisionSite, Proofs};

        let whole = e(0.0, 1.0);
        // `a` is a line along x; `b` is a quadratic loop returning to x=0.5 at t=0 and t=1
        let a = bezier(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        let b_loop = bezier(&[[0.5, 0.0, 0.0], [0.5, 0.5, 0.0], [0.5, 0.0, 0.0]]);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut search = Search {
            c: [
                Ranged::new(&a, whole, 1e-4),
                Ranged::new(&b_loop, whole, 1e-4),
            ],
            reach: 1e-4,
            budget: &mut budget,
            stop: &stop,
        };
        let frame = Frame {
            whole: [whole, whole],
        };
        let ask = |s: &mut Search<'_, '_>, last: Sol, curr: Sol| {
            Proofs::Sample
                .fork_decision(
                    DecisionSite::MeetingsSeeded,
                    s,
                    (last, curr),
                    |_, _| Ok::<_, CurveError>(false),
                    |s, licence, (last, curr)| {
                        Ok(licence.unproved(s.decide_combine(licence, &frame, &last, &curr)?))
                    },
                )
                .unwrap()
                .settle_with(|_| {})
        };
        // Same t[0], far apart in t[1] (> 0.1 * len): closed-curve end guard -> false
        assert!(!ask(
            &mut search,
            Sol::bare(at([0.5, 0.0], 0.0)),
            Sol::bare(at([0.5, 0.5], 0.0))
        ));
        // Same t[1], far apart in t[0] (> 0.1 * len): false
        assert!(!ask(
            &mut search,
            Sol::bare(at([0.0, 0.5], 0.0)),
            Sol::bare(at([0.5, 0.5], 0.0))
        ));
        // Two passes of `b_two_pass` through the same t[0] (within 0.1 of whole, but curves go away in between)
        let b_two_pass = polyline(
            vec![0.0, 0.0, 0.04, 0.08, 1.0, 1.0],
            vec![
                [0.5, 0.0, 0.0],
                [0.5, 0.05, 0.0],
                [0.5, 0.0, 0.0],
                [0.5, 1.0, 0.0],
            ],
        );
        let mut search_tp = Search {
            c: [
                Ranged::new(&a, whole, 1e-4),
                Ranged::new(&b_two_pass, whole, 1e-4),
            ],
            reach: 1e-4,
            budget: &mut budget,
            stop: &stop,
        };
        assert!(!ask(
            &mut search_tp,
            Sol::bare(at([0.5, 0.0], 0.0)),
            Sol::bare(at([0.5, 0.08], 0.0)),
        ));
        // Symmetrically: curve `a` leaves and returns while t[1] matches
        let mut search_tp_rev = Search {
            c: [
                Ranged::new(&b_two_pass, whole, 1e-4),
                Ranged::new(&a, whole, 1e-4),
            ],
            reach: 1e-4,
            budget: &mut budget,
            stop: &stop,
        };
        assert!(!ask(
            &mut search_tp_rev,
            Sol::bare(at([0.0, 0.5], 0.0)),
            Sol::bare(at([0.08, 0.5], 0.0)),
        ));
        // Points within reach on curve 0 and not across a seam -> combined
        let b_line = bezier(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        let mut search_close = Search {
            c: [
                Ranged::new(&a, whole, 1e-4),
                Ranged::new(&b_line, whole, 1e-4),
            ],
            reach: 1e-4,
            budget: &mut budget,
            stop: &stop,
        };
        assert!(ask(
            &mut search_close,
            Sol::bare(at([0.5, 0.5], 0.0)),
            Sol::bare(at([0.5 + 5e-5, 0.5 + 5e-5], 0.0)),
        ));
        // Points farther apart than reach -> not combined
        assert!(!ask(
            &mut search_close,
            Sol::bare(at([0.2, 0.2], 0.0)),
            Sol::bare(at([0.25, 0.25], 0.0)),
        ));
        // Touching points at exact same t[0] and close t[1] -> combined
        assert!(ask(
            &mut search_close,
            Sol::bare(at([0.5, 0.5], 0.0)),
            Sol::bare(at([0.5, 0.5 + 1e-5], 0.0)),
        ));
    }

    #[test]
    fn decide_combine_handles_touching_overlapping_and_gapped_ranges() {
        use scx_num::cert::{DecisionSite, Proofs};

        let whole = e(0.0, 1.0);
        let a = bezier(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        // `b` runs along `a` on [0, 0.45] and [0.55, 1.0], with a bump of 0.01 at 0.5
        let b_gapped = polyline(
            vec![0.0, 0.0, 0.45, 0.5, 0.55, 1.0, 1.0],
            vec![
                [0.0, 0.0, 0.0],
                [0.45, 0.0, 0.0],
                [0.5, 0.01, 0.0],
                [0.55, 0.0, 0.0],
                [1.0, 0.0, 0.0],
            ],
        );
        let b_coinc = bezier(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        let frame = Frame {
            whole: [whole, whole],
        };
        let ask = |b: &Curve, last: Sol, curr: Sol| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut s = Search {
                c: [Ranged::new(&a, whole, 1e-4), Ranged::new(b, whole, 1e-4)],
                reach: 1e-4,
                budget: &mut budget,
                stop: &stop,
            };
            Proofs::Sample
                .fork_decision(
                    DecisionSite::MeetingsSeeded,
                    &mut s,
                    (last, curr),
                    |_, _| Ok::<_, CurveError>(false),
                    |s, licence, (last, curr)| {
                        Ok(licence.unproved(s.decide_combine(licence, &frame, &last, &curr)?))
                    },
                )
                .unwrap()
                .settle_with(|_| {})
        };
        // Touching ranges with comparable gaps -> combined
        let r1 = Sol::Range(at([0.0, 0.0], 1e-6), at([0.2, 0.2], 1e-6));
        let r2 = Sol::Range(at([0.2, 0.2], 1e-6), at([0.4, 0.4], 1e-6));
        assert!(ask(&b_coinc, r1, r2));
        // Touching ranges where ls.gap > lend.gap * 1e5 and lengths comparable -> NOT combined
        let r_bad_start = Sol::Range(at([0.0, 0.0], 1e-4), at([0.2, 0.2], 1e-11));
        assert!(!ask(&b_coinc, r_bad_start, r2));
        // Touching ranges where cend.gap > cst.gap * 1e5 and lengths comparable -> NOT combined
        let r_bad_end = Sol::Range(at([0.2, 0.2], 1e-11), at([0.4, 0.4], 1e-4));
        assert!(!ask(&b_coinc, r1, r_bad_end));
        // Same huge gap ratio, but one range > 1000x longer than the other -> combined
        let r_tiny = Sol::Range(at([0.2, 0.2], 1e-11), at([0.2001, 0.2001], 1e-4));
        assert!(ask(&b_coinc, r_bad_start, r_tiny));
        // Overlapping ranges (forward and reversed second curve) -> combined
        assert!(ask(
            &b_coinc,
            Sol::Range(at([0.0, 0.0], 0.0), at([0.3, 0.3], 0.0)),
            Sol::Range(at([0.2, 0.2], 0.0), at([0.5, 0.5], 0.0)),
        ));
        assert!(ask(
            &b_coinc,
            Sol::Range(at([0.0, 0.8], 0.0), at([0.3, 0.5], 0.0)),
            Sol::Range(at([0.2, 0.6], 0.0), at([0.5, 0.3], 0.0)),
        ));
        // Overlapping in t[0] but disjoint in t[1] -> NOT combined
        assert!(!ask(
            &b_coinc,
            Sol::Range(at([0.0, 0.0], 0.0), at([0.3, 0.3], 0.0)),
            Sol::Range(at([0.2, 0.7], 0.0), at([0.5, 0.9], 0.0)),
        ));
        // Short opening (< 1/1000 of both domains) -> combined without sampling
        assert!(ask(
            &b_gapped,
            Sol::Range(at([0.0, 0.0], 0.0), at([0.2, 0.2], 0.0)),
            Sol::Range(at([0.2005, 0.2005], 0.0), at([0.4, 0.4], 0.0)),
        ));
        // Wider opening: curves stay within reach -> combined via sampled_curve_curve_gap
        assert!(ask(
            &b_coinc,
            Sol::Range(at([0.0, 0.0], 0.0), at([0.45, 0.45], 0.0)),
            Sol::Range(at([0.55, 0.55], 0.0), at([1.0, 1.0], 0.0)),
        ));
        // Wider opening: curves bulge 0.01 apart (> reach) -> NOT combined
        assert!(!ask(
            &b_gapped,
            Sol::Range(at([0.0, 0.0], 0.0), at([0.45, 0.45], 0.0)),
            Sol::Range(at([0.55, 0.55], 0.0), at([1.0, 1.0], 0.0)),
        ));
    }

    /// A range longer than a place (64 reaches) is an overlap, whatever the gap does along it: none,
    /// constant, growing as a line's, a touch in the middle, a touch at an end. A shorter one is
    /// the nearest approach, and two exact ends stay apart unless they are one place.
    #[test]
    fn a_range_longer_than_a_place_is_an_overlap_and_a_shorter_one_a_point() {
        let whole = e(0.0, 1.0);
        let a = bezier(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        // y = h + m x + k (x - 0.5)^2 as a quadratic
        let curve = |h: f64, m: f64, k: f64| {
            let q = k / 4.0;
            bezier(&[
                [0.0, h + q, 0.0],
                [0.5, h + 0.5 * m - q, 0.0],
                [1.0, h + m + q, 0.0],
            ])
        };
        let classified = |b: &Curve, lo: f64, hi: f64| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let search = Search {
                c: [Ranged::new(&a, whole, 1e-5), Ranged::new(b, whole, 1e-5)],
                reach: 1e-5,
                budget: &mut budget,
                stop: &stop,
            };
            let [x, y] = [lo, hi].map(|t| at([t, t], search.gap([t, t])));
            let frame = Frame {
                whole: [whole, whole],
            };
            search.classify_ranges(vec![Sol::Range(x, y)], &frame)
        };
        for (what, b, lo, hi) in [
            ("on each other", curve(0.0, 0.0, 0.0), 0.1, 0.5),
            ("beside each other", curve(3e-6, 0.0, 0.0), 0.1, 0.6),
            ("parting slowly", curve(0.0, 5e-5, 0.0), 0.0, 0.2),
            ("touching inside", curve(0.0, 0.0, 0.05), 0.49, 0.51),
            ("near inside", curve(1e-7, 0.0, 0.05), 0.49, 0.505),
            ("touching at the start", curve(0.0, 0.0, 0.05), 0.5, 0.51),
        ] {
            let got = classified(&b, lo, hi);
            let [Sol::Range(x, y)] = got[..] else {
                panic!("{what}: {got:?}");
            };
            assert_eq!([x.t[0], y.t[0]], [lo, hi], "{what}");
        }
        // 4e-4 long, the touch a quarter of the way
        let got = classified(&curve(0.0, 0.0, 50.0), 0.4999, 0.5003);
        assert!(
            matches!(got[..], [Sol::Point(p, None)] if (p.t[0] - 0.5).abs() < 1e-7 && p.gap < 1e-12),
            "{got:?}"
        );
        // exact ends: apart they stay a range, at one place the curve's end is the point
        let line = curve(0.0, 0.0, 0.0);
        let got = classified(&line, 0.5, 0.5 + 1e-4);
        assert!(matches!(got[..], [Sol::Range(..)]), "{got:?}");
        let got = classified(&line, 1.0 - 1e-9, 1.0);
        assert!(
            matches!(got[..], [Sol::Point(p, None)] if p.t[0] == 1.0),
            "{got:?}"
        );
    }
}
