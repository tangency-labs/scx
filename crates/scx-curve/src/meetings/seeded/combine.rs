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
//! 4. **Ranges** (`classify_ranges`): a range with exact ends is kept; a very short range,
//!    or one whose gap grows away from its better end as a tangency's does
//!    (`ClassifyIntersectingRangeSolution`), becomes a point.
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
use scx_num::math::{BIG_DOUBLE, EFF_ZERO, EFF_ZERO_SQRT};
use scx_num::tol::{are_same, scaled_zero};
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use super::super::{Pair, Search};
use crate::proximity::steer_foot;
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
        let sols = cull_ranges_near_points(sols, frame.whole[0]);
        let sols = self.cull_spurious_points(sols);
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

    /// Phase 3: the pin's `cull_spurious_points`.
    fn cull_spurious_points(&self, mut sols: Vec<Sol>) -> Vec<Sol> {
        let [da, db] = [self.c[0].curve, self.c[1].curve]
            .map(|c| natural(c).map_or(f64::INFINITY, |w| w.length() / 100.0));
        let n = sols.len();
        let value = |s: &Sol| s.start().gap;
        for i in 0..n.saturating_sub(1) {
            let Some(&Sol::Point(first, _)) = sols.get(i) else {
                continue;
            };
            if first.gap > BIG_DOUBLE / 2.0 {
                continue;
            }
            let [a1, b1] = first.t;
            for j in i + 1..n {
                let (Some(sa), Some(sb)) = (sols.get(i).copied(), sols.get(j).copied()) else {
                    break;
                };
                if !matches!(sb, Sol::Point(..)) || value(&sb) > BIG_DOUBLE / 2.0 {
                    continue;
                }
                let [a2, b2] = sb.start().t;
                if (a2 - a1).abs() > da {
                    break;
                }
                if (b2 - b1).abs() > db {
                    continue;
                }
                let (va, vb) = (value(&sa), value(&sb));
                if va < vb * 100.0 && va > vb / 100.0 {
                    continue;
                }
                let d1 = self.gap([a1, b1]);
                let d2 = self.gap([a2, b2]);
                let dm = self.gap([(a1 + a2) / 2.0, (b1 + b2) / 2.0]);
                let mark = if d1 < d2 && dm < d2 {
                    Some(j)
                } else if d2 < d1 && dm < d1 {
                    Some(i)
                } else {
                    None
                };
                if let Some(Sol::Point(x, _)) = mark.and_then(|k| sols.get_mut(k)) {
                    x.gap = BIG_DOUBLE;
                }
                if mark == Some(i) {
                    break;
                }
            }
        }
        sols.retain(|s| value(s) <= BIG_DOUBLE / 2.0);
        sols
    }

    /// Phase 4: the pin's `classify_ranges`.
    fn classify_ranges(&mut self, mut sols: Vec<Sol>, frame: &Frame) -> Vec<Sol> {
        let [a, b] = [self.c[0].curve, self.c[1].curve];
        let [ivl, o_ivl] = frame.whole;
        let mut lengths: Option<(f64, f64)> = None;
        // carried from one range to the next, as the pin's
        let mut degenerate = false;
        for s in &mut sols {
            let Sol::Range(mut start, end) = *s else {
                continue;
            };
            let (Some(r1), Some(r2)) = (
                Extent1d::new(start.t[0].min(end.t[0]), start.t[0].max(end.t[0])),
                Extent1d::new(start.t[1].min(end.t[1]), start.t[1].max(end.t[1])),
            ) else {
                continue;
            };
            let (this_len, other_len) = *lengths
                .get_or_insert_with(|| (polygon_length(a, ivl, 5), polygon_length(b, o_ivl, 5)));
            let seg_len = polygon_length(a, r1, 5);
            let zero = EFF_ZERO * (1.0 + a.point(start.t[0]).max_dimension());
            let ps_tol = 10_000.0 * EFF_ZERO * (1.0 + ivl.max_dimension());
            let ps_tol2 = 10_000.0 * EFF_ZERO * (1.0 + o_ivl.max_dimension());
            // exact ends over a range of some length: an overlap
            if start.gap < zero && end.gap < zero && r1.length() > ps_tol && r2.length() > ps_tol2 {
                continue;
            }
            let large = seg_len > this_len.min(other_len) / 10.0;
            let small = r1.length() < ps_tol || r2.length() < ps_tol2;
            if !small {
                let (deg, point) = self.tangent_range(start, end);
                degenerate = deg;
                if let Some(p) = point {
                    start = p;
                }
                *s = Sol::Range(start, end);
            }
            if large && !degenerate {
                continue;
            }
            if small || degenerate {
                if small && start.gap < EFF_ZERO && end.gap < EFF_ZERO {
                    let del_start0 = start.t[0] - ivl.min();
                    let del_end0 = ivl.max() - end.t[0];
                    let del_end_beg1 = end.t[1] - o_ivl.min();
                    let del_end_end1 = o_ivl.max() - end.t[1];
                    let del1_min = (start.t[1] - o_ivl.min())
                        .min(o_ivl.max() - start.t[1])
                        .min(del_end_beg1)
                        .min(del_end_end1);
                    let use_end = del_start0 >= EFF_ZERO
                        && (del_end0 < EFF_ZERO
                            || del_end_beg1 == del1_min
                            || del_end_end1 == del1_min);
                    if use_end {
                        start = end;
                    }
                } else if start.gap > end.gap {
                    start = end;
                }
                *s = Sol::bare(start);
            }
        }
        sols
    }

    /// The pin's `ClassifyIntersectingRangeSolution` for a range from `start` to `end`:
    /// whether it is a tangency's (its gap grows away from its better end, faster than
    /// linearly), and then that end as the point.
    fn tangent_range(&mut self, start: Pair, end: Pair) -> (bool, Option<Pair>) {
        let [a, b] = [self.c[0].curve, self.c[1].curve];
        let ivl = natural(a).unwrap_or(self.c[0].over);
        let o_ivl = natural(b).unwrap_or(self.c[1].over);
        let (orig_best, worst) = if start.gap < end.gap {
            (start, end)
        } else {
            (end, start)
        };
        let (Some(dom1), Some(dom2)) = (
            Extent1d::new(start.t[0].min(end.t[0]), start.t[0].max(end.t[0])),
            Extent1d::new(start.t[1].min(end.t[1]), start.t[1].max(end.t[1])),
        ) else {
            return (false, None);
        };
        // only where the gap has a minimum inside, well below the better end's
        // (unless the better end is already within zero)
        let best_zero = EFF_ZERO * (1.0 + a.point(orig_best.t[0]).max_dimension());
        let mid = [dom1.mid(), dom2.mid()];
        let least = self.polished(
            Pair {
                t: mid,
                gap: self.gap(mid),
            },
            [dom1, dom2],
        );
        let mut best = orig_best;
        let mut polished = false;
        if orig_best.gap >= best_zero {
            if least.gap > orig_best.gap / 10.0 {
                return (false, None);
            }
            best = least;
            polished = true;
        } else if least.gap < orig_best.gap {
            best = least;
            polished = true;
        }
        if !self.tangent_side(best, worst, ivl, o_ivl) {
            return (false, None);
        }
        // When interior polishing moved `best` off `orig_best`, the range has a second side
        // toward `orig_best` as well: a flat overlap on that side must stay a range rather than
        // collapsing to a single tangency point.
        let has_second_side = (orig_best.t[0] - best.t[0]).abs() > EFF_ZERO
            || (orig_best.t[1] - best.t[1]).abs() > EFF_ZERO;
        if polished
            && has_second_side
            && (orig_best.gap >= best_zero
                || (a.point(orig_best.t[0]) - a.point(best.t[0])).length() > self.reach)
            && !self.tangent_side(best, orig_best, ivl, o_ivl)
        {
            return (false, None);
        }
        (true, Some(best))
    }

    /// Whether the gap grows faster than linearly moving from `best` toward `toward`.
    fn tangent_side(&self, best: Pair, toward: Pair, ivl: Extent1d, o_ivl: Extent1d) -> bool {
        let [a, b] = [self.c[0].curve, self.c[1].curve];
        let delta = [toward.t[0] - best.t[0], toward.t[1] - best.t[1]];
        if delta[0].abs() <= EFF_ZERO && delta[1].abs() <= EFF_ZERO {
            return false;
        }
        let p0 = a.point(best.t[0]);
        let start_gap = b.point(best.t[1]) - p0;
        let zero = EFF_ZERO * (1.0 + p0.max_dimension());
        let mut gap = [Vec3::ZERO; 3];
        let mut len = [0.0_f64; 3];
        let (mut zero_gap, mut mono, mut grows) = (true, true, true);
        let mut step = 1.0 / 16.0001;
        let mut degenerate = false;
        let mut done = false;
        let mut i = 1_usize;
        while !done && step < 1.0 {
            let k = if i > 1 { 2 } else { 1 };
            let t1 = best.t[0] + step * delta[0];
            let t2 = best.t[1] + step * delta[1];
            let p = a.point(t1);
            let Some(s) = normal_foot(b, o_ivl, p, t2) else {
                // a point of the range that drops on no normal of the other curve
                degenerate = true;
                done = true;
                i += 1;
                step *= 2.0;
                continue;
            };
            let g = (b.point(s) - p) - start_gap;
            if let (Some(gk), Some(lk)) = (gap.get_mut(k), len.get_mut(k)) {
                *gk = g;
                *lk = g.length();
            }
            if i >= 2 {
                let [_, g1, g2] = gap;
                let [l0, l1, l2] = len;
                if l2 > zero {
                    zero_gap = false;
                }
                if g2.dot(g1) <= 0.0 {
                    mono = false;
                }
                if l2 == 0.0 || l2 < l1 + 1.0001 * (l1 - l0) {
                    grows = false;
                }
                if !zero_gap && mono && grows {
                    degenerate = true;
                    done = true;
                } else if zero_gap && mono && grows {
                    gap[1] = gap[2];
                    len[1] = len[2];
                } else {
                    degenerate = false;
                    done = true;
                }
            }
            i += 1;
            step *= 2.0;
        }
        if !done && grows {
            degenerate =
                delta[0].abs() < ivl.length() / 10.0 && delta[1].abs() < o_ivl.length() / 10.0;
        }
        degenerate
    }
}

/// The pin's `local_point_solve` with `Normalize` from `guess`: the foot of `p` on `curve`
/// over `over` where the line to it is normal to the curve; `None` at an end the normal
/// misses.
fn normal_foot(
    curve: &Curve,
    over: Extent1d,
    p: scx_num::vector3d::Point3,
    guess: f64,
) -> Option<f64> {
    let s = steer_foot(curve, (over.min(), over.max()), p, guess);
    let j = curve.jet::<1>(s, Approach::Above);
    let r = j.point - p;
    let [d] = j.d;
    let (rl, dl) = (r.length(), d.length());
    if rl <= EFF_ZERO * (1.0 + p.max_dimension()) || dl == 0.0 {
        return Some(s);
    }
    (r.dot(d).abs() <= 1e-6 * rl * dl).then_some(s)
}

/// Phase 2: the pin's `cull_ranges_near_points`; `ivl` the first curve's range.
fn cull_ranges_near_points(mut sols: Vec<Sol>, ivl: Extent1d) -> Vec<Sol> {
    let n = sols.len();
    let mut cull = vec![false; n];
    let close = ivl.length() / 1000.0;
    for i in 0..n {
        let Some(&Sol::Range(rs, re)) = sols.get(i) else {
            continue;
        };
        let span1 = Extent1d::new(rs.t[0].min(re.t[0]), rs.t[0].max(re.t[0]));
        let span2 = Extent1d::new(rs.t[1].min(re.t[1]), rs.t[1].max(re.t[1]));
        let (Some(span1), Some(span2)) = (span1, span2) else {
            continue;
        };
        for j in 0..n {
            if i == j {
                continue;
            }
            let Some(&Sol::Point(p, leaves)) = sols.get(j) else {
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
            if span1.length() < close {
                if let Some(c) = cull.get_mut(i) {
                    *c = true;
                }
            } else {
                let t = p.t[0];
                let drop_point = if t < span1.min() {
                    span1.min() - t < close && p.gap > 2.0 * rs.gap
                } else if t > span1.max() {
                    t - span1.max() < close && p.gap > 2.0 * re.gap
                } else {
                    true
                };
                if drop_point && let Some(c) = cull.get_mut(j) {
                    *c = true;
                }
            }
            if cull.get(i).copied().unwrap_or(false) {
                break;
            }
            if p.t[0] >= span1.max() + close {
                break;
            }
        }
    }
    if !cull.contains(&true) {
        return sols;
    }
    let mut out = Vec::with_capacity(sols.len());
    for (s, c) in sols.drain(..).zip(cull) {
        match (s, c) {
            (s, false) => out.push(s),
            // a range that goes gives its exact ends (the pin's order: its end, then its
            // start)
            (Sol::Range(x, y), true) => match (x.gap < EFF_ZERO, y.gap < EFF_ZERO) {
                (true, true) => {
                    out.push(Sol::bare(y));
                    out.push(Sol::bare(x));
                }
                (true, false) => out.push(Sol::bare(x)),
                (false, true) => out.push(Sol::bare(y)),
                (false, false) => {}
            },
            (Sol::Point(..), true) => {}
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::{Frame, Pair, Sol, cull_ranges_near_points};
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
        let kept = cull_ranges_near_points(vec![long, inside], e(0.0, 4.0));
        assert!(matches!(kept[..], [Sol::Range(..)]), "{kept:?}");
        // a range shorter than a thousandth of the range: it goes, its exact start stays
        let short = Sol::Range(at([2.0, 2.0], 0.0), at([2.001, 2.001], 1e-3));
        let near = Sol::Point(at([2.002, 2.002], 0.0), Some([e(1.9, 2.1), e(1.9, 2.1)]));
        let kept = cull_ranges_near_points(vec![short, near], e(0.0, 4.0));
        let starts: Vec<f64> = kept.iter().map(|s| s.start().t[0]).collect();
        assert_eq!(starts, [2.0, 2.002], "{kept:?}");
        assert!(kept.iter().all(|s| !s.is_range()));
    }

    #[test]
    fn tangent_range_collapses_interior_and_endpoint_tangencies_to_the_tangent_point() {
        let whole = e(0.0, 1.0);
        let a = bezier(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        // Interior tangency at t = 0.5: y(t) = 0.05 * (t - 0.5)^2.
        let c = 0.05;
        let b_mid = bezier(&[
            [0.0, c / 4.0, 0.0],
            [0.5, -c / 4.0, 0.0],
            [1.0, c / 4.0, 0.0],
        ]);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut search = Search {
            c: [
                Ranged::new(&a, whole, 1e-5),
                Ranged::new(&b_mid, whole, 1e-5),
            ],
            reach: 1e-5,
            budget: &mut budget,
            stop: &stop,
        };
        let start = at([0.49, 0.49], search.gap([0.49, 0.49]));
        let end = at([0.51, 0.51], search.gap([0.51, 0.51]));
        let (deg, pt) = search.tangent_range(start, end);
        assert!(deg, "interior tangency must be classified degenerate");
        let p = pt.expect("interior tangency must return the minimum point");
        assert!(
            (p.t[0] - 0.5).abs() < 1e-6 && (p.t[1] - 0.5).abs() < 1e-6,
            "{p:?}"
        );
        assert!(p.gap < 1e-12, "{p:?}");

        let classified = search.classify_ranges(
            vec![Sol::Range(start, end)],
            &Frame {
                whole: [whole, whole],
            },
        );
        assert!(
            matches!(classified[..], [Sol::Point(q, None)] if (q.t[0] - 0.5).abs() < 1e-6 && q.gap < 1e-12),
            "{classified:?}"
        );

        // Exact-endpoint tangency at t = 0.0: y(t) = 0.05 * t^2.
        let b_end = bezier(&[[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.05, 0.0]]);
        let mut search = Search {
            c: [
                Ranged::new(&a, whole, 1e-5),
                Ranged::new(&b_end, whole, 1e-5),
            ],
            reach: 1e-5,
            budget: &mut budget,
            stop: &stop,
        };
        let start = at([0.0, 0.0], 0.0);
        let end = at([0.01, 0.01], search.gap([0.01, 0.01]));
        let (deg, pt) = search.tangent_range(start, end);
        assert!(
            deg,
            "endpoint tangency at t=0 must be classified degenerate"
        );
        let p = pt.expect("endpoint tangency must return the tangent point");
        assert!(p.t[0].abs() < 1e-6 && p.gap < 1e-12, "{p:?}");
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
        let search = Search {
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
        let search2 = Search {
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
        let ts2: Vec<[f64; 2]> = kept2.iter().map(|s| s.start().t).collect();
        assert_eq!(ts2, [[0.500, 10.0], [0.505, 80.0]], "{kept2:?}");
    }

    #[test]
    fn cull_ranges_near_points_does_not_break_early_on_second_parameter() {
        let range = Sol::Range(at([1.0, 1.0], 1e-4), at([3.0, 2.0], 1e-4));
        // Point before span1.min() with t[1] > span2.max() whose leaves overlap the range
        let before_high_t1 = Sol::Point(at([0.999, 2.01], 0.0), Some([e(0.9, 1.1), e(1.9, 2.1)]));
        // Point strictly inside the range that must still be culled
        let inside = Sol::Point(at([2.0, 1.5], 1e-6), Some([e(1.5, 2.5), e(1.2, 1.8)]));
        let kept = cull_ranges_near_points(vec![range, before_high_t1, inside], e(0.0, 4.0));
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
                    |_, _| Ok::<_, crate::CurveError>(false),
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
                    |_, _| Ok::<_, crate::CurveError>(false),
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

    #[test]
    fn classify_ranges_and_tangent_range_cover_overlaps_linear_small_and_near_tangencies() {
        let whole = e(0.0, 1.0);
        let a = bezier(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        let frame = Frame {
            whole: [whole, whole],
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());

        // 1. Exact ends over non-tiny length -> kept as Sol::Range
        let b_coinc = bezier(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        let mut s = Search {
            c: [
                Ranged::new(&a, whole, 1e-5),
                Ranged::new(&b_coinc, whole, 1e-5),
            ],
            reach: 1e-5,
            budget: &mut budget,
            stop: &stop,
        };
        let exact = s.classify_ranges(
            vec![Sol::Range(at([0.1, 0.1], 0.0), at([0.5, 0.5], 0.0))],
            &frame,
        );
        assert!(matches!(exact[..], [Sol::Range(..)]), "{exact:?}");

        // 2. Small range (< ps_tol = 2e-8) with exact zero ends -> collapses to curve end
        let small_at_end = s.classify_ranges(
            vec![Sol::Range(
                at([1.0 - 1e-9, 1.0 - 1e-9], 0.0),
                at([1.0, 1.0], 0.0),
            )],
            &frame,
        );
        assert!(
            matches!(small_at_end[..], [Sol::Point(p, None)] if p.t[0] == 1.0),
            "{small_at_end:?}"
        );
        // Small range with unequal gaps -> picks the smaller-gap end
        let small_gap = s.classify_ranges(
            vec![Sol::Range(
                at([0.5, 0.5], 5e-6),
                at([0.5 + 1e-9, 0.5 + 1e-9], 1e-6),
            )],
            &frame,
        );
        assert!(
            matches!(small_gap[..], [Sol::Point(p, None)] if p.gap == 1e-6),
            "{small_gap:?}"
        );

        // 3. Parallel offset lines (constant 3e-6 gap over 0.5) -> NOT tangent, stays Range
        let b_par = bezier(&[[0.0, 3e-6, 0.0], [1.0, 3e-6, 0.0]]);
        let mut s_par = Search {
            c: [
                Ranged::new(&a, whole, 1e-5),
                Ranged::new(&b_par, whole, 1e-5),
            ],
            reach: 1e-5,
            budget: &mut budget,
            stop: &stop,
        };
        let par = s_par.classify_ranges(
            vec![Sol::Range(at([0.1, 0.1], 3e-6), at([0.6, 0.6], 3e-6))],
            &frame,
        );
        assert!(matches!(par[..], [Sol::Range(..)]), "{par:?}");

        // 4. Linear shallow meeting (y = 5e-5 * t, gap grows linearly) -> NOT tangent, stays Range
        let b_lin = bezier(&[[0.0, 0.0, 0.0], [1.0, 5e-5, 0.0]]);
        let mut s_lin = Search {
            c: [
                Ranged::new(&a, whole, 1e-5),
                Ranged::new(&b_lin, whole, 1e-5),
            ],
            reach: 1e-5,
            budget: &mut budget,
            stop: &stop,
        };
        let lin = s_lin.classify_ranges(
            vec![Sol::Range(at([0.0, 0.0], 0.0), at([0.2, 0.2], 1e-5))],
            &frame,
        );
        assert!(matches!(lin[..], [Sol::Range(..)]), "{lin:?}");

        // 5. Near-tangency (minimum gap 1e-7 <= 5e-6 / 10 at t = 0.5) -> collapses to minimum
        let c = 0.05;
        let b_near = bezier(&[
            [0.0, 1e-7 + c / 4.0, 0.0],
            [0.5, 1e-7 - c / 4.0, 0.0],
            [1.0, 1e-7 + c / 4.0, 0.0],
        ]);
        let mut s_near = Search {
            c: [
                Ranged::new(&a, whole, 1e-5),
                Ranged::new(&b_near, whole, 1e-5),
            ],
            reach: 1e-5,
            budget: &mut budget,
            stop: &stop,
        };
        let st = at([0.49, 0.49], s_near.gap([0.49, 0.49]));
        let en = at([0.51, 0.51], s_near.gap([0.51, 0.51]));
        let (deg, pt) = s_near.tangent_range(st, en);
        assert!(
            deg,
            "near-tangency with 10x tighter interior minimum must collapse"
        );
        let p = pt.unwrap();
        assert!(
            (p.t[0] - 0.5).abs() < 1e-6 && (p.gap - 1e-7).abs() < 1e-12,
            "{p:?}"
        );

        // 6. Normal foot misses end of other curve -> degenerate = true
        let b_short = bezier(&[[0.0, 0.0, 0.0], [0.001, 0.0, 0.0]]);
        let mut s_short = Search {
            c: [
                Ranged::new(&a, whole, 1e-5),
                Ranged::new(&b_short, whole, 1e-5),
            ],
            reach: 1e-5,
            budget: &mut budget,
            stop: &stop,
        };
        let (deg, pt) =
            s_short.tangent_range(at([0.0, 0.0], 0.0), at([0.5, 1.0], s_short.gap([0.5, 1.0])));
        assert!(deg && pt.is_some());
    }

    #[test]
    fn a_flat_overlap_survives_interior_polishing() {
        let whole = e(0.0, 1.0);
        let a = bezier(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        let b = Curve::Nurbs(Arc::new(
            NurbsCurve::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.4, 0.4, 0.6, 0.6, 1.0, 1.0, 1.0]).unwrap(),
                vec![
                    [0.2, 8e-6, 0.0],
                    [0.4, 0.0, 0.0],
                    [0.6, 0.0, 0.0],
                    [0.7, 0.0, 0.0],
                    [0.8, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [1.2, 8e-6, 0.0],
                ],
                None,
            )
            .unwrap(),
        ));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut search = Search {
            c: [Ranged::new(&a, whole, 1e-5), Ranged::new(&b, whole, 1e-5)],
            reach: 1e-5,
            budget: &mut budget,
            stop: &stop,
        };
        let s = crate::proximity::steer_foot(&b, (0.0, 1.0), a.point(1.0), 0.8);
        let range = Sol::Range(
            at([0.2, 0.0], search.gap([0.2, 0.0])),
            at([1.0, s], search.gap([1.0, s])),
        );
        let result = search.classify_ranges(
            vec![range],
            &Frame {
                whole: [whole, whole],
            },
        );
        assert!(matches!(result[..], [Sol::Range(..)]), "{result:?}");
    }
}
