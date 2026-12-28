// Written for solidcorex. Apache-2.0.
//! Where an integrand stops being smooth: a surface's break lines (an analytic kind's arc
//! joins, a NURBS surface's knots) and a trim's own knots, and where a trim crosses a break
//! line. The integrals are split there, as the pin splits them, so no Kronrod piece spans a
//! kink; a missed split costs only bisections, never accuracy. A trim's own quick turn beside a
//! pole lies on no line: [`crate::kronrod::Travel`] finds it.

use scx_curve::arcs::Arcs;
use scx_curve::{Curve, Curve2, ParamShift};
use std::cmp::Ordering;

use scx_num::domain::ParamDomain;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use crate::patch;

/// A surface's parameter direction.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Dir {
    U,
    V,
}

/// The break lines of `s` across `dir` strictly inside `(lo, hi)`, in order: a closed net's
/// on each of its copies ([`net_lines`]).
pub(crate) fn surface_breaks(s: &Surface, dir: Dir, lo: f64, hi: f64) -> Vec<f64> {
    let domain = s.domain();
    let arcs = match (s, dir) {
        (
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_),
            Dir::U,
        ) => domain.u.period().map(Arcs::turn),
        (Surface::Sphere(_), Dir::V) => Some(Arcs::half()),
        (Surface::Torus(_), Dir::V) => domain.v.period().map(Arcs::turn),
        (Surface::Nurbs(_) | Surface::Procedural(_), _) => {
            return net_lines(s, dir, (lo, hi), Lines::Breaks);
        }
        _ => None,
    };
    arcs.and_then(|a| a.breaks(lo, hi)).unwrap_or_default()
}

/// The lines that bound a trim window's cell across `dir` (PF2015): [`surface_breaks`]
/// with a NURBS surface's knots on `lo` or `hi` too. A face whose trim reaches a knot at its
/// extent's end lies on one side of it, and a sample there is read from that side
/// ([`crate::face`]'s `Cell::read`), not from the net's span past it, whose derivatives
/// jump where the knot is a crease.
pub(crate) fn cell_lines(s: &Surface, dir: Dir, lo: f64, hi: f64) -> Vec<f64> {
    if s.net().is_none() {
        return surface_breaks(s, dir, lo, hi);
    }
    net_lines(s, dir, (lo, hi), Lines::Cells)
}

/// Which of a net's knot lines [`net_lines`] gives.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Lines {
    /// Every knot strictly inside `(lo, hi)` ([`surface_breaks`]).
    Breaks,
    /// Every knot in `[lo, hi]` ([`cell_lines`]).
    Cells,
    /// The inner knots strictly inside `(lo, hi)`, and no end knot (the enclosure's `rough`
    /// lines: an end span's formula continued past its end is as smooth as inside it), except
    /// a closed net's cuts, the ends of its copies, that `(lo, hi)` runs past by more than a
    /// rounding: across a cut the next copy's first span follows the last, not the last
    /// span's formula continued ([`cuts_within`]).
    Inner,
}

/// A net's knot lines across `dir` within `(lo, hi)` as `which` says, in order and distinct:
/// on the net's own knots and, where the net closes along `dir` ([`patch::copies`]), on each
/// copy a whole period over that meets the range (PF826). A face may lie whole periods off
/// the net's knots: a turned wall's face read a period on (PF3016), or one about the seam
/// that runs below its base, and its integrals are split on the copies' knots as on the net's
/// own; else an inner integral runs across a copy's knot, where its rule's cuts change with
/// the trim, and the outer rule meets a jump it cannot halve past (PF3133).
///
/// Two copies meet at an end knot, `last` of one a rounding off `first` of the next: it is
/// taken once, the net's own where it is one of them, and otherwise the copy's nearer the net.
/// A range over [`MAX_PATCHES`](crate::enclose::MAX_PATCHES) periods long is cut on the net's
/// own knots only, as the enclosure bounds the patches a cell meets.
pub(crate) fn net_lines(s: &Surface, dir: Dir, (lo, hi): (f64, f64), which: Lines) -> Vec<f64> {
    let Some(n) = s.net() else {
        return Vec::new();
    };
    let axis = match dir {
        Dir::U => ParamAxis::U,
        Dir::V => ParamAxis::V,
    };
    let knots = n.knots(axis);
    let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
        return Vec::new();
    };
    let within = |x: f64| match which {
        Lines::Cells => lo <= x && x <= hi,
        Lines::Breaks | Lines::Inner => lo < x && x < hi,
    };
    let mut out: Vec<f64> = Vec::new();
    for &k in knots {
        let kept = which != Lines::Inner || (first < k && k < last);
        if kept && within(k) && out.last().is_none_or(|&l| l < k) {
            out.push(k);
        }
    }
    let ParamDomain::Periodic { period, base, .. } = patch::copies(s, axis) else {
        return out;
    };
    if !(period > 0.0 && (hi - lo) / period < crate::enclose::MAX_PATCHES as f64) {
        return out;
    }
    let (m0, m1) = (
        ((lo - base) / period).floor() - 1.0,
        ((hi - base) / period).floor(),
    );
    if !(m0.is_finite() && m1.is_finite()) {
        return out;
    }
    let own = out.len();
    let mut m = m0;
    while m <= m1 {
        if m != 0.0 {
            let at = m * period;
            // A copy above the net's keeps its last end knot, one below its first: the end
            // knot toward the net is the neighbour copy's.
            let on_copy = |x: f64| match which {
                Lines::Inner => first + at < x && x < last + at,
                Lines::Breaks | Lines::Cells if m > 0.0 => first + at < x && x <= last + at,
                Lines::Breaks | Lines::Cells => first + at <= x && x < last + at,
            };
            out.extend(
                knots
                    .iter()
                    .map(|&k| k + at)
                    .filter(|&x| on_copy(x) && within(x)),
            );
        }
        m += 1.0;
    }
    if which == Lines::Inner {
        out.extend(cuts_within(period, base, (lo, hi)));
    }
    if out.len() > own {
        out.sort_by(f64::total_cmp);
        out.dedup();
    }
    out
}

/// The cuts `base + m period` of a closed direction that `(lo, hi)` runs past by more than a
/// rounding on both sides, in order: where a range ends at a cut, its enclosure is grown
/// past it by a rounding ([`ParamDomain::up_to_cut`]'s scale), and is read on the one copy.
///
/// A cell across a cut read as one patch takes one copy's end span continued past the cut,
/// which is not the surface there: on a coil whose profile seam runs through a face cut by a
/// plane, the net's enclosure of the cut piece missed the net's volume by 3.2e-4 (coil-sign-2).
fn cuts_within(period: f64, base: f64, (lo, hi): (f64, f64)) -> Vec<f64> {
    let (m0, m1) = (
        ((lo - base) / period).floor(),
        ((hi - base) / period).ceil(),
    );
    let mut out = Vec::new();
    if !(m0.is_finite() && m1.is_finite() && period > 0.0) {
        return out;
    }
    let mut m = m0;
    while m <= m1 {
        let c = base + m * period;
        let near = scx_num::domain::cut_rounding(period, c);
        if lo + near < c && c < hi - near {
            out.push(c);
        }
        m += 1.0;
    }
    out
}

/// A span of `v` this small a part of its face's `v` range is short: far below any feature,
/// far above the rounding of a trim that runs along a line.
pub(crate) const SHORT: f64 = 1e-9;

/// The sampled extent of one trim piece in the parameter plane.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Extent {
    pub(crate) u: (f64, f64),
    pub(crate) v: (f64, f64),
}

impl Extent {
    pub(crate) fn of(points: impl IntoIterator<Item = Point2>) -> Self {
        let none = (f64::INFINITY, f64::NEG_INFINITY);
        let grow = |(lo, hi): (f64, f64), x: f64| (lo.min(x), hi.max(x));
        points
            .into_iter()
            .fold(Self { u: none, v: none }, |e, q| Self {
                u: grow(e.u, q.x),
                v: grow(e.v, q.y),
            })
    }
}

/// The `v` a face's inner integrals run from, for its trims' `extents`: the lowest `v`, or
/// the highest break line a [`SHORT`] way above it; zero where no sample is finite.
///
/// Both the integral and the enclosure take their base here. Green's theorem holds from any
/// base where the loops' net `u` winding is zero, which both check, so the choice moves no
/// parameter and adds no error. A trim along a line rounds to either side of it, and from a
/// base an ulp below the line every integral has a span of its own up to the line.
///
/// The line is taken only where each piece that counts (its `u` moves) runs along it or
/// stays on or above it: one that rises through it would leave the enclosure a cell across
/// the line at that end, split down to the last bit.
pub(crate) fn base_v(s: &Surface, extents: &[Extent]) -> f64 {
    let lo = extents.iter().fold(f64::INFINITY, |a, e| a.min(e.v.0));
    let hi = extents.iter().fold(f64::NEG_INFINITY, |a, e| a.max(e.v.1));
    if !lo.is_finite() {
        return 0.0;
    }
    let near = lo + SHORT * (hi - lo);
    if !(lo < near && near.is_finite()) {
        return lo;
    }
    let Some(line) = surface_breaks(s, Dir::V, lo, near).last().copied() else {
        return lo;
    };
    let clear = |e: &Extent| e.u.0 >= e.u.1 || line <= e.v.0 || e.v.1 <= near;
    if extents.iter().all(clear) { line } else { lo }
}

/// A trim's own breaks strictly inside `(lo, hi)`: a NURBS curve's distinct knots. An angle
/// curve's arc joins lie on its surface's break lines and are found as crossings.
pub(crate) fn curve_breaks(c: &Curve2, lo: f64, hi: f64) -> Vec<f64> {
    curve_joins(c, lo, hi).into_iter().map(|(t, _)| t).collect()
}

/// [`curve_breaks`], each with how smooth the trim is across it: a NURBS curve of degree
/// `p` is `C^(p - m)` across a knot of multiplicity `m` (`0` when `m >= p`), a rational
/// one too, its numerator and weight each being so.
pub(crate) fn curve_joins(c: &Curve2, lo: f64, hi: f64) -> Vec<(f64, usize)> {
    match c {
        Curve2::Nurbs(n) => joins(n.knots(), n.degree(), lo, hi),
        // Its smoothness is its 3D curve's, at the parameter moved by its shift (which
        // keeps the knots' order).
        Curve2::OnChart(o) => o
            .knots()
            .map_or_else(Vec::new, |(knots, degree)| joins(&knots, degree, lo, hi)),
        _ => Vec::new(),
    }
}

/// A pcurve of a NURBS curve at a moved parameter over `[lo, hi]`: the curve's knots strictly
/// inside its domain whose joins may lie there (a few roundings more), its degree and the shift.
/// The join of such a knot lies between floats of the pcurve's parameter
/// ([`scx_curve::OnChart::knots`] rounds it).
fn moved(c: &Curve2, lo: f64, hi: f64) -> Option<(&[f64], usize, ParamShift)> {
    let Curve2::OnChart(o) = c else { return None };
    let Curve::Nurbs(n) = o.curve() else {
        return None;
    };
    let shift = o.shift();
    if shift == ParamShift::NONE {
        return None;
    }
    let ((low, high), own) = (n.knot_vector().ends(), unmoved(shift, lo, hi));
    let near = 64.0 * f64::EPSILON * (own.lo.abs().max(own.hi.abs()) + shift.by().abs());
    let inner = inside(n.knots(), low.max(own.lo - near), high.min(own.hi + near));
    Some((inner, n.degree(), shift))
}

/// How many knots the joins of a trim over `[lo, hi]` are read from.
pub(crate) fn knots_of(c: &Curve2, lo: f64, hi: f64) -> usize {
    match c {
        Curve2::Nurbs(n) => inside(n.knots(), lo, hi).len(),
        Curve2::OnChart(o) => match (moved(c, lo, hi), o.curve()) {
            (Some((knots, ..)), _) => knots.len(),
            (None, Curve::Nurbs(n)) => inside(n.knots(), lo, hi).len(),
            _ => 0,
        },
        _ => 0,
    }
}

/// [`knots_of`] an edge's curve.
pub(crate) fn edge_knots(c: &Curve, lo: f64, hi: f64) -> usize {
    match c {
        Curve::Nurbs(n) => inside(n.knots(), lo, hi).len(),
        _ => 0,
    }
}

/// The curve's own parameter over `[lo, hi]` of a pcurve moved by `shift`, enclosed as the
/// pcurve's evaluation takes it.
fn unmoved(shift: ParamShift, lo: f64, hi: f64) -> Ivl {
    Ivl::new(lo, hi) * Ivl::from(shift.stretch()) - Ivl::from(shift.by())
}

/// [`curve_joins`] with a join between two floats given as two, one on either side of it, far
/// enough off that a range which ends there does not reach the knot by rounding. What lies
/// between the two is read as [`Corners`] says.
pub(crate) fn sure_joins(c: &Curve2, lo: f64, hi: f64) -> Vec<(f64, usize)> {
    let Some((knots, p, shift)) = moved(c, lo, hi) else {
        return curve_joins(c, lo, hi);
    };
    let mut out = Vec::new();
    for (k, smooth) in joins(knots, p, f64::NEG_INFINITY, f64::INFINITY) {
        let at = (Ivl::from(k) + Ivl::from(shift.by())) / Ivl::from(shift.stretch());
        // The rounding is of the shift's size, which can be many floats of a small parameter.
        let read = unmoved(shift, at.lo, at.lo);
        let least = (read.hi - read.lo) / shift.stretch() / 8.0;
        let (mut a, mut b, mut step) = (at.lo, at.hi, (at.hi - at.lo).max(least));
        for _ in 0..64 {
            let (below, above) = (unmoved(shift, a, a).hi <= k, unmoved(shift, b, b).lo >= k);
            if below && above {
                break;
            }
            a = if below { a } else { a - step };
            b = if above { b } else { b + step };
            step *= 2.0;
        }
        out.extend([a, b].map(|t| (t, smooth)));
    }
    out.retain(|j| lo < j.0 && j.0 < hi);
    in_order(&mut out);
    out
}

/// The joins of a moved pcurve over a range, on the curve's own parameter: no float of the
/// pcurve's says where they are. None for any other trim.
#[derive(Debug, Default)]
pub(crate) struct Corners {
    /// The pcurve's shift, and at `k` the knots across which it is `C^k`, in order.
    at: Option<(ParamShift, Vec<Vec<f64>>)>,
}

impl Corners {
    /// Those of `c` over `[lo, hi]` that are rougher than `C^top`.
    pub(crate) fn of(c: &Curve2, lo: f64, hi: f64, top: usize) -> Self {
        let at = moved(c, lo, hi).map(|(knots, p, shift)| {
            let mut at = vec![Vec::new(); top.min(p)];
            for (k, smooth) in joins(knots, p, f64::NEG_INFINITY, f64::INFINITY) {
                if let Some(x) = at.get_mut(smooth) {
                    x.push(k);
                }
            }
            (shift, at)
        });
        Self { at }
    }

    /// Whether one rougher than `C^n` may lie strictly inside `(lo, hi)`: only the
    /// derivatives' hull over the range then holds both sides of it. `n` is at most `top`.
    /// perf: a search a smoothness, however many knots lie inside.
    pub(crate) fn within(&self, lo: f64, hi: f64, n: usize) -> bool {
        self.at.as_ref().is_some_and(|(shift, at)| {
            let own = unmoved(*shift, lo, hi);
            at.iter()
                .take(n)
                .any(|k| !inside(k, own.lo, own.hi).is_empty())
        })
    }
}

/// `joins` sorted, each place once and as rough as its roughest (`-0.0` and `0.0` are one place).
pub(crate) fn in_order(joins: &mut Vec<(f64, usize)>) {
    // `-0.0 + 0.0` is `0.0`
    let at = |j: &(f64, usize)| j.0 + 0.0;
    joins.sort_by(|a, b| at(a).total_cmp(&at(b)).then(a.1.cmp(&b.1)));
    joins.dedup_by(|b, a| a.0 == b.0);
}

/// [`curve_joins`] of an edge's curve.
pub(crate) fn edge_joins(c: &Curve, lo: f64, hi: f64) -> Vec<(f64, usize)> {
    match c {
        Curve::Nurbs(n) => joins(n.knots(), n.degree(), lo, hi),
        _ => Vec::new(),
    }
}

/// The samples a trim piece over `[lo, hi]` is searched for crossings at, each `(t, point)`:
/// for a spline of degree `p` (a NURBS or an exact pcurve with knots), `4 (p + 1)` in each
/// span between its own `breaks`, as the pin's `trim_curve_breaks` samples each knot span
/// of the trim; for any other path `whole` over the piece. A spline that wanders about a
/// break line within its spans (a fitted seam pcurve on a closed net, about the period
/// line) crosses it in many spans, and samples spread over the whole piece miss most of
/// those crossings, leaving the integrand a jump inside a piece that halving never passes.
pub(crate) fn crossing_samples(
    c: Option<&Curve2>,
    (lo, hi): (f64, f64),
    whole: u32,
    mut point: impl FnMut(f64) -> Point2,
) -> Vec<(f64, Point2)> {
    let degree = match c {
        Some(Curve2::Nurbs(n)) => Some(n.degree()),
        Some(Curve2::OnChart(o)) => o.knots().map(|(_, d)| d),
        _ => None,
    };
    let mut ends = vec![lo];
    let per = match (degree, c) {
        (Some(p), Some(c)) => {
            ends.extend(curve_breaks(c, lo, hi));
            u32::try_from(4 * (p + 1)).unwrap_or(whole)
        }
        _ => whole,
    };
    ends.push(hi);
    let mut out = Vec::with_capacity(ends.len() * per as usize + 1);
    out.push((lo, point(lo)));
    for w in ends.windows(2) {
        let [a, b] = *w else { continue };
        for i in 1..=per {
            let t = a + (b - a) * f64::from(i) / f64::from(per);
            out.push((t, point(t)));
        }
    }
    out
}

/// The part of the sorted `knots` strictly inside `(lo, hi)`.
fn inside(knots: &[f64], lo: f64, hi: f64) -> &[f64] {
    let from = knots.partition_point(|&k| k <= lo);
    let to = knots.partition_point(|&k| k < hi).max(from);
    knots.get(from..to).unwrap_or(&[])
}

/// The distinct values of the sorted `knots` of a degree-`p` curve strictly inside
/// `(lo, hi)`, each with `p` less its multiplicity (at least `0`).
fn joins(knots: &[f64], p: usize, lo: f64, hi: f64) -> Vec<(f64, usize)> {
    let mut out: Vec<(f64, usize)> = Vec::new();
    for &k in inside(knots, lo, hi) {
        match out.last_mut() {
            Some((l, c)) if *l == k => *c = c.saturating_sub(1),
            _ => out.push((k, p.saturating_sub(1))),
        }
    }
    out
}

/// Where a trim crosses a break line: the bisected parameter (`f64`, not proved), the line,
/// and the two parameters it was found between, whose coordinates lie on either side of it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Crossing {
    pub(crate) at: f64,
    pub(crate) line: f64,
    pub(crate) pair: (f64, f64),
}

/// Where `coord(t)` crosses one of `lines` (ascending) in `(lo, hi)`, from a sign change
/// between `samples` (sorted, spanning `[lo, hi]`, each `(t, coord)`), bisected to the
/// last bit; in order of `at`, one per parameter. A sample that lies on a line, with its
/// neighbours on either side of it, is the crossing itself (no pair of samples changes
/// sign there). A tangent touch shows no sign change and is not split.
pub(crate) fn crossings(
    samples: &[(f64, f64)],
    lines: &[f64],
    mut coord: impl FnMut(f64) -> f64,
) -> Vec<Crossing> {
    let mut out = Vec::new();
    for pair in samples.windows(2) {
        let [(t0, c0), (t1, c1)] = pair else {
            continue;
        };
        // Only the lines strictly between the pair's values can change sign over it (the
        // pin's `lines_between`): a piece's thousands of knot lines are not each asked.
        let (lo, hi) = (c0.min(*c1), c0.max(*c1));
        let a = lines.partition_point(|&x| x <= lo);
        let z = lines.partition_point(|&x| x < hi).max(a);
        for &b in lines.get(a..z).unwrap_or(&[]) {
            let (f0, f1) = (c0 - b, c1 - b);
            if (f0 * f1).partial_cmp(&0.0) != Some(Ordering::Less) {
                continue;
            }
            let (mut a, mut z, fa) = (*t0, *t1, f0);
            for _ in 0..80 {
                let m = 0.5 * (a + z);
                if !(a < m && m < z) {
                    break;
                }
                if (coord(m) - b) * fa > 0.0 {
                    a = m;
                } else {
                    z = m;
                }
            }
            out.push(Crossing {
                at: 0.5 * (a + z),
                line: b,
                pair: (*t0, *t1),
            });
        }
    }
    for w in samples.windows(3) {
        let [(t0, c0), (t, c), (t1, c1)] = w else {
            continue;
        };
        for &b in lines {
            if *c == b && ((c0 - b) * (c1 - b)).partial_cmp(&0.0) == Some(Ordering::Less) {
                out.push(Crossing {
                    at: *t,
                    line: b,
                    pair: (*t0, *t1),
                });
            }
        }
    }
    out.sort_by(|x, y| x.at.total_cmp(&y.at));
    out.dedup_by(|x, y| x.at == y.at);
    out
}

/// Where a trim leaves one side of a line and comes back between two samples on that side,
/// which [`crossings`] cannot see (nor the pin's sign-change search). A fitted seam pcurve
/// whose knot is put on the period line, rounding a few hundred ulps to one side, may run
/// over the line in the span before it and back by the knot (PF1779's coil wire: `1.7e-7`
/// past the line, the knot `4.4e-14` short of it). A pair (`samples`, each `(t, coord)`) is
/// looked at when its nearer sample is closer to the line than the pair's own change, and
/// the trim's `slope` there, taken from inside the pair, heads for the line and reaches it
/// within the pair. It is probed inside that sample at twice the distance the slope gives,
/// and twice as far each time up to the pair's middle (by a knot rounding onto the line the
/// first guess can fall short); where a probe lies over the line, each half is bisected for
/// its crossing as [`crossings`] bisects. A trim no probe finds over the line is left as it
/// is: a missed split costs only bisections, never accuracy.
pub(crate) fn excursions(
    samples: &[(f64, f64)],
    lines: &[f64],
    mut slope: impl FnMut(f64, Approach) -> f64,
    mut coord: impl FnMut(f64) -> f64,
) -> Vec<f64> {
    let mut out = Vec::new();
    for pair in samples.windows(2) {
        let [(t0, c0), (t1, c1)] = *pair else {
            continue;
        };
        let h = t1 - t0;
        if h.partial_cmp(&0.0) != Some(Ordering::Greater) {
            continue;
        }
        // The one line nearest the pair, with both samples strictly on one side of it.
        let i = lines.partition_point(|&x| x < 0.5 * (c0 + c1));
        for &line in lines
            .get(i.saturating_sub(1)..(i + 1).min(lines.len()))
            .unwrap_or(&[])
        {
            let (f0, f1) = (c0 - line, c1 - line);
            if (f0 * f1).partial_cmp(&0.0) != Some(Ordering::Greater) {
                continue;
            }
            // From the nearer end, inward.
            let (t, f, inward, side) = if f0.abs() <= f1.abs() {
                (t0, f0, 1.0, Approach::Above)
            } else {
                (t1, f1, -1.0, Approach::Below)
            };
            if f.abs().partial_cmp(&(c1 - c0).abs()) != Some(Ordering::Less) {
                continue;
            }
            let g = slope(t, side) * inward;
            // Heading for the line, and reaching it within the interval by its slope.
            if !(g * f < 0.0 && f.abs() < g.abs() * h) {
                continue;
            }
            let mut d = 2.0 * f.abs() / g.abs();
            let probe = loop {
                let d_here = d.min(0.5 * h);
                let probe = t + inward * d_here;
                if t0 < probe && probe < t1 && (coord(probe) - line) * f < 0.0 {
                    break Some(probe);
                }
                if d_here >= 0.5 * h {
                    break None;
                }
                d *= 2.0;
            };
            let Some(probe) = probe else {
                continue;
            };
            out.push(bisect((t0, probe), f0, line, &mut coord));
            out.push(bisect((probe, t1), -f1, line, &mut coord));
        }
    }
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

/// The parameter in `(a, z)` where `coord - line` changes sign, `fa` its sign at `a`,
/// bisected to the last bit.
fn bisect(
    (mut a, mut z): (f64, f64),
    fa: f64,
    line: f64,
    coord: &mut impl FnMut(f64) -> f64,
) -> f64 {
    for _ in 0..80 {
        let m = 0.5 * (a + z);
        if !(a < m && m < z) {
            break;
        }
        if (coord(m) - line) * fa > 0.0 {
            a = m;
        } else {
            z = m;
        }
    }
    0.5 * (a + z)
}

/// A proved bracket `[lo, hi]` about crossing `c`, inside its pair: `side(t)` is the
/// certified side of the line the trim's coordinate lies on at `t` (`None` where its
/// enclosure holds the line), and the bracket's ends lie on the sides of the pair's ends.
/// Each end is stepped out from `at` by a growing number of ulps until its side is proved;
/// `None` when a pair end's own side is not.
pub(crate) fn bracket(
    c: &Crossing,
    mut side: impl FnMut(f64) -> Option<Ordering>,
) -> Option<(f64, f64)> {
    let (t0, t1) = c.pair;
    let s0 = side(t0).filter(|o| o.is_ne())?;
    let s1 = side(t1).filter(|o| *o == s0.reverse())?;
    if !(t0 <= c.at && c.at <= t1) {
        return None;
    }
    let step = 4.0 * f64::EPSILON * c.at.abs().max(t1 - t0);
    let mut reach = |end: f64, want: Ordering, toward: f64| {
        let mut d = step;
        loop {
            let t = (c.at + toward * d).clamp(t0, t1);
            if t == end || side(t) == Some(want) {
                return t;
            }
            d *= 2.0;
        }
    };
    let lo = reach(t0, s0, -1.0);
    let hi = reach(t1, s1, 1.0);
    Some((lo, hi))
}

#[cfg(test)]
mod tests {

    /// coil-sign-2: a closed net's cuts inside a range by more than a rounding are lines
    /// (across one lies the next copy's first span); a cut the range only touches, or
    /// passes by a rounding (an enclosure of a range ending there), is not.
    #[test]
    fn a_closed_net_s_cuts_are_lines_where_a_range_runs_past_them() {
        assert_eq!(cuts_within(1.0, 0.0, (-0.165, 0.165)), vec![0.0]);
        assert_eq!(cuts_within(1.0, 0.0, (-1.5, 1.2)), vec![-1.0, 0.0, 1.0]);
        assert!(cuts_within(1.0, 0.0, (0.0, 0.5)).is_empty());
        assert!(cuts_within(1.0, 0.0, (-1e-17, 1.0 + 1e-16)).is_empty());
        assert!(cuts_within(1.0, 0.0, (0.2, 0.8)).is_empty());
    }

    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::Torus;

    /// The two zeros are one place, which keeps the rougher join whatever their order.
    #[test]
    fn joins_at_the_two_zeros_are_one() {
        for (a, b) in [(-0.0, 0.0), (0.0, -0.0)] {
            for (m, n) in [(6, 0), (0, 6)] {
                let mut joins = vec![(1.0, 2), (a, m), (-1.0, 3), (b, n)];
                in_order(&mut joins);
                assert_eq!(joins, vec![(-1.0, 3), (0.0, 0), (1.0, 2)]);
            }
        }
    }

    /// A knot that a large shift puts at or beside 0: the parameter there is far finer than the
    /// shift's rounding, and the two joins still stand outside it, close to the knot.
    #[test]
    fn a_moved_knot_near_zero_has_two_sure_joins() {
        use scx_num::extent1d::Extent1d;
        use scx_num::vector3d::Point3;
        use scx_nurbs::{KnotVector, NurbsCurve};
        use std::sync::Arc;
        let (lo, hi) = (999.0, 1001.0);
        for (knot, stretch) in [(1000.0, 1.0), (1000.0, 0.3), (1000.0 + 1e-12, 1.0)] {
            let knots = KnotVector::new(1, vec![lo, lo, knot, hi, hi]).unwrap();
            let points = vec![[0.0; 3], [0.5, 0.0, 0.0], [2.0, 0.0, 0.0]];
            let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
            let plane = scx_curve::ChartKind::Plane;
            let chart = scx_curve::Chart::new(Frame::WORLD, Sense::Forward, plane).unwrap();
            let ends = [lo, hi].map(|t| chart.inverse(Point3::new(t - lo, 0.0, 0.0)));
            let over = Extent1d::new(lo, hi).unwrap();
            let shift = ParamShift::try_affine(-1000.0, stretch).unwrap();
            let on = scx_curve::OnChart::new(c, chart, over, ends).unwrap();
            let c = Curve2::OnChart(Arc::new(on.reparametrized(shift).unwrap()));
            let (a, b) = (shift.apply(lo), shift.apply(hi));
            let joins = sure_joins(&c, a, b);
            let [(x, 0), (y, 0)] = joins[..] else {
                panic!("{joins:?}");
            };
            assert!(x < y && y - x < 1e-11, "{joins:?}");
            let corners = Corners::of(&c, a, b, 1);
            assert!(corners.within(x, y, 1), "{joins:?}");
            assert!(
                !corners.within(a, x, 1) && !corners.within(y, b, 1),
                "{joins:?}"
            );
        }
    }

    /// The pin's `a_cut_of_a_straight_pcurve_visits_only_the_knot_lines_it_crosses`: of a
    /// thousand lines, a straight piece over `[0, 1]` is bisected against the one it
    /// crosses, and finds it.
    #[test]
    fn a_piece_is_asked_only_against_the_lines_it_crosses() {
        let lines: Vec<f64> = (-500..500).map(|k| f64::from(k) + 0.5).collect();
        let samples = [(0.0, 0.0), (0.5, 0.25), (1.0, 1.0)];
        let mut calls = 0;
        let found: Vec<f64> = crossings(&samples, &lines, |t| {
            calls += 1;
            t
        })
        .iter()
        .map(|c| c.at)
        .collect();
        assert_eq!(found.len(), 1, "{found:?}");
        assert!((found[0] - 0.5).abs() <= 1e-15, "{found:?}");
        assert!(calls <= 80, "{calls}");
    }

    /// PF1779, SD139: a trim that runs over a line and back between two samples on the line's
    /// one side, the second a rounding short of it (a seam pcurve's knot put on the period
    /// line), has no sign change for [`crossings`]; [`excursions`] finds both crossings. The
    /// last stretch before the knot reads flat at the rounding, below the line, as the coil
    /// wire's does, so the slope's first probe falls short and a farther one is taken.
    #[test]
    fn a_trim_over_a_line_and_back_between_samples_is_split_at_both_crossings() {
        let line = 0.0;
        let flat = 1e-10;
        let coord = |t: f64| {
            if t > 0.5 - flat {
                -1e-14
            } else {
                (t - 0.3) * (0.5 - t) - 1e-14
            }
        };
        let slope = |t: f64, _: Approach| 0.8 - 2.0 * t;
        let samples: Vec<(f64, f64)> = [0.0, 0.5, 1.0].map(|t| (t, coord(t))).to_vec();
        assert!(crossings(&samples, &[line], coord).is_empty());
        let found = excursions(&samples, &[line], slope, coord);
        assert_eq!(found.len(), 2, "{found:?}");
        assert!((found[0] - 0.3).abs() <= 1e-12, "{found:?}");
        assert!(found[1] > 0.5 - 2.0 * flat && found[1] < 0.5, "{found:?}");
        // A trim heading away from the line, or not reaching it, is left as it is.
        let away = |t: f64| -0.1 - t;
        let samples: Vec<(f64, f64)> = [0.0, 0.5, 1.0].map(|t| (t, away(t))).to_vec();
        assert!(excursions(&samples, &[line], |_, _| -1.0, away).is_empty());
    }

    /// A crossing's bracket has the pair's sides proved at its ends, a few ulps apart
    /// about the bisected parameter; none where a pair end's side is not proved.
    #[test]
    fn a_crossing_has_a_proved_bracket() {
        use scx_num::interval::Ivl;
        let samples: Vec<(f64, f64)> = (0..=4)
            .map(|i| (f64::from(i), f64::from(i) * 0.3))
            .collect();
        let found = crossings(&samples, &[0.45], |t| t * 0.3);
        let [c] = found.as_slice() else {
            panic!("{found:?}");
        };
        assert_eq!((c.line, c.pair), (0.45, (1.0, 2.0)));
        let side = |t: f64| {
            let x = Ivl::from(t) * Ivl::from(0.3);
            (x.hi < 0.45)
                .then_some(Ordering::Less)
                .or_else(|| (x.lo > 0.45).then_some(Ordering::Greater))
        };
        let (lo, hi) = bracket(c, side).unwrap();
        assert!(lo <= c.at && c.at <= hi && lo < hi, "{lo} {} {hi}", c.at);
        assert_eq!(
            (side(lo), side(hi)),
            (Some(Ordering::Less), Some(Ordering::Greater))
        );
        assert!(hi - lo <= 64.0 * f64::EPSILON * 1.5, "{lo} {hi}");
        assert_eq!(bracket(c, |_| None), None);
    }

    /// The base is the line where the trims run along it or stay above it, and the lowest
    /// `v` where one that counts rises through it or the line is no rounding away.
    #[test]
    fn the_base_is_the_line_a_trim_runs_along() {
        let mm = Length::from_mm;
        let t = Torus::new(Frame::WORLD, mm(10.0), mm(3.0), Sense::Forward).unwrap();
        let s = Surface::Torus(t);
        let e = |u: (f64, f64), v: (f64, f64)| Extent { u, v };
        let low = 0.25_f64.next_down().next_down();
        let along = e((0.0, 1.0), (low, 0.25_f64.next_up()));
        let top = e((0.0, 1.0), (0.4, 0.4));
        let side = e((0.0, 0.0), (low, 0.4));
        assert_eq!(base_v(&s, &[along, top, side]), 0.25);
        let rising = e((0.0, 0.1), (low, 0.4));
        assert_eq!(base_v(&s, &[along, top, rising]), low);
        let below = e((0.0, 1.0), (0.2499, 0.2499));
        assert_eq!(base_v(&s, &[below, top]), 0.2499);
        assert_eq!(base_v(&s, &[]), 0.0);
    }

    #[test]
    fn a_join_is_as_smooth_as_its_multiplicity_leaves() {
        let knots = [
            0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.5, 1.5, 1.5, 2.0, 2.0, 2.0, 2.0,
        ];
        assert_eq!(
            joins(&knots, 3, 0.0, 2.0),
            vec![(0.5, 2), (1.0, 1), (1.5, 0)]
        );
        assert_eq!(joins(&knots, 3, 0.5, 1.5), vec![(1.0, 1)]);
    }

    #[test]
    fn a_crossing_is_bisected() {
        let samples: Vec<(f64, f64)> = (0..=4)
            .map(|i| (f64::from(i), f64::from(i) * 0.3))
            .collect();
        let t: Vec<f64> = crossings(&samples, &[0.45, 2.0], |t| t * 0.3)
            .iter()
            .map(|c| c.at)
            .collect();
        assert_eq!(t.len(), 1);
        assert!((t[0] - 1.5).abs() < 1e-15);
    }

    /// A trim that crosses a break line exactly at one of its samples crosses it there: no
    /// pair of samples changes sign, as the sample's own coordinate is the line's.
    #[test]
    fn a_crossing_at_a_sample_is_that_sample() {
        let samples: Vec<(f64, f64)> = (0..=4).map(|i| (f64::from(i), f64::from(i))).collect();
        let at = crossings(&samples, &[1.0, 4.0], |t| t);
        assert_eq!(at.iter().map(|c| c.at).collect::<Vec<_>>(), vec![1.0]);
        assert_eq!(at[0].pair, (0.0, 2.0));
        // a touch at a sample is not a crossing
        let touch: Vec<(f64, f64)> = [(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)].to_vec();
        assert!(crossings(&touch, &[1.0], |t| 1.0 - (t - 1.0).abs()).is_empty());
    }
}
