// Written for solidcorex. Apache-2.0.
//! Where an integrand stops being smooth: a surface's break lines (an analytic kind's arc
//! joins, a NURBS surface's knots) and a trim's own knots, and where a trim crosses a break
//! line. The integrals are split there, as the pin splits them, so no Kronrod piece spans a
//! kink; a missed split costs only bisections, never accuracy. A trim's own quick turn beside a
//! pole lies on no line: [`crate::kronrod::Travel`] finds it.

use scx_curve::arcs::Arcs;
use scx_curve::{Curve, Curve2, ParamShift};
use std::cmp::Ordering;
use std::convert::Infallible;
use std::ops::RangeInclusive;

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
/// on each of its copies ([`net_lines`]), or on its own knots only where those cannot be told.
/// They are places to split at: that none is given does not say that none lies there
/// ([`sure_breaks`] does).
pub(crate) fn surface_breaks(s: &Surface, dir: Dir, lo: f64, hi: f64) -> Vec<f64> {
    sure_breaks(s, dir, (lo, hi), Lines::Breaks, usize::MAX)
        .unwrap_or_else(|| own_lines(s, dir, (lo, hi), Lines::Breaks))
}

/// Every break line of `s` across `dir` in `(lo, hi)`, in order, a net's as `which` says; `None`
/// where they cannot all be told ([`net_lines`], [`Arcs::breaks`]). Of a net with more than `most`
/// more than `most` are given, not all: the walk ends there.
pub(crate) fn sure_breaks(
    s: &Surface,
    dir: Dir,
    (lo, hi): (f64, f64),
    which: Lines,
    most: usize,
) -> Option<Vec<f64>> {
    let domain = s.domain();
    let arcs = match (s, dir) {
        (
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_),
            Dir::U,
        ) => domain.u.period().map(Arcs::turn),
        (Surface::Sphere(_), Dir::V) => Some(Arcs::half()),
        (Surface::Torus(_), Dir::V) => domain.v.period().map(Arcs::turn),
        (Surface::Nurbs(_) | Surface::Procedural(_), _) => {
            return net_lines(s, dir, (lo, hi), which, most);
        }
        _ => None,
    };
    arcs.map_or_else(|| Some(Vec::new()), |a| a.breaks(lo, hi))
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
    let Ok(lines) = cell_lines_paid(s, dir, (lo, hi), &mut |_| Ok::<_, Infallible>(()));
    lines
}

/// [`cell_lines`], with `pay` before each [`POLL`] of the knots gone over and before each copy of a
/// closed net's, given the units they cost: one for every 256, so none for a net of a few. The walk is
/// of the knots in the range, all of them, whether or not anything is found on one.
///
/// # Errors
///
/// `pay`'s, which ends the walk.
pub(crate) fn cell_lines_paid<E>(
    s: &Surface,
    dir: Dir,
    (lo, hi): (f64, f64),
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<f64>, E> {
    if s.net().is_none() {
        return Ok(surface_breaks(s, dir, lo, hi));
    }
    let (over, which) = ((lo, hi), Lines::Cells);
    match net_lines_paid(s, dir, over, which, usize::MAX, pay)? {
        Some(lines) => Ok(lines),
        None => lines_up_to(s, dir, over, which, usize::MAX, pay),
    }
}

/// Read a quadrature sample on the span picked by the cell's written lines (#2217).
/// A point query wraps by the remainder, which may round across a cut. Here the
/// integral has already been split, and changing spans can reverse its normal.
pub(crate) fn in_span(s: &Surface, axis: ParamAxis, t: f64, side: Approach) -> (f64, Approach) {
    let Surface::Nurbs(net) = s else {
        return (t, side);
    };
    let (a, b) = net.knot_vector(axis).ends();
    // An end read from outside is on the next copy, where the net's end span can have no width.
    if net.period(axis).is_none() || (a < t && t < b) {
        return (t, side);
    }
    if let Some(on) = net.row_span(axis, t, side)
        && let Some([start, end]) = net.row_lines(axis, on)
        && let Some(&[lo, hi]) = net.knots(axis).get(on.span..=on.span + 1)
    {
        // Moving a written line back by whole periods need not recover its knot.
        // A sample between lines that rounds onto a knot stays inside its span.
        if t == start {
            return (lo, Approach::Above);
        }
        if t == end {
            return (hi, Approach::Below);
        }
        let x = net.param_domain(axis).turned_to(t, on.turns);
        if x.is_finite() {
            return if x <= lo {
                (lo, Approach::Above)
            } else if x >= hi {
                (hi, Approach::Below)
            } else {
                (x, side)
            };
        }
    }
    // Keep the surface's own reading where the copy or its shift cannot be told.
    (t, side)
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
    /// a closed net's cuts, the ends of its copies, that `(lo, hi)` runs past, however little:
    /// across a cut the next copy's first span follows the last, not the last span's formula
    /// continued ([`cuts_within`]).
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
/// Two copies meet at a cut, `last` of one a rounding off `first` of the next. Take it once,
/// where [`patch::copy_start`] writes it, including the net's own ends to the bit.
/// `None` where the copies cannot all be told ([`copies_over`]): an empty list says that no line
/// lies in the range. Over more than `most` lines the walk ends with more than `most`, so that its
/// work is a search on each copy and that many lines, whatever the net has. A list of `most` or
/// fewer has every line; a longer one can have a line twice, or not have one.
pub(crate) fn net_lines(
    s: &Surface,
    dir: Dir,
    over: (f64, f64),
    which: Lines,
    most: usize,
) -> Option<Vec<f64>> {
    let Ok(lines) = net_lines_paid(s, dir, over, which, most, &mut |_| Ok::<_, Infallible>(()));
    lines
}

/// [`net_lines`], paid as [`cell_lines_paid`] is.
fn net_lines_paid<E>(
    s: &Surface,
    dir: Dir,
    (lo, hi): (f64, f64),
    which: Lines,
    most: usize,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<Vec<f64>>, E> {
    let axis = axis_of(dir);
    let ParamDomain::Periodic { period, base, .. } = patch::copies(s, axis) else {
        return lines_up_to(s, dir, (lo, hi), which, most, pay).map(Some);
    };
    let knots = s.net().map_or(&[][..], |n| n.knots(axis));
    let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
        return Ok(Some(Vec::new()));
    };
    let Some(copies) = copies_over(period, [base, last], (lo, hi)) else {
        return Ok(None);
    };
    let mut out = lines_up_to(s, dir, (lo, hi), which, most, pay)?;
    let own = out.len();
    let moved = match which {
        Lines::Inner => knots,
        Lines::Breaks | Lines::Cells => inside(knots, first, last),
    };
    for m in copies.map(|m| m as f64) {
        if m == 0.0 {
            continue;
        }
        if out.len() > most {
            break;
        }
        let at = m * period;
        // The copy's ends as `own_copy` reads them: `last + at` can be a float below the next
        // copy's start, with an inner knot on it. The span before that knot ends there.
        let (from, to) = (
            patch::copy_start(period, [base, last], m),
            patch::copy_start(period, [base, last], m + 1.0),
        );
        // The quotient at `hi` can round down past a whole number even at the cut itself
        // (#2217). Compare the cut, keeping the extra copy from `copies_over` for this check.
        if from > hi {
            break;
        }
        // Copies 0 and 1 start at the net's own ends, already in `lines_up_to`.
        if which != Lines::Inner && m != 1.0 && which.holds((lo, hi), from) {
            out.push(from);
            if out.len() > most {
                break;
            }
        }
        let on_copy = |x: f64| match which {
            Lines::Inner => from.min(first + at) < x && x < to.max(last + at),
            Lines::Breaks | Lines::Cells => from < x && x < to,
        };
        let moved = between(moved, at, (lo, hi));
        // Knots on one float are one place, wherever a block ends, and passed by a search.
        for (i, x) in places(moved, |&k| k + at).enumerate() {
            if i % POLL == 0 {
                pay((moved.len() - i).min(POLL) as u64 / 256)?;
            }
            if on_copy(x) && which.holds((lo, hi), x) {
                out.push(x);
                if out.len() > most {
                    break;
                }
            }
        }
    }
    // A list that stopped keeps the lines that two copies share, so that it has more than `most`.
    let stopped = out.len() > most;
    if which == Lines::Inner {
        let Some(cuts) = cuts_within(period, [base, last], (lo, hi)) else {
            return Ok(None);
        };
        out.extend(cuts);
    }
    if out.len() > own {
        out.sort_by(f64::total_cmp);
        if !stopped {
            out.dedup();
        }
    }
    Ok(Some(out))
}

pub(crate) fn axis_of(dir: Dir) -> ParamAxis {
    match dir {
        Dir::U => ParamAxis::U,
        Dir::V => ParamAxis::V,
    }
}

impl Lines {
    /// Whether a line at `x` counts over `(lo, hi)`.
    fn holds(self, (lo, hi): (f64, f64), x: f64) -> bool {
        match self {
            Self::Cells => lo <= x && x <= hi,
            Self::Breaks | Self::Inner => lo < x && x < hi,
        }
    }
}

/// The `knots` that lie in `[lo, hi]` once moved by `at`, repeated ones too: found by a search, as
/// a sum's rounding keeps the order.
pub(crate) fn between(knots: &[f64], at: f64, (lo, hi): (f64, f64)) -> &[f64] {
    let from = knots.partition_point(|&k| k + at < lo);
    let to = knots.partition_point(|&k| k + at <= hi);
    knots.get(from..to).unwrap_or_default()
}

/// The distinct floats `at` of the `sorted`, in order. On a far copy a hundred thousand knots can be one
/// float: such a run is passed by a search and not walked, so that a walk's work is the lines it gives.
pub(crate) fn places<T>(sorted: &[T], at: impl Fn(&T) -> f64) -> impl Iterator<Item = f64> {
    let mut rest = sorted;
    std::iter::from_fn(move || {
        let x = at(rest.first()?);
        let (mut n, mut looks) = (1, 1);
        while rest.get(n).is_some_and(|t| at(t) <= x) {
            n *= 2;
            looks += 1;
        }
        let run = rest.get(..n).unwrap_or(rest).partition_point(|t| {
            looks += 1;
            at(t) <= x
        });
        // A place that is no number is not even at most itself.
        rest = rest.get(run.max(1)..).unwrap_or_default();
        looked(Of::Lines, looks);
        Some(x)
    })
}

/// [`net_lines`] on the net's own knots alone.
fn own_lines(s: &Surface, dir: Dir, over: (f64, f64), which: Lines) -> Vec<f64> {
    let Ok(lines) = lines_up_to(s, dir, over, which, usize::MAX, &mut |_| {
        Ok::<_, Infallible>(())
    });
    lines
}

/// [`own_lines`], ended with more than `most`, and paid as [`cell_lines_paid`] is.
fn lines_up_to<E>(
    s: &Surface,
    dir: Dir,
    over: (f64, f64),
    which: Lines,
    most: usize,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<f64>, E> {
    let mut out: Vec<f64> = Vec::new();
    let knots = s.net().map_or(&[][..], |n| n.knots(axis_of(dir)));
    let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
        return Ok(out);
    };
    for block in between(knots, 0.0, over).chunks(POLL) {
        pay(block.len() as u64 / 256)?;
        for &k in block {
            if out.len() > most {
                return Ok(out);
            }
            let kept = which != Lines::Inner || (first < k && k < last);
            if kept && which.holds(over, k) && out.last().is_none_or(|&l| l < k) {
                out.push(k);
            }
        }
    }
    Ok(out)
}

/// The distinct knots of the surface's net from `lo` to `hi`, both included, that a strip beside a
/// trim is read by ([`crate::closure::strip_at`]). None for a surface with no net, nor along a
/// direction with a period: at its cut a point read from the other side can be another point, as
/// the net's two ends may be a gap apart (PF11373).
///
/// Only the knots in the range are gone over, with `pay` before each [`POLL`] of them, given the
/// units they cost: one for every 256, so none for a net of a few.
///
/// # Errors
///
/// `pay`'s, which ends the walk.
pub(crate) fn strip_lines<E>(
    s: &Surface,
    dir: Dir,
    (lo, hi): (f64, f64),
    mut pay: impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<f64>, E> {
    let axis = axis_of(dir);
    let mut out: Vec<f64> = Vec::new();
    if matches!(patch::copies(s, axis), ParamDomain::Periodic { .. }) {
        return Ok(out);
    }
    let knots = s.net().map_or(&[][..], |n| n.knots(axis));
    let from = knots.partition_point(|&k| k < lo);
    let to = knots.partition_point(|&k| k <= hi);
    for block in knots.get(from..to).unwrap_or_default().chunks(POLL) {
        pay(block.len() as u64 / 256)?;
        for &k in block {
            if out.last().is_none_or(|&l| l < k) {
                out.push(k);
            }
        }
    }
    Ok(out)
}

/// The knots gone over between two calls of a walk's `poll`.
pub(crate) const POLL: usize = 1 << 12;

/// [`net_lines`]'s [`Lines::Inner`] for a column that may have only so much room: the same
/// lines, or `None` once there are more than `most` or the memory for them is declined. Only the
/// knots inside `(lo, hi)` are gone over, those on one float at once ([`places`]), with a `poll`
/// before each [`POLL`] of the floats, whose error ends the walk. Where the copies cannot all be told ([`copies_over`]) it gives no line,
/// which says nothing of the range: the column then has the one span, found to cross them.
pub(crate) fn inner_lines_within<E>(
    s: &Surface,
    dir: Dir,
    (lo, hi): (f64, f64),
    most: usize,
    mut poll: impl FnMut() -> Result<(), E>,
) -> Result<Option<Vec<f64>>, E> {
    let axis = axis_of(dir);
    let mut out: Vec<f64> = Vec::new();
    let knots = s.net().map_or(&[][..], |n| n.knots(axis));
    let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
        return Ok(Some(out));
    };
    // The copies the range meets and the cuts between them; the net's own knots alone where it
    // does not close.
    let (copies, period, cuts) = match patch::copies(s, axis) {
        ParamDomain::Periodic { period, base, .. } => {
            let ends = [base, last];
            let told = copies_over(period, ends, (lo, hi)).zip(cuts_within(period, ends, (lo, hi)));
            let Some((copies, cuts)) = told else {
                return Ok(Some(out));
            };
            (copies, period, cuts)
        }
        _ => (0..=0, 0.0, Vec::new()),
    };
    let mut cuts = cuts.into_iter().peekable();
    let mut keep = |x: f64| {
        // In order but for a rounding where two copies meet, which the end sorts out.
        if out.last() == Some(&x) {
            return true;
        }
        if out.len() >= most || out.try_reserve(1).is_err() {
            return false;
        }
        out.push(x);
        true
    };
    let mut walked = 0_usize;
    for m in copies {
        let at = m as f64 * period;
        // The copy's ends as in [`net_lines`]: an inner knot can stand on the float below the next
        // copy's start, with the last one.
        let ends = [first, last];
        let start = (first + at).min(patch::copy_start(period, ends, m as f64));
        let end = (last + at).max(patch::copy_start(period, ends, m as f64 + 1.0));
        let from = knots.partition_point(|&k| !(lo < k + at && start < k + at));
        let to = knots.partition_point(|&k| k + at < hi && k + at < end);
        for x in places(knots.get(from..to).unwrap_or(&[]), |&k| k + at) {
            if walked.is_multiple_of(POLL) {
                poll()?;
            }
            walked += 1;
            while let Some(c) = cuts.next_if(|&c| c <= x) {
                if !keep(c) {
                    return Ok(None);
                }
            }
            if !keep(x) {
                return Ok(None);
            }
        }
    }
    for c in cuts {
        if !keep(c) {
            return Ok(None);
        }
    }
    if !out.is_sorted() {
        out.sort_unstable_by(f64::total_cmp);
        out.dedup();
    }
    Ok(Some(out))
}

/// The numbers of the copies of a closed net that `(lo, hi)` may meet, one more each way as the
/// quotients round; `ends` as [`patch::copy_start`] takes them. `None` over more than
/// [`MAX_PATCHES`](crate::enclose::MAX_PATCHES) periods, and so far out that one copy cannot be
/// told from the next, by its number or by the float it starts at.
fn copies_over(period: f64, ends: [f64; 2], (lo, hi): (f64, f64)) -> Option<RangeInclusive<i64>> {
    // `2^52`: each whole number to here and a few more is a float.
    const COUNTED: f64 = 4_503_599_627_370_496.0;
    let [base, _] = ends;
    let (a, b) = ((lo - base) / period, (hi - base) / period);
    if !(period > 0.0
        && (hi - lo) / period < crate::enclose::MAX_PATCHES as f64
        && a.abs().max(b.abs()) < COUNTED)
    {
        return None;
    }
    let (m0, m1) = (a.floor() as i64 - 1, b.ceil() as i64 + 1);
    let start = |m: i64| patch::copy_start(period, ends, m as f64);
    (m0..=m1)
        .all(|m| start(m) < start(m + 1))
        .then_some(m0..=m1)
}

/// The cuts of a closed direction ([`patch::copy_start`]) strictly inside `(lo, hi)`, in order,
/// however little it runs past them; `None` where they cannot be told ([`copies_over`]).
///
/// A cell across a cut read as one patch takes one copy's end span continued past the cut,
/// which is not the surface there: on a coil whose profile seam runs through a face cut by a
/// plane, the net's enclosure of the cut piece missed the net's volume by 3.2e-4 (coil-sign-2).
fn cuts_within(period: f64, ends: [f64; 2], (lo, hi): (f64, f64)) -> Option<Vec<f64>> {
    let starts = copies_over(period, ends, (lo, hi))?;
    Some(
        starts
            .map(|m| patch::copy_start(period, ends, m as f64))
            .filter(|&c| lo < c && c < hi)
            .collect(),
    )
}

/// Whether the lines of a closed net across `dir` in `(lo, hi)` cannot all be told
/// ([`copies_over`]): no reading of the range by one patch is one of the surface.
pub(crate) fn untold(s: &Surface, dir: Dir, range: (f64, f64)) -> bool {
    closed_ends(s, dir).is_some_and(|(period, ends)| copies_over(period, ends, range).is_none())
}

/// A short span of a net's knots with a place that it has on some copy, and the span on the net's own.
pub(crate) type SpanAt = (f64, [f64; 2]);

/// The spans of a closed net that have no float on one of its moved copies, each as that copy's float
/// of both its knots, in `[lo, hi]`, and the two knots on the net's own copy, in the order of the
/// floats. [`net_lines`] has one
/// line for the two knots, or the cut alone where they round onto it. A span that no `near` of
/// [`crate::patch::eval`] reads on a copy is one of these. The converse fails for the last span
/// alone, where the last knot rounds to below the next copy's start: the floats between the two are
/// read by its formula, and it is counted twice. Only spans up to `short` long are looked at.
///
/// `poll` is asked before each [`POLL`] knots and places; its error ends the walk. `None` over more
/// than `most`, and where there are spans so short and the lines are not all told ([`untold`]).
pub(crate) fn lost_spans_within<E>(
    s: &Surface,
    dir: Dir,
    (lo, hi): (f64, f64),
    short: f64,
    most: usize,
    mut poll: impl FnMut() -> Result<(), E>,
) -> Result<Option<Vec<SpanAt>>, E> {
    let mut out = Vec::new();
    let Some((period, ends)) = closed_ends(s, dir) else {
        return Ok(Some(out));
    };
    // The walk's copies end sooner than those that a rounded quotient can hide: near `2^52` periods
    // it and the start of the copy each round, by almost a copy together. One more each way.
    let copies = copies_over(period, ends, (lo, hi)).map(|c| (c.start() - 1)..=(c.end() + 1));
    let knots = s.net().map_or(&[][..], |n| n.knots(axis_of(dir)));
    let mut walked = 0_usize;
    let mut step = || {
        walked += 1;
        if (walked - 1).is_multiple_of(POLL) {
            poll()
        } else {
            Ok(())
        }
    };
    for w in knots.windows(2) {
        step()?;
        let [a, b] = *w else { continue };
        if !(a < b && b - a <= short) {
            continue;
        }
        let Some(copies) = copies.clone() else {
            return Ok(None);
        };
        for m in copies.filter(|&m| m != 0).map(|m| m as f64) {
            step()?;
            // As `own_copy` reads them: a knot that rounds past an end of its copy is on that end.
            let (from, to) = (
                patch::copy_start(period, ends, m),
                patch::copy_start(period, ends, m + 1.0),
            );
            let [x, y] = [a, b].map(|k| (k + m * period).max(from).min(to));
            if x == y && lo <= x && x <= hi {
                if out.len() >= most || out.try_reserve(1).is_err() {
                    return Ok(None);
                }
                out.push((x, [a, b]));
            }
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(Some(out))
}

/// [`lost_spans_within`] with room for all; none where the lines are not all told.
#[cfg(test)]
pub(crate) fn lost_spans(s: &Surface, dir: Dir, over: (f64, f64), short: f64) -> Vec<SpanAt> {
    let all = lost_spans_within(s, dir, over, short, usize::MAX, || Ok::<_, Infallible>(()));
    let Ok(all) = all;
    all.unwrap_or_default()
}

/// The place of a short span of a net's knots on some copy, and the span on the net's own.
pub(crate) type ShortSpan = (f64, [f64; 2]);

/// The spans across `dir` of the net that `s` is or reads, up to `short` long, with the place of
/// each on every copy that `(lo, hi)` reaches, the net's own with them: the spans that an integral
/// over samples can pass by. `None` where there are some and the copies cannot be told
/// ([`untold`]), and over more than `most`. Each knot looked at counts, and each copy of a span, one
/// that the range misses too: `pay` is asked at the start and with each [`POLL`] of them, then with
/// the rest, where there is no list too, and its error ends the walk.
pub(crate) fn short_spans<E>(
    s: &Surface,
    dir: Dir,
    (lo, hi): (f64, f64),
    short: f64,
    most: usize,
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Option<Vec<ShortSpan>>, E> {
    let knots = s.net().map_or(&[][..], |n| n.knots(axis_of(dir)));
    let (period, copies) = match closed_ends(s, dir) {
        Some((period, ends)) => (period, copies_over(period, ends, (lo, hi))),
        None => (0.0, Some(0..=0)),
    };
    pay(0)?;
    let mut owed = 0_usize;
    let mut step = |pay: &mut dyn FnMut(usize) -> Result<(), E>| {
        owed += 1;
        if owed < POLL {
            return Ok(());
        }
        pay(core::mem::take(&mut owed))
    };
    let found = 'walk: {
        let mut out = Vec::new();
        for w in knots.windows(2) {
            step(&mut pay)?;
            let [a, b] = *w else { continue };
            if !(a < b && b - a <= short) {
                continue;
            }
            let Some(copies) = copies.clone() else {
                break 'walk None;
            };
            for m in copies {
                step(&mut pay)?;
                let at = m as f64 * period;
                if a + at <= hi && lo <= b + at {
                    if out.len() >= most || out.try_reserve(1).is_err() {
                        break 'walk None;
                    }
                    out.push((a + at, [a, b]));
                }
            }
        }
        Some(out)
    };
    pay(owed)?;
    Ok(found)
}

/// How many cuts of `s` across `dir` lie strictly inside `(lo, hi)`: none where it does not close,
/// and no count (infinite) where they cannot be told ([`untold`]).
pub(crate) fn cuts(s: &Surface, dir: Dir, range: (f64, f64)) -> f64 {
    closed_ends(s, dir).map_or(0.0, |(period, ends)| {
        cuts_within(period, ends, range).map_or(f64::INFINITY, |c| c.len() as f64)
    })
}

/// The period of a net closed along `dir`, and its own copy's ends as [`patch::copy_start`] takes
/// them.
fn closed_ends(s: &Surface, dir: Dir) -> Option<(f64, [f64; 2])> {
    let axis = axis_of(dir);
    let last = s.net()?.knot_vector(axis).ends().1;
    match patch::copies(s, axis) {
        ParamDomain::Periodic { period, base, .. } => Some((period, [base, last])),
        _ => None,
    }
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

/// The knots that [`control_range`] and [`line_hits`] walk over `[lo, hi]`.
pub(crate) fn spline_knots(c: &Curve2, lo: f64, hi: f64) -> usize {
    match c {
        Curve2::Nurbs(_) => knots_of(c, lo, hi),
        _ => 0,
    }
}

/// Counts the numbers of a spline trim that were walked, for the tests that pin them.
#[inline]
pub(crate) fn looked_at(n: usize) {
    looked(Of::Trims, n);
}

/// What the tests' counts are of.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Of {
    /// Spline trims ([`looked_at`]).
    Trims,
    /// The knots of a net's lines ([`places`]).
    Lines,
}

#[inline]
fn looked(of: Of, n: usize) {
    #[cfg(test)]
    seen::add(of, n);
    #[cfg(not(test))]
    let _ = (of, n);
}

#[cfg(test)]
mod seen {
    use std::sync::{Mutex, PoisonError};
    use std::thread::{ThreadId, current};

    use super::Of;

    /// Each test's own count: a test runs in one thread.
    static LOOKED: Mutex<Vec<((ThreadId, Of), usize)>> = Mutex::new(Vec::new());

    pub(crate) fn add(of: Of, n: usize) {
        let mut all = LOOKED.lock().unwrap_or_else(PoisonError::into_inner);
        let me = (current().id(), of);
        match all.iter_mut().find(|x| x.0 == me) {
            Some(x) => x.1 += n,
            None => all.push((me, n)),
        }
    }

    /// All that this thread's walks have counted so far.
    pub(crate) fn count(of: Of) -> usize {
        let all = LOOKED.lock().unwrap_or_else(PoisonError::into_inner);
        let me = (current().id(), of);
        all.iter().find(|x| x.0 == me).map_or(0, |x| x.1)
    }
}
#[cfg(test)]
pub(crate) use seen::count as looked_so_far;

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

/// The range of each coordinate of `c` over `[t0, t1]` by its control points, whose hull holds
/// it, with no rounding ([`spline_knots`] and a few points are walked): a pcurve that lies on a line of its surface has just the line's float
/// there. `None` for another kind than a polynomial spline, or outside its domain.
pub(crate) fn control_range(c: &Curve2, t0: f64, t1: f64) -> Option<[Ivl; 2]> {
    let Curve2::Nurbs(n) = c else { return None };
    // A rational curve's points may be its homogeneous ones divided, and so rounded.
    let (d, knots, p) = (n.domain(), n.knots(), n.degree());
    if n.weights().is_some() || !(d.min() <= t0 && t0 < t1 && t1 <= d.max()) {
        return None;
    }
    // Point `i` weighs over `[knots[i], knots[i + p + 1]]`.
    let first = (knots.partition_point(|&k| k <= t0)).saturating_sub(p + 1);
    let end = knots.partition_point(|&k| k < t1);
    let points = n.points().get(first..end.min(n.points().len()))?;
    looked_at(points.len());
    let mut held = points.iter();
    let at = |q: &[f64; 2]| q.map(Ivl::from);
    let one = at(held.next()?);
    Some(
        held.map(at)
            .fold(one, |[a, b], [x, y]| [a.hull(x), b.hull(y)]),
    )
}

/// How many times at most `c` crosses one line `u = const` or `v = const` over `[t0, t1]`
/// (where it runs along the line it does not cross it): the zeros of a coordinate less a
/// constant. A span of a spline of degree `p` has `p`, a rational one too, its numerator
/// being of that degree. Infinite where no count is known.
pub(crate) fn line_hits(c: &Curve2, t0: f64, t1: f64) -> f64 {
    match c {
        // Each coordinate is constant or goes one way.
        Curve2::Line(_) | Curve2::AngleLine(_) | Curve2::BoostLine(_) => 1.0,
        Curve2::Parabola(_) | Curve2::Hyperbola(_) => 2.0,
        // Two in each turn; 6 is less than a turn, so no rounding loses one.
        Curve2::Circle(_) | Curve2::Ellipse(_) | Curve2::AngleWave(_) => {
            2.0 * (((t1 - t0) / 6.0).floor() + 1.0)
        }
        // perf: counted, not listed.
        Curve2::Nurbs(n) => {
            let inner = inside(n.knots(), t0, t1);
            looked_at(inner.len());
            (n.degree() * (inner.chunk_by(|a, b| a == b).count() + 1)) as f64
        }
        Curve2::OnChart(o) => chart_hits(c, o, t0, t1),
        _ => f64::INFINITY,
    }
}

/// [`line_hits`] of a 3-D curve read through a chart, which a net in its cylinder's own uv keeps.
/// On a plane and on a cylinder a line `u = const` or `v = const` lies in a plane of space, so the
/// curve crosses it at zeros of a linear function of its point: a spline's of degree `p` has `p`
/// in a span at most, a rational one too, and a conic's two (in each turn of a closed one). Not
/// counted on the other charts.
fn chart_hits(c: &Curve2, o: &scx_curve::OnChart, t0: f64, t1: f64) -> f64 {
    use scx_curve::ChartKind;
    if !matches!(
        o.chart().kind(),
        ChartKind::Plane | ChartKind::Cylinder { .. }
    ) {
        return f64::INFINITY;
    }
    match o.curve() {
        Curve::Line(_) => 1.0,
        Curve::Parabola(_) | Curve::Hyperbola(_) => 2.0,
        // As a circle's own pcurve, over the curve's own parameter.
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let own = unmoved(o.shift(), t0, t1);
            2.0 * (((own.hi - own.lo) / 6.0).floor() + 1.0)
        }
        // A knot counts as often as it stands there, and one a rounding outside counts too.
        Curve::Nurbs(n) => (n.degree() * (knots_of(c, t0, t1) + 1)) as f64,
        // A kind that no count is known of.
        _ => f64::INFINITY,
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
        let on = lines.partition_point(|&x| x < *c);
        for &b in lines
            .get(on..)
            .unwrap_or_default()
            .iter()
            .take_while(|&b| b == c)
        {
            if ((c0 - b) * (c1 - b)).partial_cmp(&0.0) == Some(Ordering::Less) {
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

    /// coil-sign-2: a closed net's cuts inside a range are lines, however little the range
    /// runs past them (across one lies the next copy's first span); a cut the range only
    /// touches is not.
    #[test]
    fn a_closed_net_s_cuts_are_lines_where_a_range_runs_past_them() {
        let cuts = |lo, hi| cuts_within(1.0, [0.0, 1.0], (lo, hi)).unwrap();
        assert_eq!(cuts(-0.165, 0.165), vec![0.0]);
        assert_eq!(cuts(-1.5, 1.2), vec![-1.0, 0.0, 1.0]);
        assert!(cuts(0.0, 0.5).is_empty());
        assert!(cuts(0.0, 1.0).is_empty());
        // However little a range runs past a cut, the surface past it is the next copy's.
        assert_eq!(cuts(-1e-17, 1.0), vec![0.0]);
        assert_eq!(cuts(0.0, 1.0_f64.next_up()), vec![1.0]);
        assert_eq!(cuts(-1e-17, 1.0_f64.next_up()), vec![0.0, 1.0]);
        // On every copy, a cut that rounds too: at the float it is written as, one side of it
        // being the next copy's and the range that ends there not past it.
        for m in -40..=40 {
            let c = patch::copy_start(0.8 - 0.1, [0.1, 0.8], f64::from(m));
            let past = |lo, hi| cuts_within(0.8 - 0.1, [0.1, 0.8], (lo, hi)).unwrap();
            assert_eq!(past(c.next_down(), c.next_up()), vec![c], "{m}");
            assert!(
                past(c, c + 0.1).is_empty() && past(c - 0.1, c).is_empty(),
                "{m}"
            );
        }
        assert!(cuts(0.2, 0.8).is_empty());
    }

    /// A net of 200,000 spans: with room for a few lines the walk ends at once, it goes over the
    /// knots of its range alone, and a stop during it ends it there.
    #[test]
    fn a_dense_net_is_walked_no_further_than_there_is_room() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        const N: u32 = 200_000;
        let at = |i: u32| f64::from(i) / f64::from(N);
        let mut knots = vec![0.0];
        knots.extend((0..=N).map(at));
        knots.push(1.0);
        let points = [0.0, 1.0]
            .into_iter()
            .flat_map(|x| (0..=N).map(move |i| [x, at(i), 0.0]))
            .collect();
        let s = Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                KnotVector::new(1, knots).unwrap(),
                Net::new(2, N as usize + 1, points).unwrap(),
                None,
            )
            .unwrap(),
        ));
        // The looks at the stop flag, which is set at the `stop`th.
        let walk = |range, most, stop| {
            let mut looks = 0;
            let r = inner_lines_within(&s, Dir::V, range, most, || {
                looks += 1;
                if looks == stop { Err(()) } else { Ok(()) }
            });
            (r, looks)
        };
        let all = N as usize - 1;
        assert_eq!(walk((0.0, 1.0), 2, 0), (Ok(None), 1));
        assert_eq!(walk((0.0, 1.0), all - 1, 0).0, Ok(None));
        let (r, looks) = walk((0.0, 1.0), all, 0);
        assert_eq!(r.unwrap().unwrap().len(), all);
        assert_eq!(looks, all.div_ceil(POLL));
        assert_eq!(walk((0.0, 1.0), all, 3), (Err(()), 3));
        // Ten spans near the far end: no look goes to the knots before them.
        let (r, looks) = walk((at(N - 20), at(N - 9)), all, 0);
        assert_eq!((r.unwrap().unwrap().len(), looks), (10, 1));
    }

    /// Runs of every length pass as one place each, in some looks a run and not in one a number.
    #[test]
    fn a_run_of_one_float_is_passed_by_a_search() {
        for lengths in [vec![1; 9], vec![1, 2, 3, 4, 5, 8, 9], vec![7, 1, 1, 64, 2]] {
            let runs = || lengths.iter().enumerate();
            let all: Vec<f64> = runs().flat_map(|(i, &n)| vec![i as f64; n]).collect();
            let want: Vec<f64> = runs().map(|(i, _)| i as f64).collect();
            assert_eq!(places(&all, |&x| x).collect::<Vec<_>>(), want);
        }
        assert_eq!(places(&[f64::NAN; 3], |&x| x).count(), 3);
        let before = looked_so_far(Of::Lines);
        assert_eq!(places(&vec![0.5; 100_000], |&x| x).count(), 1);
        assert!(looked_so_far(Of::Lines) - before < 50);
    }

    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Torus;

    /// A net closed along `u`, with the knots `base`, `inner` and `last`.
    fn closed(base: f64, inner: &[f64], last: f64) -> Surface {
        let knots = [&[base, base], inner, &[last, last]].concat();
        let n = knots.len() - 2;
        let points = (0..n)
            .flat_map(|i| [0.0, 1.0].map(|z| [(i % (n - 1)) as f64, 0.0, z]))
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(n, 2, points).unwrap(),
            None,
        );
        let net = net.unwrap().with_period(ParamAxis::U).unwrap();
        Surface::Nurbs(std::sync::Arc::new(net))
    }

    /// Beside each cut the knots stand on neighbouring floats, and two copies' lines on one. A list
    /// with a limit has every line, or is longer than the limit, for each limit and in each mode.
    #[test]
    fn a_limited_list_beside_a_cut_is_complete_or_longer_than_its_limit() {
        let mut stopped = 0;
        for (a, mid, b) in [
            (0.0, 0.15, 0.3),
            // the first knot moved by a period is some floats short of the last one
            (-1.0, -0.2, 0.13),
            (-3.345_983_226_087_408, -3.1, -2.979_011_146_220_043),
        ] {
            for near in 0..4 {
                let mut inner = vec![mid];
                inner.extend((0..near).map(|k| (0..=k).fold(a, |x: f64, _| x.next_up())));
                inner.extend((0..near).map(|k| (0..=k).fold(b, |x: f64, _| x.next_down())));
                inner.sort_by(f64::total_cmp);
                let s = closed(a, &inner, b);
                for m in [-46.0, -3.0, 0.0, 1.0, 46.0] {
                    let cut = patch::copy_start(b - a, [a, b], m);
                    let low = (0..12).fold(cut, |x: f64, _| x.next_down());
                    let high = (0..12).fold(cut, |x: f64, _| x.next_up());
                    for range in [(low, high), (low, cut), (cut, high), (low, high + b - a)] {
                        for which in [Lines::Inner, Lines::Cells, Lines::Breaks] {
                            let list = |most| net_lines(&s, Dir::U, range, which, most).unwrap();
                            let all = list(usize::MAX);
                            for most in 0..all.len() + 2 {
                                let some = list(most);
                                assert!(
                                    some == all || some.len() > most,
                                    "{a} near {near} copy {m} {range:?} {which:?}: {most}"
                                );
                                stopped += usize::from(some != all);
                            }
                        }
                    }
                }
            }
        }
        assert!(stopped > 100, "{stopped}");
    }

    /// A cell needs its end lines (#2217) even when the quotient rounds below the cut
    /// (copy -6), or the last knot of the previous copy rounds to a different float.
    /// The two spans of `closed` run in opposite directions at each cut.
    #[test]
    fn a_cell_ends_where_the_closed_net_changes_span() {
        use Approach::{Above, Below};
        for (a, inner, b, cut) in [
            (0.0, 0.15, 0.3, -3.0 * 0.3),
            (0.0, 0.15, 0.3, 3.0 * 0.3),
            (0.0, 0.15, 0.3, 6.0 * 0.3),
            // Just below 1, subtracting the base rounds to 2 (#2404).
            (-1.0, -0.5, 0.0, 1.0),
            // Both neighbours of zero round onto an end when moved home.
            (1.0, 1.5, 2.0, 0.0),
            (
                -7.4156446462900885,
                -6.535920782797785,
                -5.594683628518089,
                -18.341410752922087_f64,
            ),
        ] {
            let s = closed(a, &[inner], b);
            let (lo, hi) = (cut.next_down(), cut.next_up());
            for (l, h) in [(cut, cut), (lo, cut), (cut, hi), (lo, hi)] {
                assert_eq!(cell_lines(&s, Dir::U, l, h), [cut]);
                let splits = surface_breaks(&s, Dir::U, l, h);
                if l < cut && cut < h {
                    assert_eq!(splits, [cut]);
                } else {
                    assert!(splits.is_empty());
                }
            }
            let net = s.net().unwrap();
            let home = |u, side| {
                let (x, at) = in_span(&s, ParamAxis::U, u, side);
                net.home(ParamAxis::U, x, at)
            };
            let du = |u, side| {
                let (x, at) = in_span(&s, ParamAxis::U, u, side);
                let jet = net.jet::<1>([x, 0.5], [at, Above]).unwrap();
                jet.get(1, 0).unwrap()[0]
            };
            assert_eq!(home(cut, Below), (b, Below));
            assert_eq!(home(cut, Above), (a, Above));
            assert!(du(cut, Below) < 0.0 && du(cut, Above) > 0.0);
            for side in [Below, Above] {
                assert!(du(lo, side) < 0.0 && du(hi, side) > 0.0, "{cut} {side}");
                if cut == 0.0 {
                    assert_eq!(home(lo, side), (b, Below));
                    assert_eq!(home(hi, side), (a, Above));
                }
            }
            if cut == 1.0 {
                // A point query still takes the rounded remainder (#2404).
                assert_eq!(net.home(ParamAxis::U, lo, Above), (a, Above));
                assert_eq!(home(lo, Above), (lo - cut, Above));
            }
        }
    }

    /// Beside each cut the knots stand on neighbouring floats, and two copies' lines on one. A line is
    /// a parameter the surface reads from two spans ([`NurbsSurface::row_span`]): the lists of a cell
    /// and of the splits inside it have all of these and no other, and the enclosure's has each one
    /// inside, as its column's walk has.
    #[test]
    fn the_lines_beside_a_cut_are_where_the_net_changes_span() {
        use Approach::{Above, Below};
        let mut lines = 0;
        for (a, mid, b) in [
            (0.0, 0.15, 0.3),
            (-1.0, -0.2, 0.1),
            // the first knot moved by a period is some floats short of the last one
            (-1.0, -0.2, 0.13),
            (-3.345_983_226_087_408, -3.1, -2.979_011_146_220_043),
            (-7.4156446462900885, -6.535920782797785, -5.594683628518089),
        ] {
            for near in 0..4 {
                let mut inner = vec![mid];
                inner.extend((0..near).map(|k| (0..=k).fold(a, |x: f64, _| x.next_up())));
                inner.extend((0..near).map(|k| (0..=k).fold(b, |x: f64, _| x.next_down())));
                inner.sort_by(f64::total_cmp);
                let s = closed(a, &inner, b);
                let net = s.net().unwrap();
                for m in [-46.0, -6.0, -3.0, -1.0, 0.0, 1.0, 2.0, 3.0, 6.0, 46.0] {
                    let cut = patch::copy_start(b - a, [a, b], m);
                    let mut at = vec![(0..12).fold(cut, |x: f64, _| x.next_down())];
                    for _ in 0..24 {
                        at.push(at.last().unwrap().next_up());
                    }
                    let is_line = |t: f64| {
                        let on = |side| net.row_span(ParamAxis::U, t, side).unwrap();
                        on(Below) != on(Above)
                    };
                    let all: Vec<f64> = at.iter().copied().filter(|&t| is_line(t)).collect();
                    assert!(all.contains(&cut), "{a} {near} {m}");
                    lines += all.len();
                    // A sample on either side of each float is read on the span between the lines.
                    for &t in &at {
                        for side in [Below, Above] {
                            let on = net.row_span(ParamAxis::U, t, side).unwrap().span;
                            let (x, from) = in_span(&s, ParamAxis::U, t, side);
                            let what = format!("{a} near {near} copy {m}: {t} {side}");
                            assert_eq!(net.home(ParamAxis::U, x, from), (x, from), "{what}");
                            let read = net.knot_vector(ParamAxis::U).span(x, from).unwrap();
                            assert_eq!(read, on, "{what}");
                        }
                    }
                    for (i, &lo) in at.iter().enumerate() {
                        for &hi in &at[i..] {
                            let cell = |x: &&f64| lo <= **x && **x <= hi;
                            let inside = |x: &&f64| lo < **x && **x < hi;
                            let what = format!("{a} near {near} copy {m}: {lo} {hi}");
                            let want: Vec<f64> = all.iter().filter(cell).copied().collect();
                            assert_eq!(cell_lines(&s, Dir::U, lo, hi), want, "{what}");
                            let want: Vec<f64> = all.iter().filter(inside).copied().collect();
                            assert_eq!(surface_breaks(&s, Dir::U, lo, hi), want, "{what}");
                            let most = usize::MAX;
                            let got = net_lines(&s, Dir::U, (lo, hi), Lines::Inner, most).unwrap();
                            assert!(want.iter().all(|x| got.contains(x)), "{what}: {got:?}");
                            let walk =
                                inner_lines_within(&s, Dir::U, (lo, hi), most, || Ok::<_, ()>(()));
                            assert_eq!(walk, Ok(Some(got.clone())), "{what}");
                        }
                    }
                }
            }
        }
        assert!(lines > 200, "{lines}");
    }

    /// At a translated inner knot, moving home can round past the knot in either
    /// direction. In the last case both neighbours round onto the knot (#2217).
    #[test]
    fn a_cell_reads_the_requested_side_of_a_translated_inner_knot() {
        use Approach::{Above, Below};
        let u = ParamAxis::U;
        for (a, inner, b, turns) in [
            (-1.0, -0.2, 0.1, 7.0),
            (-0.1, 0.2, 1.0, -7.0),
            (1.0, 1.5, 2.0, -1.0),
        ] {
            let s = closed(a, &[inner], b);
            let net = s.net().unwrap();
            let swapped = Surface::Nurbs(std::sync::Arc::new(net.swapped()));
            let line = inner + turns * (b - a);
            let (lo, hi) = (line.next_down(), line.next_up());
            assert_eq!(cell_lines(&s, Dir::U, line, line), [line]);
            assert_eq!(cell_lines(&swapped, Dir::V, line, line), [line]);
            assert_eq!(surface_breaks(&s, Dir::U, lo, hi), [line]);
            for side in [Below, Above] {
                assert_eq!(in_span(&s, u, line, side), (inner, side));
                for (t, from) in [(lo, Below), (line, side), (hi, Above)] {
                    let span = if from == Below { 1 } else { 2 };
                    assert_eq!(net.row_span(u, t, side).unwrap().span, span);
                    let (x, at) = in_span(&s, u, t, side);
                    assert_eq!(in_span(&swapped, ParamAxis::V, t, side), (x, at));
                    assert_eq!(net.home(u, x, at), (x, at));
                    assert_eq!(net.knot_vector(u).span(x, at).unwrap(), span);
                    let jet = net.jet::<1>([x, 0.5], [at, Above]).unwrap();
                    let dx = jet.get(1, 0).unwrap()[0];
                    assert!(
                        if from == Below { dx > 0.0 } else { dx < 0.0 },
                        "{t} {side}"
                    );
                }
            }
        }
    }

    /// The net's end knots read from outside: there the span beside the end can have no width on the
    /// next copy, `1.next_up() + 3 == 4`, and was read all the same, with `2^52` for `-1/3`.
    #[test]
    fn an_end_of_the_net_is_read_on_the_span_that_the_next_copy_has_there() {
        use Approach::{Above, Below};
        let past = |a: f64, n: usize| (0..n).fold(a, |x, _| x.next_up());
        let u = ParamAxis::U;
        for (a, k, b) in [
            (1.0, past(1.0, 1), 4.0),
            (-1.0, past(-1.0, 1), 0.13),
            // 16 floats of the first knot are one of the last
            (0.125, past(0.125, 16), 8.0),
            (1.0, 1.5, 4.0),
        ] {
            // `x` rises to 1 at `k` and falls to 0 at `b`; the mirrored net has it the other way.
            let narrow = k != 1.5;
            for (s, [from, to], sign) in [
                (closed(a, &[k], b), [a, b], 1.0),
                (closed(-b, &[-k], -a), [-a, -b], -1.0),
            ] {
                let (wide, short) = (-sign / (b - k), sign / (k - a));
                let (inward, outward) = if sign > 0.0 {
                    (Below, Above)
                } else {
                    (Above, Below)
                };
                let net = s.net().unwrap();
                let swapped = Surface::Nurbs(std::sync::Arc::new(net.swapped()));
                for (t, side, want) in [
                    (to, inward, wide),
                    (to, outward, if narrow { wide } else { short }),
                    (from, inward, wide),
                    (from, outward, short),
                ] {
                    let (x, at) = in_span(&s, u, t, side);
                    assert_eq!(in_span(&swapped, ParamAxis::V, t, side), (x, at));
                    let du = net.jet::<1>([x, 0.5], [at, Above]).unwrap();
                    let dv = swapped.net().unwrap().jet::<1>([0.5, x], [Above, at]);
                    for got in [du.get(1, 0).unwrap()[0], dv.unwrap().get(0, 1).unwrap()[0]] {
                        assert!(
                            (got - want).abs() <= 1e-12 * want.abs(),
                            "{a} {k} {b}: {t} {side}: {got} for {want}"
                        );
                    }
                }
            }
        }
    }

    /// The knots of a copy are gone over in blocks, each paid for before it, and knots that are one
    /// float there are one line, those at a block's edge too.
    #[test]
    fn a_copys_knots_are_gone_over_in_blocks() {
        let step = scx_num::fmath::powi(2.0, -33);
        let inner: Vec<f64> = (1..=20_000).map(|i| f64::from(i) * step).collect();
        let s = closed(0.0, &inner, 1.0);
        // near and with two knots on each float
        for at in [1.0, scx_num::fmath::powi(2.0, 20)] {
            let over = (at + 0.5 * step, at + 0.5);
            let mut want: Vec<f64> = inner.iter().map(|k| k + at).collect();
            want.retain(|&x| over.0 <= x);
            want.dedup();
            let run = |last: usize| {
                let mut calls = 0;
                let lines = cell_lines_paid(&s, Dir::U, over, &mut |_| {
                    calls += 1;
                    if calls == last { Err(()) } else { Ok(()) }
                });
                (lines, calls)
            };
            let (lines, calls) = run(usize::MAX);
            assert_eq!(lines.unwrap(), want);
            assert!(want.len() > 2 * POLL && calls >= want.len().div_ceil(POLL));
            assert_eq!(run(calls), (Err(()), calls));
            assert_eq!(run(calls - 1), (Err(()), calls - 1));
        }
    }

    /// Far out the quotient and the copy's start each round. Near `-2^51.8` two copies of a period
    /// of a few floats have the span to the last knot on one float, and no copy is told from the
    /// next there. Where they are told, the walk finds each lost span, and ends.
    #[test]
    fn a_lost_span_is_found_however_far_out_its_copy_is() {
        // `-0x1.2469ec9c0a5c6p+2`, `...c2p+2`, `...c1p+2`, and `-0x1.5cb7daad697c0p+4`.
        let at = |bits| f64::from_bits(bits);
        let (base, inner) = (at(0xc012_469e_c9c0_a5c6), at(0xc012_469e_c9c0_a5c2));
        let (last, x) = (at(0xc012_469e_c9c0_a5c1), at(0xc035_cb7d_aad6_97c0));
        let s = closed(base, &[inner], last);
        assert!(untold(&s, Dir::U, (x, x)));
        let s = closed(0.0, &[0.5, 0.5_f64.next_up()], 1.0);
        let far = 4_503_599_627_370_495.0; // 2^52 - 1
        for (lo, hi) in [(-far, 40.0 - far), (far - 40.0, far)] {
            assert!(!untold(&s, Dir::U, (lo, hi)));
            assert!(lost_spans(&s, Dir::U, (lo, hi), 1e-9).len() >= 40);
        }
    }

    /// Of a dense net over many of its copies a walk that is asked for the first lines ends with
    /// them, each a line of the full walk; asked for more than there are, it gives them all.
    #[test]
    fn a_walk_ends_with_the_lines_that_are_asked_for() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        const N: usize = 2048;
        // Every fourth inner knot twice.
        let inner = (1..N).flat_map(|i| vec![i as f64 / N as f64; if i % 4 == 0 { 2 } else { 1 }]);
        let u: Vec<f64> = [0.0; 3].into_iter().chain(inner).chain([1.0; 3]).collect();
        let n = u.len() - 3;
        let points = (0..n).flat_map(|i| {
            let x = if i == n - 1 {
                0.0
            } else {
                scx_num::fmath::sin(i as f64) * (i.min(1) as f64)
            };
            [0.0, 1.0].map(|z| [x, 0.0, z])
        });
        let net = Net::new(n, 2, points.collect()).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(KnotVector::new(2, u).unwrap(), v, net, None).unwrap();
        let s = Surface::Nurbs(std::sync::Arc::new(net.with_period(ParamAxis::U).unwrap()));
        for (lo, hi) in [(-7.3, 24.6), (0.1, 0.9), (3.0, 4.0), (5.2, 5.2), (1.0, 0.0)] {
            for which in [Lines::Inner, Lines::Breaks, Lines::Cells] {
                let all = net_lines(&s, Dir::U, (lo, hi), which, usize::MAX).unwrap();
                assert!(all.windows(2).all(|w| w[0] < w[1]));
                if hi - lo > 0.5 {
                    // Each step of a 2048th, and the cuts.
                    let steps = |x: f64| (x * N as f64).ceil();
                    let want = steps(hi) - (lo * N as f64).floor() - 1.0;
                    let ends = if which == Lines::Cells { 2.0 } else { 0.0 };
                    let on = lo.fract() == 0.0;
                    let want = want + if on { ends } else { 0.0 };
                    assert_eq!(all.len() as f64, want, "{lo} {hi} {which:?}");
                }
                for most in [0, 1, 64, 5000] {
                    let some = net_lines(&s, Dir::U, (lo, hi), which, most).unwrap();
                    assert!(some.iter().all(|x| all.contains(x)));
                    assert!(some.len() == all.len() || some.len() > most);
                    assert!(
                        some.len() <= all.len().min(most + 1 + 33),
                        "{} {most}",
                        some.len()
                    );
                }
            }
        }
    }

    /// Where a copy cannot be told from the next, by its number or by the float it starts at, and
    /// over too many periods, no list is given: an empty one would say that nothing is crossed.
    #[test]
    fn cuts_that_cannot_be_told_are_not_an_empty_list() {
        const M: f64 = 9_007_199_254_740_992.0;
        let cuts = |by: f64, lo: f64, hi: f64| cuts_within(1.0, [by, by + 1.0], (lo, hi));
        for far in [M / 2.0, M - 2.0, M, 4.0 * M] {
            for far in [far, -far] {
                assert_eq!(cuts(0.0, far, far + 1.0), None, "{far}");
            }
        }
        assert_eq!(cuts(0.0, M / 4.0 - 0.5, M / 4.0 + 0.5), Some(vec![M / 4.0]));
        // The net's own knots far out: few copies on, two starts are one float.
        let at = M - 8.0;
        assert_eq!(cuts(at, at - 1.0, at + 2.0), Some(vec![at, at + 1.0]));
        assert_eq!(cuts(at, at + 7.0, at + 10.0), None);
        for (lo, hi) in [(0.0, 64.0), (f64::NEG_INFINITY, 0.5), (0.5, f64::INFINITY)] {
            assert_eq!(cuts(0.0, lo, hi), None);
        }
        assert_eq!(cuts(0.0, 0.0, 63.5).unwrap().len(), 63);
    }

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

    /// A curve on a cylinder read through its chart: cubic waves about the line `u = 0` cross it no
    /// more often than counted, each knot counted as often as it stands (a sharp corner on the line
    /// is one crossing), at a moved parameter too, however its knots round there. A circle is
    /// counted by its turns, and on a sphere nothing is.
    #[test]
    fn a_curve_on_a_cylinder_is_counted_by_its_planes() {
        use scx_curve::{Chart, ChartKind, Circle, OnChart};
        use scx_num::extent1d::Extent1d;
        use scx_num::units::Length;
        use scx_nurbs::{KnotVector, NurbsCurve};
        use std::sync::Arc;
        let r = 10.0;
        let radius = Length::from_mm(r);
        let chart = |k| Chart::new(Frame::WORLD, Sense::Forward, k).unwrap();
        let on = |curve: Curve, kind, (lo, hi): (f64, f64), shift| {
            let (chart, over) = (chart(kind), Extent1d::new(lo, hi).unwrap());
            let ends = [lo, hi].map(|t| chart.inverse(curve.point(t)));
            let on = OnChart::new(curve, chart, over, ends).unwrap();
            Curve2::OnChart(Arc::new(on.reparametrized(shift).unwrap()))
        };
        let wall = ChartKind::Cylinder { radius };
        // Beside the wall by 1e-12 at most: `y` alone matters.
        let simple = (vec![1.0, 2.0], vec![1.0, -4.0, 4.0, -4.0, 4.0, -1.0]);
        let sharp = (
            vec![1.0, 1.0, 1.0, 2.0, 2.0],
            vec![1.0, -4.0, 4.0, 0.0, -4.0, 4.0, -4.0, 4.0, -1.0],
        );
        for (inner, ys) in [simple, sharp] {
            let knots = [&[0.0; 4][..], &inner, &[3.0; 4]].concat();
            let points = (0_u8..).zip(&ys).map(|(i, y)| [r, y * 1e-6, f64::from(i)]);
            let k = KnotVector::new(3, knots).unwrap();
            let wave = NurbsCurve::new(k, points.collect(), None).unwrap();
            let wave = Curve::Nurbs(Arc::new(wave));
            for (by, stretch) in [(0.0, 1.0), (0.3, 7.0), (1e6, 0.3), (-1e9, 1.0)] {
                let shift = ParamShift::try_affine(by, stretch).unwrap();
                let c = on(wave.clone(), wall, (0.0, 3.0), shift);
                // How often it is seen to cross over `[a, b]` of its own parameter, and the count.
                let read = |a: f64, b: f64| {
                    let [a, b] = [a, b].map(|t| shift.apply(t));
                    let at = |i: u16| c.point(a + (b - a) * f64::from(i) / 3000.0).x;
                    let sides: Vec<f64> = (0..=3000).map(at).filter(|&u| u != 0.0).collect();
                    let met = sides.windows(2).filter(|w| w[0] * w[1] < 0.0).count();
                    (met as f64, line_hits(&c, a, b))
                };
                let (met, all) = read(0.0, 3.0);
                assert_eq!(all, 3.0 * (inner.len() + 1) as f64);
                assert!(2.0 <= met && met <= all, "{met} of {all}");
                assert_eq!(read(0.1, 0.9).1, 3.0);
                // Up to a knot and from it: with it or without it, by how it rounds.
                for (lo, hi) in [(0.1, 1.0), (1.0, 2.0), (2.0, 2.9)] {
                    let (met, some) = read(lo, hi);
                    assert!(some >= 3.0 && met <= some && some <= all, "{met} of {some}");
                }
            }
        }
        let circle = Circle::new(Frame::WORLD, radius, Sense::Forward).unwrap();
        let c = on(circle.into(), wall, (0.0, 3.0), ParamShift::NONE);
        assert_eq!(line_hits(&c, 0.0, 3.0), 2.0);
        let ball = on(
            circle.into(),
            ChartKind::Sphere,
            (0.0, 3.0),
            ParamShift::NONE,
        );
        assert_eq!(line_hits(&ball, 0.0, 3.0), f64::INFINITY);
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

    /// PF11244: the walk over a net's short spans hears a stop, ends at a limit, and gives none where
    /// there are some on copies that cannot be told apart.
    #[test]
    fn the_short_spans_are_listed_to_a_limit() {
        use scx_nurbs_surface::{Net, NurbsSurface};
        let net = |pairs: u32| {
            let inner = (0..pairs).flat_map(|i| {
                let k = 0.4 + 0.2 * f64::from(i) / f64::from(pairs);
                [k, k.next_up()]
            });
            let knots = [0.0, 0.0].into_iter().chain(inner).chain([1.0, 1.0]);
            let u = KnotVector::new(1, knots.collect()).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let rows = 2 * pairs + 2;
            let x = |i: u32| if i == 0 || i + 1 == rows { 0.0 } else { 1.0 };
            let points = (0..rows).flat_map(|i| [[x(i), 0.0, 0.0], [x(i), 0.0, 1.0]]);
            let net = Net::new(rows as usize, 2, points.collect()).unwrap();
            let net = NurbsSurface::new(u, v, net, None).unwrap();
            Surface::Nurbs(std::sync::Arc::new(net.with_period(ParamAxis::U).unwrap()))
        };
        let s = net(5_000);
        let list = |over, most, last: u32| {
            let (mut asked, mut paid) = (0, 0);
            let all = short_spans(&s, Dir::U, over, 1e-13, most, |n| {
                asked += 1;
                paid += n;
                if asked == last { Err("stop") } else { Ok(()) }
            });
            (all, asked, paid)
        };
        let (all, asked, paid) = list((0.0, 30.0), usize::MAX, u32::MAX);
        assert_eq!(
            all,
            Ok(short_spans(&s, Dir::U, (0.0, 30.0), 1e-13, 150_000, |_| Ok::<_, ()>(())).unwrap())
        );
        assert_eq!(all.unwrap().unwrap().len(), 150_000);
        assert!(asked > 30, "{asked}");
        // Each window of the knots, and each span on each copy asked for.
        assert!(paid >= 10_000 + 150_000, "{paid}");
        // One place reached: its copies either side are missed, and paid for too.
        let (one, _, paid) = list((3.0, 3.1), usize::MAX, u32::MAX);
        assert_eq!(one, Ok(Some(Vec::new())));
        assert!(paid >= 10_000 + 5_000, "{paid}");
        assert_eq!(list((0.0, 30.0), 149_999, u32::MAX).0, Ok(None));
        for last in [1, 20] {
            let (all, asked, _) = list((0.0, 30.0), usize::MAX, last);
            assert_eq!((all, asked), (Err("stop"), last));
        }
        // Over more periods than are told one by one: none, but where there is no such span.
        assert_eq!(list((0.0, 100.0), usize::MAX, u32::MAX).0, Ok(None));
        // A refusal pays for what was looked at before it: the knots and copies up to the limit, or
        // up to the first span. A grant short of that ends it.
        for (over, most, least) in [((0.0, 30.0), 100, 100), ((0.0, 100.0), usize::MAX, 1)] {
            let (all, asked, paid) = list(over, most, u32::MAX);
            assert_eq!((all, asked), (Ok(None), 2));
            assert!((least..POLL).contains(&paid), "{paid}");
            let under = |grant: usize| {
                let mut left = grant;
                short_spans(&s, Dir::U, over, 1e-13, most, |n| {
                    left = left.checked_sub(n).ok_or("short")?;
                    Ok(())
                })
            };
            assert_eq!(under(paid), Ok(None));
            assert_eq!(under(paid - 1), Err("short"));
        }
        let long = short_spans(&s, Dir::U, (0.0, 100.0), 1e-17, 9, |_| Ok::<_, ()>(()));
        assert_eq!(long, Ok(Some(Vec::new())));
    }
}
