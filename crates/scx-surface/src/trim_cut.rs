// Written for solidcorex. Apache-2.0.
//! A net less the margin a face does not use, for a net that folds past the face. The pin's
//! `shrink_folded_faces` cuts at the box of the trim curves, snapped to a knot on either side of it;
//! [`cut_margin`] never cuts inside that box, and either changes nothing in it or says by how much.

use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Vec2;
use scx_nurbs_surface::bezier::restriction_error;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

/// How near the next knot a cut inside a span moves out onto it, and how far it stays from the knot
/// before it, as a part of the diagonal of the box kept: no sliver span. The pin's
/// (`face::p1::shrink_geometry`, "within a thousandth of the new domain's diagonal").
const SNAP: f64 = 1e-3;

/// Why [`cut_margin`] left a net whole.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MarginKept {
    /// The net closes in a direction, or an end of it is not clamped: no side to cut at.
    NoEnd,
    /// The net is a piece of another surface and read on that one's formula
    /// ([`NurbsSurface::as_piece_of`]): a cut would be read on its own, a rounding or more off.
    Piece,
    /// The part to keep reaches every end of the net, or stops too near one to be cut from it.
    NoRoom,
    /// The piece could not be made, or how far it lies from the net over the part to keep is not
    /// bounded. In a cut of the margin ([`cut_margin`]) a part that runs on past an end is bounded
    /// only where nothing there changes; [`run_on_past_sliver`] can bound a continuation it changed.
    Changed,
}

/// What [`cut_margin`] does with a side that has no place to cut at without a change to the part kept.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OtherSides {
    /// It stays whole.
    Whole,
    /// It is cut at the kept part's own end or, within a thousandth of the box's diagonal past
    /// it, at the next knot: never inside the part. That writes the spans of the part anew, and
    /// [`MarginCut::moved`] bounds by how much ([`restriction_error`]).
    Inside,
}

/// A net less margin of its own ([`cut_margin`]).
#[derive(Debug, Clone, PartialEq)]
pub struct MarginCut {
    /// The piece, on the net's own parameters.
    pub net: NurbsSurface<3>,
    /// How far at most (mm) a point of the piece lies from the net's at the same parameters, over
    /// the part kept: proved. Zero where every span kept is the net's own, bit for bit. It says nothing
    /// of a derivative taken from outside the part ([`cut_margin`]).
    pub moved: f64,
}

/// `n` without what of its margin can go, over a box that holds `keep`. A side of `keep` on or past
/// an end of the net keeps that end, and with it how the net runs on.
///
/// A span of a net of degree `p` reads `p` knots to either side of it. A cut puts `p + 1` knots at
/// its place and writes anew only the control points that read a knot past it, so the nearest place
/// that leaves a span alone is the `p`-th knot from it, repeats counted: the span's own end where
/// that has multiplicity `p`, and `p - 1` spans on where the knots are simple. `keep` ending at an
/// inner knot of less multiplicity keeps the span past it too, since a point there may be read
/// from either. Each side is cut there, where the net has such a place short of its end: then no point
/// over `keep` changes by a bit, nor what is proved of the net there. Derivatives stay too, but at a
/// side of `keep` that a cut stands on they are the ones from inside: the net may turn a corner at
/// that knot, and its far side is gone. A caller that reads both sides there must keep the next span.
///
/// `other` says what becomes of a side with no such place (one span across the net, or few).
///
/// # Errors
///
/// [`MarginKept`], the net as it was.
// perf: a side cut inside a span costs the Bezier pieces of both nets over the box, once
pub fn cut_margin(
    n: &NurbsSurface<3>,
    keep: Extent2d,
    other: OtherSides,
) -> Result<MarginCut, MarginKept> {
    cut(n, keep, other, false)
}

/// [`cut_margin`] with every side cut as [`OtherSides::Inside`] cuts one, also a side that has a place
/// where nothing changes: that place may be spans past the part, where the net need not be sound.
///
/// # Errors
///
/// [`MarginKept`], the net as it was.
// perf: as `cut_margin` with a side cut inside a span
pub fn cut_margin_at_part(n: &NurbsSurface<3>, keep: Extent2d) -> Result<MarginCut, MarginKept> {
    cut(n, keep, OtherSides::Inside, true)
}

/// `n` with a last span that is no more than a sliver of it given up, and the span before it run on by
/// its own polynomial to the net's own end: for a net that folds there and nowhere a cut of its margin
/// can take away, since `keep` ends on the sliver. Such a span comes of a surface cut a hair past one of
/// its knots (a rim's torus past the quarter of its tube); its control points stand closer together
/// than the fit's own accuracy, in any order. A side is asked where `keep` runs past the knot the
/// span starts at, and the span is no longer than a thousandth of the diagonal of `keep`, the length a
/// cut leaves no shorter span than.
///
/// The domain stays. [`MarginCut::moved`] is proved over all of it and over all of `keep`, which may
/// run past any end of the net: there each net goes on as its end piece's own polynomial, and the two
/// part faster than on the sliver. Both are continued over the box that holds the domain and `keep`
/// ([`NurbsSurface::extended_within`]) and compared there span by span ([`restriction_error`]); what
/// the two continuations lose to rounding is added.
///
/// # Errors
///
/// [`MarginKept`], the net as it was: [`MarginKept::NoRoom`] with no such side,
/// [`MarginKept::Changed`] also where a net cannot be continued over `keep` (a weight that is not
/// positive there) or how far the two part is not bounded.
// perf: for each such side a cut and a run-on; then, once, both nets continued and their Bezier pieces
pub fn run_on_past_sliver(n: &NurbsSurface<3>, keep: Extent2d) -> Result<MarginCut, MarginKept> {
    if !core::ptr::eq(n.formula(), n) {
        return Err(MarginKept::Piece);
    }
    let axes = [ParamAxis::U, ParamAxis::V];
    if axes
        .iter()
        .any(|&a| n.period(a).is_some() || !n.knot_vector(a).is_clamped())
    {
        return Err(MarginKept::NoEnd);
    }
    let long = SNAP * Vec2::new(keep.x_max() - keep.x_min(), keep.y_max() - keep.y_min()).length();
    let d = n.domain();
    let mut out: Option<NurbsSurface<3>> = None;
    for axis in axes {
        let (ends, held) = match axis {
            ParamAxis::U => (d.x_interval(), keep.x_interval()),
            ParamAxis::V => (d.y_interval(), keep.y_interval()),
        };
        let knots = n.knots(axis);
        let low = (knots.iter().copied().find(|&k| k > ends.min()))
            .filter(|&k| k < ends.max() && held.min() < k && k - ends.min() <= long);
        let high = (knots.iter().rev().copied().find(|&k| k < ends.max()))
            .filter(|&k| k > ends.min() && held.max() > k && ends.max() - k <= long);
        for (knot, [a, b]) in [
            low.map(|k| (k, [k, ends.max()])),
            high.map(|k| (k, [ends.min(), k])),
        ]
        .into_iter()
        .flatten()
        {
            // both ends of a net of two spans: the first taken away leaves no inner knot
            let from = out.as_ref().unwrap_or(n);
            if !from.knots(axis).contains(&knot) {
                continue;
            }
            let rest = match axis {
                ParamAxis::U => Extent2d::from_bounds(a, d.y_min(), b, d.y_max()),
                ParamAxis::V => Extent2d::from_bounds(d.x_min(), a, d.x_max(), b),
            };
            let made = rest.and_then(|rest| from.restrict(&rest).ok()?.extended(d).ok());
            out = Some(made.ok_or(MarginKept::Changed)?);
        }
    }
    let net = out.ok_or(MarginKept::NoRoom)?;
    let moved = apart(n, &net, d.union(keep)).ok_or(MarginKept::Changed)?;
    Ok(MarginCut { net, moved })
}

/// How far at most (mm) a point of `b` lies from `a`'s at the same parameters anywhere in `over`, a box
/// that holds the one domain both have: past its ends each goes on as its end piece's polynomial.
/// `None` where that is not bounded ([`restriction_error`], [`NurbsSurface::extended_within`]).
fn apart(a: &NurbsSurface<3>, b: &NurbsSurface<3>, over: Extent2d) -> Option<f64> {
    let ((a, off_a), (b, off_b)) = (a.extended_within(over).ok()?, b.extended_within(over).ok()?);
    let between = restriction_error(&a, &over, &b)?;
    // three bounds that are not negative, each sum rounded up
    let moved = ((between + off_a?).next_up() + off_b?).next_up();
    moved.is_finite().then_some(moved)
}

/// [`cut_margin`], or [`cut_margin_at_part`] for `every` side.
fn cut(
    n: &NurbsSurface<3>,
    keep: Extent2d,
    other: OtherSides,
    every: bool,
) -> Result<MarginCut, MarginKept> {
    if !core::ptr::eq(n.formula(), n) {
        return Err(MarginKept::Piece);
    }
    let axes = [ParamAxis::U, ParamAxis::V];
    if axes
        .iter()
        .any(|&a| n.period(a).is_some() || !n.knot_vector(a).is_clamped())
    {
        return Err(MarginKept::NoEnd);
    }
    let snap = SNAP * Vec2::new(keep.x_max() - keep.x_min(), keep.y_max() - keep.y_min()).length();
    let inside = (other == OtherSides::Inside).then_some(snap);
    let run = |axis, lo, hi| {
        Run::of(
            n.knots(axis),
            n.knot_vector(axis).degree(),
            [lo, hi],
            (inside, every),
        )
    };
    let u = run(ParamAxis::U, keep.x_min(), keep.x_max()).ok_or(MarginKept::Changed)?;
    let v = run(ParamAxis::V, keep.y_min(), keep.y_max()).ok_or(MarginKept::Changed)?;
    if u.whole && v.whole {
        return Err(MarginKept::NoRoom);
    }
    let window =
        Extent2d::from_bounds(u.at[0], v.at[0], u.at[1], v.at[1]).ok_or(MarginKept::Changed)?;
    let net = n.restrict(&window).map_err(|_| MarginKept::Changed)?;
    if let (Some(u), Some(v)) = (&u.read, &v.read) {
        let same = u.same_knots(n.knots(ParamAxis::U), net.knots(ParamAxis::U))
            && v.same_knots(n.knots(ParamAxis::V), net.knots(ParamAxis::V))
            // a rational net is its homogeneous points; the others are their rounded quotients
            && match (
                (n.weights(), n.weighted_points()),
                (net.weights(), net.weighted_points()),
            ) {
                ((None, None), (None, None)) => same_net(n.points(), net.points(), u, v),
                ((Some(a), Some(p)), (Some(b), Some(q))) => {
                    same_net(a, b, u, v) && same_net(p, q, u, v)
                }
                _ => false,
            };
        return if same {
            Ok(MarginCut { net, moved: 0.0 })
        } else {
            Err(MarginKept::Changed)
        };
    }
    let held = window.x_min() <= keep.x_min()
        && window.y_min() <= keep.y_min()
        && keep.x_max() <= window.x_max()
        && keep.y_max() <= window.y_max();
    let moved = held
        .then(|| restriction_error(n, &window, &net))
        .flatten()
        .ok_or(MarginKept::Changed)?;
    Ok(MarginCut { net, moved })
}

/// One direction of a cut ([`cut_margin`]).
struct Run {
    /// Where the piece ends.
    at: [f64; 2],
    /// Neither end is a cut.
    whole: bool,
    /// What the spans that meet the part to keep read, where no cut writes any of it.
    read: Option<Read>,
}

/// The knots and control points some spans of one direction read.
struct Read {
    /// The knots.
    knots: core::ops::Range<usize>,
    /// The control points.
    points: core::ops::Range<usize>,
    /// How many knots, and so control points, the piece has fewer before them.
    dropped: usize,
}

impl Run {
    /// Of the clamped `knots` of degree `p`, for the part `lo..=hi`, with the snap of a cut inside
    /// a span where one may be made, and whether it is made where another could be. `None` for a
    /// list too short.
    fn of(
        knots: &[f64],
        p: usize,
        [lo, hi]: [f64; 2],
        (inside, every): (Option<f64>, bool),
    ) -> Option<Self> {
        let (&a, &b) = (knots.first()?, knots.last()?);
        let below = |t: f64| knots.partition_point(|&k| k < t);
        let to = |t: f64| knots.partition_point(|&k| k <= t);
        // the outermost knot read on each side, and its place
        let low = if lo <= a {
            None
        } else {
            let (from, end) = (below(lo), to(lo));
            let first = if end - from >= p { end } else { from }.checked_sub(p)?;
            Some((first, *knots.get(first)?))
        };
        let high = if hi >= b {
            None
        } else {
            let (from, end) = (below(hi), to(hi));
            let last = if end - from >= p { from } else { end }
                .checked_add(p)?
                .checked_sub(1)?;
            Some((last, *knots.get(last)?))
        };
        // a cut inside a span: clear of the knot before it, on the knot past it where that is near
        let inner_low = |t: f64, snap: f64| {
            let t = knots.get(to(t)).map_or(t, |&k| t.min(k - snap));
            let k = knots.get(to(t).checked_sub(1)?).copied()?;
            Some(if t - k <= snap { k } else { t })
        };
        let inner_high = |t: f64, snap: f64| {
            let t = knots
                .get(below(t).checked_sub(1)?)
                .map_or(t, |&k| t.max(k + snap));
            let k = knots.get(below(t)).copied()?;
            Some(if k - t <= snap { k } else { t })
        };
        let (mut read, mut at) = (true, [a, b]);
        let [from, up] = &mut at;
        if let Some((_, t)) = low {
            *from = match inside {
                _ if t > a && !every => t,
                None => a,
                Some(snap) => inner_low(lo, snap)?,
            };
            read &= (t > a && !every) || *from <= a;
        }
        if let Some((_, t)) = high {
            *up = match inside {
                _ if t < b && !every => t,
                None => b,
                Some(snap) => inner_high(hi, snap)?,
            };
            read &= (t < b && !every) || *up >= b;
        }
        let (low, high) = (low.filter(|&(_, t)| t > a), high.filter(|&(_, t)| t < b));
        let count = knots.len().checked_sub(p + 1)?;
        let read = if read {
            Some(Read {
                knots: low.map_or(0, |(i, _)| i)..high.map_or(knots.len(), |(i, _)| i + 1),
                points: low.map_or(0, |(i, _)| i.saturating_sub(1))
                    ..high.map_or(count, |(i, _)| (i + 1).saturating_sub(p)),
                // the piece keeps `p + 1` knots at a cut, the last of them the net's last there
                dropped: low.map_or(Some(0), |(_, t)| to(t).checked_sub(p + 1))?,
            })
        } else {
            None
        };
        Some(Self {
            whole: at == [a, b],
            at,
            read,
        })
    }
}

impl Read {
    /// Whether the knots read of `from` are the piece's own.
    fn same_knots(&self, from: &[f64], piece: &[f64]) -> bool {
        let moved = shifted(&self.knots, self.dropped);
        let (a, b) = (
            from.get(self.knots.clone()),
            moved.and_then(|r| piece.get(r)),
        );
        a.is_some() && a == b
    }
}

/// `range` less `by`; `None` where it would start before the first.
fn shifted(range: &core::ops::Range<usize>, by: usize) -> Option<core::ops::Range<usize>> {
    Some(range.start.checked_sub(by)?..range.end.checked_sub(by)?)
}

/// Whether the rows `u` and columns `v` of `from` are those of `piece`.
fn same_net<P: Copy + PartialEq>(from: &Net<P>, piece: &Net<P>, u: &Read, v: &Read) -> bool {
    let (Some(rows), Some(cols)) = (shifted(&u.points, u.dropped), shifted(&v.points, v.dropped))
    else {
        return false;
    };
    rows.end <= piece.nrows()
        && u.points.end <= from.nrows()
        && from
            .rows()
            .skip(u.points.start)
            .take(u.points.len())
            .zip(piece.rows().skip(rows.start))
            .all(|(a, b)| {
                let (a, b) = (a.get(v.points.clone()), b.get(cols.clone()));
                a.is_some() && a == b
            })
}
