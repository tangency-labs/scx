// Written for solidcorex. Apache-2.0.
//! The balls' progress over a span whose feet come near interior knot lines of their NURBS
//! supports ([`progress_across`], row PF6407).

use scx_num::interval::Ivl;
use scx_nurbs::Approach;
use scx_nurbs_surface::{CopySpan, NurbsSurface, ParamAxis};

use super::super::{Blend, Support, breaks, station};
use super::{Lines, OFF_LINES, Over, progress_on};
use crate::Surface;

/// [`super::progress_over`] over the span `[a, b]` whose feet come near the interior knot lines
/// `first` of their NURBS supports ([`lines_met`]), `x` the feet at its middle station (row
/// PF6407: a half-cylinder's wall as its NURBS twin has a knot line down its middle, where no
/// box about a station lies in one piece however short the span).
///
/// Each piece is a polynomial read on past the line ([`station::homes_on`]). A coordinate's
/// line is crossed where some piece's feet, enclosed over the span, hold the knot itself: no
/// margin excuses a piece. The span is proved on every piece the crossed lines part, over the
/// whole span, and the pieces are proved to pass the ball on:
///
/// - Either side of a crossed line the wall has the same oriented unit normals all along it
///   ([`normals_meet`]), so the two pieces' station equations agree there, and together they
///   are one continuous system.
/// - That system has at most one root in the box that holds every piece's feet
///   ([`station::one_root`]), for each `t`. The two pieces' own roots then cannot both stand past
///   the line: on the segment between them the system would come back to its value. So
///   at every station one piece holds its own root, on its own side of the line, and the ball
///   follows it over the line. (Two lines are crossed one after the other: the pieces joined
///   over the first are one continuous system on each side of the second.)
/// - The section goes forward on both sides ([`progress_on`]) and does not jump between: the
///   ball is one there, and the centres' tangent, which fixes the touch circle's plane, is
///   given by the normals, the radius's rate and the station's plane. A chord's width gives the
///   radius by the normals, so its rate jumps with the wall's curvature: undecided where that
///   may jump.
///
/// The wall is the corrected one ([`super::super::corrected`]) at every one of these steps, and
/// its ball stands within `tol` of the stored wall's ([`station::beside`]).
///
/// `None` where a part is not proved: a crease, however small, is not crossed. Nothing here is
/// sampled.
pub(super) fn progress_across(
    blend: &Blend,
    [a, b]: [f64; 2],
    x: [f64; 4],
    first: Lines,
    tol: f64,
) -> Option<Proved> {
    let mid = 0.5 * (a + b);
    let ts = Ivl::new(a, b);
    let width = matches!(
        station::size_at(blend.size(), ts),
        station::SizeAt::Width(_)
    );
    let mut pieces: Vec<Branch> = Vec::new();
    let mut least = f64::INFINITY;
    let mut waiting = vec![first];
    let mut crossed = [false; 4];
    // at most one piece per choice of side, sixteen
    while let Some(lines) = waiting.pop() {
        if pieces.iter().any(|(l, ..)| *l == lines) {
            continue;
        }
        let x = station::point_root_on(blend, mid, Approach::Above, x, lines)?;
        let ov = station::over_met_on(blend, ts, Approach::Above, x, lines).ok()?;
        least = least.min(progress_on(blend, ts, x, lines, &ov)?);
        for (q, ((line, foot), crossed)) in
            (lines.iter().flatten().zip(ov.root).zip(&mut crossed)).enumerate()
        {
            let off = |k: f64| breaks::slip(blend, q, k);
            *crossed |= match *line {
                Some((Approach::Below, k)) => foot.hi >= k - off(k),
                Some((Approach::Above, k)) => foot.lo <= k + off(k),
                None => false,
            };
        }
        if station::beside(blend, ts, Approach::Above, x, lines, &ov)? > tol {
            return None;
        }
        pieces.push((lines, x, ov));
        // every piece the lines crossed so far part
        for (lines, ..) in &pieces {
            waiting.extend(
                (0..4)
                    .filter(|&q| crossed.get(q) == Some(&true))
                    .filter_map(|q| beyond(*lines, q)),
            );
        }
        waiting.retain(|w| !pieces.iter().any(|(l, ..)| l == w));
    }
    if pieces.len() > 1 {
        for (lines, ..) in &pieces {
            for q in (0..4).filter(|&q| crossed.get(q) == Some(&true)) {
                if !passes(blend, *lines, q, width)? {
                    return None;
                }
            }
        }
        let on: Vec<_> = pieces.iter().map(|(l, x, ov)| (*l, *x, ov.root)).collect();
        if !station::one_root(blend, ts, &on) {
            return None;
        }
    }
    least.is_finite().then_some(Proved { least, mid, pieces })
}

/// `lines` with the unknown `q` read on the other side of its line; `None` where it has none.
fn beyond(mut lines: Lines, q: usize) -> Option<Lines> {
    let (side, _) = lines.get_mut(q / 2)?.get_mut(q % 2)?.as_mut()?;
    *side = match *side {
        Approach::Below => Approach::Above,
        Approach::Above => Approach::Below,
    };
    Some(lines)
}

/// Whether the wall's oriented normals are proved to meet over the line unknown `q` crosses, one of
/// `lines` ([`normals_meet`]), and by a chord's `width` its
/// curvature too.
fn passes(blend: &Blend, lines: Lines, q: usize, width: bool) -> Option<bool> {
    let (s, c) = (q / 2, q % 2);
    let support = blend.supports().get(s)?;
    let Surface::Nurbs(n) = support.surface() else {
        return None;
    };
    let (_, k) = (*lines.get(s)?.get(c)?)?;
    let axis = if c == 0 { ParamAxis::U } else { ParamAxis::V };
    if width && times_at(n, axis, k).saturating_add(1) >= n.knot_vector(axis).degree() {
        return Some(false);
    }
    Some(normals_meet(support, n, axis, k))
}

/// The feet of a span on one piece of each support: the lines read past, Newton's feet at the
/// span's middle, and the box they are proved in over the span.
pub(super) type Branch = (Lines, [f64; 4], Over);

/// A span proved ([`super::progress_over`]).
pub(super) struct Proved {
    /// A lower bound on its progress.
    pub(super) least: f64,
    /// Its middle station, the one its feet are Newton's at.
    pub(super) mid: f64,
    /// Every piece its feet may stand on.
    pub(super) pieces: Vec<Branch>,
}

/// Whether the spans `before` and `after` that meet at `t` are proved to follow the same balls
/// there. Each is proved about its own middle station, and at a hollow bend two balls stand at
/// one station, one on each wall: proved apart, the spans would clear a round whose ball jumps
/// from one to the other (row PF6407). So the feet at `t` on each piece `before` may stand on
/// are enclosed, and lie in a box of `after` whose root is alone on the same pieces.
///
/// At a knot of the spine the two spans' stations read two pieces of it, so their equations
/// differ by the spine's rounding or its turn: the feet read from above are enclosed too, they
/// are the ones that lie in `after`'s box, and the ball moves from the one feet to the other by
/// at most `tol`. So does the circle the ball touches the round on: where the spine's curvature
/// jumps the station's plane starts to turn, and the centre's tangent, square to the circle,
/// jumps with it though feet and centre stay (row PF6966). Past `tol` the two sides' rounds
/// leave a gap on the ball or run through each other, and the join is not one round. Elsewhere
/// the equations are one, the law being one polynomial.
pub(super) fn one_branch(blend: &Blend, t: f64, before: &Proved, after: &Proved, tol: f64) -> bool {
    let turns = breaks::at_spine_knot(blend.spine(), t) && !station::reads_alike(blend, t);
    // perf: away from every knot line, on one reading of the spine, the feet at `t` need no
    // Newton of their own: one value of the system between the two spans' feet and the
    // Jacobian already enclosed over the span before bound them (row PF6407)
    if let ([(l, x, ov)], [(m, y, o)]) = (before.pieces.as_slice(), after.pieces.as_slice())
        && !turns
        && *l == OFF_LINES
        && *m == OFF_LINES
    {
        let part = (t - before.mid) / (after.mid - before.mid);
        let near = core::array::from_fn(|i| match (x.get(i), y.get(i)) {
            (Some(a), Some(b)) => a + (b - a) * part,
            _ => f64::NAN,
        });
        return spans_of(blend, *x, *l) == spans_of(blend, *y, *m)
            && station::root_by(blend, t, *x, ov, near)
                .is_some_and(|feet| breaks::within(feet, o.region));
    }
    let mut met = false;
    for (lines, x, ov) in &before.pieces {
        let feet = || -> Option<([f64; 4], [Ivl; 4])> {
            let x = station::point_root_on(blend, t, Approach::Below, *x, *lines)?;
            let root = station::over_point(blend, t, Approach::Below, x, *lines)?.root;
            breaks::within(root, ov.region).then_some((x, root))
        };
        let Some((below, feet)) = feet() else {
            return false;
        };
        if past_line(blend, *lines, &feet) {
            continue;
        }
        met = true;
        // the same feet as the span after reads them
        let feet = if turns {
            let above = || -> Option<[Ivl; 4]> {
                let x = station::point_root_on(blend, t, Approach::Above, below, *lines)?;
                let root = station::over_point(blend, t, Approach::Above, x, *lines)?.root;
                let moved = station::moved_between(blend, Ivl::from(t), x, *lines, [feet, root])?;
                let turned = super::circle_turned(blend, t, [below, x], *lines)?;
                (moved <= tol && turned <= tol).then_some(root)
            };
            let Some(above) = above() else {
                return false;
            };
            above
        } else {
            feet
        };
        let on = spans_of(blend, *x, *lines);
        let same =
            |(l, y, o): &Branch| spans_of(blend, *y, *l) == on && breaks::within(feet, o.region);
        if !after.pieces.iter().any(same) {
            return false;
        }
    }
    met
}

/// Whether the feet at `t`, an end of the span `span`, are proved to lie in the box `y`: on every
/// piece of the span they may stand on, of which there has to be one. Membership only: the box
/// may hold other feet at `t` too, and says nothing of the run past it.
pub(super) fn feet_within(blend: &Blend, t: f64, span: &Proved, y: [Ivl; 4]) -> bool {
    let mut met = false;
    for (lines, x, ov) in &span.pieces {
        let feet = || -> Option<[Ivl; 4]> {
            let x = station::point_root_on(blend, t, Approach::Above, *x, *lines)?;
            let root = station::over_point(blend, t, Approach::Above, x, *lines)?.root;
            breaks::within(root, ov.region).then_some(root)
        };
        let Some(feet) = feet() else {
            return false;
        };
        if past_line(blend, *lines, &feet) {
            continue;
        }
        met = true;
        if !breaks::within(feet, y) {
            return false;
        }
    }
    met
}

/// Whether one of the feet `feet` is proved past its piece's line, so that it stands on the
/// next piece.
fn past_line(blend: &Blend, lines: Lines, feet: &[Ivl; 4]) -> bool {
    (lines.iter().flatten().zip(feet).enumerate()).any(|(q, (line, foot))| match line {
        Some((Approach::Below, k)) => foot.lo > *k + breaks::slip(blend, q, *k),
        Some((Approach::Above, k)) => foot.hi < *k - breaks::slip(blend, q, *k),
        None => false,
    })
}

/// The knot spans, with the copy each is on, of the pieces the feet `x` on `lines` are read on, by
/// unknown; `None` for an
/// analytic support's.
fn spans_of(blend: &Blend, x: [f64; 4], lines: Lines) -> [Option<CopySpan>; 4] {
    let [a, b] = station::homes_on(x, lines);
    let [s, t] = blend.supports();
    let of = |s: &Surface, axis: ParamAxis, at: f64, side: Approach| match s {
        Surface::Nurbs(n) => n.copy_span(axis, at, side),
        _ => None,
    };
    [
        of(s.surface(), ParamAxis::U, a.at.x, a.sides[0]),
        of(s.surface(), ParamAxis::V, a.at.y, a.sides[1]),
        of(t.surface(), ParamAxis::U, b.at.x, b.sides[0]),
        of(t.surface(), ParamAxis::V, b.at.y, b.sides[1]),
    ]
}

/// The knot line each foot's coordinate may cross over a span whose first, middle and last
/// stations' feet are `at`, each on the side the middle one stands on; `None` where one
/// coordinate's feet reach two.
pub(super) fn lines_met(blend: &Blend, at: [[f64; 4]; 3]) -> Option<Lines> {
    let mut first = OFF_LINES;
    for (s, (support, sides)) in blend.supports().iter().zip(&mut first).enumerate() {
        let Surface::Nurbs(n) = support.surface() else {
            continue;
        };
        for ((c, axis), side) in [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .enumerate()
            .zip(sides)
        {
            let q = 2 * s + c;
            let [p0, pm, p1] = at.map(|x| x.get(q).copied().unwrap_or(f64::NAN));
            let (lo, hi) = (p0.min(p1).min(pm), p0.max(p1).max(pm));
            // twice the margin at the reach's ends holds the margin of every knot by them
            let (from, to) = (
                lo - 2.0 * station::on_knot(lo),
                hi + 2.0 * station::on_knot(hi),
            );
            // how far each line near the feet stands from their reach, nought within it
            if breaks::holds_cuts(n, axis, from, to) {
                return None;
            }
            let mut near: Vec<(f64, f64)> = breaks::knots(n, axis, from, to)?
                .map(|k| ((lo - k).max(k - hi).max(0.0), k))
                .filter(|&(off, k)| off <= station::on_knot(k))
                .collect();
            near.sort_by(|p, q| p.0.total_cmp(&q.0));
            match near.as_slice() {
                [(_, _), (off, _), ..] if *off == 0.0 => return None,
                [(_, k), ..] => {
                    let from = if pm < *k {
                        Approach::Below
                    } else {
                        Approach::Above
                    };
                    *side = Some((from, *k));
                }
                [] => {}
            }
        }
    }
    Some(first)
}

/// How often the knot of the line `k` of `axis` is repeated, on whichever copy the line is: nought
/// at no line, and the most there is where the lines cannot be told.
fn times_at(n: &NurbsSurface<3>, axis: ParamAxis, k: f64) -> usize {
    match n.copies_met(axis, k, k) {
        None if n.period(axis).is_some() => usize::MAX,
        _ => breaks::line_at(n, axis, k).map_or(0, |l| l.times),
    }
}

/// Whether the pieces of the support `s`, the net `n`, either side of the knot `k` of `axis` have
/// the same oriented unit normal all along the line.
///
/// By construction, where the knot is repeated less often than the degree: the homogeneous
/// rows join `C1` there. At one repeated the degree's times the pieces share the row of points
/// on the line and nothing more, and the normals are the same on the corrected wall every proof
/// reads, where it is smooth there ([`super::super::corrected::Corrected::passes`]).
fn normals_meet(s: &Support, n: &NurbsSurface<3>, axis: ParamAxis, k: f64) -> bool {
    times_at(n, axis, k) < n.knot_vector(axis).degree()
        || breaks::line_at(n, axis, k)
            .zip(s.corrected())
            .is_some_and(|(l, c)| c.passes(axis, l.own))
}
