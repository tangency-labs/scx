// Written for solidcorex. Apache-2.0.
//! A face's surface along a pcurve with no step at a cut (row `PF9421`), for the bounds that carry
//! a distance along an image by its tangent ([`super::gap_by`], [`super::images_apart`] and the
//! tangent the linked bands follow).
//!
//! A net with a period closes at its cut only to within the scale its period was shown at
//! ([`NurbsSurface::cut_gap`]), and a point at the cut or past it is read on the net's other end. An
//! image that meets the cut steps there by up to that gap. No partial counts the step, so a mean
//! value bound over the cut leaves it out: at 1e6 mm from the origin a net's ends may stand 5e-6
//! apart, and an image that crossed them in its last hundredth of a micron read 1e-8 off its edge.
//!
//! So the image is followed on the net's copies laid end to end as one net
//! ([`NurbsSurface::repeated`]), which has no step, and every point of it is within a stated gap of
//! the face's own, which the bound takes besides. That holds however often the pcurve goes over the
//! cut, or runs along it. A pcurve that meets no cut is read on the surface itself.
//!
//! That pays for the image alone. A band goes from the image into the face by the partial across,
//! which counts no step either: a band that one measured side made possible holds what its strip may
//! step by ([`over_cuts`]) as it holds a procedural net's pad, in its depth and in its link.
//!
//! Both gaps are known over the other parameter's domain. Past an open end of that the two rows part
//! further as they run on: by a factor from the last span's length ([`grown`]), or on a net with
//! weights by no more than each runs on by ([`run_on`]).

use std::borrow::Cow;
use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Definition;
use scx_surface::Surface;

/// The surface an image is followed on, and how far the face's own point may be from its point at
/// the same parameters, in mm.
pub(super) struct Unrolled<'a> {
    pub(super) surface: Cow<'a, Surface>,
    pub(super) step: f64,
}

/// The most numbers a net laid out over its copies may hold, points, weights and weighted points
/// together (32 MB): past it an image is not measured, and its side keeps the accuracy it had. A
/// limit on work, stated before any of it.
const MOST: usize = 1 << 22;

/// The numbers laid out for one unit of the budget: about the work of a measured piece.
const A_UNIT: usize = 1 << 12;

/// `s` along `p` over `[t0, t1]`; `None` where a cut `p` may meet has no bound: a net's
/// ([`NurbsSurface::repeated`]), or a definition's own, which states none. `None` too where the
/// copies `p` runs over make more than [`MOST`] numbers, before any is laid, or where `tick`, asked
/// for a unit for every [`A_UNIT`] of them first, gives none.
pub(super) fn unrolled<'a>(
    s: &'a Surface,
    p: &Curve2,
    (t0, t1): (f64, f64),
    mut tick: impl FnMut() -> Option<()>,
) -> Option<Unrolled<'a>> {
    let at = p.enclose_over(t0, t1);
    let (net, copies) = met(s, at)?;
    let Some(net) = net.filter(|_| copies.into_iter().any(over)) else {
        return Some(Unrolled {
            surface: Cow::Borrowed(s),
            step: 0.0,
        });
    };
    // perf: the net's rows once for each copy, only where a pcurve may meet a cut.
    for _ in 0..laid_numbers(net, copies)?.div_ceil(A_UNIT) {
        tick()?;
    }
    let mut laid: Option<NurbsSurface<3>> = None;
    let mut step = 0.0;
    for (axis, c) in [ParamAxis::U, ParamAxis::V].into_iter().zip(copies) {
        if !over(c) {
            continue;
        }
        let r = laid.as_ref().unwrap_or(net).repeated(axis, c.0..=c.1)?;
        if r.gap != 0.0 {
            step = (Ivl::from(step) + Ivl::from(r.gap)).hi;
        }
        laid = Some(r.surface);
    }
    let laid = Surface::Nurbs(Arc::new(laid?));
    if step != 0.0 {
        // The stated gap holds over the other parameter's domain; past an open end both run on.
        let on = hull_of(p, (t0, t1)).unwrap_or(at);
        step = match grown(s, copies, on) {
            Some(by) => (Ivl::from(step) * Ivl::from(by)).hi,
            None => {
                let mut sum = Ivl::from(step);
                for of in [s, &laid] {
                    sum = sum + Ivl::from(run_on(of, net, copies, at, on, &mut tick)?);
                }
                sum.hi
            }
        };
        if !step.is_finite() {
            return None;
        }
    }
    Some(Unrolled {
        surface: Cow::Owned(laid),
        step,
    })
}

/// The hull of `p` over [`HULL_PIECES`] equal pieces of `[t0, t1]`: a pcurve that ends on an open end
/// of a net is known to stay by it far closer than its enclosure in one piece tells.
fn hull_of(p: &Curve2, (t0, t1): (f64, f64)) -> Option<Point2<Ivl>> {
    let cut = |k: u32| {
        if k == HULL_PIECES {
            t1
        } else {
            t0 + (t1 - t0) * (f64::from(k) / f64::from(HULL_PIECES))
        }
    };
    (0..HULL_PIECES)
        .map(|k| p.enclose_over(cut(k), cut(k + 1)))
        .reduce(|a, b| Point2::new(a.x.hull(b.x), a.y.hull(b.y)))
}

/// The pieces [`hull_of`] reads a pcurve in, a reading each.
const HULL_PIECES: u32 = 16;

/// How many times the gap at a cut of the net `s` may be over the parameters `on` across, those past
/// an open end included; one inside the domain. `None` on a net with weights, and on a definition,
/// whose own points past the end need not be its net's ([`run_on`] then).
///
/// The two sides of the cut are apart by a spline across whose control points are no longer than the
/// gap: the difference of the end rows, or of the net's rows on knots along that rounding moved. Past
/// an end it is its end piece carried on. Each of de Boor's `p` steps there takes `(1 - a) x + a y`
/// with `a` a ratio over a stretch of knots that holds the end's span, `h` long, so at `d` past the
/// end no step makes the points longer than `|1 - a| + |a| <= 1 + 2 d / h` times.
fn grown(s: &Surface, copies: [Copies; 2], on: Point2<Ivl>) -> Option<f64> {
    let Surface::Nurbs(net) = s else {
        return None;
    };
    if net.weights().is_some() {
        return None;
    }
    let one = Ivl::from(1.0);
    let mut most = 1.0_f64;
    // each axis across the cut of the copies beside it
    for ((axis, c), x) in [ParamAxis::V, ParamAxis::U]
        .into_iter()
        .zip(copies)
        .zip([on.y, on.x])
    {
        if !over(c) || net.period(axis).is_some() {
            continue;
        }
        let kv = net.knot_vector(axis);
        // the proof's stretches end on the end itself
        if !kv.is_clamped() {
            return None;
        }
        let (a, b) = kv.ends();
        let inside = |t: &&f64| **t > a && **t < b;
        let first = kv.knots().iter().find(inside).copied().unwrap_or(b);
        let last = kv.knots().iter().rev().find(inside).copied().unwrap_or(a);
        for (way, span) in [
            (
                Ivl::from(a) - Ivl::from(x.lo),
                Ivl::from(first) - Ivl::from(a),
            ),
            (
                Ivl::from(x.hi) - Ivl::from(b),
                Ivl::from(b) - Ivl::from(last),
            ),
        ] {
            if way.hi <= 0.0 {
                continue;
            }
            let step = one + Ivl::from(2.0) * Ivl::from(way.hi) / span;
            let by = (0..kv.degree()).fold(one, |by, _| by * step);
            most = most.max(by.hi);
        }
    }
    most.is_finite().then_some(most)
}

/// The most, in mm, that a point of `of` at parameters of `on` past an open end of `net` is from the
/// point of `of` on that end at the same parameter along the cut: its speed across over the way there.
///
/// The gap at a cut is known between the two end rows over the other parameter's domain. Past an
/// open end of that the rows part further. Where [`grown`] does not say by how much, a step there is no more than the gap at the end and this on either side of it. A direction that repeats has no
/// such end, and one of rounding size costs as little. `at` is the box asked along the cut; `None`
/// where the speed is not known, or `tick` gives no unit.
fn run_on(
    of: &Surface,
    net: &NurbsSurface<3>,
    copies: [Copies; 2],
    at: Point2<Ivl>,
    on: Point2<Ivl>,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<f64> {
    let mut most = 0.0_f64;
    for (axis, c) in [ParamAxis::U, ParamAxis::V].into_iter().zip(copies) {
        let across = axis.opposite();
        if !over(c) || net.period(across).is_some() {
            continue;
        }
        let (a, b) = net.knot_vector(across).ends();
        let (cut, x) = match axis {
            ParamAxis::U => (at.x, on.y),
            ParamAxis::V => (at.y, on.x),
        };
        // both sides of a cut the range only comes to
        let by = 4.0 * f64::EPSILON * (cut.mag() + net.period(axis).unwrap_or(0.0));
        for (lo, hi) in [(x.lo, a), (b, x.hi)] {
            if hi <= lo {
                continue;
            }
            // perf: one speed reading for a pcurve or a strip past an open end, over a cut only.
            tick()?;
            let (from, to) = (cut.lo - by, cut.hi + by);
            let (uv, k) = match axis {
                ParamAxis::U => (Extent2d::from_bounds(from, lo, to, hi)?, 1),
                ParamAxis::V => (Extent2d::from_bounds(lo, from, hi, to)?, 0),
            };
            let speed = *super::speeds(of, uv)?.get(k)?;
            most = most.max((Ivl::from(speed) * (Ivl::from(hi) - Ivl::from(lo))).hi);
        }
    }
    most.is_finite().then_some(most)
}

/// The most, in mm, that the points of `s` step by at cuts on a way in the box `uv`, which no partial
/// counts: nought where the box meets no cut, `None` where it may meet one with no bound.
///
/// A band's way from the image to a point of its strip is a straight run along the pcurve's side or
/// piece and one across. A straight run goes over each cut once at most, and there the surface steps
/// from one end row of the net to the other at one parameter across, by no more than
/// [`NurbsSurface::cut_gap`]: so twice that for every cut in the box, and where the box runs past an
/// open end across, what the rows part by there ([`grown`], [`run_on`]). `tick` is asked for a
/// unit for every [`A_UNIT`] numbers of the two end rows before they are read; `None` where it gives
/// none.
pub(super) fn over_cuts(
    s: &Surface,
    uv: Extent2d,
    mut tick: impl FnMut() -> Option<()>,
) -> Option<f64> {
    let at = Point2::new(
        Ivl::new(uv.x_min(), uv.x_max()),
        Ivl::new(uv.y_min(), uv.y_max()),
    );
    let (net, copies) = met(s, at)?;
    let mut sum = 0.0;
    for (axis, c) in [ParamAxis::U, ParamAxis::V].into_iter().zip(copies) {
        if !over(c) {
            continue;
        }
        let net = net?;
        for _ in 0..row_numbers(net, axis).div_ceil(A_UNIT) {
            tick()?;
        }
        let gap = net.cut_gap(axis)?;
        if gap != 0.0 {
            let gap = match grown(s, copies, at) {
                Some(by) => Ivl::from(gap) * Ivl::from(by),
                None => {
                    let on = run_on(s, net, copies, at, at, &mut tick)?;
                    Ivl::from(gap) + Ivl::from(2.0) * Ivl::from(on)
                }
            }
            .hi;
            let cuts = f64::from(c.1) - f64::from(c.0);
            sum = (Ivl::from(sum) + Ivl::from(2.0 * cuts) * Ivl::from(gap)).hi;
        }
    }
    sum.is_finite().then_some(sum)
}

const fn over(c: Copies) -> bool {
    c.0 != c.1
}

/// The numbers in the two end rows of `net` across `axis`.
fn row_numbers(net: &NurbsSurface<3>, axis: ParamAxis) -> usize {
    let row = match axis {
        ParamAxis::U => net.points().ncols(),
        ParamAxis::V => net.points().nrows(),
    };
    row.saturating_mul(2 * numbers_each(net))
}

/// `P`, and on a rational net `w` and `w P`.
fn numbers_each(net: &NurbsSurface<3>) -> usize {
    if net.weights().is_some() { 7 } else { 3 }
}

/// The numbers `net` holds laid out over `copies` each way, the first row of every copy but the
/// first left out; `None` past [`MOST`].
fn laid_numbers(net: &NurbsSurface<3>, copies: [Copies; 2]) -> Option<usize> {
    let rows = |own: usize, (from, to): Copies| {
        let copies = usize::try_from(i64::from(to) - i64::from(from) + 1).ok()?;
        own.checked_sub(1)?.checked_mul(copies)?.checked_add(1)
    };
    let points = net.points();
    let all = rows(points.nrows(), copies[0])?.checked_mul(rows(points.ncols(), copies[1])?)?;
    all.checked_mul(numbers_each(net)).filter(|&n| n <= MOST)
}

/// The net a surface is read on, where it is one.
type OwnNet<'a> = Option<&'a Arc<NurbsSurface<3>>>;

/// The first and last of the copies of a domain.
type Copies = (i32, i32);

/// Whether `s` may step at a cut: a net with a period may, or a definition that repeats and states no
/// gap. No analytic kind does, nor a bounded net, wherever its pcurve is known to run.
pub(super) fn may_step(s: &Surface) -> bool {
    cuts_of(s).1.into_iter().any(|c| c.is_some())
}

/// The net `s` is read on, where it is one, and the start and length of the period each way that has a
/// cut the surface may step at.
fn cuts_of(s: &Surface) -> (OwnNet<'_>, [Option<(f64, f64)>; 2]) {
    let net = match s {
        Surface::Nurbs(n) => Some(n),
        Surface::Procedural(d) => d.exact_shared_net(),
        // An analytic kind's turn is its own formula on either side.
        _ => return (None, [None; 2]),
    };
    let d = net.map_or_else(
        || s.domain(),
        |n| UvDomain::new(n.param_domain(ParamAxis::U), n.param_domain(ParamAxis::V)),
    );
    let mut cuts = [d.u, d.v].map(|d| match d {
        ParamDomain::Periodic { period, base, .. } => Some((base, period)),
        _ => None,
    });
    // A revolution turns by its angle, which has no step.
    if net.is_none()
        && matches!(s, Surface::Procedural(d) if matches!(d.definition(), Definition::Revolution(_)))
    {
        cuts[0] = None;
    }
    (net, cuts)
}

/// The net `s` is read on, where it is one, and the copies of its domain that hold a point of `at`
/// each way: one and the same along a direction with no step at a cut. `None` where `at` may meet a
/// cut of a definition that states no gap there, or where the copies cannot be told.
fn met(s: &Surface, at: Point2<Ivl>) -> Option<(OwnNet<'_>, [Copies; 2])> {
    let (net, cuts) = cuts_of(s);
    let mut out = [(0, 0); 2];
    for (c, (cut, x)) in out.iter_mut().zip(cuts.into_iter().zip([at.x, at.y])) {
        let Some((base, period)) = cut else {
            continue;
        };
        *c = copies_of(base, period, x)?;
        if net.is_none() && c.0 != c.1 {
            return None;
        }
    }
    Some((net, out))
}

/// The first and last of the copies `[base + k period, base + (k + 1) period)` that hold a point of
/// `x`, or one more at an end that rounding cannot tell from a cut; `None` for a range that is not
/// finite or too far off to count them. A parameter of the domain itself (copy 0) is read where it
/// is; any other is taken home first, which rounds.
fn copies_of(base: f64, period: f64, x: Ivl) -> Option<Copies> {
    let copy = |t: f64| {
        let k = ((t - base) / period).floor();
        (k.abs() < f64::from(1 << 20)).then_some(k as i32)
    };
    let cut = |k: i32| Ivl::from(base) + Ivl::from(f64::from(k)) * Ivl::from(period);
    let count = |x: Ivl| {
        let (mut from, mut to) = (copy(x.lo)?, copy(x.hi)?);
        while x.lo < if from == 0 { base } else { cut(from).hi } {
            from -= 1;
        }
        while cut(to + 1).lo <= x.hi {
            to += 1;
        }
        Some((from, to))
    };
    let near = count(x)?;
    if near == (0, 0) {
        return Some(near);
    }
    let by = 4.0 * f64::EPSILON * (x.mag() + base.abs() + period);
    count(Ivl::new(x.lo - by, x.hi + by))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;

    /// A ring torus of straight pieces, four each way, closed both ways: `[0, 4] x [0, 4]`.
    fn doubly_closed() -> Surface {
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let round = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)];
        let rows = round
            .iter()
            .flat_map(|&(c, s)| round.map(|(x, z)| [c * (3.0 + x), s * (3.0 + x), z]))
            .collect();
        let net = scx_nurbs_surface::Net::new(5, 5, rows).unwrap();
        let net = NurbsSurface::new(knots(), knots(), net, None)
            .and_then(|n| n.with_period(ParamAxis::U))
            .and_then(|n| n.with_period(ParamAxis::V))
            .unwrap();
        Surface::Nurbs(Arc::new(net))
    }

    fn line(a: [f64; 2], b: [f64; 2]) -> Curve2 {
        Curve2::Line(
            scx_curve::Line2::new(
                Point2::new(a[0], a[1]),
                scx_num::vector2d::Vec2::new(b[0] - a[0], b[1] - a[1]),
            )
            .unwrap(),
        )
    }

    /// Row PF9421: a line over 4097 copies each way would lay 16389 by 16389 points. It is not
    /// measured, and nothing is laid or charged to learn that; nor is one over so many one way. The
    /// numbers a rational net keeps count too.
    #[test]
    fn copies_past_the_limit_are_refused_before_any_is_laid() {
        let s = doubly_closed();
        let Surface::Nurbs(net) = &s else {
            unreachable!()
        };
        let mut asked = 0;
        let mut tick = || {
            asked += 1;
            Some(())
        };
        let far = line([0.25, 0.25], [16384.25, 16384.25]);
        assert!(unrolled(&s, &far, (0.0, 1.0), &mut tick).is_none());
        assert_eq!(asked, 0);
        let (_, copies) = met(&s, far.enclose_over(0.0, 1.0)).unwrap();
        assert_eq!(copies.map(|(a, b)| b - a + 1), [4097, 4097]);
        assert_eq!(laid_numbers(net, copies), None);
        assert_eq!(laid_numbers(net, [(i32::MIN, i32::MAX); 2]), None);
        // 5 by 16389 points
        assert_eq!(laid_numbers(net, [(0, 0), copies[1]]), Some(3 * 5 * 16389));
        let ones = scx_nurbs_surface::Net::new(5, 5, vec![1.0; 25]).unwrap();
        let rational = NurbsSurface::new(
            net.knot_vector(ParamAxis::U).clone(),
            net.knot_vector(ParamAxis::V).clone(),
            net.points().clone(),
            Some(ones),
        )
        .unwrap();
        let some = [(0, 1), (0, 0)];
        assert_eq!(laid_numbers(net, some), Some(3 * 9 * 5));
        let each = if rational.weights().is_some() { 7 } else { 3 };
        assert_eq!(laid_numbers(&rational, some), Some(each * 9 * 5));
    }

    /// Row PF9421: a short line far round costs the two copies it runs over, each one unit, and is
    /// read there as on the net.
    #[test]
    fn a_short_line_many_turns_away_lays_two_copies() {
        let s = doubly_closed();
        let mut asked = 0;
        let p = line([16383.75, 0.5], [16384.25, 0.5]);
        let on = unrolled(&s, &p, (0.0, 1.0), || {
            asked += 1;
            Some(())
        })
        .unwrap();
        assert_eq!(asked, 1);
        let Surface::Nurbs(laid) = &*on.surface else {
            unreachable!()
        };
        assert_eq!((laid.points().nrows(), laid.points().ncols()), (9, 5));
        assert!(on.step < 1e-9, "{:e}", on.step);
        for k in 0..=8 {
            let uv = p.point(f64::from(k) / 8.0);
            let off = (on.surface.point(uv) - s.point(uv)).length();
            assert!(off <= on.step + 1e-12, "{off:e}");
        }
        // with no unit left nothing is laid
        assert!(unrolled(&s, &p, (0.0, 1.0), || None).is_none());
    }
}
