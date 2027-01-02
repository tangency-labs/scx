// Written for solidcorex. Apache-2.0.
//! A surface over one piece in rational Bernstein form (research 73 §4.5, row SM6a): the
//! homogeneous control net `(H, W)` of the piece's single Bézier patch, read from
//! [`Surface::to_nurbs`], and `delta`, a bound of the distance between the net's point and
//! the surface's own point at the same uv.
//!
//! An analytic kind's image keeps the kind's uv (its quarter arcs are the kind's own
//! parameter, research 63 D13) and differs from the kind only by the rounding of its control
//! data; a NURBS surface's is its restriction to the piece, by knot insertion, which rounds
//! each control point by a few convex combinations of the surface's own. `delta` bounds both (see [`Net::of`]).

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_num::certified::gamma;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, cmax};
use scx_num::vector2d::Point2;
use scx_nurbs_surface::bezier::{Patch, patch_on, patches_within, spans_within};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Surface, restricted_from};

/// The rational Bernstein form of a surface over one piece: `x(s, t) = H(s, t) / W(s, t)` on
/// the unit square, `(s, t)` mapped affinely onto `uv` (`s` along u).
#[derive(Clone, Debug)]
pub(crate) struct Net {
    /// The homogeneous coordinates `w P`, one polynomial per axis.
    pub(crate) h: [Bernstein2; 3],
    /// The weight, positive over the square.
    pub(crate) w: Bernstein2,
    /// A bound of `|H / W - S|` at every uv of the piece, `S` the surface's own point there in exact
    /// arithmetic, on whichever copy of a closed net `uv` lies. It covers no evaluated point. Its
    /// readers compare exact surfaces: the field path's signs (`field::Bounds`) and the boxes of
    /// its overlaps, `Implicit::planar`, `same_place`'s gap and a closed form's image
    /// (`rim_curves::image`).
    pub(crate) delta: f64,
    /// A bound of the distance of each coefficient of `h` and of `w` from the surface's own;
    /// infinite where the surface is not one polynomial over the piece ([`strayed`]).
    pub(crate) err: [f64; 2],
}

impl Net {
    /// The net of `s` over `uv`, when its Bézier form there is one patch on exactly `uv`
    /// with positive weights. `None` otherwise (several spans, a domain that moved, a weight
    /// not positive or a value not finite): the field path then does not apply to the piece.
    ///
    /// `delta` is `gamma(32 + 8 (p + q)) (sqrt(3) max|H| + reach max W) / min W`, with
    /// `reach` the largest control coordinate: the control data are within that many
    /// roundings of the exact ones relative to their size (an analytic kind's weights and
    /// points are one or two roundings each; a restriction is at most `p + q` insertions per
    /// end, each a convex combination of two roundings), and a rational point moves by at
    /// most the homogeneous change over the least weight plus the weight's change times the
    /// point's size, over the least weight.
    ///
    /// A restriction rounds at the size of the numbers it is made from, not of those it leaves
    /// (row PF7345). So a NURBS surface's bounds are no less than how far its coefficients lie from
    /// the surface's own, enclosed from the stored numbers ([`cut_error`]). Where those are not
    /// read, `max|H|` and `max W` are taken over the stored coefficients of the spans `uv` meets
    /// too ([`stored_size`]), and `None` is given where that rounding is not under half the least
    /// weight: the net's weights then say nothing of the surface's.
    ///
    /// Past the domain of a closed net the piece is another copy's: it is cut from the window its
    /// ends are taken back to, and that rounds. Its point at a parameter is then the surface's a
    /// little beside it, and the way between counts too ([`strayed`]).
    /// perf: one reading of the spans `uv` meets for each net cut from a NURBS surface.
    pub(crate) fn of(s: &Surface, uv: &Extent2d) -> Option<Self> {
        let n = s.to_nurbs(uv).ok()?;
        if n.domain() != *uv {
            return None;
        }
        let (p, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
        if !single_span(n.knots(ParamAxis::U), p) || !single_span(n.knots(ParamAxis::V), q) {
            return None;
        }
        let points = n.points();
        if points.nrows() != p + 1 || points.ncols() != q + 1 {
            return None;
        }
        let (hs, ws): (Vec<[f64; 3]>, Vec<f64>) = match (n.weighted_points(), n.weights()) {
            (Some(h), Some(w)) => (h.points().to_vec(), w.points().to_vec()),
            _ => (points.points().to_vec(), vec![1.0; (p + 1) * (q + 1)]),
        };
        let coord = |k: usize| -> Option<Bernstein2> {
            Bernstein2::new(
                p,
                q,
                hs.iter()
                    .map(|x| x.get(k).copied())
                    .collect::<Option<_>>()?,
            )
            .ok()
        };
        let h = [coord(0)?, coord(1)?, coord(2)?];
        let w = Bernstein2::new(p, q, ws.clone()).ok()?;
        let w_min = ws.iter().copied().fold(f64::INFINITY, f64::min);
        let w_max = ws.iter().copied().fold(0.0_f64, f64::max);
        if w_min.is_nan() || w_min <= 0.0 || !w_max.is_finite() {
            return None;
        }
        let h_max = h
            .iter()
            .fold(0.0_f64, |m, b| m.max(b.max_abs_coefficient()));
        let reach = points
            .points()
            .iter()
            .flatten()
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        let rounds = gamma(32 + 8 * (p + q));
        let root = 3.0_f64.sqrt() * (1.0 + gamma(4));
        // The bounds at the size of the numbers given, the least weight allowing for its own.
        let sized = |h_max: f64, w_max: f64| -> Option<(f64, [f64; 2])> {
            let (eh, ew) = (up(rounds * h_max), up(rounds * w_max));
            let least = w_min - ew;
            let size = up(root * h_max + reach * w_max);
            (least >= 0.5 * w_min).then(|| (up(rounds * size / least), [eh, ew]))
        };
        let here = sized(h_max, w_max)?;
        let (delta, err) = match s {
            Surface::Nurbs(own) => {
                // The window of the surface's own knots the net was cut from, and what the net's
                // parameters lying off it by a rounding adds.
                let from = restricted_from(own, uv)?;
                let (stray, strays) = strayed(own, uv, &from)?;
                let (h_own, w_own) = stored_size(own, &from);
                let most = sized(h_max.max(h_own), w_max.max(w_own));
                let read = cut_error(own, &from, (p, q), &hs, &ws).map(|([eh, ew], least)| {
                    let off = up(root * (eh + reach * ew));
                    (up(off / least), [eh, ew])
                });
                let (d, [eh, ew]) = match (read, most) {
                    (Some((d, [eh, ew])), Some((sd, [sh, sw]))) => {
                        (d.min(sd), [eh.min(sh), ew.min(sw)])
                    }
                    (read, most) => read.or(most)?,
                };
                let (hd, [hh, hw]) = here;
                let most = (hd.max(d), [hh.max(eh), hw.max(ew)]);
                if stray == 0.0 && strays == [0.0; 2] {
                    most
                } else {
                    let ((d, [eh, ew]), [sh, sw]) = (most, strays);
                    (up(d + stray), [up(eh + sh), up(ew + sw)])
                }
            }
            _ => here,
        };
        delta.is_finite().then_some(Self { h, w, delta, err })
    }

    /// The weight raised to `k`, with its rounding bound.
    pub(crate) fn weight_power(&self, k: usize) -> Option<Bounded> {
        let w = Bounded::exact(self.w.clone());
        let mut out = w.clone();
        for _ in 1..k {
            out = out.mul(&w).ok()?;
        }
        Some(out)
    }
}

/// How far the coefficients `hs` and `ws` of a net cut from `n` to `uv` lie from the surface's own,
/// at most, and the least either's weight can be. `None` where `uv` is not one patch of `n`, of the
/// degrees given, inside its domain, or the patch cannot be read ([`Held::of`]).
fn cut_error(
    n: &NurbsSurface<3>,
    uv: &Extent2d,
    degrees: (usize, usize),
    hs: &[[f64; 3]],
    ws: &[f64],
) -> Option<([f64; 2], f64)> {
    let patches = patches_within(n, uv)?;
    let [patch] = patches.as_slice() else {
        return None;
    };
    let own = Held::of(patch, n.weights().is_some())?;
    if own.degrees != degrees || own.net.len() != hs.len() || hs.len() != ws.len() {
        return None;
    }
    let (mut eh, mut ew, mut least) = (0.0_f64, 0.0_f64, f64::INFINITY);
    for ((h, w), (ch, cw)) in own.net.iter().zip(hs.iter().zip(ws)) {
        for (h, c) in h.iter().zip(ch) {
            eh = cmax(eh, (*h - Ivl::from(*c)).mag());
        }
        ew = cmax(ew, (*w - Ivl::from(*cw)).mag());
        least = least.min(w.lo).min(*cw);
    }
    (eh.is_finite() && ew.is_finite() && least > 0.0).then_some(([eh, ew], least))
}

/// How far apart at most two places of `n` over `uv` stand whose parameters are next to each other
/// as numbers, along u and along v together: finer than that no place of it can be named. A bound
/// of the partials (`(H - c W)'` and `W'` over the least weight, `c` a point of the patch) times
/// the last place of the largest parameter. Read over the whole knot spans `uv` meets, over all of
/// the net where `uv` lies past its domain: over a sliver of a span the differences of enclosed
/// coefficients are rounding alone, and divided by its width they bound nothing. `None` where the
/// net cannot be read ([`Held::over`]).
#[allow(clippy::cast_precision_loss)]
pub(super) fn grain(n: &NurbsSurface<3>, uv: &Extent2d) -> Option<f64> {
    let last = |a: f64, b: f64| {
        let x = a.abs().max(b.abs());
        x.next_up() - x
    };
    let last = [last(uv.x_min(), uv.x_max()), last(uv.y_min(), uv.y_max())];
    let have = n.domain();
    let spans = if uv.is_contained_by(&have, 0.0) {
        spans_about(n, uv)?
    } else {
        have
    };
    way(n, &spans, last).map(|(point, _)| point)
}

/// The least rectangle of whole knot spans of `n` that holds `uv`, a window of its domain.
fn spans_about(n: &NurbsSurface<3>, uv: &Extent2d) -> Option<Extent2d> {
    let have = n.domain();
    let whole = |axis: ParamAxis, lo: f64, hi: f64, [min, max]: [f64; 2]| {
        let t = n.knots(axis);
        let below = t.iter().copied().filter(|x| *x <= lo).fold(min, f64::max);
        let above = t.iter().copied().filter(|x| *x >= hi).fold(max, f64::min);
        [below, above]
    };
    let [a, b] = whole(
        ParamAxis::U,
        uv.x_min(),
        uv.x_max(),
        [have.x_min(), have.x_max()],
    );
    let [c, d] = whole(
        ParamAxis::V,
        uv.y_min(),
        uv.y_max(),
        [have.y_min(), have.y_max()],
    );
    Extent2d::from_bounds(a, c, b, d)
}

/// How far at most a place of `n` over `spans`, whole knot spans, moves where its parameters move by
/// `by` along u and v within them: the point, and each coordinate of `w P` and `w`. Within one span
/// the last two bound as well how far a coefficient of a piece moves with the piece's ends: it is the
/// polynomial's polar form at the ends, `p` along u and `q` along v, and one of them moved by `by`
/// changes it by at most `by` times the largest difference of neighbours over the span's width.
/// `None` where the net cannot be read ([`Held::over`]) or a span moved in is not proved to have a
/// width.
#[allow(clippy::cast_precision_loss)]
fn way(n: &NurbsSurface<3>, spans: &Extent2d, by: [f64; 2]) -> Option<(f64, [f64; 2])> {
    let (mut most, mut parts) = (0.0_f64, [0.0_f64; 2]);
    for held in Held::over(n, spans)? {
        let (p, q) = held.degrees;
        let c = held
            .net
            .first()
            .map(|(h, w)| h.map(|h| Ivl::from((h / *w).mid())))?;
        let about: Vec<([Ivl; 3], Ivl)> = held
            .net
            .iter()
            .map(|([x, y, z], w)| ([*x - c[0] * *w, *y - c[1] * *w, *z - c[2] * *w], *w))
            .collect();
        let size = |h: &[Ivl; 3]| h.iter().map(|x| x.mag()).sum::<f64>();
        let (mut least, mut far) = (f64::INFINITY, 0.0_f64);
        for (h, w) in &about {
            least = least.min(w.lo);
            far = cmax(up(size(h) / w.lo), far);
        }
        let (mut step, mut each) = (0.0, [0.0_f64; 2]);
        let ways = [(p, q + 1), (q, 1)].into_iter().zip(by).zip(held.widths);
        for (((degree, stride), by), width) in ways {
            if by == 0.0 {
                continue;
            }
            // Below the scale of 1e-300 the enclosed width of a real span may reach 0 or less:
            // divided by it the term would drop out, not bound.
            if width.lo <= 0.0 || !width.lo.is_finite() {
                return None;
            }
            let (mut turn, mut turns) = (0.0_f64, [0.0_f64; 2]);
            for (k, (h, w)) in about.iter().enumerate() {
                // the neighbour along the axis; along v a row's last has none
                if stride == 1 && (k + 1) % (q + 1) == 0 {
                    continue;
                }
                if let Some((g, v)) = about.get(k + stride) {
                    let d = [g[0] - h[0], g[1] - h[1], g[2] - h[2]];
                    turn = cmax(up(size(&d) + up(far * (*v - *w).mag())), turn);
                    if let (Some((a, _)), Some((b, _))) =
                        (held.net.get(k), held.net.get(k + stride))
                    {
                        for (a, b) in a.iter().zip(b) {
                            turns[0] = turns[0].max((*b - *a).mag());
                        }
                    }
                    turns[1] = turns[1].max((*v - *w).mag());
                }
            }
            // The step over the span's width and the turn over the weight first: neither ratio has
            // the scale of the parameters or of the weights, where the product of the two divisors
            // can leave the doubles and take the term with it. Each is rounded up past underflow,
            // and one that overflows gives no bound.
            let share = up(up(by / width.lo) * (degree as f64));
            step = up(step + up(share * up(turn / least)));
            for (each, turn) in each.iter_mut().zip(turns) {
                *each = up(*each + up(share * turn));
            }
        }
        // the new bound first: one that is no number is kept
        most = cmax(step, most);
        for (part, each) in parts.iter_mut().zip(each) {
            *part = cmax(each, *part);
        }
    }
    (most.is_finite() && parts.iter().all(|x| x.is_finite())).then_some((most, parts))
}

/// How far a net cut from the window `from` of `n` and read over `uv` lies from the surface over
/// `uv`, beside what the cut rounds ([`way`]'s bounds): 0 where the two windows are exactly a whole
/// number of periods apart (row PF7345). The surface is the exact periodic one, its parameter
/// taken back by whole periods without rounding, and so is the one [`Net::delta`] covers: a point
/// the evaluator returns past the domain is that surface's at a parameter it has rounded once more
/// (`NurbsSurface::home`), which nothing here pays for.
///
/// The two maps of the piece onto the domain are affine, so they are farthest apart at an end of
/// it, and the way between them may cross a knot: it is bounded over every whole span it reaches.
/// The surface is then no one polynomial over the piece,
/// and nothing bounds the coefficients: infinite. `None` where it reaches past the domain, or a
/// knot where the surface may part.
fn strayed(n: &NurbsSurface<3>, uv: &Extent2d, from: &Extent2d) -> Option<(f64, [f64; 2])> {
    if from == uv {
        return Some((0.0, [0.0; 2]));
    }
    // Along one axis, how far the ends lie apart at most, and the stretch between the two maps.
    let along = |axis: ParamAxis, want: Extent1d, got: Extent1d| -> Option<(f64, [f64; 2])> {
        if want == got {
            return Some((0.0, [got.min(), got.max()]));
        }
        let period = n.period(axis)?;
        let turns = ((want.min() - got.min()) / period).round();
        let shift = Expansion::of(turns).mul(&Expansion::of(period));
        let off = |want: f64, got: f64| Expansion::difference(want, got).sub(&shift).enclosure();
        let (lo, hi) = (off(want.min(), got.min()), off(want.max(), got.max()));
        // A knot at the window's own end is crossed by any step past it.
        let below = |x: f64, by: f64| if by < 0.0 { (x + by).next_down() } else { x };
        let start = below(got.min(), lo.lo);
        let end = -below(-got.max(), -hi.hi);
        Some((lo.mag().max(hi.mag()), [start, end]))
    };
    let (du, [a, b]) = along(ParamAxis::U, uv.x_interval(), from.x_interval())?;
    let (dv, [c, d]) = along(ParamAxis::V, uv.y_interval(), from.y_interval())?;
    if du == 0.0 && dv == 0.0 {
        return Some((0.0, [0.0; 2]));
    }
    let reach = Extent2d::from_bounds(a, c, b, d)?;
    if !reach.is_contained_by(&n.domain(), 0.0) {
        return None;
    }
    let mut crossed = false;
    for (axis, lo, hi) in [(ParamAxis::U, a, b), (ParamAxis::V, c, d)] {
        for (x, times) in n.knot_vector(axis).breakpoints() {
            if lo < x && x < hi {
                if times > n.degree(axis) {
                    return None;
                }
                crossed = true;
            }
        }
    }
    let (point, parts) = way(n, &spans_about(n, &reach)?, [du, dv])?;
    Some((point, if crossed { [f64::INFINITY; 2] } else { parts }))
}

/// The largest stored `|w P|` and `w` of `n` over the spans `uv` meets, over all of it where `uv`
/// lies past the domain (another copy of a closed net): what a restriction to `uv` is made from.
fn stored_size(n: &NurbsSurface<3>, uv: &Extent2d) -> (f64, f64) {
    let (rows, cols) = (n.points().nrows(), n.points().ncols());
    let met = |axis: ParamAxis, count: usize, lo: f64, hi: f64| {
        let (t, p) = (n.knots(axis), n.degree(axis));
        // control `i` acts over `t[i] .. t[i + p + 1]`
        let first = t.partition_point(|x| *x <= lo).saturating_sub(p + 1);
        let end = t.partition_point(|x| *x < hi).min(count);
        if first < end { first..end } else { 0..count }
    };
    let (us, vs) = if uv.is_contained_by(&n.domain(), 0.0) {
        (
            met(ParamAxis::U, rows, uv.x_min(), uv.x_max()),
            met(ParamAxis::V, cols, uv.y_min(), uv.y_max()),
        )
    } else {
        (0..rows, 0..cols)
    };
    let points = n.weighted_points().unwrap_or_else(|| n.points());
    let (mut h, mut w) = (0.0_f64, if n.weights().is_some() { 0.0 } else { 1.0_f64 });
    for i in us {
        for j in vs.clone() {
            for x in points.get(i, j).into_iter().flatten() {
                h = h.max(x.abs());
            }
            if let Some(x) = n.weights().and_then(|w| w.get(i, j)) {
                w = w.max(*x);
            }
        }
    }
    (h, w)
}

/// One Bezier patch of a net's own polynomials, each homogeneous coefficient enclosed: read from
/// the stored `w P` and `w`, never from a net already cut, whose own size says nothing of what
/// cancelled when it was made (row PF7345).
pub(super) struct Held {
    /// The degrees `(p, q)` along u and v.
    pub(super) degrees: (usize, usize),
    /// The widths of its uv rectangle.
    pub(super) widths: [Ivl; 2],
    /// The enclosed `w P` and `w`, index `i (q + 1) + j`; every `w` is positive.
    pub(super) net: Vec<([Ivl; 3], Ivl)>,
}

impl Held {
    fn of(p: &Patch, rational: bool) -> Option<Self> {
        let (m, n) = p.degrees;
        if m == 0 || n == 0 || p.net.len() != (m + 1) * (n + 1) {
            return None;
        }
        let net = p.net.iter().map(|([x, y, z, w], [ex, ey, ez, ew])| {
            let held = |v: &f64, e: &f64| Ivl::from(*v) + Ivl::new(-*e, *e);
            // the weight of a net without any is 1 however it is cut
            let w = if rational {
                held(w, ew)
            } else {
                Ivl::from(1.0)
            };
            let h = [held(x, ex), held(y, ey), held(z, ez)];
            (w.lo > 0.0 && w.is_finite() && h.iter().all(|x| x.is_finite())).then_some((h, w))
        });
        Some(Self {
            degrees: p.degrees,
            widths: [
                Ivl::from(p.hi.x) - Ivl::from(p.lo.x),
                Ivl::from(p.hi.y) - Ivl::from(p.lo.y),
            ],
            net: net.collect::<Option<_>>()?,
        })
    }

    /// The patches of `n` over `uv`, which may reach past an end of a closed net's domain by less
    /// than a period: what lies past is read a period back, over no less than its stretch there.
    /// `None` where a weight is not proved positive or a patch cannot be read.
    pub(super) fn over(n: &NurbsSurface<3>, uv: &Extent2d) -> Option<Vec<Self>> {
        let read = Self::over_paid(n, uv, &mut |_| Ok::<_, core::convert::Infallible>(()));
        match read {
            Ok(held) => held,
            Err(never) => match never {},
        }
    }

    /// [`Self::over`], with `pay` asked for a patch's points before each patch is read.
    ///
    /// # Errors
    ///
    /// `pay`'s, at once.
    pub(super) fn over_paid<E>(
        n: &NurbsSurface<3>,
        uv: &Extent2d,
        pay: &mut dyn FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<Vec<Self>>, E> {
        let have = n.domain();
        let ways = |lo: f64, hi: f64, min: f64, max: f64| -> Option<Vec<[f64; 2]>> {
            if min <= lo && hi <= max {
                return Some(vec![[lo, hi]]);
            }
            let period = Ivl::from(max) - Ivl::from(min);
            if (Ivl::from(min) - Ivl::from(lo)).hi >= period.lo
                || (Ivl::from(hi) - Ivl::from(max)).hi >= period.lo
            {
                return None;
            }
            let back = |k: f64| {
                let by = period * Ivl::from(k);
                let a = (Ivl::from(lo) + by).lo.max(min);
                let b = (Ivl::from(hi) + by).hi.min(max);
                (a < b).then_some([a, b])
            };
            Some([-1.0, 0.0, 1.0].into_iter().filter_map(back).collect())
        };
        let (Some(us), Some(vs)) = (
            ways(uv.x_min(), uv.x_max(), have.x_min(), have.x_max()),
            ways(uv.y_min(), uv.y_max(), have.y_min(), have.y_max()),
        ) else {
            return Ok(None);
        };
        let rational = n.weights().is_some();
        let each = (n.degree(ParamAxis::U) + 1) * (n.degree(ParamAxis::V) + 1);
        let mut out = Vec::new();
        for [a, b] in us {
            for &[c, d] in &vs {
                let spans = |axis, lo, hi| spans_within(n, axis, lo, hi, usize::MAX);
                let (Some(su), Some(sv)) = (spans(ParamAxis::U, a, b), spans(ParamAxis::V, c, d))
                else {
                    return Ok(None);
                };
                if su.is_empty() || sv.is_empty() {
                    return Ok(None);
                }
                for &(i, a, b) in &su {
                    for &(j, c, d) in &sv {
                        pay(each as u64)?;
                        let (lo, hi) = (Point2::new(a, c), Point2::new(b, d));
                        let held = patch_on(n, i, j, lo, hi).and_then(|p| Self::of(&p, rational));
                        let Some(held) = held else {
                            return Ok(None);
                        };
                        out.push(held);
                    }
                }
            }
        }
        Ok((!out.is_empty()).then_some(out))
    }
}

/// A knot vector of one span over its domain: `p + 1` equal knots, then `p + 1` equal knots.
fn single_span(knots: &[f64], p: usize) -> bool {
    knots.len() == 2 * (p + 1)
        && knots
            .split_at(p + 1)
            .0
            .windows(2)
            .all(|w| w.first() == w.last())
        && knots
            .split_at(p + 1)
            .1
            .windows(2)
            .all(|w| w.first() == w.last())
}

/// `x` raised past the rounding of the few operations that computed it from nonnegative
/// terms (at most 8, each within the unit roundoff), and past underflow: the bound
/// `scx_algo::bernstein` uses for its own error terms.
pub(crate) fn up(x: f64) -> f64 {
    x * (1.0 + gamma(16)) + f64::MIN_POSITIVE
}

/// `x b`, where the exact constant is within `x_err` of `x`: the product's own bound
/// ([`Bounded::scale`]) plus `x_err` times the polynomial's size.
pub(crate) fn scale_inexact(b: &Bounded, x: f64, x_err: f64) -> Bounded {
    let mut out = b.scale(x);
    out.err = up(out.err + x_err * (b.f.max_abs_coefficient() + b.err));
    out
}
