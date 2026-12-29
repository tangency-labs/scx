// Written for solidcorex. Apache-2.0.
//! The NURBS arm of the gaps (research 77 FT4): [`super::curve_surface_gap`] and
//! [`super::pcurve_edge_gap`] on a [`Surface::Nurbs`](crate::Surface::Nurbs), through the
//! same branch and bound as the analytic kinds ([`super::search`]).
//!
//! - **The surface over a uv box.** The box is cut at the knot lines strictly inside it, in
//!   each direction; each part is enclosed on its own polynomial piece by
//!   [`NurbsSurface::partials_over_piece`] (NS4, about the piece's middle), and the parts'
//!   enclosures are hulled, so every partial holds at every point of the box from either
//!   side of a line it crosses. A part past the domain (a pcurve on the boundary, enclosed a
//!   few ulps outside it) takes the end piece continued, the surface's own extension there.
//!   A crossed line where the degree minus the knot's multiplicity is below one leaves the
//!   surface only C0 across it: the piece then gets no chord bound (below).
//! - **The chain rule.** For `(u(t), v(t))` with jets `(u', u'')`, `(v', v'')` over a piece,
//!   `d/dt S = S_u u' + S_v v'` and `d²/dt² S = S_uu u'² + 2 S_uv u' v' + S_vv v'² + S_u u'' +
//!   S_v v''`, each term from the enclosed partials. `|S(u(t), v(t)) - C(t)|` over the piece is
//!   then bounded as the analytic pcurves' ([`super::vector_bound`]: the chord bound on `D`
//!   and on `|D|²`, and the direct enclosure). Across a C0 line, where the second derivative
//!   does not exist, the bound is the Lipschitz one: `|D|` rises from either end at most at
//!   `sup |D'|`, so it is at most `min((|D(a)| + |D(b)| + h sup |D'|) / 2, min(|D(a)|,
//!   |D(b)|) + h sup |D'|)`; it shrinks linearly with the piece, not quadratically.
//! - **Piece by piece** (`BL16p`). Where a pcurve's box crosses such a line, the gap there
//!   also has a bound that shrinks quadratically: at each `t`, `S(p(t))` is the polynomial
//!   `P` of one of the pieces the box meets (a point on a crossed line takes one side's), so
//!   `|S(p(t)) - C(t)| <= max_P |P(p(t)) - C(t)|`, and each `P(p(t)) - C(t)` is smooth over the
//!   whole box (`P` continued past its own span). Its chord bound takes `|P(p) - C|` at the
//!   ends from that `P`. The smaller of this and the Lipschitz bound is the piece's. A
//!   pcurve running along a knot line of a degree-one surface (a lofted wall's edge, every
//!   piece's box straddling the line) took 831,734 pieces on the Lipschitz bound alone.
//! - **A pcurve** is `(u(t), v(t))` itself, sharing the edge's parameter: the gap is
//!   `sup_t |S(p(t)) - C(t)|` as on the analytic kinds.
//! - **A curve against the surface** is `sup_t min_uv |C(t) - S(uv)|`. A point's distance is
//!   [`nurbs_invert`]'s certified nearest: its foot is within `eps = GAP_REL (diagonal +
//!   first incumbent)` of the true nearest, and the first incumbent is a patch corner, inside
//!   the net's box, so `eps <= GAP_REL (1.5 diagonal + |q - centre|)` with `diagonal` and
//!   `centre` the net box's, or the gap the search reports where that is larger (a piece
//!   closed at its coefficients' rounding, far from the origin). The bracket at `t` is `|C(t) - S(foot)|` enclosed above; below,
//!   that less `2 eps`, twice the query's distance from the enclosed `C(t)`, and how far the
//!   search's own distance (in doubles, at its rounded point) can sit below the true one. A
//!   piece is bounded through a correspondence `uv(t)`, since `min_uv |C - S| <=
//!   |C(t) - S(uv(t))|` for any: the feet of its ends joined linearly (the chain rule over
//!   the box the feet span, `u'' = v'' = 0`), and either foot held (`S` a constant, the chord
//!   bound on `C` alone); the smallest. `C''` over a piece is met with its centred form
//!   ([`jet2_centred`]), as on a pcurve. Held feet keep a piece bounded where the linear one
//!   is not: the feet on either side of a seam, or across a C0 line.
//!
//! The gap of a curve from a NURBS surface is from the whole surface over its domain (the
//! face's trim is not this crate's). One budget unit per point evaluated, as the analytic
//! kinds, and the nearest point search's own units at each point.

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::jet::CurveJet;
use scx_num::jet::SurfaceJet;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};

pub(super) mod angular;
use super::{Bracket, Field, Jet2, Short, ivl3, jets3, norm, sq, sub3, vector_bound};
use crate::error::SurfaceError;
use crate::nurbs_invert::{self, GAP_REL};

/// One direction of a uv box cut at the knot lines strictly inside it and inside the
/// domain: each part with the span whose polynomial holds the surface there (an end span,
/// continued, past the domain), and whether every line crossed keeps the surface C1. A
/// point on a knot line inside the domain takes both sides' spans. Each part carries `o`,
/// the whole periods its box was taken in by ([`homed`]).
fn parts(kv: &KnotVector, t: Ivl, o: Ivl) -> Option<(Vec<Part>, bool)> {
    if !(t.lo.is_finite() && t.hi.is_finite() && t.lo <= t.hi) {
        return None;
    }
    let (dlo, dhi) = (kv.domain().min(), kv.domain().max());
    let p = kv.degree();
    let mut ends = vec![t.lo];
    let mut c1 = true;
    // perf: the knots past the box's low end, not all of them: a long net's are thousands
    let first = kv.knots().partition_point(|&k| k <= t.lo);
    for &k in kv.knots().iter().skip(first).take_while(|&&k| k < t.hi) {
        if k > dlo && k < dhi && ends.last() != Some(&k) {
            ends.push(k);
            c1 &= p > kv.multiplicity(k);
        }
    }
    ends.push(t.hi);
    if t.lo == t.hi {
        let below = kv.span(t.lo, Approach::Below).ok()?;
        let above = kv.span(t.lo, Approach::Above).ok()?;
        let mut out = vec![(o, t, below)];
        if above != below {
            out.push((o, t, above));
        }
        return Some((out, true));
    }
    let out = ends
        .iter()
        .zip(ends.iter().skip(1))
        .map(|(&a, &b)| {
            // The span that runs up from the low end. The middle of ends an ulp apart is one of
            // them, and at the high one the span after this part's.
            let span = kv.span(a, Approach::Above).ok()?;
            let (lo, hi) = (*kv.knots().get(span)?, *kv.knots().get(span + 1)?);
            let holds = (lo <= a || lo <= dlo) && (b <= hi || dhi <= hi);
            holds.then_some((o, Ivl::new(a, b), span))
        })
        .collect::<Option<Vec<_>>>()?;
    Some((out, c1))
}

/// A part of a box: the whole periods taken off, the part's box, and its span.
pub(super) type Part = (Ivl, Ivl, usize);

/// One direction of a uv box taken into the surface's domain by whole periods: for each
/// shift `o` (an enclosure of `k` periods) whose box `t - o` meets the domain, `o` with
/// [`parts`] of that box kept within the domain, and whether every line crossed keeps the
/// surface C1 (the cut is taken as not, where the box crosses it). A direction without a
/// period, or a box in the domain, has the one shift zero and [`parts`] of `t` itself (an
/// end span continued past the domain): at the domain's high end that is the limit from
/// inside, where the surface is evaluated at the low end ([`wraps`]). `None` where `t` is not
/// finite, or a period wide or wider.
pub(super) fn homed(n: &NurbsSurface<3>, axis: ParamAxis, t: Ivl) -> Option<(Vec<Part>, bool)> {
    homed_by(n, axis, t, n.period(axis))
}

/// [`homed`] with `period` in place of the direction's own: the domain's length, where a
/// bounded direction is walked round as if it closed.
pub(super) fn homed_by(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    t: Ivl,
    period: Option<f64>,
) -> Option<(Vec<Part>, bool)> {
    let kv = n.knot_vector(axis);
    let (a, b) = kv.ends();
    let Some(p) = period.filter(|_| !(a <= t.lo && t.hi <= b)) else {
        return parts(kv, t, Ivl::from(0.0));
    };
    if !(t.lo.is_finite() && t.hi.is_finite() && t.hi - t.lo < p) {
        return None;
    }
    let k0 = ((t.lo - a) / p).floor() - 1.0;
    let mut out = Vec::new();
    let (mut shifts, mut c1) = (0_u8, true);
    for i in 0..4_u8 {
        let o = Ivl::from(k0 + f64::from(i)).mul_ulp(Ivl::from(p));
        let s = t.sub_ulp(o);
        if s.hi < a || b < s.lo {
            continue;
        }
        shifts += 1;
        let (parts, smooth) = parts(kv, Ivl::new(s.lo.max(a), s.hi.min(b)), o)?;
        c1 &= smooth;
        out.extend(parts);
    }
    (shifts > 0).then_some((out, c1 && shifts == 1))
}

/// `t` along `axis` as the surface is evaluated there ([`Approach::Above`]): the domain's start where
/// [`NurbsSurface::home`] takes it there, as it does the high end of a period; else `t` itself.
pub(super) fn read_at(n: &NurbsSurface<3>, axis: ParamAxis, t: f64) -> f64 {
    let a = n.knot_vector(axis).ends().0;
    if n.home(axis, t, Approach::Above).0 == a {
        a
    } else {
        t
    }
}

/// Whether the surface at the high end of `t` is read at the domain's start ([`read_at`]), so that
/// the row there is not the limit of the box's own points: the two end rows of a net whose period
/// is stated may stand apart ([`NurbsSurface::with_stated_period`]). [`homed`] of such a box may
/// hold that limit alone.
pub(super) fn wraps(n: &NurbsSurface<3>, axis: ParamAxis, t: Ivl) -> bool {
    let a = n.knot_vector(axis).ends().0;
    t.hi != a && read_at(n, axis, t.hi) == a
}

/// The partials of `n` to order `N` over the box `uv`, hulled over its pieces, and whether
/// the surface is C1 across every knot line the box crosses; `None` where a piece cannot
/// be enclosed (the weights not proved positive over it).
pub(super) fn partials<const N: usize>(
    n: &NurbsSurface<3>,
    uv: [Ivl; 2],
) -> Option<(SurfaceJet<[Ivl; 3], N>, bool)> {
    let (us, cu) = homed(n, ParamAxis::U, uv[0])?;
    let (vs, cv) = homed(n, ParamAxis::V, uv[1])?;
    let mut out: Option<SurfaceJet<[Ivl; 3], N>> = None;
    for &(_, ui, su) in &us {
        for &(_, vi, sv) in &vs {
            let part = n
                .partials_over_piece::<N>([su, sv], [ui, vi], About::Middle)
                .ok()?;
            out = Some(match out {
                None => part,
                Some(mut h) => {
                    for ((i, j), v) in part.iter() {
                        if let Some(e) = h.get_mut(i, j) {
                            *e = [e[0].hull(v[0]), e[1].hull(v[1]), e[2].hull(v[2])];
                        }
                    }
                    h
                }
            });
        }
    }
    Some((out?, cu && cv))
}

/// `S` enclosed at the box `uv` (a point, or a point's rounding).
pub(super) fn point_over(n: &NurbsSurface<3>, uv: [Ivl; 2]) -> Option<[Ivl; 3]> {
    partials::<0>(n, uv).map(|(j, _)| j.point())
}

/// `j` with `o` taken off its value (exactly when `o` is zero).
pub(super) fn shifted(j: Jet2, o: Ivl) -> Jet2 {
    if o.lo == 0.0 && o.hi == 0.0 {
        return j;
    }
    Jet2::new(j.f.sub_ulp(o), j.d1, j.d2)
}

/// `S(u(t), v(t))` and its first two derivatives in `t` over a piece, by the chain rule
/// from `S`'s partials over the box `(u, v)` lies in.
pub(super) fn chain(s: &SurfaceJet<[Ivl; 3], 2>, u: Jet2, v: Jet2) -> Option<[Jet2; 3]> {
    let (s00, s10, s01) = (s.get(0, 0)?, s.get(1, 0)?, s.get(0, 1)?);
    let (s20, s11, s02) = (s.get(2, 0)?, s.get(1, 1)?, s.get(0, 2)?);
    let (uu, uv, vv) = (sq(u.d1), u.d1 * v.d1, sq(v.d1));
    let two = Ivl::from(2.0);
    let one = |e: [Ivl; 6]| {
        let [f, a, b, aa, ab, bb] = e;
        Jet2::new(
            f,
            a * u.d1 + b * v.d1,
            aa * uu + two * ab * uv + bb * vv + a * u.d2 + b * v.d2,
        )
    };
    let ([f0, f1, f2], [a0, a1, a2], [b0, b1, b2]) = (s00, s10, s01);
    let ([c0, c1, c2], [d0, d1, d2], [e0, e1, e2]) = (s20, s11, s02);
    Some([
        one([f0, a0, b0, c0, d0, e0]),
        one([f1, a1, b1, c1, d1, e1]),
        one([f2, a2, b2, c2, d2, e2]),
    ])
}

/// `|D|` over a piece of length `h` with `|D|` at its ends and `D'` enclosed over it, for a
/// `D` only continuous with a bounded derivative: the Lipschitz bound (module docs).
fn lipschitz(ends: (Ivl, Ivl), d1: [Ivl; 3], h: f64) -> f64 {
    let (a, b) = (ends.0.mag(), ends.1.mag());
    let m = round_up(norm(d1).mag() * h);
    let mean = round_up(round_up(round_up(a + b) + m) / 2.0);
    let near = round_up(a.min(b) + m);
    let x = mean.min(near);
    if x.is_nan() { f64::INFINITY } else { x }
}

/// `|D|` over a piece from its jets: the chord bounds where the surface is C1 over the
/// piece's box, else the Lipschitz bound and the direct enclosure.
fn piece_bound(d: [Jet2; 3], ends: (Ivl, Ivl), h: f64, c1: bool) -> f64 {
    let b = if c1 {
        vector_bound(d, ends, h)
    } else {
        let direct = norm([d[0].f, d[1].f, d[2].f]).mag();
        lipschitz(ends, [d[0].d1, d[1].d1, d[2].d1], h).min(direct)
    };
    if b.is_nan() { f64::INFINITY } else { b }
}

fn minus(a: [Jet2; 3], b: [Jet2; 3]) -> [Jet2; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// A bracket from an enclosure of a distance, its upper end infinite where not finite.
fn bracket(lower: f64, upper: f64) -> Bracket {
    Bracket {
        lower: if lower.is_nan() { 0.0 } else { lower },
        upper: if upper.is_nan() { f64::INFINITY } else { upper },
    }
}

// ---------------------------------------------------------------------------------------
// A pcurve on a NURBS surface.

/// The curve's jet to the second order over `i`, its `C''` met with its centred form
/// `C''(m) + C'''(i) (i - m)` about `i`'s middle `m`, where the curve is smooth over `i` (a
/// NURBS curve with no knot strictly inside it: one rational or polynomial piece), by the mean
/// value theorem coordinate by coordinate; else the jet as it is. The basis form of `C''` over
/// an interval grows with the control points' size over the span's length squared, the
/// centred one with `C'''` times half `i`'s width: on a row of 13,000 knots it took the gap
/// search on an elliptic rim from 121,118 points to 71,586 (research 80, the `EC2d` as-built
/// notes).
///
/// A NURBS curve's jet is read once, to the third order: each order is summed on its own (the
/// basis derivatives row by row, the rational quotient order by order), so the point and the
/// first two derivatives of the third-order jet are the second-order jet's to the bit, and
/// `C'''` comes with them instead of from a second read over `i` (SD242). The other kinds'
/// formulas are not read order by order: they are read twice.
pub(super) fn jet2_centred(curve: &Curve, i: Ivl) -> CurveJet<2, Ivl> {
    if !smooth_over(curve, i) {
        return curve.jet_over::<Ivl, 2>(i, Approach::Above);
    }
    if !matches!(curve, Curve::Nurbs(_)) {
        let mut j = curve.jet_over::<Ivl, 2>(i, Approach::Above);
        let third = curve.jet_over::<Ivl, 3>(i, Approach::Above).d[2];
        j.d[1] = centred_second(curve, i, j.d[1], third);
        return j;
    }
    let j = curve.jet_over::<Ivl, 3>(i, Approach::Above);
    let [d1, d2, d3] = j.d;
    CurveJet {
        point: j.point,
        d: [d1, centred_second(curve, i, d2, d3)],
    }
}

/// `d2` (`C''` over `i` as read) met with its centred form as [`jet2_centred`] meets it, from
/// a second read of `C'''` over `i`: the two-read form the tests hold [`jet2_centred`] to.
#[cfg(test)]
pub(super) fn second_about_middle(curve: &Curve, i: Ivl, d2: Vec3<Ivl>) -> Vec3<Ivl> {
    if !smooth_over(curve, i) {
        return d2;
    }
    let third = curve.jet_over::<Ivl, 3>(i, Approach::Above).d[2];
    centred_second(curve, i, d2, third)
}

/// Whether [`jet2_centred`]'s centred form applies over `i`: wider than a point, and
/// for a NURBS curve no knot strictly inside it.
fn smooth_over(curve: &Curve, i: Ivl) -> bool {
    let smooth = match curve {
        Curve::Nurbs(n) => {
            let ks = n.knots();
            ks.partition_point(|&k| k <= i.lo) == ks.partition_point(|&k| k < i.hi)
        }
        _ => true,
    };
    smooth && i.hi.partial_cmp(&i.lo) == Some(std::cmp::Ordering::Greater)
}

/// `d2` met with `C''(m) + third (i - m)`, `m` the middle of `i`.
fn centred_second(curve: &Curve, i: Ivl, d2: Vec3<Ivl>, third: Vec3<Ivl>) -> Vec3<Ivl> {
    let m = 0.5 * i.lo + 0.5 * i.hi;
    let at = curve.jet_over::<Ivl, 2>(Ivl::from(m), Approach::Above).d[1];
    let dt = i - Ivl::from(m);
    let meet = |x: Ivl, c: Ivl, d: Ivl| {
        let e = c + d * dt;
        if e.lo <= x.hi && e.hi >= x.lo {
            Ivl::new(x.lo.max(e.lo), x.hi.min(e.hi))
        } else {
            x
        }
    };
    Vec3::new(
        meet(d2.x, at.x, third.x),
        meet(d2.y, at.y, third.y),
        meet(d2.z, at.z, third.z),
    )
}

/// The knots inside the domain at which a polynomial NURBS curve of degree two or more is
/// not C1 (multiplicity at least the degree): the only ones a gap piece must not straddle,
/// since across a knot where the curve is C1 the chord bound needs only `C''` bounded
/// (it may jump there), which [`second_over_run`] gives. `None` for any other curve: every
/// knot is then a break.
pub(super) fn breaks_c1(curve: &Curve) -> Option<Vec<f64>> {
    let Curve::Nurbs(n) = curve else {
        return None;
    };
    let p = n.degree();
    if p < 2 || n.weights().is_some() {
        return None;
    }
    Some(
        n.knot_vector()
            .breakpoints()
            .filter(|&(_, m)| m >= p)
            .map(|(k, _)| k)
            .collect(),
    )
}

/// `C''` over `[a, b]` on a polynomial NURBS curve of degree `p >= 2` with a knot strictly
/// inside: the hull of the second hodograph's control points over the spans the range meets,
/// `Q2_i = (p - 1) (Q1_(i+1) - Q1_i) / (U_(i+p+1) - U_(i+2))` from the first hodograph's
/// `Q1_i = p (P_(i+1) - P_i) / (U_(i+p+1) - U_(i+1))` (Piegl and Tiller, *The NURBS Book*,
/// §3.3), span `k`'s second derivative lying in `Q2_(k-p) ..= Q2_(k-2)` by the convex hull
/// property, in interval arithmetic. The basis form of `C''` over a whole span grows with
/// the control points' size over the span's length squared; the hull only with how `C''`
/// itself varies. `None` with no knot inside, a rational or lower-degree curve, a range
/// past the control points, or a step of no length (a knot where `C'` breaks).
pub(super) fn second_over_run(curve: &Curve, a: f64, b: f64) -> Option<Vec3<Ivl>> {
    let Curve::Nurbs(n) = curve else {
        return None;
    };
    let p = n.degree();
    if p < 2 || n.weights().is_some() || a.partial_cmp(&b) != Some(std::cmp::Ordering::Less) {
        return None;
    }
    let ks = n.knots();
    let s0 = ks.partition_point(|&k| k <= a).checked_sub(1)?;
    let s1 = ks.partition_point(|&k| k < b).checked_sub(1)?;
    let pts = n.points();
    if s1 <= s0 || s0 < p || s1 >= pts.len() {
        return None;
    }
    let k = |j: usize| ks.get(j).copied().map(Ivl::from);
    let positive = |x: Ivl| x.lo > 0.0;
    let pf = Ivl::from(p as f64);
    let q1 = |i: usize| -> Option<[Ivl; 3]> {
        let (&[x0, y0, z0], &[x1, y1, z1]) = (pts.get(i)?, pts.get(i + 1)?);
        let gap = k(i + p + 1)? - k(i + 1)?;
        if !positive(gap) {
            return None;
        }
        let d = |a: f64, b: f64| (Ivl::from(b) - Ivl::from(a)) * pf / gap;
        Some([d(x0, x1), d(y0, y1), d(z0, z1)])
    };
    let pm = Ivl::from((p - 1) as f64);
    let mut hull: Option<[Ivl; 3]> = None;
    for i in (s0 - p)..=(s1 - 2) {
        let ([x0, y0, z0], [x1, y1, z1]) = (q1(i)?, q1(i + 1)?);
        let gap = k(i + p + 1)? - k(i + 2)?;
        if !positive(gap) {
            return None;
        }
        let d = |a: Ivl, b: Ivl| (b - a) * pm / gap;
        let q = [d(x0, x1), d(y0, y1), d(z0, z1)];
        hull = Some(match hull {
            None => q,
            Some([hx, hy, hz]) => {
                let [qx, qy, qz] = q;
                [hx.hull(qx), hy.hull(qy), hz.hull(qz)]
            }
        });
    }
    let [x, y, z] = hull?;
    if [x, y, z]
        .iter()
        .any(|c| !(c.lo.is_finite() && c.hi.is_finite()))
    {
        return None;
    }
    Some(Vec3::new(x, y, z))
}

/// `|S(p(t)) - C(t)|` on a NURBS surface, or on a procedural surface through its net.
pub(super) struct PcurveOnNurbs<'a> {
    pub(super) n: &'a NurbsSurface<3>,
    pub(super) pcurve: &'a Curve2,
    pub(super) curve: &'a Curve,
    /// For a procedural surface that is not exactly its net: the net's bound from
    /// the definition, which holds inside the net's knots' box only.
    pub(super) net: Option<NetPad>,
    /// Per direction, the domain a pcurve's values are proved to stay in ([`kept_in`]),
    /// where `n` repeats along it or is read within a bound: a box of the pcurve is cut back
    /// to it, so rounding that widens the box past the cut never takes in the other side, nor
    /// takes it off the net's box.
    pub(super) kept: [Option<Ivl>; 2],
    /// For a procedural surface read through its net: its definition where that is read
    /// past the net's box too ([`reads_past_box`]), so a pcurve enclosure that leaves the
    /// box (a trim on the face's edge, a rounding past it) is bounded from the definition
    /// there, not left unbounded (row PF4228; the pin's `eval_offset_allow_ext_oob`).
    pub(super) past: Option<&'a crate::Procedural>,
}

/// Whether `p`'s definition is read past its net's box ([`PcurveOnNurbs::past`]): its
/// enclosure over a uv box is the definition's ([`crate::Procedural::eval`] in [`Ivl`]), not
/// the net's within a bound, so it holds at any `uv` where it is finite. Two kinds read
/// their own formula there:
/// - an in-volume surface over a base read by its own formula (an analytic kind or a NURBS
///   surface, continued past its domain by its end pieces, the surface's own extension),
///   whose volume map is defined everywhere (row PF4228);
/// - a path sweep ([`crate::procedural::Motion::Path`]): the first and last legs of its
///   motion run on past the path's ends (a line or helix carried on, the twist and the end
///   scale still in proportion to the arc length), as its definition reads them and as a
///   sweep run past its domain is carried (row PF5521), and its profile is a closed form
///   or a NURBS curve continued by its end pieces. Where the run-on frame is not defined
///   (an upright carry whose tangent turns onto its direction) the enclosure is not finite
///   and the point stays undecided, as on any kind kept to its box (row PF5625).
///
/// Every other kind keeps its box: a blend, an offset or a draft wall reads its own solve or
/// fit, and a procedural base nests one. A screw sweep is not read past its box yet.
pub(super) fn reads_past_box(p: &crate::Procedural) -> bool {
    use crate::procedural::{Definition, Motion};
    match p.definition() {
        Definition::InVolume(v) => !matches!(v.base(), crate::Surface::Procedural(_)),
        Definition::Sweep(s) => matches!(s.motion(), Motion::Path(_)),
        _ => false,
    }
}

/// Per direction `n` repeats in, or per direction where it is a surface's net read within a
/// bound over its domain only (`padded`, [`NetPad`]), its domain where the pcurve's values provably stay in
/// it: a NURBS pcurve whose control points lie in the domain along that direction, its
/// weights positive (each value is a convex combination of the points), or a line constant
/// along that direction (an iso line, a seam's pcurve on the cut) at a value in the domain:
/// its interval values there are that value widened by rounding, past the cut. A point past an
/// end by no more than the rounding of a parameter there ([`EDGE_SLACK`], as a net box's
/// edge reads it) is on that end: a fitted seam's points sit on the cut to that rounding, and
/// a fit along a side of a padded net's box on the side ([`NetPad::holds`] reads an enclosure
/// so far past the side on it too, but not the wider one of a piece of the curve).
/// Decided once per pcurve from its exact data, so a seam's pcurve on the cut keeps to
/// its side.
pub(super) fn kept_in(n: &NurbsSurface<3>, pcurve: &Curve2, padded: bool) -> [Option<Ivl>; 2] {
    // Along direction `k`, whether every value of the pcurve is within `[lo, hi]`.
    let within = |k: usize, lo: f64, hi: f64| match pcurve {
        Curve2::Nurbs(c) => {
            c.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0))
                && c.points()
                    .iter()
                    .all(|q| q.get(k).is_some_and(|&x| lo <= x && x <= hi))
        }
        Curve2::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            let (x, dx) = if k == 0 { (o.x, d.x) } else { (o.y, d.y) };
            dx == 0.0 && lo <= x && x <= hi
        }
        _ => false,
    };
    [(ParamAxis::U, 0), (ParamAxis::V, 1)].map(|(axis, k)| {
        if n.period(axis).is_none() && !padded {
            return None;
        }
        let (a, b) = n.knot_vector(axis).ends();
        let slack = |e: f64| EDGE_SLACK * e.abs().max(1.0);
        let (lo, hi) = (a - slack(a), b + slack(b));
        within(k, lo, hi).then(|| Ivl::new(a, b))
    })
}

/// `t` cut back to `kept` where there is one (`t` itself where they do not meet).
pub(super) fn kept_to(t: Ivl, kept: Option<Ivl>) -> Ivl {
    match kept {
        Some(k) if t.lo <= k.hi && k.lo <= t.hi => Ivl::new(t.lo.max(k.lo), t.hi.min(k.hi)),
        _ => t,
    }
}

/// The relative rounding of a parameter at a net box's edge ([`NetPad`]).
const EDGE_SLACK: f64 = 8.0 * f64::EPSILON;

/// A procedural surface read through its net (the pin's `eval_offset_on_net` and
/// approximate-net lift): at a `uv` inside `box_`, the surface is within `bound` of the
/// net, so `|S(p) - C|` is within `bound` of `|N(p) - C|` (the triangle inequality). A
/// `uv` enclosure leaving the box has no such bound: the point is undecided and the piece
/// unbounded, never a pass. An enclosure past an edge by no more than the rounding of a
/// parameter there ([`EDGE_SLACK`] of the edge's magnitude, at least 1) is read on the edge:
/// a pcurve along a face's edge (the generator of a revolution at `u = 0`) is enclosed a
/// rounding past it, and is on it.
///
/// Along a direction in which the surface and its net share a period (`periods`: a closed
/// profile's `v`), a `uv` past the box is a box point moved by whole periods, where both
/// surfaces take the same points: the bound holds there too, so that direction keeps no
/// edge (PF3075: a plane's section round a coil's wire crosses the wire's seam, and its
/// pcurve, unwrapped, runs a little below `v = 0`). The net is read there by whole periods
/// already ([`partials`]).
#[derive(Clone, Copy)]
pub(super) struct NetPad {
    pub(super) bound: f64,
    pub(super) box_: Extent2d,
    pub(super) periods: [Option<f64>; 2],
}

impl NetPad {
    /// The pad of `p` read through its net: its bound over the net's box, an estimate where the
    /// net was fitted without its proof ([`NetPad::proved`]), and the periods the definition and
    /// the net share.
    pub(super) fn of(p: &crate::Procedural) -> Self {
        let net = p.net();
        let own = p.domain();
        let shared =
            |axis: ParamAxis, period: Option<f64>| period.filter(|&q| net.period(axis) == Some(q));
        Self {
            bound: p.bound(),
            box_: net.domain(),
            periods: [
                shared(ParamAxis::U, own.u.period()),
                shared(ParamAxis::V, own.v.period()),
            ],
        }
    }

    /// The pad with its bound proved, where `p`'s is only an estimate, over what `pcurve` reads
    /// of the net along `(lo, hi)` (row PF7877): the cells of the net that hold its image
    /// ([`Procedural::proved_gap_about`](crate::Procedural::proved_gap_about)). It is a bound
    /// along that image alone, and infinite where nothing is proved.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's, from that proof.
    pub(super) fn proved(
        self,
        p: &crate::Procedural,
        pcurve: &Curve2,
        (lo, hi): (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, Short> {
        if !p.pad_is_estimate() {
            return Ok(self);
        }
        let bound = p
            .proved_gap_about(&self.read_by(pcurve, (lo, hi)), budget, stop)
            .map_err(|e| match e {
                SurfaceError::Exhausted(x) => Short::Exhausted(x),
                SurfaceError::Stopped => Short::Stopped,
                _ => Short::Precision,
            })?;
        Ok(Self { bound, ..self })
    }

    /// Boxes in the net's box that hold the image of `pcurve` over `(lo, hi)` (at `lo` where the
    /// two are one), where that lies in it: a piece's enclosure cut to the box, one along a shared
    /// period moved into it by whole periods (in two where it runs over the net's end). A part of
    /// the image past an end that is no period's is in none of them: nothing is said of it here.
    pub(super) fn read_by(&self, pcurve: &Curve2, (lo, hi): (f64, f64)) -> Vec<Extent2d> {
        /// Pieces a stretch between two knots is enclosed in: a curved image's box is taken no
        /// wider than a quarter of the stretch makes it. More only narrows the cells proved.
        const PIECES: usize = 4;
        let (min, max) = (self.box_.min(), self.box_.max());
        let mut out = Vec::new();
        let mut read = |p: Point2<Ivl>| {
            let us = home_stretches(p.x, (min.x, max.x), self.periods[0]);
            let vs = home_stretches(p.y, (min.y, max.y), self.periods[1]);
            for &(u0, u1) in &us {
                for &(v0, v1) in &vs {
                    out.push(Extent2d::from_bounds(u0, v0, u1, v1).unwrap_or(self.box_));
                }
            }
        };
        let cuts = super::cuts_in(lo, hi, &super::knots2(pcurve), |_, _| PIECES);
        if cuts.len() < 2 {
            read(pcurve.point_over(Ivl::from(lo)));
        }
        for w in cuts.windows(2) {
            let &[a, b] = w else { continue };
            read(
                pcurve
                    .jet_over::<Ivl, 0>(Ivl::new(a, b), Approach::Above)
                    .point,
            );
        }
        out
    }

    /// Whether the enclosure `(u, v)` lies in the box, within the rounding at its edges, or
    /// anywhere along a shared period.
    pub(super) fn holds(&self, u: Ivl, v: Ivl) -> bool {
        let (lo, hi) = (self.box_.min(), self.box_.max());
        let within = |x: Ivl, a: f64, b: f64, period: Option<f64>| {
            if period.is_some() {
                return x.lo.is_finite() && x.hi.is_finite();
            }
            let slack = |e: f64| EDGE_SLACK * e.abs().max(1.0);
            a - slack(a) <= x.lo && x.hi <= b + slack(b)
        };
        let [pu, pv] = self.periods;
        within(u, lo.x, hi.x, pu) && within(v, lo.y, hi.y, pv)
    }
}

/// The stretches of `[a, b]`, one direction of a net's box, that hold what `x` reads there: `x`
/// cut to it, or along a period every copy of `x` moved by whole periods that meets it. The moves
/// are [`homed`]'s: the turns either side of the rounded one too, each taken off outward, so a
/// copy that ends at the net's end is found on both sides of it whatever the size of the
/// parameters. The whole of `[a, b]` where `x` is a period wide, or the turns cannot be told
/// apart. Never empty.
fn home_stretches(x: Ivl, (a, b): (f64, f64), period: Option<f64>) -> Vec<(f64, f64)> {
    /// Past this many turns the next one is not another double.
    const TURNS: f64 = 1.0 / f64::EPSILON;
    let whole = vec![(a, b)];
    if !(x.lo.is_finite() && x.hi.is_finite()) {
        return whole;
    }
    let slack = EDGE_SLACK * x.lo.abs().max(x.hi.abs()).max(1.0);
    let x = Ivl::new(round_down(x.lo - slack), round_up(x.hi + slack));
    let Some(q) = period else {
        return vec![(x.lo.clamp(a, b), x.hi.clamp(a, b))];
    };
    let turn = ((x.lo - a) / q).floor();
    if !(x.hi - x.lo < q && turn.abs() < TURNS) {
        return whole;
    }
    let out: Vec<_> = (-2..=2_i32)
        .map(|i| x.sub_ulp(Ivl::from(turn + f64::from(i)).mul_ulp(Ivl::from(q))))
        .filter(|s| s.lo <= b && a <= s.hi)
        .map(|s| (s.lo.max(a), s.hi.min(b)))
        .collect();
    if out.is_empty() { whole } else { out }
}

impl Field for PcurveOnNurbs<'_> {
    /// The gap at the point, on the net.
    type Mark = Ivl;

    fn at(&self, t: f64, budget: &mut Budget, _: &Stop) -> Result<(Bracket, Ivl), Short> {
        budget.charge(1).map_err(Short::Exhausted)?;
        let ti = Ivl::from(t);
        let p = self.pcurve.point_over(ti);
        let p = Point2::new(kept_to(p.x, self.kept[0]), kept_to(p.y, self.kept[1]));
        let g = point_over(self.n, [p.x, p.y]).map_or(Ivl::whole(), |s| {
            norm(sub3(s, ivl3(self.curve.point_over(ti))))
        });
        let Some(pad) = self.net else {
            return Ok((bracket(g.lo.max(0.0), g.hi), g));
        };
        if !pad.holds(p.x, p.y) {
            let d = self.past_box(p, ti);
            return Ok((bracket(round_down(d.lo).max(0.0), d.hi), g));
        }
        Ok((
            bracket(
                round_down(g.lo - pad.bound).max(0.0),
                round_up(g.hi + pad.bound),
            ),
            g,
        ))
    }

    fn over(&self, a: (f64, Ivl), b: (f64, Ivl), _: &mut Budget, _: &Stop) -> Result<f64, Short> {
        Ok(self.piece(a, b))
    }
}

impl PcurveOnNurbs<'_> {
    /// [`Field::over`]'s bound, which does no work to charge.
    fn piece(&self, a: (f64, Ivl), b: (f64, Ivl)) -> f64 {
        let Some(pad) = self.net else {
            return self.on_net(a, b);
        };
        let p = self
            .pcurve
            .jet_over::<Ivl, 0>(Ivl::new(a.0, b.0), Approach::Above)
            .point;
        let p = Point2::new(kept_to(p.x, self.kept[0]), kept_to(p.y, self.kept[1]));
        if !pad.holds(p.x, p.y) {
            let d = self.past_box(p, Ivl::new(a.0, b.0));
            return if d.hi.is_nan() { f64::INFINITY } else { d.hi };
        }
        round_up(self.on_net(a, b) + pad.bound)
    }

    /// `|S(p) - C(t)|` enclosed from the definition over the uv enclosure `p` of the pcurve
    /// over `t` ([`PcurveOnNurbs::past`], [`definition_over`]): the direct enclosure, which
    /// narrows with the piece only linearly, so it is read only where `p` leaves the net's
    /// box. Not finite (the whole line) where there is no such definition or no finite
    /// enclosure there.
    fn past_box(&self, p: Point2<Ivl>, t: Ivl) -> Ivl {
        let Some(s) = self.past.and_then(|def| definition_over(def, p)) else {
            return Ivl::whole();
        };
        let d = norm(sub3(s, ivl3(self.curve.point_over(t))));
        if d.lo.is_finite() && d.hi.is_finite() {
            d
        } else {
            Ivl::whole()
        }
    }
}

/// `S` over the uv box `p` enclosed from `def`'s definition ([`crate::Procedural::eval`]):
/// the box cut at the arcs whose formula the definition picks by its `near`
/// ([`crate::Procedural::near_arcs`], a conic profile's quarters), each part read on its own
/// arc and the parts hulled, as the formula route reads a point (row PF1147). `None` where a
/// direction crosses more breaks than [`super::on_arcs`] cuts at or a part's enclosure is not
/// finite (row PF5625).
pub(super) fn definition_over(def: &crate::Procedural, p: Point2<Ivl>) -> Option<[Ivl; 3]> {
    let [ua, va] = def.near_arcs();
    let us = super::on_arcs(ua, p.x)?;
    let vs = super::on_arcs(va, p.y)?;
    let mut hull: Option<[Ivl; 3]> = None;
    for &u in &us {
        for &v in &vs {
            let part = ivl3(def.eval(u, v, Point2::new(u.mid(), v.mid())));
            if !part.iter().all(|c| c.is_finite()) {
                return None;
            }
            hull = Some(match hull {
                None => part,
                Some(h) => [h[0].hull(part[0]), h[1].hull(part[1]), h[2].hull(part[2])],
            });
        }
    }
    hull
}

impl PcurveOnNurbs<'_> {
    /// The bound over `[a, b]` of `|N(p(t)) - C(t)|`, `N` the NURBS surface (the net).
    fn on_net(&self, (a, ga): (f64, Ivl), (b, gb): (f64, Ivl)) -> f64 {
        let i = Ivl::new(a, b);
        let p = self.pcurve.jet_over::<Ivl, 2>(i, Approach::Above);
        let (x, y) = (
            kept_to(p.point.x, self.kept[0]),
            kept_to(p.point.y, self.kept[1]),
        );
        let Some((s, c1)) = partials::<2>(self.n, [x, y]) else {
            return f64::INFINITY;
        };
        let u = Jet2::new(x, p.d[0].x, p.d[1].x);
        let v = Jet2::new(y, p.d[0].y, p.d[1].y);
        let Some(sj) = chain(&s, u, v) else {
            return f64::INFINITY;
        };
        let c = if let Some(d2) = second_over_run(self.curve, a, b) {
            let c = self.curve.jet_over::<Ivl, 1>(i, Approach::Above);
            jets3(c.point, c.d[0], d2)
        } else {
            let c = jet2_centred(self.curve, i);
            jets3(c.point, c.d[0], c.d[1])
        };
        let joint = piece_bound(minus(sj, c), (ga, gb), b - a, c1);
        if c1 {
            return joint;
        }
        joint.min(self.by_pieces((a, b), u, v, c))
    }

    /// `|S(p(t)) - C(t)|` over `[a, b]` where the box `(u, v)` of the pcurve's jets crosses a
    /// knot line across which the surface is not C1, piece by piece (module docs): the
    /// largest over the surface's polynomial pieces the box meets, each continued over the
    /// whole box, of the chord bound on `P(p(t)) - C(t)` with `|P(p) - C|` at the ends from
    /// that piece. Infinite where a piece cannot be enclosed.
    fn by_pieces(&self, (a, b): (f64, f64), u: Jet2, v: Jet2, c: [Jet2; 3]) -> f64 {
        let Some((us, _)) = homed(self.n, ParamAxis::U, u.f) else {
            return f64::INFINITY;
        };
        let Some((vs, _)) = homed(self.n, ParamAxis::V, v.f) else {
            return f64::INFINITY;
        };
        let ends = [a, b].map(|t| {
            let ti = Ivl::from(t);
            let p = self.pcurve.point_over(ti);
            let p = Point2::new(kept_to(p.x, self.kept[0]), kept_to(p.y, self.kept[1]));
            (p, ivl3(self.curve.point_over(ti)))
        });
        let mut out = 0.0_f64;
        // Each piece continued over the whole box taken off by its part's periods: at each
        // `t`, `S(p(t))` is one of them (the surface repeats by its period).
        for &(ou, _, su) in &us {
            for &(ov, _, sv) in &vs {
                let at = |(p, c): (Point2<Ivl>, [Ivl; 3])| {
                    let p = [p.x.sub_ulp(ou), p.y.sub_ulp(ov)];
                    self.n
                        .partials_over_piece::<0>([su, sv], p, About::Middle)
                        .ok()
                        .map(|j| norm(sub3(j.point(), c)))
                };
                let (Some(ea), Some(eb)) = (at(ends[0]), at(ends[1])) else {
                    return f64::INFINITY;
                };
                let (u, v) = (shifted(u, ou), shifted(v, ov));
                let Some(sj) = self
                    .n
                    .partials_over_piece::<2>([su, sv], [u.f, v.f], About::Middle)
                    .ok()
                    .and_then(|s| chain(&s, u, v))
                else {
                    return f64::INFINITY;
                };
                let x = vector_bound(minus(sj, c), (ea, eb), b - a);
                if x.is_nan() {
                    return f64::INFINITY;
                }
                out = out.max(x);
            }
        }
        out
    }
}

/// [`row_gap`] for a row anywhere in the net, and through a procedural surface's net: the
/// pcurve is the line `p(t) = (t, at)` (or `(at, t)`) and the edge's curve is on the net's
/// knots along it (a screw wall's row through a profile point, `PF34`); or `p(t) = (-t, at)`
/// and the curve is the row reversed, on its knots negated (the other wall's). The net's row at
/// `at` has the homogeneous points `Q_i = sum_j N_j(at) W_ij`, enclosed from the net's
/// points `W_ij = (w P, w)` and the basis at `at` (Cox-de Boor in [`Ivl`]), and
/// `S(p(t)) = sum B_i Q_i / sum B_i q_i` (`q_i` their weights) on the same basis `B` as
/// `C(t) = sum B_i P~_i / sum B_i w_i`. With `B` not negative and summing to one, so that
/// `|C| <= max |P_i|` (positive weights), their difference is at most
/// `(max |Q_i - P~_i| + max |P_i| max |q_i - w_i|) / min q_i`. Through a procedural
/// surface's net, `pad`'s bound is added where the line lies in its box ([`NetPad`]), and
/// the row is not taken where it leaves it. `None` where the shapes differ: the search
/// decides those.
///
/// A polynomial net's row is also taken for a straight pcurve that stands a little off the
/// row's own parameter (the pin's `row_parameter_shift` and `spline_speed`, #26763: a loft's
/// rails are rows of its walls' nets, and the trims a boolean drops onto them stand about
/// 1e-10 off): `p(t) = (x(t), y(t))`, affine, with `x(t)` near `τ(t) = ±t`. Then
/// `|C(t) - S(p(t))| <= |C(t) - R(τ(t))| + |R(τ(t)) - R(x(t))| + |S(x(t), at) - S(x(t), y(t))|`,
/// `R` the row at `at`: the first term is the bound above, the second at most the row's
/// speed ([`row_speed`]) times `sup |x - τ|`, which is affine and so largest at an end; the
/// third is zero for a constant `y`, and for a `y` that drifts (the pin's two-row case) on a
/// net of degree one and two lines across, `S(x, y) = (1 - β) R_0(x) + β R_1(x)`, so at most
/// `max_j |P_j1 - P_j0|` times the largest `|Δβ|`, again at an end. A rational net is taken
/// only on its own parameter, as before (the pin's speed is of weights 1).
///
/// A polynomial Bézier curve on knots other than the row's (row SD7: a crease region's rail,
/// the law's polynomial along the round net's row) is first written on the row's knots,
/// enclosed ([`bezier_on_knots`]): the same curve, so the bound above holds with those
/// points. Only on the row's own parameter, run forwards.
pub(super) fn iso_row_gap(
    n: &NurbsSurface<3>,
    pcurve: &Curve2,
    curve: &Curve,
    (lo, hi): (f64, f64),
    pad: Option<NetPad>,
) -> Option<f64> {
    let Curve::Nurbs(c) = curve else {
        return None;
    };
    let ends = straight_ends(pcurve, (lo, hi))?;
    let [[x0, y0], [x1, y1]] = ends;
    let fixed = |a: Ivl, b: Ivl| a.lo == a.hi && b.lo == a.lo && b.hi == a.lo;
    // The held parameter's axis: the coordinate that stays put (exactly, or else the one
    // that moves less), and whether the curve runs the row backwards (`C(t)` the row at `-t`).
    let (axis, [s0, s1], [h0, h1]) = if fixed(y0, y1) {
        (ParamAxis::V, [x0, x1], [y0, y1])
    } else if fixed(x0, x1) {
        (ParamAxis::U, [y0, y1], [x0, x1])
    } else if (y1.mid() - y0.mid()).abs() <= (x1.mid() - x0.mid()).abs() {
        (ParamAxis::V, [x0, x1], [y0, y1])
    } else {
        (ParamAxis::U, [y0, y1], [x0, x1])
    };
    let back = s1.mid() < s0.mid();
    let along = match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    let kv = n.knot_vector(axis);
    let (a, b) = kv.ends();
    let drift = !fixed(h0, h1);
    let at = if drift { h0.mid().clamp(a, b) } else { h0.lo };
    let dom = c.domain();
    if !(a <= at && at <= b && dom.min() <= lo && hi <= dom.max() && lo <= hi) {
        return None;
    }
    let row = n.knot_vector(along);
    let same = if back {
        // The row's knots negated and reversed: `C(t)` is the row at `-t`.
        row.degree() == c.degree()
            && row.knots().len() == c.knots().len()
            && row
                .knots()
                .iter()
                .rev()
                .zip(c.knots())
                .all(|(r, k)| -*r == *k)
    } else {
        row == c.knot_vector()
    };
    // A polynomial Bézier edge along a row on other knots (a crease region's rail, the law's
    // polynomial on the net's row, row SD7): its control points on the row's knots, enclosed.
    let refined = if same {
        None
    } else if back {
        return None;
    } else {
        Some(bezier_on_knots(c, row)?)
    };
    // `sup |x - τ|` over the pcurve, at its ends: zero on the row's own parameter.
    // (`|s - x|` enclosed, 0 where `s` is `x` exactly)
    let gap_to = |s: Ivl, x: f64| {
        if s.lo == x && s.hi == x {
            0.0
        } else {
            (s - Ivl::from(x)).mag()
        }
    };
    let tau = |t: f64| if back { -t } else { t };
    let shift = gap_to(s0, tau(lo)).max(gap_to(s1, tau(hi)));
    let (ra, rb) = row.ends();
    let on_row = |s: Ivl| ra <= s.lo && s.hi <= rb;
    let off_own = shift > 0.0 || drift;
    if off_own && (refined.is_some() || !(n.weights().is_none() && on_row(s0) && on_row(s1))) {
        return None;
    }
    // A drift only across a net of degree one and two lines, inside it.
    let held_in = |h: Ivl| a <= h.lo && h.hi <= b;
    if drift && !(kv.degree() == 1 && kv.knots().len() == 4 && held_in(h0) && held_in(h1)) {
        return None;
    }
    if let Some(pad) = pad {
        let (s, h) = (s0.hull(s1), h0.hull(h1));
        let (u, v) = match axis {
            ParamAxis::V => (s, h),
            ParamAxis::U => (h, s),
        };
        if !pad.holds(u, v) {
            return None;
        }
    }
    let (k, basis) = basis_at(kv, at)?;
    let q = kv.degree();
    let first = k.checked_sub(q)?;
    let net = n.points();
    let (wnet, weights) = (n.weighted_points(), n.weights());
    let count = refined.as_ref().map_or_else(|| c.points().len(), Vec::len);
    // The net's homogeneous point `(i, j)` along the curve's index `i` (the row's
    // `count - 1 - i` where the curve runs it backwards).
    let net_at = |i: usize, j: usize| -> Option<([f64; 3], f64)> {
        let i = if back { count.checked_sub(1 + i)? } else { i };
        let (r, col) = match axis {
            ParamAxis::V => (i, j),
            ParamAxis::U => (j, i),
        };
        match (wnet, weights) {
            (Some(wp), Some(w)) => Some((*wp.get(r, col)?, *w.get(r, col)?)),
            _ => Some((*net.get(r, col)?, 1.0)),
        }
    };
    let curve_w = |i: usize| -> Option<([Ivl; 3], f64)> {
        if let Some(r) = &refined {
            return Some((*r.get(i)?, 1.0));
        }
        match (c.weighted_points(), c.weights()) {
            (Some(wp), Some(w)) => Some((wp.get(i)?.map(Ivl::from), *w.get(i)?)),
            _ => Some((c.points().get(i)?.map(Ivl::from), 1.0)),
        }
    };
    let mut gap = Ivl::from(0.0);
    let mut off = Ivl::from(0.0);
    let mut least = f64::INFINITY;
    let mut qs = Vec::with_capacity(if off_own { count } else { 0 });
    for i in 0..count {
        let mut qi = [Ivl::from(0.0); 3];
        let mut wi = Ivl::from(0.0);
        for (l, nl) in basis.iter().enumerate() {
            let (p, w) = net_at(i, first + l)?;
            qi = [
                qi[0] + *nl * Ivl::from(p[0]),
                qi[1] + *nl * Ivl::from(p[1]),
                qi[2] + *nl * Ivl::from(p[2]),
            ];
            wi = wi + *nl * Ivl::from(w);
        }
        let (p, w) = curve_w(i)?;
        let g = norm(sub3(qi, p));
        gap = Ivl::from(gap.hi.max(g.hi));
        off = Ivl::from(off.hi.max((wi - Ivl::from(w)).mag()));
        least = least.min(wi.lo);
        if off_own {
            qs.push(qi);
        }
    }
    if !least.is_finite() || least <= 0.0 {
        return None;
    }
    let size = match &refined {
        Some(r) => r.iter().map(|p| norm(*p).hi).fold(0.0, f64::max),
        None => c
            .points()
            .iter()
            .map(|p| norm(p.map(Ivl::from)).hi)
            .fold(0.0, f64::max),
    };
    let mut upper = (gap + Ivl::from(size) * off) / Ivl::from(least);
    if shift > 0.0 {
        // The row's speed in the curve's parameter (its knots are the row's, or the row's
        // negated and reversed, so the speed is the row's either way).
        upper = upper + Ivl::from(row_speed(&qs, c.knots(), c.degree())?) * Ivl::from(shift);
    }
    if drift {
        let mut spread = 0.0_f64;
        for i in 0..count {
            let (p0, _) = net_at(i, 0)?;
            let (p1, _) = net_at(i, 1)?;
            spread = spread.max(norm(sub3(p1.map(Ivl::from), p0.map(Ivl::from))).hi);
        }
        let moved = gap_to(h0, at).max(gap_to(h1, at));
        let beta = (Ivl::from(moved) / (Ivl::from(b) - Ivl::from(a))).hi;
        upper = upper + Ivl::from(spread) * Ivl::from(beta);
    }
    let upper = match pad {
        Some(pad) => upper + Ivl::from(pad.bound),
        None => upper,
    };
    upper.hi.is_finite().then_some(upper.hi)
}

/// The ends `p(lo)` and `p(hi)` of a straight pcurve over `[lo, hi]`, enclosed: a line, or a
/// polynomial NURBS curve of degree one and two points (the pin's trims). An affine `p` takes
/// its extremes in each coordinate at the ends. `None` for any other pcurve.
fn straight_ends(pcurve: &Curve2, (lo, hi): (f64, f64)) -> Option<[[Ivl; 2]; 2]> {
    match pcurve {
        Curve2::Line(line) => {
            let (o, d) = (line.origin(), line.direction());
            // (exact where the coordinate is held, or is `±t`: [`Ivl`]'s sums widen by an
            // ulp even where they are exact)
            let coord = |o: f64, d: f64, t: f64| {
                if d == 0.0 {
                    Ivl::from(o)
                } else if o == 0.0 && (d == 1.0 || d == -1.0) {
                    Ivl::from(d * t)
                } else {
                    Ivl::from(o) + Ivl::from(t) * Ivl::from(d)
                }
            };
            let at = |t: f64| [coord(o.x, d.x, t), coord(o.y, d.y, t)];
            Some([at(lo), at(hi)])
        }
        Curve2::Nurbs(p) => {
            let ([p0, p1], [k0, k1]) = (
                <[[f64; 2]; 2]>::try_from(p.points()).ok()?,
                [p.domain().min(), p.domain().max()],
            );
            if p.degree() != 1 || p.weights().is_some() || k0 >= k1 || lo < k0 || hi > k1 {
                return None;
            }
            let span = Ivl::from(k1) - Ivl::from(k0);
            let at = |t: f64| {
                // at an end of its knots the line is its end point (PF4299): the
                // enclosure below widens it by an ulp, past a side of the net it runs along
                let exact = |[x, y]: [f64; 2]| [Ivl::from(x), Ivl::from(y)];
                if t == k0 {
                    return exact(p0);
                }
                if t == k1 {
                    return exact(p1);
                }
                let (f, g) = (Ivl::from(k1) - Ivl::from(t), Ivl::from(t) - Ivl::from(k0));
                let mix = |a: f64, b: f64| {
                    if a == b {
                        Ivl::from(a)
                    } else {
                        (Ivl::from(a) * f + Ivl::from(b) * g) / span
                    }
                };
                let ([ax, ay], [bx, by]) = (p0, p1);
                [mix(ax, bx), mix(ay, by)]
            };
            Some([at(lo), at(hi)])
        }
        _ => None,
    }
}

/// A bound on the speed `|r'|` of the polynomial B-spline of degree `p` with the control
/// points `qs` (enclosed) over the knots `k`, whatever the knots' multiplicities (the pin's
/// `spline_speed`): `r'` is the B-spline of degree `p - 1` with the control points
/// `p (Q_(i+1) - Q_i) / (k_(i+p+1) - k_(i+1))` (a span of zero length gives none), so
/// `|r'|` is at most the largest of their lengths (its basis is not negative and sums to
/// one). `None` for data not of that shape or a bound that is not finite.
fn row_speed(qs: &[[Ivl; 3]], k: &[f64], p: usize) -> Option<f64> {
    if p == 0 || k.len() != qs.len().checked_add(p + 1)? {
        return None;
    }
    let mut most = 0.0_f64;
    for (i, pair) in qs.windows(2).enumerate() {
        let (Some(&d0), Some(&d1)) = (pair.first(), pair.get(1)) else {
            return None;
        };
        let span = Ivl::from(*k.get(i + p + 1)?) - Ivl::from(*k.get(i + 1)?);
        if span.hi <= 0.0 {
            continue;
        }
        if !span.is_positive() {
            return None;
        }
        let q = Ivl::from(p as f64) * Ivl::from(norm(sub3(d1, d0)).hi) / span;
        most = most.max(q.hi);
    }
    most.is_finite().then_some(most)
}

/// The control points of the polynomial Bézier curve `c` written on the clamped knots `row`
/// of no lower degree over the same domain, enclosed: `c` raised to the row's degree `q`
/// (`P'_i = sum_j C(p, j) C(q - p, i - j) / C(q, i) P_j`), then each point the blossom of
/// the raised curve at the row's knots `t_{i+1}, ..., t_{i+q}` (de Casteljau with those
/// arguments, de Boor's identity for B-spline control points), all in [`Ivl`]. Exact but for
/// the rounding the intervals hold. `None` for a curve that is not one polynomial Bézier
/// piece, or knots of lower degree, unclamped, or over another domain.
fn bezier_on_knots(c: &scx_nurbs::NurbsCurve<3>, row: &KnotVector) -> Option<Vec<[Ivl; 3]>> {
    let (p, q) = (c.degree(), row.degree());
    let ck = c.knots();
    let (a, b) = (*ck.first()?, *ck.last()?);
    let clamped = |k: &[f64], d: usize| {
        k.len() >= 2 * (d + 1)
            && k.get(..=d).is_some_and(|s| s.iter().all(|x| *x == a))
            && k.get(k.len() - d - 1..)
                .is_some_and(|s| s.iter().all(|x| *x == b))
    };
    let rk = row.knots();
    if c.weights().is_some()
        || q < p
        || a.partial_cmp(&b) != Some(core::cmp::Ordering::Less)
        || ck.len() != 2 * (p + 1)
        || !clamped(ck, p)
        || !clamped(rk, q)
    {
        return None;
    }
    let of = Ivl::from;
    // the binomial C(n, k), exact in f64 for the degrees a net has
    let choose = |n: usize, k: usize| -> f64 {
        (0..k).fold(1.0, |acc, i| acc * ((n - i) as f64) / ((i + 1) as f64))
    };
    let pts = c.points();
    let mut raised = Vec::with_capacity(q + 1);
    for i in 0..=q {
        let mut s = [of(0.0); 3];
        for j in i.saturating_sub(q - p)..=i.min(p) {
            let w = of(choose(p, j)) * of(choose(q - p, i - j)) / of(choose(q, i));
            let pj = pts.get(j)?;
            s = [
                s[0] + w * of(pj[0]),
                s[1] + w * of(pj[1]),
                s[2] + w * of(pj[2]),
            ];
        }
        raised.push(s);
    }
    let span = of(b) - of(a);
    let count = rk.len().checked_sub(q + 1)?;
    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let mut pts = raised.clone();
        for (level, t) in rk.get(i + 1..=i + q)?.iter().enumerate() {
            let s = (of(*t) - of(a)) / span;
            let r = of(1.0) - s;
            for j in 0..q - level {
                let (x, y) = (*pts.get(j)?, *pts.get(j + 1)?);
                *pts.get_mut(j)? = [
                    r * x[0] + s * y[0],
                    r * x[1] + s * y[1],
                    r * x[2] + s * y[2],
                ];
            }
        }
        out.push(*pts.first()?);
    }
    Some(out)
}

/// The span `k` holding `t` and the nonzero basis values `N_{k-q..=k}(t)` there, enclosed
/// (Piegl-Tiller A2.2 in [`Ivl`]); `None` past the domain.
fn basis_at(kv: &KnotVector, t: f64) -> Option<(usize, Vec<Ivl>)> {
    let k = kv.span(t, Approach::Above).ok()?;
    let q = kv.degree();
    let knots = kv.knots();
    let of = Ivl::from;
    let mut out = vec![of(0.0); q + 1];
    let mut left = vec![of(0.0); q + 1];
    let mut right = vec![of(0.0); q + 1];
    *out.first_mut()? = of(1.0);
    for j in 1..=q {
        *left.get_mut(j)? = of(t) - of(*knots.get(k + 1 - j)?);
        *right.get_mut(j)? = of(*knots.get(k + j)?) - of(t);
        let mut saved = of(0.0);
        for r in 0..j {
            let (rr, lr) = (*right.get(r + 1)?, *left.get(j - r)?);
            let den = rr + lr;
            if !den.is_positive() {
                return None;
            }
            let temp = *out.get(r)? / den;
            *out.get_mut(r)? = saved + rr * temp;
            saved = lr * temp;
        }
        *out.get_mut(j)? = saved;
    }
    Some((k, out))
}

/// `sup |S(p(t)) - C(t)|` over `[lo, hi]` from the control points alone, where the pcurve
/// runs along a clamped end of the net and the edge's curve is that end's row on the same
/// knots and weights (a blend's rails are: the curve is the row, copied): `S(p(t))` and
/// `C(t)` are then `sum R_i(t) Q_i` and `sum R_i(t) P_i` with one rational basis, which is
/// not negative and sums to one inside the domain, so their difference is at most
/// `max |Q_i - P_i|`. Over homogeneous points of equal weight `w_i`, that is
/// `|w Q_i - w P_i| / w_i`. `None` where the shapes differ: the search decides those.
pub(super) fn row_gap(
    n: &NurbsSurface<3>,
    pcurve: &Curve2,
    curve: &Curve,
    (lo, hi): (f64, f64),
) -> Option<f64> {
    let (Curve2::Line(line), Curve::Nurbs(c)) = (pcurve, curve) else {
        return None;
    };
    let (o, d) = (line.origin(), line.direction());
    // `p(t) = o + t d` is `(t, o.y)` or `(o.x, t)` exactly: the held parameter's axis.
    let (axis, at) = if d.x == 1.0 && d.y == 0.0 && o.x == 0.0 {
        (ParamAxis::V, o.y)
    } else if d.x == 0.0 && d.y == 1.0 && o.y == 0.0 {
        (ParamAxis::U, o.x)
    } else {
        return None;
    };
    let kv = n.knot_vector(axis);
    let (a, b) = kv.ends();
    if !(kv.is_clamped() && (at == a || at == b)) {
        return None;
    }
    let dom = c.domain();
    if !(dom.min() <= lo && hi <= dom.max()) {
        return None;
    }
    // At a clamped end the iso is exactly the outer control row
    // or column. Read it in place: extracting the iso would copy
    // every line of the wall even for an incompatible edge.
    let free = match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    if n.knot_vector(free) != c.knot_vector() {
        return None;
    }
    let held = if at == a {
        0
    } else {
        kv.point_count().checked_sub(1)?
    };
    let mut out = 0.0_f64;
    for (i, &point) in c.points().iter().enumerate() {
        let (r, col) = match axis {
            ParamAxis::U => (held, i),
            ParamAxis::V => (i, held),
        };
        let (q, p, w) = match (
            n.weighted_points(),
            n.weights(),
            c.weighted_points(),
            c.weights(),
        ) {
            (Some(qw), Some(wq), Some(pw), Some(wp)) => {
                let w = *wq.get(r, col)?;
                if w != *wp.get(i)? || w <= 0.0 {
                    return None;
                }
                (*qw.get(r, col)?, *pw.get(i)?, w)
            }
            (None, None, None, None) => (*n.points().get(r, col)?, point, 1.0),
            _ => return None,
        };
        let lift = |x: [f64; 3]| x.map(Ivl::from);
        let g = norm(sub3(lift(q), lift(p))) / Ivl::from(w);
        let x = g.hi;
        if !x.is_finite() {
            return None;
        }
        out = out.max(x);
    }
    Some(out)
}

// ---------------------------------------------------------------------------------------
// A curve against a NURBS surface.

/// A point's nearest on the surface: the foot's `uv`, `S` there and `C(t)` enclosed, and
/// `|C(t) - S(foot)|` enclosed.
#[derive(Clone, Copy)]
pub(super) struct Foot {
    uv: Point2,
    s: [Ivl; 3],
    c: [Ivl; 3],
    g: Ivl,
}

/// `sup_t min_uv |C(t) - S(uv)|` on a NURBS surface.
pub(super) struct CurveToNurbs<'a> {
    curve: &'a Curve,
    n: &'a NurbsSurface<3>,
    /// The net box's diagonal and centre, for the nearest point search's gap.
    diagonal: f64,
    centre: [f64; 3],
    /// The gap each point's nearest point search may certify (`Aim::point_gap`).
    wide: f64,
}

impl<'a> CurveToNurbs<'a> {
    pub(super) fn new(curve: &'a Curve, n: &'a NurbsSurface<3>, wide: f64) -> Self {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in n.points().points() {
            for ((l, h), &x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
                *l = l.min(x);
                *h = h.max(x);
            }
        }
        let ([l0, l1, l2], [h0, h1, h2]) = (lo, hi);
        let side = |l: f64, h: f64| Ivl::from(h) - Ivl::from(l);
        let d = norm([side(l0, h0), side(l1, h1), side(l2, h2)]);
        let mid = |l: f64, h: f64| l + (h - l) / 2.0;
        Self {
            curve,
            n,
            diagonal: d.hi,
            centre: [mid(l0, h0), mid(l1, h1), mid(l2, h2)],
            wide,
        }
    }
}

/// The bound of a piece with `S` held at `s`, `|C - s|` at the ends `ends`.
fn held(cj: [Jet2; 3], s: [Ivl; 3], ends: (Ivl, Ivl), h: f64) -> f64 {
    let d = minus(cj, s.map(Jet2::lift_ivl));
    let b = vector_bound(d, ends, h);
    if b.is_nan() { f64::INFINITY } else { b }
}

/// The bound over `[ta, tb]` of `|C(t) - S(uv(t))|` for the feet joined linearly, `uv(t) =
/// uv_a + k (t - ta)`, from the curve's jet `cj` over the piece and `|C - S|` at the ends;
/// infinite where the surface's partials over the feet's box are not enclosed.
pub(super) fn linear_gap(
    n: &NurbsSurface<3>,
    cj: [Jet2; 3],
    (ta, uva, ga): (f64, Point2, Ivl),
    (tb, uvb, gb): (f64, Point2, Ivl),
) -> f64 {
    let h = tb - ta;
    let span = Ivl::from(tb) - Ivl::from(ta);
    let k = |a: f64, b: f64| (Ivl::from(b) - Ivl::from(a)) / span;
    let range = |a: f64, b: f64| Ivl::new(a.min(b), a.max(b));
    let (bu, bv) = (range(uva.x, uvb.x), range(uva.y, uvb.y));
    let Some((s, c1)) = partials::<2>(n, [bu, bv]) else {
        return f64::INFINITY;
    };
    let zero = Ivl::from(0.0);
    let u = Jet2::new(bu, k(uva.x, uvb.x), zero);
    let v = Jet2::new(bv, k(uva.y, uvb.y), zero);
    chain(&s, u, v).map_or(f64::INFINITY, |sj| {
        piece_bound(minus(cj, sj), (ga, gb), h, c1)
    })
}

/// A [`Short`] for the nearest point search's error.
pub(super) fn short(e: SurfaceError) -> Short {
    match e {
        SurfaceError::Exhausted(x) => Short::Exhausted(x),
        SurfaceError::Stopped => Short::Stopped,
        SurfaceError::Defect { reason } => Short::Defect(reason),
        _ => Short::Defect("the nearest point search failed"),
    }
}

impl Field for CurveToNurbs<'_> {
    type Mark = Foot;

    fn at(&self, t: f64, budget: &mut Budget, stop: &Stop) -> Result<(Bracket, Foot), Short> {
        budget.charge(1).map_err(Short::Exhausted)?;
        let c = ivl3(self.curve.point_over(Ivl::from(t)));
        let q = self.curve.point(t);
        let qi = [Ivl::from(q.x), Ivl::from(q.y), Ivl::from(q.z)];
        let (inv, gap) =
            nurbs_invert::invert_gapped(self.n, q, None, None, self.wide, budget, stop)
                .map_err(short)?;
        let foot = inv.foot();
        let uv = foot.at;
        let Foot { s, g, .. } = self.held_at(c, uv);
        // The query's distance from the true `C(t)`; the search's gap for this query; how
        // far the search's own distance (in doubles, at its rounded point) may sit below
        // the true one at its foot.
        let cq = norm(sub3(c, qi)).mag();
        let off = norm(sub3(qi, self.centre.map(Ivl::from))).mag();
        let eps = round_up(GAP_REL * round_up(round_up(1.5 * self.diagonal) + off)).max(gap);
        let fp = foot.point;
        let rounded = norm(sub3(s, [Ivl::from(fp.x), Ivl::from(fp.y), Ivl::from(fp.z)])).mag();
        let rounded = round_up(rounded + round_up(8.0 * f64::EPSILON * foot.distance));
        let pad = round_up(round_up(2.0 * round_up(cq + eps)) + rounded);
        let lower = round_down(g.lo - pad);
        Ok((bracket(lower, g.hi), Foot { uv, s, c, g }))
    }

    fn over(&self, a: (f64, Foot), b: (f64, Foot), _: &mut Budget, _: &Stop) -> Result<f64, Short> {
        Ok(self.piece(a, b))
    }

    /// Newton alone ([`nurbs_invert::local_foot`]) from the `uv` of the neighbours' feet
    /// joined linearly (the one foot, where they are one point): any point of the surface bounds the nearest distance above, so where
    /// `|C(t) - S(uv)|` is at most `floor` the point is shown under it without the global
    /// search that [`Field::at`] runs to bound it below. Its mark is that point, which the
    /// piece bounds may use as they use a foot (each holds for any point of the surface). A
    /// `floor` below zero is never met (a distance is not negative): no work is done.
    fn under(
        &self,
        t: f64,
        (ta, fa): (f64, Foot),
        (tb, fb): (f64, Foot),
        floor: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Bracket, Foot)>, Short> {
        if floor.is_nan() || floor < 0.0 {
            return Ok(None);
        }
        budget.charge(1).map_err(Short::Exhausted)?;
        let k = if tb > ta { (t - ta) / (tb - ta) } else { 0.0 };
        let seed = Point2::new(
            fa.uv.x + (fb.uv.x - fa.uv.x) * k,
            fa.uv.y + (fb.uv.y - fa.uv.y) * k,
        );
        let q = self.curve.point(t);
        let Some((uv, _)) =
            nurbs_invert::local_foot(self.n, q, seed, budget, stop).map_err(short)?
        else {
            return Ok(None);
        };
        let c = ivl3(self.curve.point_over(Ivl::from(t)));
        let foot = self.held_at(c, uv);
        Ok((foot.g.hi <= floor).then(|| (bracket(0.0, foot.g.hi), foot)))
    }
}

impl CurveToNurbs<'_> {
    /// The mark of `C(t)`, enclosed as `c`, held at the surface's point at `uv`.
    fn held_at(&self, c: [Ivl; 3], uv: Point2) -> Foot {
        let s = point_over(self.n, [Ivl::from(uv.x), Ivl::from(uv.y)]).unwrap_or([Ivl::whole(); 3]);
        let g = norm(sub3(c, s));
        Foot { uv, s, c, g }
    }

    /// [`Field::over`]'s bound, which does no work to charge.
    fn piece(&self, (ta, fa): (f64, Foot), (tb, fb): (f64, Foot)) -> f64 {
        let h = tb - ta;
        let i = Ivl::new(ta, tb);
        // `C''` met with its centred form, as the pcurve gap takes it (research 80, EC2d):
        // the search's cuts are the curve's knots, so each piece is one polynomial piece
        // of it. On fillets 25210's band gap: 15,721 pieces cut to 3,581 (PF2338).
        let cj = jet2_centred(self.curve, i);
        let cj = jets3(cj.point, cj.d[0], cj.d[1]);
        let best = held(cj, fa.s, (fa.g, norm(sub3(fb.c, fa.s))), h).min(held(
            cj,
            fb.s,
            (norm(sub3(fa.c, fb.s)), fb.g),
            h,
        ));
        best.min(linear_gap(self.n, cj, (ta, fa.uv, fa.g), (tb, fb.uv, fb.g)))
    }
}
