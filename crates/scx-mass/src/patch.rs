// Written for solidcorex. Apache-2.0.
//! A surface and a trim evaluated in [`Ser`]: one smooth patch of the surface (the analytic
//! kinds' arc, a NURBS surface's knot span, picked by a point `near` inside it) at series
//! `u` and `v`, and a curve's Taylor coefficients at a point or over a box.

use scx_curve::{Curve, Curve2};
use scx_num::domain::ParamDomain;
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_num::ring::Ring;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::tseries::{LEN, SMALL, SMALL_TOP, Ser};

/// A point in series.
pub(crate) type P3<const L: usize = LEN> = [Ser<L>; 3];

/// Why a patch cannot be evaluated: a kind this method has no series for, or a NURBS span
/// or point outside the surface's tables.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum PatchFail {
    /// The surface kind has no series form.
    Kind,
    /// A NURBS table read failed.
    Table,
}

/// The period a closed net's copies repeat by along `axis`, as the surface's domain states
/// it: a NURBS surface's own; a procedural surface's where its net spans exactly one period
/// there (its uv is the definition's, so the net's knots run from the domain's base a whole
/// period on); anything else no period ([`ParamDomain::Unbounded`]), read as given.
pub(crate) fn copies(s: &Surface, axis: ParamAxis) -> ParamDomain {
    let d = s.domain();
    let d = match axis {
        ParamAxis::U => d.u,
        ParamAxis::V => d.v,
    };
    match (s, d) {
        (Surface::Nurbs(_), _) => d,
        (Surface::Procedural(p), ParamDomain::Periodic { period, base, .. }) => {
            let (lo, hi) = p.net().knot_vector(axis).ends();
            if lo == base && hi == base + period {
                d
            } else {
                ParamDomain::Unbounded
            }
        }
        _ => ParamDomain::Unbounded,
    }
}

/// `S(u, v)` on the patch holding `near`.
pub(crate) fn eval<const L: usize>(
    s: &Surface,
    u: &Ser<L>,
    v: &Ser<L>,
    near: Point2,
) -> Result<P3<L>, PatchFail> {
    let (u, v) = (*u, *v);
    let p = match s {
        Surface::Plane(p) => p.eval(u, v, near),
        Surface::Cylinder(c) => c.eval(u, v, near),
        Surface::Cone(c) => c.eval(u, v, near),
        Surface::Sphere(c) => c.eval(u, v, near),
        Surface::Torus(c) => c.eval(u, v, near),
        // A NURBS surface, or a procedural surface's net (the series are the net's, and the
        // gap to the definition is added by the caller, [`crate::enclose`]'s allowance, not
        // read here), each read on its own copy of a period (PF826, PF1163).
        Surface::Nurbs(_) | Surface::Procedural(_) => {
            let n = s.net().ok_or(PatchFail::Kind)?;
            let (u, nu) = own_copy(copies(s, ParamAxis::U), n.knots(ParamAxis::U), u, near.x);
            let (v, nv) = own_copy(copies(s, ParamAxis::V), n.knots(ParamAxis::V), v, near.y);
            return nurbs(n, &u, &v, Point2::new(nu, nv));
        }
        _ => return Err(PatchFail::Kind),
    };
    Ok([p.x, p.y, p.z])
}

/// A closed net's parameter series moved by whole periods onto the net's own knots, with
/// `near`, where its range lies on another copy (PF826). The net's tables hold one period:
/// read there, the end span's formula continued a period past the cut is no longer the
/// surface, and an enclosure of a face put on the copy below its net's own is only as
/// narrow as its strips to the 3D edges. A range that straddles a cut, and a direction with
/// no period, are as given; so is a range a rounding past the cut ([`ParamDomain::up_to_cut`]).
///
/// What is on the net's own `knots` is there already: one whose period does not meet its last knot
/// to the bit has spans past `base + period` (row PF9314).
fn own_copy<const L: usize>(d: ParamDomain, knots: &[f64], x: Ser<L>, near: f64) -> (Ser<L>, f64) {
    let ParamDomain::Periodic { period, base, .. } = d else {
        return (x, near);
    };
    let m = ((near - base) / period).floor();
    if base <= near && knots.last().is_some_and(|&end| near < end) {
        return (x, near);
    }
    if m == 0.0 || !m.is_finite() {
        return (x, near);
    }
    let shift = Ivl::from(m) * Ivl::from(period);
    let moved = x - Ser::constant(shift, Ser::<L>::TOP);
    let c = moved.at(0, 0);
    let (lo, hi) = d.up_to_cut(c.lo, c.hi);
    let end = base + period;
    if base <= lo && hi <= end {
        (moved, (near - m * period).clamp(base, end))
    } else {
        (x, near)
    }
}

/// A polynomial in `d = x - m`: its coefficients, lowest first.
type Poly = Vec<Ivl>;

/// The `p + 1` basis functions of degree `p` on span `i` as polynomials in `d = x - m`
/// (Cox-de Boor on polynomials, every knot difference a constant, so nothing divides by a
/// polynomial): the span's own formula, exact up to rounding, continued past the span where
/// `x` reaches past it.
fn basis(knots: &[f64], p: usize, i: usize, m: f64) -> Result<Vec<Poly>, PatchFail> {
    let k = |j: usize| knots.get(j).copied().ok_or(PatchFail::Table);
    let below = |j: usize| (i + 1).checked_sub(j).ok_or(PatchFail::Table);
    let zero = Ivl::from(0.0);
    let mut n: Vec<Poly> = vec![vec![zero]; p + 1];
    if let Some(f) = n.first_mut() {
        *f = vec![Ivl::from(1.0)];
    }
    // left[j] = x - U[i + 1 - j] = (m - U[i + 1 - j]) + d; right[j] = U[i + j] - x.
    let (mut left, mut right) = (vec![zero; p + 1], vec![zero; p + 1]);
    let mx = Ivl::from(m);
    for j in 1..=p {
        if let (Some(l), Some(r)) = (left.get_mut(j), right.get_mut(j)) {
            *l = mx - Ivl::from(k(below(j)?)?);
            *r = Ivl::from(k(i + j)?) - mx;
        }
    }
    // `q (a + s d)`, `s` = 1 for a left factor, -1 for a right one.
    let lin = |q: &Poly, a: Ivl, s: f64| -> Poly {
        let mut out = vec![zero; q.len() + 1];
        for (e, &c) in q.iter().enumerate() {
            if let Some(o) = out.get_mut(e) {
                *o = *o + c * a;
            }
            if let Some(o) = out.get_mut(e + 1) {
                *o = *o + c * Ivl::from(s);
            }
        }
        out
    };
    for j in 1..=p {
        let mut saved: Poly = vec![zero];
        for r in 0..j {
            // right[r + 1] + left[j - r] = U[i + r + 1] - U[i + 1 - j + r], free of x.
            let width = Ivl::from(k(i + r + 1)?) - Ivl::from(k(below(j - r)?)?);
            let inv = Ivl::from(1.0) / width;
            let temp: Poly = n
                .get(r)
                .ok_or(PatchFail::Table)?
                .iter()
                .map(|&c| c * inv)
                .collect();
            let rr = right.get(r + 1).copied().ok_or(PatchFail::Table)?;
            let lr = left.get(j - r).copied().ok_or(PatchFail::Table)?;
            let a = lin(&temp, rr, -1.0);
            let sum: Poly = (0..a.len().max(saved.len()))
                .map(|e| a.get(e).copied().unwrap_or(zero) + saved.get(e).copied().unwrap_or(zero))
                .collect();
            if let Some(slot) = n.get_mut(r) {
                *slot = sum;
            }
            saved = lin(&temp, lr, 1.0);
        }
        if let Some(slot) = n.get_mut(j) {
            *slot = saved;
        }
    }
    Ok(n)
}

/// `Σ_k c[k] d^k` at the series `d`, by Horner.
fn horner<const L: usize>(c: &[Ivl], d: &Ser<L>) -> Ser<L> {
    let mut acc = Ser::lift(0.0);
    for (e, &x) in c.iter().enumerate().rev() {
        let cx = Ser::constant(x, Ser::<L>::TOP);
        acc = if e + 1 == c.len() { cx } else { acc * *d + cx };
    }
    acc
}

/// The least and greatest of `w`.
fn bounds<'w>(w: impl IntoIterator<Item = &'w f64>) -> (f64, f64) {
    w.into_iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| {
            (a.min(x), b.max(x))
        })
}

/// A NURBS surface's point on the knot span holding `near` (`Above` at a knot), in the
/// span's power form about the middles `(mu, mv)` of `u`'s and `v`'s constant terms:
/// `S = Σ c_kl (u - mu)^k (v - mv)^l` (homogeneous, then divided by the weight's). Over a
/// box this is a centred form: each term's width is its coefficient's times the box's
/// half-width to its power, where the basis form's interval Cox-de Boor holds every basis
/// function's whole range at once and, rational, can hold a zero weight over a span. Where
/// the box lies on the span, the weight's constant term is also met with the span's least
/// and greatest weights (the basis is a partition of unity, non-negative there).
fn nurbs<const L: usize>(
    n: &NurbsSurface<3>,
    u: &Ser<L>,
    v: &Ser<L>,
    near: Point2,
) -> Result<P3<L>, PatchFail> {
    let (ku, kv) = (n.knot_vector(ParamAxis::U), n.knot_vector(ParamAxis::V));
    let (p, q) = (ku.degree(), kv.degree());
    let i = ku
        .span(near.x, Approach::Above)
        .map_err(|_| PatchFail::Table)?;
    let j = kv
        .span(near.y, Approach::Above)
        .map_err(|_| PatchFail::Table)?;
    let (u0, v0) = (u.at(0, 0), v.at(0, 0));
    let (mu, mv) = (u0.mid(), v0.mid());
    if !(mu.is_finite() && mv.is_finite()) {
        return Err(PatchFail::Table);
    }
    let nu = basis(ku.knots(), p, i, mu)?;
    let nv = basis(kv.knots(), q, j, mv)?;
    let (i0, j0) = (
        i.checked_sub(p).ok_or(PatchFail::Table)?,
        j.checked_sub(q).ok_or(PatchFail::Table)?,
    );
    let zero = Ivl::from(0.0);
    let points = n.weighted_points().unwrap_or_else(|| n.points());
    let weights = n.weights();
    let comps = if weights.is_some() { 4 } else { 3 };
    // A rational patch is taken about its first control point `o`: `S = o + Σ N w (P - o) /
    // Σ N w`. About the world origin the quotient's enclosure grows with `|P|` (a net a
    // million units out spreads its derivative enclosures a millionfold); about `o` it
    // grows with the patch's size (research 74 §89). A polynomial patch has no quotient.
    let o = match weights {
        Some(_) => *n.points().get(i0, j0).ok_or(PatchFail::Table)?,
        None => [0.0; 3],
    };
    // c[comp][k][l], the homogeneous point's power coefficients: `Σ_a Nu_a(k) Σ_b Nv_b(l)
    // val[a][b]`, the inner sums over `b` first (one pass per direction, as the tensor
    // product is separable), with `val` the control point's `w (P - o)` and `w`.
    let mut c = vec![vec![vec![zero; q + 1]; p + 1]; comps];
    let mut local_w = Vec::new();
    // row[comp][l] = Σ_b Nv_b(l) val[a][b][comp], for the current `a`.
    let mut row = vec![vec![zero; q + 1]; comps];
    for (a, bu) in nu.iter().enumerate() {
        for r in &mut row {
            r.fill(zero);
        }
        for (b, bv) in nv.iter().enumerate() {
            let pt = points.get(i0 + a, j0 + b).ok_or(PatchFail::Table)?;
            let wt = match weights {
                Some(ws) => {
                    let w = *ws.get(i0 + a, j0 + b).ok_or(PatchFail::Table)?;
                    local_w.push(w);
                    Some(w)
                }
                None => None,
            };
            // `w (P - o)` from the homogeneous point `w P`, then `w`.
            let w = Ivl::from(wt.unwrap_or(1.0));
            let vals = pt
                .iter()
                .zip(o)
                .map(|(&x, oc)| Ivl::from(x) - w * Ivl::from(oc))
                .chain(wt.map(Ivl::from));
            for (rc, val) in row.iter_mut().zip(vals) {
                for (slot, &y) in rc.iter_mut().zip(bv) {
                    *slot = *slot + y * val;
                }
            }
        }
        for (cc, rc) in c.iter_mut().zip(&row) {
            for (ck, &x) in cc.iter_mut().zip(bu) {
                for (slot, &r) in ck.iter_mut().zip(rc) {
                    *slot = *slot + x * r;
                }
            }
        }
    }
    // Re-centred on the patch's own point at `(mu, mv)`: the quotient's enclosure grows with
    // `|S - o|` times the weight's derivative, so about the first control point a far side of
    // a short, steeply weighted span spreads its derivative a millionfold (the pin's #23718
    // case). `S = o + A / W = (o + d) + (A - d W) / W` for any constant `d`.
    let mut shift = [0.0; 3];
    if let Some(cw) = c.get(3) {
        let w00 = cw.first().and_then(|r| r.first()).map_or(0.0, |x| x.mid());
        if w00.is_finite() && w00 != 0.0 {
            for (k, sh) in shift.iter_mut().enumerate() {
                let a00 = c
                    .get(k)
                    .and_then(|cc| cc.first())
                    .and_then(|r| r.first())
                    .map_or(0.0, |x| x.mid());
                let d = a00 / w00;
                if d.is_finite() {
                    *sh = d;
                }
            }
            let cw = cw.clone();
            for (cc, &d) in c.iter_mut().zip(&shift) {
                for (row, wrow) in cc.iter_mut().zip(&cw) {
                    for (x, &w) in row.iter_mut().zip(wrow) {
                        *x = *x - Ivl::from(d) * w;
                    }
                }
            }
        }
    }
    let du = *u - Ser::lift(mu);
    let dv = *v - Ser::lift(mv);
    let mut pv = vec![Ser::lift(1.0)];
    for l in 1..=q {
        let next = pv.get(l - 1).map_or(dv, |x| *x * dv);
        pv.push(next);
    }
    let comp = |cc: &Vec<Vec<Ivl>>| -> Ser<L> {
        let rows: Vec<Ser<L>> = cc
            .iter()
            .map(|row| {
                row.iter()
                    .zip(&pv)
                    .fold(Ser::lift(0.0), |acc, (&x, d)| acc + d.scale(x))
            })
            .collect();
        // Σ_k du^k row_k, by Horner over the rows.
        let mut acc = Ser::lift(0.0);
        for (e, r) in rows.iter().enumerate().rev() {
            acc = if e + 1 == rows.len() {
                *r
            } else {
                acc * du + *r
            };
        }
        acc
    };
    let mut out = [Ser::lift(0.0), Ser::lift(0.0), Ser::lift(0.0)];
    for (o, cc) in out.iter_mut().zip(&c) {
        *o = comp(cc);
    }
    let Some(cw) = c.get(3) else {
        return Ok(out);
    };
    let mut w = comp(cw);
    let on = |kv: &scx_nurbs::KnotVector, s: usize, x: Ivl| {
        let k = kv.knots();
        matches!((k.get(s), k.get(s + 1)), (Some(&a), Some(&b)) if a <= x.lo && x.hi <= b)
    };
    if on(ku, i, u0) && on(kv, j, v0) {
        let (lo, hi) = bounds(&local_w);
        if lo > 0.0 {
            w = w.clip_constant(lo, hi);
        }
    }
    let r = Ser::lift(1.0) / w;
    let mut k = 0;
    Ok(out.map(|s| {
        let oc = o.get(k).copied().unwrap_or(0.0);
        let d = shift.get(k).copied().unwrap_or(0.0);
        k += 1;
        s * r + Ser::lift(oc) + Ser::lift(d)
    }))
}

/// Whether a knot of the nondecreasing `knots` lies strictly between `lo` and `hi` (a
/// binary search: a traced curve has tens of thousands of knots).
fn knot_inside(knots: &[f64], lo: f64, hi: f64) -> bool {
    let i = knots.partition_point(|&k| k <= lo);
    knots.get(i).is_some_and(|&k| k < hi)
}

/// The middle `m` of `[lo, hi]`, or `lo` where `m` rounds onto `hi` (a range one float wide). A
/// curve is read from above, so at a knot on `hi` it would give the span after the range.
pub(crate) fn short_of(m: f64, lo: f64, hi: f64) -> f64 {
    if m < hi { m } else { lo }
}

/// A NURBS curve's Taylor coefficients up to degree `n` over a box `t` lying on one knot
/// span (no knot strictly inside it), in the span's power form about the box's middle, as
/// [`nurbs`]: `None` for a point, a box across a knot, or one not finite. A rational curve is
/// taken about its own point `o` at that middle, `C = o + Σ N w (P - o) / Σ N w`, for the reason
/// a patch is: about the world's origin the quotient's enclosure is as wide as the box times
/// `|C|`, so a trim 1e5 out took more cells than an enclosure may hold. Each `w P - w o` is an
/// enclosure and `o` is added back in one, so the shift's rounding is held, not left out.
fn curve_centred<const D: usize>(c: &NurbsCurve<D>, t: Ivl, n: usize) -> Option<Vec<[Ivl; D]>> {
    if n <= SMALL_TOP {
        centred_in::<D, SMALL>(c, t, n)
    } else {
        centred_in::<D, LEN>(c, t, n)
    }
}

/// [`curve_centred`] in series of capacity `L` (`n` at most its degree).
fn centred_in<const D: usize, const L: usize>(
    c: &NurbsCurve<D>,
    t: Ivl,
    n: usize,
) -> Option<Vec<[Ivl; D]>> {
    let (lo, hi) = (t.lo, t.hi);
    if !(lo < hi && lo.is_finite() && hi.is_finite()) || n > Ser::<L>::TOP {
        return None;
    }
    let kv = c.knot_vector();
    let knots = kv.knots();
    if knot_inside(knots, lo, hi) {
        return None;
    }
    let m = short_of(0.5 * lo + 0.5 * hi, lo, hi);
    let p = kv.degree();
    let span = kv.span(m, Approach::Above).ok()?;
    let nb = basis(knots, p, span, m).ok()?;
    let first = span.checked_sub(p)?;
    let points = c.weighted_points().unwrap_or_else(|| c.points());
    let weights = c.weights();
    let o = match weights {
        // Any finite `o` serves; the curve's own point makes the quotient's numerator small.
        Some(_) => c
            .jet::<0>(m, Approach::Above)
            .ok()
            .map(|(o, _)| o)
            .filter(|o| o.iter().all(|x| x.is_finite()))?,
        None => [0.0; D],
    };
    let zero = Ivl::from(0.0);
    let mut cs = vec![vec![zero; p + 1]; D + 1];
    let mut local_w = Vec::new();
    for (a, b) in nb.iter().enumerate() {
        let pt = points.get(first + a)?;
        let wt = match weights {
            Some(ws) => {
                let w = *ws.get(first + a)?;
                local_w.push(w);
                w
            }
            None => 0.0,
        };
        // `w (P - o)` from the homogeneous point `w P` (`o` is 0 without weights), then `w`.
        let w = Ivl::from(wt);
        let less = |(&x, oc): (&f64, f64)| Ivl::from(x) - w * Ivl::from(oc);
        for (k, &x) in b.iter().enumerate() {
            for (cc, val) in cs.iter_mut().zip(pt.iter().zip(o).map(less).chain([w])) {
                if let Some(slot) = cc.get_mut(k) {
                    *slot = *slot + x * val;
                }
            }
        }
    }
    let d = Ser::<L>::var_t(t - Ivl::from(m), n);
    let mut sers: Vec<Ser<L>> = cs.iter().take(D).map(|cc| horner(cc, &d)).collect();
    if weights.is_some() {
        let mut w = horner(cs.get(D)?, &d);
        let on = matches!((knots.get(span), knots.get(span + 1)), (Some(&a), Some(&b)) if a <= lo && hi <= b);
        let (wl, wh) = bounds(&local_w);
        if on && wl > 0.0 {
            w = w.clip_constant(wl, wh);
        }
        // A weight that may vanish has no quotient here; the jet's own enclosure answers.
        // (The constant term is the same at every degree, so the choice is too.)
        let w0 = w.at(0, 0);
        if !(w0.lo > 0.0 || w0.hi < 0.0) {
            return None;
        }
        let r = Ser::lift(1.0) / w;
        for (x, oc) in sers.iter_mut().zip(o) {
            *x = *x * r + Ser::lift(oc);
        }
    }
    Some(
        (0..=n)
            .map(|k| core::array::from_fn(|e| sers.get(e).map_or(Ivl::whole(), |x| x.at(k, 0))))
            .collect(),
    )
}

/// The degree up to which [`coeffs2`] and [`coeffs3`] read one jet of this order: at
/// `n <= JET` they are the first `n + 1` coefficients of the call at `JET`, bit for bit, so
/// a caller holding that call's may truncate it rather than ask again.
pub(crate) const JET: usize = 4;

/// The `[u, v]` coefficients up to degree `D`, from a jet of order `D`; `n`
/// below `D` takes the first `n + 1` (the same arithmetic, so the same bits).
fn take2<const D: usize>(c: &Curve2, t: Ivl, n: usize) -> Vec<[Ivl; 2]> {
    let j = match c {
        // A pcurve through a chart of a NURBS curve: over a box on one knot span, the 3-D
        // curve's jet from its power form ([`curve_centred`]), whose derivatives grow with
        // the curve's own; the basis form's grow with the control points' size over the
        // knot gaps, which on a traced curve's short spans is far wider.
        Curve2::OnChart(o) => o.jet_through::<Ivl, D>(t, Approach::Above, |at| {
            if let Curve::Nurbs(nc) = o.curve()
                && let Some(cs) = curve_centred(nc, at, D)
            {
                let mut fact = 1.0;
                let mut d = [Vec3::new(Ivl::whole(), Ivl::whole(), Ivl::whole()); D];
                for (k, slot) in d.iter_mut().enumerate() {
                    fact *= (k + 1) as f64;
                    let f = Ivl::from(fact);
                    if let Some(&[x, y, z]) = cs.get(k + 1) {
                        *slot = Vec3::new(x * f, y * f, z * f);
                    }
                }
                if let Some(&[x, y, z]) = cs.first() {
                    return CurveJet {
                        point: Point3::new(x, y, z),
                        d,
                    };
                }
            }
            over_box(o.curve(), at)
        }),
        _ if t.lo < t.hi => c.enclose_derivs_over::<D>(t),
        _ => c.jet_over::<Ivl, D>(t, Approach::Above),
    };
    let mut out = vec![[j.point.x, j.point.y]];
    let mut fact = 1.0;
    for (k, d) in j.d.iter().enumerate().take(n) {
        fact *= (k + 1) as f64;
        let f = Ivl::from(fact);
        out.push([d.x / f, d.y / f]);
    }
    out
}

/// A 3-D curve's jet of order `D` over `t`: over a box, a NURBS curve's is met with its
/// control hulls ([`Curve::enclose_derivs_over`]). A box across a traced curve's short spans
/// takes the interval evaluator's derivatives many times their true variation (the edge of
/// a torus section moved far off: `x'` over `[-4.6, 2.7]` where the hull gives a few
/// tenths), and every strip and span cell over it then shrinks only linearly as it splits.
/// The meet is never wider than either, and each order's hull is its own (the same at every
/// `D`), so the coefficients of a lower `n` stay the first of a higher one's, bit for bit.
fn over_box<const D: usize>(c: &Curve, t: Ivl) -> CurveJet<D, Ivl> {
    if t.lo < t.hi {
        c.enclose_derivs_over::<D>(t)
    } else {
        c.jet_over::<Ivl, D>(t, Approach::Above)
    }
}

/// As [`take2`] for a 3-D curve.
fn take3<const D: usize>(c: &Curve, t: Ivl, n: usize) -> Vec<[Ivl; 3]> {
    let j = over_box::<D>(c, t);
    let mut out = vec![[j.point.x, j.point.y, j.point.z]];
    let mut fact = 1.0;
    for (k, d) in j.d.iter().enumerate().take(n) {
        fact *= (k + 1) as f64;
        let f = Ivl::from(fact);
        out.push([d.x / f, d.y / f, d.z / f]);
    }
    out
}

/// A 2-D curve's Taylor coefficients at `t` (a point, or a box for the remainder's), up to
/// degree `n <= 9`: `[u, v]` per degree. A NURBS curve over a box on one knot span takes the
/// span's power form about the box's middle ([`curve_centred`]); its first `n + 1`
/// coefficients are the same at every degree asked, as the jet's are.
pub(crate) fn coeffs2(c: &Curve2, t: Ivl, n: usize) -> Vec<[Ivl; 2]> {
    if let Curve2::Nurbs(nc) = c
        && let Some(out) = curve_centred(nc, t, n)
    {
        return out;
    }
    if n <= JET {
        take2::<JET>(c, t, n)
    } else {
        take2::<9>(c, t, n)
    }
}

/// A 3-D curve's Taylor coefficients at `t`, as [`coeffs2`]. A NURBS curve over a box
/// across its knots whose jet does not enclose (a traced edge's knot per step, each of full
/// multiplicity) takes its point and first derivative from the control hull
/// ([`Curve::enclose_jet_over`], which holds both sides at every knot inside); the higher
/// coefficients stay as they were.
pub(crate) fn coeffs3(c: &Curve, t: Ivl, n: usize) -> Vec<[Ivl; 3]> {
    if let Curve::Nurbs(nc) = c
        && let Some(out) = curve_centred(nc, t, n)
    {
        return out;
    }
    let mut out = if n <= JET {
        take3::<JET>(c, t, n)
    } else {
        take3::<9>(c, t, n)
    };
    let open = |x: &[Ivl; 3]| !x.iter().all(|v| v.is_finite());
    if matches!(c, Curve::Nurbs(_)) && t.lo < t.hi && out.iter().take(2).any(open) {
        let h = c.enclose_jet_over(t.lo, t.hi);
        let [d] = h.d;
        let hull = [[h.point.x, h.point.y, h.point.z], [d.x, d.y, d.z]];
        for (o, x) in out.iter_mut().zip(hull) {
            if open(o) && !open(&x) {
                *o = x;
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_surface::{Cone, Cylinder, Plane, Sphere, Torus};

    use super::*;

    fn holds(x: Ivl, v: f64, slack: f64) -> bool {
        x.lo - slack <= v && v <= x.hi + slack
    }

    fn surfaces() -> Vec<Surface> {
        let f = Frame::new(
            Point3::new(0.5, -1.0, 2.0),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let mm = Length::from_mm;
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let mut pts = Vec::new();
        let mut ws = Vec::new();
        for i in 0..4 {
            for j in 0..3 {
                let (x, y) = (f64::from(i), f64::from(j));
                pts.push([x, y, 0.3 * x * y - 0.1 * x * x]);
                ws.push(1.0 + 0.25 * f64::from((i + j) % 2));
            }
        }
        let net = Net::new(4, 3, pts).unwrap();
        let wnet = Net::new(4, 3, ws).unwrap();
        vec![
            Surface::Plane(Plane::new(f)),
            Surface::Cylinder(Cylinder::new(f, mm(1.5), Sense::Forward).unwrap()),
            Surface::Cylinder(Cylinder::new(f, mm(1.5), Sense::Reversed).unwrap()),
            Surface::Cone(Cone::new(f, mm(1.0), 0.3, Sense::Forward).unwrap()),
            Surface::Sphere(Sphere::new(f, mm(2.0), Sense::Forward).unwrap()),
            Surface::Torus(Torus::new(f, mm(3.0), mm(1.0), Sense::Forward).unwrap()),
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(ku.clone(), kv.clone(), net.clone(), None).unwrap(),
            )),
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(ku, kv, net, Some(wnet)).unwrap(),
            )),
        ]
    }

    /// Each kind's series point and first partials, at a point, hold the surface's own jet.
    #[test]
    fn a_patch_series_holds_the_surface_jet() {
        for s in surfaces() {
            for uv in [Point2::new(0.3, 0.2), Point2::new(0.7, 0.8)] {
                let u = Ser::<LEN>::var_t(Ivl::from(uv.x), 3);
                let v = Ser::var_s(Ivl::from(uv.y), 3);
                let p = eval(&s, &u, &v, uv).unwrap();
                let j = s.jet::<1>(uv, [Approach::Above; 2]);
                let (q, su, sv) = (j.point(), j.get(1, 0).unwrap(), j.get(0, 1).unwrap());
                let want = [[q.x, su.x, sv.x], [q.y, su.y, sv.y], [q.z, su.z, sv.z]];
                for (c, w) in p.iter().zip(want) {
                    let slack = 1e-12 * (1.0 + w[0].abs() + w[1].abs() + w[2].abs());
                    assert!(holds(c.at(0, 0), w[0], slack), "{s:?} {uv:?} point");
                    assert!(holds(c.at(1, 0), w[1], slack), "{s:?} {uv:?} su");
                    assert!(holds(c.at(0, 1), w[2], slack), "{s:?} {uv:?} sv");
                }
            }
        }
    }

    /// Over a whole box on one knot span, a rational surface's series is finite and its
    /// point and first partials hold the surface's own at every sampled point of the box.
    #[test]
    fn a_rational_patch_series_over_a_span_box_holds_every_sample() {
        let s = surfaces().pop().unwrap();
        let (bu, bv) = (Ivl::new(0.4, 1.0), Ivl::new(0.5, 1.0));
        let u = Ser::<LEN>::var_t(bu, 3);
        let v = Ser::var_s(bv, 3);
        let p = eval(&s, &u, &v, Point2::new(0.7, 0.75)).unwrap();
        for i in 0..=6 {
            for j in 0..=6 {
                let uv = Point2::new(0.4 + 0.1 * f64::from(i), 0.5 + f64::from(j) / 12.0);
                let side = |k: i32| {
                    if k == 6 {
                        Approach::Below
                    } else {
                        Approach::Above
                    }
                };
                let jt = s.jet::<1>(uv, [side(i), side(j)]);
                let (q, su, sv) = (jt.point(), jt.get(1, 0).unwrap(), jt.get(0, 1).unwrap());
                let want = [[q.x, su.x, sv.x], [q.y, su.y, sv.y], [q.z, su.z, sv.z]];
                for (c, w) in p.iter().zip(want) {
                    for (k, (a, b)) in [(0, 0), (1, 0), (0, 1)].into_iter().enumerate() {
                        let x = c.at(a, b);
                        assert!(x.lo.is_finite() && x.hi.is_finite(), "{x:?}");
                        assert!(
                            holds(x, w[k], 1e-12 * (1.0 + w[k].abs())),
                            "{uv:?} {k} {x:?} {}",
                            w[k]
                        );
                    }
                }
            }
        }
    }

    /// A rational patch a million units out keeps its partials' enclosures as narrow as in
    /// place (the series are taken about the patch's own control point, research 74 §89),
    /// and its point still holds the moved surface's.
    #[test]
    fn a_far_rational_patch_keeps_tight_partials() {
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let patch = |off: f64| {
            let mut pts = Vec::new();
            let mut ws = Vec::new();
            for i in 0..4 {
                for j in 0..3 {
                    let (x, y) = (f64::from(i), f64::from(j));
                    pts.push([x + off, y + off, 0.3 * x * y - 0.1 * x * x + off]);
                    ws.push(1.0 + 0.25 * f64::from((i + j) % 2));
                }
            }
            let net = Net::new(4, 3, pts).unwrap();
            let wnet = Net::new(4, 3, ws).unwrap();
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(ku.clone(), kv.clone(), net, Some(wnet)).unwrap(),
            ))
        };
        let (u, v) = (
            Ser::<LEN>::var_t(Ivl::new(0.4, 1.0), 3),
            Ser::var_s(Ivl::new(0.5, 1.0), 3),
        );
        let near_uv = Point2::new(0.7, 0.75);
        let near = eval(&patch(0.0), &u, &v, near_uv).unwrap();
        let far_s = patch(1e6);
        let far = eval(&far_s, &u, &v, near_uv).unwrap();
        let q = far_s.jet::<0>(near_uv, [Approach::Above; 2]).point();
        for ((n, f), w) in near.iter().zip(&far).zip([q.x, q.y, q.z]) {
            for (a, b) in [(1, 0), (0, 1), (1, 1)] {
                let wd = |x: Ivl| x.hi - x.lo;
                let (wn, wf) = (wd(n.at(a, b)), wd(f.at(a, b)));
                assert!(wf <= wn + 1e-6, "({a}, {b}): far {wf} near {wn}");
            }
            assert!(holds(f.at(0, 0), w, 1e-9 * w.abs()));
        }
    }

    /// A rational cubic trim of C0 Bezier pieces, weights 0.2 to 5, over a whole piece (where
    /// interval Cox-de Boor holds a zero weight): finite Taylor coefficients holding the
    /// curve's own derivatives over k! at every sample, and the same over a part of the piece.
    #[test]
    fn a_rational_trim_over_a_whole_piece_is_finite_and_holds_its_jets() {
        let kv = KnotVector::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0],
        )
        .unwrap();
        let pts = vec![
            [0.0, 0.0],
            [1.0, 2.0],
            [2.0, -1.0],
            [3.0, 0.5],
            [4.0, 3.0],
            [5.0, -2.0],
            [6.0, 0.0],
        ];
        let ws = vec![1.0, 5.0, 0.2, 1.0, 0.2, 5.0, 1.0];
        let nc = NurbsCurve::new(kv, pts, Some(ws)).unwrap();
        let c = Curve2::Nurbs(Arc::new(nc.clone()));
        for (lo, hi) in [(1.0, 2.0), (1.25, 1.5), (0.0, 1.0)] {
            let co = coeffs2(&c, Ivl::new(lo, hi), 4);
            // A lower degree is the same arithmetic cut short: the same bits.
            let bits = |r: &[Ivl; 2]| r.map(|x| (x.lo.to_bits(), x.hi.to_bits()));
            let short = coeffs2(&c, Ivl::new(lo, hi), 2);
            assert!(short.iter().zip(&co).all(|(a, b)| bits(a) == bits(b)));
            for i in 0..=8 {
                let t = lo + (hi - lo) * f64::from(i) / 8.0;
                let side = if i == 8 {
                    Approach::Below
                } else {
                    Approach::Above
                };
                let (q, d) = nc.jet::<4>(t, side).unwrap();
                let mut fact = 1.0;
                for (k, row) in co.iter().enumerate() {
                    if k > 0 {
                        fact *= k as f64;
                    }
                    let want = if k == 0 { q } else { d[k - 1] };
                    for (x, w) in row.iter().zip(want) {
                        assert!(x.lo.is_finite() && x.hi.is_finite(), "{lo} {hi} {k} {x:?}");
                        let w = w / fact;
                        assert!(holds(*x, w, 1e-9 * (1.0 + w.abs())), "{t} {k} {x:?} {w}");
                    }
                }
            }
        }
    }

    /// A rational curve 1e5 out keeps its coefficients over a small box as narrow as in place,
    /// but for its coordinates' rounding, and they still hold its jets there. About the world's
    /// origin they were as wide as the box times 1e5.
    #[test]
    fn a_far_rational_curve_keeps_tight_coefficients() {
        let curve = |off: f64| {
            let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let pts = vec![[1.0 + off, off], [1.0 + off, 1.0 + off], [off, 1.0 + off]];
            NurbsCurve::new(kv, pts, Some(vec![1.0, 0.5, 2.0])).unwrap()
        };
        let (near, far) = (curve(0.0), curve(131_072.0));
        let t = Ivl::new(0.3, 0.3 + 1e-6);
        let at = |c: &NurbsCurve<2>| coeffs2(&Curve2::Nurbs(Arc::new(c.clone())), t, 2);
        for (k, (n, f)) in at(&near).iter().zip(&at(&far)).enumerate() {
            for (a, b) in n.iter().zip(f) {
                let (a, b) = (a.hi - a.lo, b.hi - b.lo);
                assert!(b <= a + 1e-8, "degree {k}: far {b} near {a}");
            }
        }
        for q in [t.lo, 0.5 * (t.lo + t.hi), t.hi] {
            let (p, d) = far.jet::<2>(q, Approach::Above).unwrap();
            for (k, row) in at(&far).iter().enumerate() {
                let want = [p, d[0], d[1].map(|x| 0.5 * x)][k];
                for (x, w) in row.iter().zip(want) {
                    assert!(holds(*x, w, 1e-9), "{q} {k} {x:?} {w}");
                }
            }
        }
    }

    /// A closed cylinder net of radius 2, height 1, with its period in `u` (one turn over
    /// `[0, 1]`, four quarter arcs).
    fn round_net() -> NurbsSurface<3> {
        let h = std::f64::consts::FRAC_1_SQRT_2;
        let xy = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let mut pts = Vec::new();
        let mut ws = Vec::new();
        for (i, &(x, y)) in xy.iter().enumerate() {
            let w = if i % 2 == 1 { h } else { 1.0 };
            for z in [0.0, 1.0] {
                pts.push([2.0 * x, 2.0 * y, z]);
                ws.push(w);
            }
        }
        let ku = KnotVector::new(
            2,
            vec![
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ],
        )
        .unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsSurface::new(
            ku,
            kv,
            Net::new(9, 2, pts).unwrap(),
            Some(Net::new(9, 2, ws).unwrap()),
        )
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap()
    }

    /// A box on the copy below a closed net's own, or a period above, is read on the net's
    /// own knots: its series holds the surface there, as narrow as the same box on the net's
    /// own copy (PF826). The end span's formula continued a period on is not the circle.
    #[test]
    fn a_box_on_another_copy_of_a_closed_net_is_read_on_its_own() {
        let s = Surface::Nurbs(Arc::new(round_net()));
        let (bv, mv) = (Ivl::new(0.2, 0.3), 0.25);
        let width = |p: &P3<LEN>| p.iter().map(|c| c.at(0, 0).hi - c.at(0, 0).lo).sum::<f64>();
        let own = {
            let u = Ser::<LEN>::var_t(Ivl::new(0.625, 0.6875), 3);
            let v = Ser::var_s(bv, 3);
            eval(&s, &u, &v, Point2::new(0.65625, mv)).unwrap()
        };
        for at in [-1.0, 1.0, -2.0] {
            let (lo, hi) = (0.625 + at, 0.6875 + at);
            let u = Ser::<LEN>::var_t(Ivl::new(lo, hi), 3);
            let v = Ser::var_s(bv, 3);
            let p = eval(&s, &u, &v, Point2::new(0.5 * (lo + hi), mv)).unwrap();
            assert!(width(&p) <= 2.0 * width(&own) + 1e-12, "{at}");
            for k in 0..=4 {
                let uv = Point2::new(lo + (hi - lo) * f64::from(k) / 4.0, mv);
                let q = s.point(uv);
                for (c, w) in p.iter().zip([q.x, q.y, q.z]) {
                    assert!(holds(c.at(0, 0), w, 1e-12), "{at} {uv:?}");
                }
            }
        }
        // The other copies' inner knots are lines, as the net's own are.
        assert_eq!(
            crate::enclose::rough_lines(&s, -0.9, -0.1),
            vec![-0.75, -0.5, -0.25]
        );
    }

    /// PF3133: a face about a closed net's seam, or a period on, is split on its copies'
    /// knots as on the net's own, each line once where two copies meet: the integrals'
    /// breaks and cell lines on a closed net's copies, as the enclosure's (above). A range
    /// on the net's own knots gives what it did.
    #[test]
    fn a_range_past_a_closed_net_s_ends_breaks_on_its_copies_knots() {
        use crate::breaks::{Dir, cell_lines, surface_breaks};
        let s = Surface::Nurbs(Arc::new(round_net()));
        assert_eq!(
            surface_breaks(&s, Dir::U, -0.335, 0.335),
            vec![-0.25, 0.0, 0.25]
        );
        assert_eq!(
            surface_breaks(&s, Dir::U, 0.6, 2.3),
            vec![0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25]
        );
        assert_eq!(cell_lines(&s, Dir::U, -0.5, -0.25), vec![-0.5, -0.25]);
        assert_eq!(cell_lines(&s, Dir::U, 0.75, 1.0), vec![0.75, 1.0]);
        assert_eq!(surface_breaks(&s, Dir::U, 0.1, 0.9), vec![0.25, 0.5, 0.75]);
        assert_eq!(
            cell_lines(&s, Dir::U, 0.0, 1.0),
            vec![0.0, 0.25, 0.5, 0.75, 1.0]
        );
        // not closed along `v`: its own knots only
        assert_eq!(surface_breaks(&s, Dir::V, -2.0, 3.0), vec![0.0, 1.0]);
        assert_eq!(cell_lines(&s, Dir::V, -2.0, 3.0), vec![0.0, 1.0]);
    }

    /// The last spans of a closed net whose period, `4 h` more than `2^40`, rounds to `2^40`: a
    /// place there is on the net's own knots, and is read there (row PF9314).
    #[test]
    fn a_place_past_a_rounded_period_is_read_on_its_own_span() {
        let (far, h) = (1_099_511_627_776.0, 1.0 / 65_536.0); // 2^40, 2^-16
        let knots = [
            -far,
            -far,
            -far / 2.0,
            0.0,
            h,
            2.0 * h,
            3.0 * h,
            4.0 * h,
            4.0 * h,
        ];
        let rows = [
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [2.0, 1.0, 1.0],
            [2.0, 2.0, 1.0],
            [1.0, 3.0, 100.0],
            [0.0, 2.0, 1.0],
            [0.0, 0.0, 1.0],
        ];
        let pts = (rows.iter())
            .flat_map(|&[x, y, z]| [[x, y, 0.0], [x, y, z]])
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(1, knots.to_vec()).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(7, 2, pts).unwrap(),
            None,
        )
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
        let s = Surface::Nurbs(Arc::new(net));
        // the top edge's highest point, and half way up to it
        for (u, want) in [(2.0 * h, 100.0), (1.5 * h, 50.5)] {
            let at = |x: f64| Ser::<2>::constant(Ivl::from(x), Ser::<2>::TOP);
            let p = eval(&s, &at(u), &at(1.0), Point2::new(u, 1.0)).unwrap();
            let z = p[2].at(0, 0);
            assert!(holds(z, want, 1e-9) && z.hi - z.lo < 1e-6, "{u}: {z:?}");
        }
    }
}
