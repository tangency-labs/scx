// Written for solidcorex. Apache-2.0.
//! The Gⁿ section's control points over a span of spine parameters, as series in the spine
//! parameter (row `BL3b`): the feet's jets and the equal-area weight, each enclosed at every
//! `t` of the span, so a Gⁿ span is certified as the others are.
//!
//! The feet's jets of [`super::super::section`]'s `feet.rs` (each foot's curve as the ball
//! shrinks, `F_i(1 + e) = sum_k c_ik e^k`) are found there by a chord iteration in a series
//! in `e` at one station. Here the same iteration runs in the ring `R` of series in `e`
//! whose coefficients are [`Ser`]s in the spine parameter: the surface formulas of the
//! analytic kinds are polynomial or rational in `(u, v)` ([`Cylinder::eval`] and the others
//! take any ring), so they run unchanged on `R`; the station's Jacobian `J0` is a matrix of
//! `Ser`s, inverted by cofactors, so each pass fixes one more coefficient of `e` at every `t`
//! of the span, as it does at a point. Every operation is the point formula run on
//! intervals, so each coefficient (in `e` and in the spine parameter) encloses the exact one
//! at every `t`. The weight's series along the parameter is `weight_series` of the cosine
//! between the radii (`SectionMemo::weight_series`: the equal-area root proved over the
//! span's half angles and the pin's `sm_GnInvert` over intervals).
//!
//! NURBS and procedural supports have no formula over `R` and are [`Fail::NoSeries`]; so is
//! a section of a middle radius (its weight is a different solve).

// `!(x < 0.0)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::trig::Ranged;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;

use super::ser::{D1, K, Ser};
use super::{Hom, Solved, station};
use crate::Surface;
use crate::blend::section::form::form_in;
use crate::blend::section::tay::Tay;
use crate::blend::section::{SectionMemo, crossing_of, holds, slowing};
use crate::blend::{Blend, Fullness, Section};

/// The coefficients of `e` kept: `e^0` to `e^4`, what the form of order 4 takes.
const E: usize = 5;
/// A series in `e` whose coefficients are series in the spine parameter.
type R = Tay<Ser, E>;
/// The same cut to `N` coefficients of `e`: pass `j` of the iteration fixes `e^j` and reads
/// only the coefficients up to it, so it runs at `N = j + 1`.
type RN<const N: usize> = Tay<Ser, N>;
type VN<const N: usize> = Vec3<RN<N>>;

/// Why a span has no series.
pub(super) enum Fail {
    /// A support has no formula over `R`, or the section's weight has no series.
    NoSeries,
    /// The enclosures were too wide: bisect.
    Over,
    /// Two enclosures of one section do not meet.
    Apart,
}

fn lifted<const N: usize>(v: &Vec3<Ser>) -> VN<N> {
    Vec3::new(RN::constant(v.x), RN::constant(v.y), RN::constant(v.z))
}

/// The first `N` coefficients of `d`.
fn cut<const N: usize>(d: &R) -> RN<N> {
    Tay {
        c: core::array::from_fn(|i| d.at(i)),
    }
}

/// `1 / b`, the constant term's reciprocal taken once (a quotient of series divides each
/// coefficient by it).
fn recip<const N: usize>(b: &RN<N>) -> RN<N> {
    let r0 = Ser::lift(1.0) / b.at(0);
    let mut q = RN::<N>::zero();
    q.set(0, r0);
    for i in 1..N {
        let mut sum = Ser::lift(0.0);
        for k in 1..=i {
            sum = sum + b.at(k) * q.at(i - k);
        }
        q.set(i, -(sum * r0));
    }
    q
}

/// `sqrt(y)`: `r_0 = sqrt(y_0)`, `r_i = (y_i - sum_{k=1..i-1} r_k r_(i-k)) / (2 r_0)`, the
/// division by `2 r_0` taken once.
fn root<const N: usize>(y: &RN<N>) -> RN<N> {
    let r0 = y.at(0).sqrt();
    let half = Ser::lift(0.5) / r0;
    let mut r = RN::<N>::zero();
    r.set(0, r0);
    for i in 1..N {
        let mut sum = y.at(i);
        for k in 1..i {
            sum = sum - r.at(k) * r.at(i - k);
        }
        r.set(i, sum * half);
    }
    r
}

/// The point and the unit normal on the side `sign` of `s` at `x + (du, dv)`, `du` and `dv`
/// series in `e` with no constant term; `None` for a kind with no formula over the ring or
/// where the box leaves the home piece.
fn offset<const N: usize>(
    s: &Surface,
    near: Point2,
    sign: f64,
    at: [Ser; 2],
    du: &RN<N>,
    dv: &RN<N>,
) -> Option<(VN<N>, VN<N>)> {
    if !station::in_piece(s, near, at[0].value(), at[1].value()) {
        return None;
    }
    let (u, v) = (RN::constant(at[0]) + *du, RN::constant(at[1]) + *dv);
    let (u, v) = (D1::variable(u, 0), D1::variable(v, 1));
    let p: [D1<RN<N>>; 3] = match s {
        Surface::Plane(k) => k.eval(u, v, near).to_array(),
        Surface::Cylinder(k) => k.eval(u, v, near).to_array(),
        Surface::Cone(k) => k.eval(u, v, near).to_array(),
        Surface::Sphere(k) => k.eval(u, v, near).to_array(),
        Surface::Torus(k) => k.eval(u, v, near).to_array(),
        Surface::Nurbs(_) | Surface::Procedural(_) => return None,
    };
    let [x, y, z] = p;
    let (pt, su, sv) = (
        Vec3::new(x.f, y.f, z.f),
        Vec3::new(x.u, y.u, z.u),
        Vec3::new(x.v, y.v, z.v),
    );
    let n = su.cross(sv);
    let k = recip(&root(&n.dot(n))) * RN::constant(Ser::lift(sign));
    Some((pt, n * k))
}

/// The determinant of the 3 x 3 matrix with row `skip_r` and column `skip_c` of the 4 x 4
/// `m` removed.
fn minor(m: &[[Ser; 4]; 4], skip_r: usize, skip_c: usize) -> Ser {
    let pick = |skip: usize| -> [usize; 3] {
        let mut out = [0; 3];
        for (slot, i) in out.iter_mut().zip((0..4).filter(|&i| i != skip)) {
            *slot = i;
        }
        out
    };
    let (rows, cols) = (pick(skip_r), pick(skip_c));
    let at = |i: usize, j: usize| -> Ser {
        rows.get(i)
            .zip(cols.get(j))
            .and_then(|(&r, &c)| m.get(r).and_then(|row| row.get(c)))
            .copied()
            .unwrap_or_else(Ser::undefined)
    };
    at(0, 0) * (at(1, 1) * at(2, 2) - at(1, 2) * at(2, 1))
        - at(0, 1) * (at(1, 0) * at(2, 2) - at(1, 2) * at(2, 0))
        + at(0, 2) * (at(1, 0) * at(2, 1) - at(1, 1) * at(2, 0))
}

/// The inverse of a 4 x 4 matrix of series by cofactors, the determinant's reciprocal taken
/// once; `None` where the determinant's value may hold zero or a coefficient is not finite.
fn inverse(m: &[[Ser; 4]; 4]) -> Option<[[Ser; 4]; 4]> {
    let minors: [[Ser; 4]; 4] = core::array::from_fn(|r| core::array::from_fn(|c| minor(m, r, c)));
    let sign = |i: usize, j: usize| Ser::lift(if (i + j).is_multiple_of(2) { 1.0 } else { -1.0 });
    let mut det = Ser::lift(0.0);
    for c in 0..4 {
        det = det + sign(0, c) * m.first()?.get(c).copied()? * minors.first()?.get(c).copied()?;
    }
    let v = det.value();
    if !(v.lo > 0.0 || v.hi < 0.0) {
        return None;
    }
    let rdet = Ser::lift(1.0) / det;
    let mut out = [[Ser::lift(0.0); 4]; 4];
    for (i, row) in out.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            // inverse[i][j] = cofactor[j][i] / det
            *x = sign(i, j) * minors.get(j)?.get(i).copied()? * rdet;
        }
    }
    out.iter().flatten().all(Ser::is_finite).then_some(out)
}

/// What the iteration reads of the station: each support's surface, home piece, side and
/// feet parameters, the normal of the section's own plane (`m_1 x m_2`, as in `feet.rs`) and
/// the ball's radius.
struct Ctx<'a> {
    supports: [(&'a Surface, Point2, f64, [Ser; 2]); 2],
    d: Vec3<Ser>,
    r: Ser,
}

/// Pass `j = N - 1` of the chord iteration: `delta` is right to `e^(j-1)`, and on return to
/// `e^j`. The residual is taken at `N` coefficients, which is all its `e^j` reads.
fn pass<const N: usize>(
    ctx: &Ctx<'_>,
    inv: &[[Ser; 4]; 4],
    delta: &mut [R; 4],
    j: usize,
) -> Result<(), Fail> {
    let [(s1, h1, g1, a1), (s2, h2, g2, a2)] = ctx.supports;
    let [da, db, dc, dd] = delta.each_ref().map(cut::<N>);
    let (p1, m1) = offset(s1, h1, g1, a1, &da, &db).ok_or(Fail::NoSeries)?;
    let (p2, m2) = offset(s2, h2, g2, a2, &dc, &dd).ok_or(Fail::NoSeries)?;
    let tau_r = RN::<N>::of_terms(ctx.r, ctx.r);
    let v1 = p1 + m1 * tau_r;
    let g = v1 - (p2 + m2 * tau_r);
    // the plane's own point enters the constant term only, which no pass reads (`j >= 1`)
    let h = v1.dot(lifted::<N>(&ctx.d));
    let f = [g.x.at(j), g.y.at(j), g.z.at(j), h.at(j)];
    for (di, row) in delta.iter_mut().zip(inv) {
        let mut step = Ser::lift(0.0);
        for (&a, &fj) in row.iter().zip(&f) {
            step = step + a * fj;
        }
        di.set(j, -step);
    }
    Ok(())
}

/// The two feet's jets `c_ik`, `k < E`.
type Jets = ([Vec3<Ser>; E], [Vec3<Ser>; E]);

/// The feet's curves `F_i(1 + e)` at `delta`, to `N` coefficients: the jets `c_ik`.
fn ends<const N: usize>(ctx: &Ctx<'_>, delta: &[R; 4]) -> Result<Jets, Fail> {
    let [(s1, h1, g1, a1), (s2, h2, g2, a2)] = ctx.supports;
    let [da, db, dc, dd] = delta.each_ref().map(cut::<N>);
    let (p1, _) = offset(s1, h1, g1, a1, &da, &db).ok_or(Fail::NoSeries)?;
    let (p2, _) = offset(s2, h2, g2, a2, &dc, &dd).ok_or(Fail::NoSeries)?;
    let jet = |p: &VN<N>| -> [Vec3<Ser>; E] {
        core::array::from_fn(|k| Vec3::new(p.x.at(k), p.y.at(k), p.z.at(k)))
    };
    Ok((jet(&p1), jet(&p2)))
}

/// Whether the blend's Gⁿ section has a series at all: equal area, unimodal or a lead-in, on
/// supports the ring has formulas for.
pub(super) fn has_series(blend: &Blend) -> bool {
    let kinds = blend
        .supports()
        .iter()
        .all(|s| !matches!(s.surface(), Surface::Nurbs(_) | Surface::Procedural(_)));
    kinds
        && matches!(
            blend.section(),
            Section::Smooth {
                fullness: Fullness::EqualArea
                    | Fullness::Unimodal
                    | Fullness::LeadIn(_)
                    | Fullness::Saved(_),
                ..
            }
        )
}

/// The weight of order `n` and `fullness` over the span the series `sol` is about: its series
/// along the spine parameter, from the cosine between the radii (the normals' dot product,
/// free of the feet's travel), and that cosine. `None` where the weight is not decided.
fn weight_series(
    fullness: Fullness,
    n: usize,
    sol: &Solved,
    memo: &mut SectionMemo,
) -> Option<([Ivl; K], Ser)> {
    let [m1, m2] = sol.feet.m;
    let cos = m1.dot(m2);
    Some((memo.weight_series(fullness, n, cos.c)?, cos))
}

/// An interval holding the section weight of order `n` (the pin's thumbweight) at every
/// `t` of the span the series `sol` is about: its series' constant term. `None` where the
/// section has no series or the weight is not decided.
pub(super) fn weight_over(
    blend: &Blend,
    n: usize,
    sol: &Solved,
    memo: &mut SectionMemo,
) -> Option<Ivl> {
    if !has_series(blend) {
        return None;
    }
    let Section::Smooth { fullness, .. } = blend.section() else {
        return None;
    };
    weight_series(fullness, n, sol, memo).and_then(|(ws, _)| ws.first().copied())
}

/// The homogeneous control points of the Gⁿ section of order `n` over the span the series
/// `sol` is about, relative to the origin `o`, each coefficient enclosing the exact one at
/// every `t` of the span.
pub(super) fn controls(
    blend: &Blend,
    n: usize,
    sol: &Solved,
    o: Vec3,
    memo: &mut SectionMemo,
) -> Result<Vec<Hom<Ser>>, Fail> {
    if !has_series(blend) {
        return Err(Fail::NoSeries);
    }
    let [s1, s2] = blend.supports();
    let [h1, h2] = sol.homes;
    let (g1, g2) = (s1.side().sign(), s2.side().sign());
    let [u1, v1, u2, v2] = sol.x;
    let [n1, n2] = sol.feet.m;
    let d = n1.cross(n2);
    let r = sol.feet.r;
    let ctx = Ctx {
        supports: [
            (s1.surface(), h1, g1, [u1, v1]),
            (s2.surface(), h2, g2, [u2, v2]),
        ],
        d,
        r,
    };

    // J0 by columns in (u1, v1, u2, v2): the e^1 coefficient of each offset point along one
    // parameter, the first three rows the points' difference, the fourth the first foot's
    // component along the plane's normal
    let x = RN::<2>::of_terms(Ser::lift(0.0), Ser::lift(1.0));
    let o_r = RN::<2>::zero();
    let mut jac = [[Ser::lift(0.0); 4]; 4];
    for k in 0..4 {
        let (du, dv) = if k % 2 == 0 { (x, o_r) } else { (o_r, x) };
        let (i, by) = if k < 2 { (0, 1.0) } else { (1, -1.0) };
        let &(surface, near, sign, at) = ctx.supports.get(i).ok_or(Fail::Over)?;
        let (p, m) = offset(surface, near, sign, at, &du, &dv).ok_or(Fail::NoSeries)?;
        let w = p + m * RN::constant(r);
        let g = Vec3::new(w.x.at(1), w.y.at(1), w.z.at(1));
        let h = if k < 2 { g.dot(d) } else { Ser::lift(0.0) };
        let col = [
            Ser::lift(by) * g.x,
            Ser::lift(by) * g.y,
            Ser::lift(by) * g.z,
            h,
        ];
        for (row, val) in jac.iter_mut().zip(col) {
            if let Some(slot) = row.get_mut(k) {
                *slot = val;
            }
        }
    }
    let inv = inverse(&jac).ok_or(Fail::Over)?;

    // the chord iteration: pass `j` fixes the coefficient `e^j`, the form of order `n` takes
    // them to `e^n`
    let mut delta = [R::zero(); 4];
    for j in 1..=n {
        match j {
            1 => pass::<2>(&ctx, &inv, &mut delta, j)?,
            2 => pass::<3>(&ctx, &inv, &mut delta, j)?,
            3 => pass::<4>(&ctx, &inv, &mut delta, j)?,
            _ => pass::<5>(&ctx, &inv, &mut delta, j)?,
        }
    }
    let (p1, p2) = match n {
        2 => ends::<3>(&ctx, &delta)?,
        3 => ends::<4>(&ctx, &delta)?,
        _ => ends::<5>(&ctx, &delta)?,
    };
    let jet = |p: &[Vec3<Ser>; E]| -> [Vec3<Ser>; E] {
        core::array::from_fn(|k| match (k, p.get(k)) {
            (0, Some(&q)) => q - Vec3::new(Ser::lift(o.x), Ser::lift(o.y), Ser::lift(o.z)),
            (_, Some(&q)) => q,
            _ => Vec3::new(Ser::lift(0.0), Ser::lift(0.0), Ser::lift(0.0)),
        })
    };
    let (mut c1, mut c2) = (jet(&p1), jet(&p2));
    // the top jet as the section at a station takes it (`section::held_in`)
    let Section::Smooth { fullness, .. } = blend.section() else {
        return Err(Fail::NoSeries);
    };
    let holds = holds(blend, fullness);
    let [m1, m2] = sol.feet.m;
    for (c, m) in [(&mut c1, m1), (&mut c2, m2)] {
        let along = m.cross(d);
        let first = along.dot(*c.get(1).ok_or(Fail::Over)?);
        let top = c.get_mut(n).ok_or(Fail::Over)?;
        let own = along.dot(*top);
        *top = m * m.dot(*top);
        if holds && let Some(kept) = slowing(n, own / first).share() {
            *top = *top + along * (kept * own / along.dot(along));
        }
    }
    if !c1
        .iter()
        .chain(&c2)
        .all(|v| [v.x, v.y, v.z].iter().all(Ser::is_finite))
    {
        return Err(Fail::Over);
    }

    let (ws, cos) = weight_series(fullness, n, sol, memo).ok_or(Fail::Over)?;
    // coefficient `k` of the weight reads the cosine's to `k` only, so it holds as far as the cosine does
    let form = form_in(n, crossing_of(fullness), Ser::of(ws).to_order(cos.order()));
    let [fa, fb] = &form.g;
    let mut out = Vec::with_capacity(form.w.len());
    for (j, &wj) in form.w.iter().enumerate() {
        let mut p = Vec3::new(Ser::lift(0.0), Ser::lift(0.0), Ser::lift(0.0));
        for (gk, ck) in fa.iter().zip(&c1).chain(fb.iter().zip(&c2)) {
            let g = gk.get(j).copied().ok_or(Fail::Over)?;
            p = p + *ck * g;
        }
        let h: Hom<Ser> = [p.x, p.y, p.z, wj];
        if !h.iter().all(Ser::is_finite) {
            return Err(Fail::Over);
        }
        out.push(h);
    }
    Ok(out)
}
