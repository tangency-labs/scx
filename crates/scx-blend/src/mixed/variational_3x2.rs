// Written for solidcorex. Apache-2.0.
//! Variational bicubic B-spline fill for smooth (G2/G3 and mixed G1+G2) 3x2 mixed-convexity
//! corners (`CornerRoute::ThreeTwo`).
//!
//! A bicubic Coons patch driven by endpoint Hermite blending + projected `SmTangentField`
//! (`pin_fill`) balloons outward into a visible belly hump on smooth (`Fullness::Unimodal`) G2
//! rounds, because the tight G2 concave section (`0.189 R` at midpoint vs G1's `0.293 R`) and
//! `O((1 - v)^3)` flat wall tails clash with cubic Hermite blending, leaving an ~89.8° normal
//! cliff near the contact edge (`u = 1`) that forces `tangent_to_sides` to refine to 64 spans.
//!
//! Instead, we solve a compact geometric thin-plate + membrane variational B-spline problem on a
//! `32 x 18` C2 cubic grid (`N_SPANS_U = 32` uniform across `u`, `N_SPANS_V = 16` plus two dyadic
//! apex refinements toward `fv0`) using exact 4-point Gauss-Legendre Gram matrices weighted by the
//! collapsed-triangle arc-length metric, enforce exact G1 tangent-plane continuity along all three
//! real sides via a banded Cholesky Schur complement (`scx_num::ordered_solve::Band`) plus
//! orthogonal monotone inward-ramp half-space inequalities, and finally apply exact homogeneous
//! Hermite C0 boundary residual correction so all four boundary curves (including rational G1
//! circular ribs in mixed G1+G2 corners) are matched to machine precision without perturbing
//! cross-boundary tangent directions.

use core::cmp::Ordering;

use scx_num::budget::{Budget, Stop};
use scx_num::ordered_solve::Band;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::algebra::{self, Crv, MixedStep};
use super::tangent_sides::{On, tangent_to_sides_nurbs};
use super::three_two::refuse;
use crate::MixedPatch;
use crate::corner::CornerError;
use crate::mixed::three_two::ThreeTwoStep;

/// Uniform power-of-two span count along `u` (across the corner from `nc` to `nl`; aligns
/// with `line_image`'s power-of-two grid and keeps G1 cylinder end-span error well below 0.3°).
const N_SPANS_U: usize = 32;

/// Uniform power-of-two base span count along `v` (from `ne` to collapsed apex `fv0`, plus two
/// dyadic apex refinements `1 - 1/(2 N_SPANS_V)` and `1 - 1/(4 N_SPANS_V)`).
const N_SPANS_V: usize = 16;

/// Cubic B-spline degree.
const DEG: usize = 3;

/// Relative bending energy weight against geometric membrane energy (`W_MEM`).
const W_BEND: f64 = 0.20;

/// Geometric membrane energy weight (regularizes collapsed triangle without creating a belly).
const W_MEM: f64 = 1.0;

/// Collapsed-apex metric floor `eps_v` in `L_u(v) = L_u * (1 - v + eps_v)`.
const EPS_V: f64 = 0.12;

/// 4-point Gauss-Legendre nodes on `[-1, 1]`.
const GL_X: [f64; 4] = [
    -0.861_136_311_594_052_6,
    -0.339_981_043_584_856_3,
    0.339_981_043_584_856_3,
    0.861_136_311_594_052_6,
];

/// 4-point Gauss-Legendre weights on `[-1, 1]`.
const GL_W: [f64; 4] = [
    0.347_854_845_137_453_8,
    0.652_145_154_862_546_1,
    0.652_145_154_862_546_1,
    0.347_854_845_137_453_8,
];

/// Checks `stop` and charges `units` to `budget`, returning the corner's budget/stop errors.
fn charge(budget: &mut Budget, stop: &Stop, units: u64) -> Result<(), CornerError> {
    stop.check().map_err(|_| CornerError::Stopped)?;
    budget.charge(units).map_err(CornerError::Exhausted)
}

/// Maps a variational solve precondition/algebra failure into a 3x2 corner fill error.
const fn fill_err(step: MixedStep) -> CornerError {
    refuse(ThreeTwoStep::Fill { step })
}

/// Deterministic precondition check for whether [`fill_variational_three_two`] applies to `sides`
/// and `on`: all three real boundary curves (`ne`, `nc`, `nl`) must have degree at most `DEG`
/// (cubic), non-empty segments, convertible cubic NURBS forms with positive finite lengths
/// (`l_ref > 1e-9`), and support surfaces on sides 0, 2, and 3.
pub(crate) fn can_variational_three_two(sides: [&Crv; 4], on: &On) -> bool {
    let [side_e, _, side_c, side_l] = sides;
    if ![0_usize, 2, 3]
        .into_iter()
        .all(|i| on.get(i).and_then(Option::as_ref).is_some())
    {
        return false;
    }
    let lengths: [Option<f64>; 3] = [side_e, side_c, side_l].map(|s| {
        if s.seg.is_empty() || s.deg().is_none_or(|d| d > DEG) {
            return None;
        }
        let crv = to_cubic_curve(s)?;
        curve_length(&crv)
    });
    let [Some(lu), Some(lc), Some(ll)] = lengths else {
        return false;
    };
    let lv = 0.5 * (lc + ll);
    let l_ref = (lu * lv).sqrt();
    l_ref.is_finite() && l_ref > 1e-9
}

/// Solves the variational bicubic B-spline 3x2 corner patch and polishes it with
/// [`tangent_to_sides_nurbs`].
///
/// Callers must select this path deterministically up front (when at least one round uses
/// `Section::Smooth` and [`can_variational_three_two`] holds). Any failure in the solve or
/// polishing is propagated directly with no silent fallback to Coons.
pub(crate) fn fill_variational_three_two(
    sides: [&Crv; 4],
    on: &On,
    patch: MixedPatch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsSurface<3>, CornerError> {
    stop.check().map_err(|_| CornerError::Stopped)?;
    let srf = solve_variational(sides, on, budget, stop)?;
    tangent_to_sides_nurbs(srf, on, patch).map_err(fill_err)
}

/// Evaluates the unit normal of side `side`'s support surface at parameter `s in [0, 1]`.
fn support_normal(on: &On, side: usize, s: f64) -> Option<Vec3> {
    let (surf, uv) = on.get(side)?.as_ref()?;
    let pt = uv.point(s);
    let app = if s >= 1.0 {
        [Approach::Below; 2]
    } else {
        [Approach::Above; 2]
    };
    let n = surf
        .normal(pt, app)
        .or_else(|| surf.normal(pt, [Approach::Above; 2]))?;
    Some(n.as_vec())
}

/// Converts a non-rational `Crv` on `[0, 1]` to a cubic `NurbsCurve<3>` (elevating linear or
/// quadratic curves to degree 3).
fn to_cubic_curve(crv: &Crv) -> Option<NurbsCurve<3>> {
    let c = algebra::crv_to_nurbs(crv).ok()?;
    let deg = c.knots().len().checked_sub(c.points().len() + 1)?;
    match deg.cmp(&DEG) {
        Ordering::Equal => Some(c),
        Ordering::Less => c.elevate(DEG - deg).ok(),
        Ordering::Greater => None,
    }
}

/// Builds a clamped uniform cubic knot vector on `[0, 1]` with `n_spans` spans.
fn uniform_cubic_knots(n_spans: usize) -> Vec<f64> {
    let mut k = Vec::with_capacity(n_spans + 2 * DEG + 1);
    k.resize(DEG + 1, 0.0);
    for i in 1..n_spans {
        k.push(i as f64 / n_spans as f64);
    }
    k.extend(core::iter::repeat_n(1.0, DEG + 1));
    k
}

/// Builds a clamped cubic knot vector on `[0, 1]` with `n_spans` uniform spans plus two dyadic
/// refinements (`1 - 1/(2 n_spans)`, `1 - 1/(4 n_spans)`) toward the collapsed apex `v = 1`.
/// These power-of-two knots are a subset of `line_image`'s 64-span grid so boundary knot union
/// adds no extra spans, while resolving a G2 cross-round's `O((1 - v)^3)` flat wall tail near
/// `fv0` without Gibbs oscillation.
fn apex_graded_cubic_knots(n_spans: usize) -> Vec<f64> {
    let mut k = Vec::with_capacity(n_spans + 2 + 2 * DEG + 1);
    k.resize(DEG + 1, 0.0);
    for i in 1..n_spans {
        k.push(i as f64 / n_spans as f64);
    }
    let h = 1.0 / n_spans as f64;
    k.push(1.0 - 0.5 * h);
    k.push(1.0 - 0.25 * h);
    k.extend(core::iter::repeat_n(1.0, DEG + 1));
    k
}

/// Greville abscissas of a clamped degree-`DEG` knot vector.
fn greville_abscissas(knots: &[f64]) -> Option<Vec<f64>> {
    let n = knots.len().checked_sub(DEG + 1)?;
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let sum: f64 = knots.get(i + 1..=i + DEG)?.iter().sum();
        out.push(sum / DEG as f64);
    }
    Some(out)
}

/// Non-zero cubic B-spline basis values and first/second derivatives on `span - 3 ..= span`.
struct CubicBasisD2 {
    span: usize,
    b0: [f64; 4],
    b1: [f64; 4],
    b2: [f64; 4],
}

/// Evaluates all non-zero cubic B-spline basis functions and their 1st and 2nd derivatives at
/// `t in [0, 1]` (Piegl & Tiller A2.3).
fn cubic_basis_d2(knots: &[f64], t: f64) -> Option<CubicBasisD2> {
    let n = knots.len().checked_sub(DEG + 1)?;
    if n < 4 {
        return None;
    }
    let t = t.clamp(0.0, 1.0);
    let mut span = DEG;
    if t >= 1.0 {
        span = n - 1;
        while span > DEG && *knots.get(span)? >= 1.0 {
            span -= 1;
        }
    } else {
        while span + 1 < n && t >= *knots.get(span + 1)? {
            span += 1;
        }
    }

    let mut ndu = [[0.0_f64; 4]; 4];
    let mut left = [0.0_f64; 4];
    let mut right = [0.0_f64; 4];
    *ndu.get_mut(0)?.get_mut(0)? = 1.0;
    for j in 1..=DEG {
        *left.get_mut(j)? = t - *knots.get(span + 1 - j)?;
        *right.get_mut(j)? = *knots.get(span + j)? - t;
        let mut saved = 0.0;
        for r in 0..j {
            let rr = *right.get(r + 1)?;
            let ll = *left.get(j - r)?;
            let denom = rr + ll;
            *ndu.get_mut(j)?.get_mut(r)? = denom;
            let temp = if denom.abs() > 0.0 {
                *ndu.get(r)?.get(j - 1)? / denom
            } else {
                0.0
            };
            *ndu.get_mut(r)?.get_mut(j)? = saved + rr * temp;
            saved = ll * temp;
        }
        *ndu.get_mut(j)?.get_mut(j)? = saved;
    }

    let mut ders = [[0.0_f64; 4]; 3];
    for j in 0..=DEG {
        *ders.get_mut(0)?.get_mut(j)? = *ndu.get(j)?.get(DEG)?;
    }
    let mut a = [[0.0_f64; 4]; 2];
    for r in 0..=DEG {
        let mut s1 = 0_usize;
        let mut s2 = 1_usize;
        *a.get_mut(0)?.get_mut(0)? = 1.0;
        for k in 1..=2_usize {
            let mut d = 0.0;
            let rk = r as isize - k as isize;
            let pk = DEG as isize - k as isize;
            let pkp1 = usize::try_from(pk + 1).ok()?;
            let pku = usize::try_from(pk).ok()?;
            if r >= k {
                let rku = usize::try_from(rk).ok()?;
                let den = *ndu.get(pkp1)?.get(rku)?;
                let val = if den.abs() > 0.0 {
                    *a.get(s1)?.first()? / den
                } else {
                    0.0
                };
                *a.get_mut(s2)?.get_mut(0)? = val;
                d = val * *ndu.get(rku)?.get(pku)?;
            }
            let j1 = if rk >= -1 {
                1
            } else {
                usize::try_from(-rk).ok()?
            };
            let j2 = if (r as isize) - 1 <= pk {
                k - 1
            } else {
                DEG - r
            };
            for j in j1..=j2 {
                let rkj = usize::try_from(rk + j as isize).ok()?;
                let den = *ndu.get(pkp1)?.get(rkj)?;
                let val = if den.abs() > 0.0 {
                    (*a.get(s1)?.get(j)? - *a.get(s1)?.get(j - 1)?) / den
                } else {
                    0.0
                };
                *a.get_mut(s2)?.get_mut(j)? = val;
                d += val * *ndu.get(rkj)?.get(pku)?;
            }
            if (r as isize) <= pk {
                let den = *ndu.get(pkp1)?.get(r)?;
                let val = if den.abs() > 0.0 {
                    -*a.get(s1)?.get(k - 1)? / den
                } else {
                    0.0
                };
                *a.get_mut(s2)?.get_mut(k)? = val;
                d += val * *ndu.get(r)?.get(pku)?;
            }
            *ders.get_mut(k)?.get_mut(r)? = d;
            core::mem::swap(&mut s1, &mut s2);
        }
    }
    let mut r_fac = DEG as f64;
    for (k, row) in ders.iter_mut().enumerate().skip(1) {
        for val in row.iter_mut() {
            *val *= r_fac;
        }
        r_fac *= (DEG - k) as f64;
    }
    Some(CubicBasisD2 {
        span,
        b0: ders[0],
        b1: ders[1],
        b2: ders[2],
    })
}

/// Evaluates a `NurbsCurve<3>` at `t` as a `Point3`.
fn eval_pt(curve: &NurbsCurve<3>, t: f64) -> Option<Point3> {
    let app = if t >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    };
    let p = curve.point(t.clamp(0.0, 1.0), app).ok()?;
    Some(Point3::new(p[0], p[1], p[2]))
}

/// Evaluates a `NurbsCurve<3>`'s first derivative at `t` as a `Vec3`.
fn eval_deriv(curve: &NurbsCurve<3>, t: f64) -> Option<Vec3> {
    let app = if t >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    };
    let [_, d] = curve.derivs::<2>(t.clamp(0.0, 1.0), app).ok()?;
    Some(Vec3::new(d[0], d[1], d[2]))
}

/// Approximates the arc length of a curve on `[0, 1]` via 64 chords.
fn curve_length(curve: &NurbsCurve<3>) -> Option<f64> {
    const N: usize = 64;
    let mut prev = eval_pt(curve, 0.0)?;
    let mut sum = 0.0;
    for k in 1..=N {
        let p = eval_pt(curve, k as f64 / N as f64)?;
        sum += (p - prev).length();
        prev = p;
    }
    (sum.is_finite() && sum > 1e-12).then_some(sum)
}

/// Fits a `NurbsCurve<3>` onto the cubic knot vector `knots` with exact endpoints and
/// exact end tangents via banded least squares (`Band`).
fn fit_curve_exact_ends(curve: &NurbsCurve<3>, knots: &[f64]) -> Option<Vec<Point3>> {
    // Sample 8 interior points per non-empty knot span so dyadic apex spans are well-conditioned.
    const PER_SPAN: usize = 8;
    let n = knots.len().checked_sub(DEG + 1)?;
    if n < 5 {
        return None;
    }
    let p0 = eval_pt(curve, 0.0)?;
    let p1 = eval_pt(curve, 1.0)?;
    let d0 = eval_deriv(curve, 0.0)?;
    let d1 = eval_deriv(curve, 1.0)?;
    let k_start = *knots.get(DEG + 1)? - *knots.get(1)?;
    let k_end = *knots.get(knots.len() - 2)? - *knots.get(knots.len() - DEG - 2)?;
    let q0 = p0 + d0 * (k_start / DEG as f64);
    let q1 = p1 - d1 * (k_end / DEG as f64);

    let nf = n - 4;
    let mut band = Band::new(nf, DEG).ok()?;
    let mut rhs = [vec![0.0_f64; nf], vec![0.0_f64; nf], vec![0.0_f64; nf]];
    let fixed: [(usize, Point3); 4] = [(0, p0), (1, q0), (n - 2, q1), (n - 1, p1)];

    for pair in knots.windows(2) {
        let &[a, b] = pair else { continue };
        if b - a <= 1e-14 {
            continue;
        }
        for s in 1..=PER_SPAN {
            let t = a + (b - a) * ((s as f64 - 0.5) / PER_SPAN as f64);
            let CubicBasisD2 { span, b0: nb, .. } = cubic_basis_d2(knots, t)?;
            let pt = eval_pt(curve, t)?;
            let mut r = [pt.x, pt.y, pt.z];
            for (loc, &w) in nb.iter().enumerate() {
                let idx = span - DEG + loc;
                for &(fi, fp) in &fixed {
                    if idx == fi {
                        r[0] -= w * fp.x;
                        r[1] -= w * fp.y;
                        r[2] -= w * fp.z;
                    }
                }
            }
            for (loc_i, &wi) in nb.iter().enumerate() {
                let gi = span - DEG + loc_i;
                if gi < 2 || gi >= n - 2 {
                    continue;
                }
                let ii = gi - 2;
                for (rhs_c, &rc) in rhs.iter_mut().zip(&r) {
                    if let Some(slot) = rhs_c.get_mut(ii) {
                        *slot += wi * rc;
                    }
                }
                for (loc_j, &wj) in nb.iter().enumerate().skip(loc_i) {
                    let gj = span - DEG + loc_j;
                    if gj < 2 || gj >= n - 2 {
                        continue;
                    }
                    band.add(ii, gj - 2, wi * wj);
                }
            }
        }
    }

    let fac = band.factor_rows().ok()?;
    let sx = fac.substitute(rhs[0].clone()).ok()?;
    let sy = fac.substitute(rhs[1].clone()).ok()?;
    let sz = fac.substitute(rhs[2].clone()).ok()?;

    let mut out = Vec::with_capacity(n);
    out.push(p0);
    out.push(q0);
    for i in 0..nf {
        out.push(Point3::new(*sx.get(i)?, *sy.get(i)?, *sz.get(i)?));
    }
    out.push(q1);
    out.push(p1);
    Some(out)
}

/// Computes weighted 1D cubic B-spline Gram matrices `(G0, G1, G2)` (flat `n x n` row-major)
/// via exact 4-point Gauss-Legendre quadrature over each non-empty knot span.
fn gram_1d(knots: &[f64], weight: impl Fn(f64) -> f64) -> Option<(Vec<f64>, Vec<f64>, Vec<f64>)> {
    let n = knots.len().checked_sub(DEG + 1)?;
    let mut g0 = vec![0.0_f64; n * n];
    let mut g1 = vec![0.0_f64; n * n];
    let mut g2 = vec![0.0_f64; n * n];
    for pair in knots.windows(2) {
        let &[a, b] = pair else { continue };
        if b - a <= 1e-14 {
            continue;
        }
        let mid = 0.5 * (a + b);
        let half = 0.5 * (b - a);
        for (&gx, &gw) in GL_X.iter().zip(&GL_W) {
            let t = mid + half * gx;
            let wt = half * gw * weight(t);
            let CubicBasisD2 { span, b0, b1, b2 } = cubic_basis_d2(knots, t)?;
            for (li, ((&b0i, &b1i), &b2i)) in b0.iter().zip(&b1).zip(&b2).enumerate() {
                let i = span - DEG + li;
                for (lj, ((&b0j, &b1j), &b2j)) in b0.iter().zip(&b1).zip(&b2).enumerate() {
                    let j = span - DEG + lj;
                    let idx = i * n + j;
                    if let Some(s) = g0.get_mut(idx) {
                        *s += wt * b0i * b0j;
                    }
                    if let Some(s) = g1.get_mut(idx) {
                        *s += wt * b1i * b1j;
                    }
                    if let Some(s) = g2.get_mut(idx) {
                        *s += wt * b2i * b2j;
                    }
                }
            }
        }
    }
    Some((g0, g1, g2))
}

/// One linear constraint `sum (var_idx, coord, coeff) * x = rhs` (or `>= rhs` for inequalities).
struct LinRow {
    terms: Vec<(usize, usize, f64)>,
    rhs: f64,
}

/// Merges the interior knot multiplicities of several clamped cubic knot vectors on `[0, 1]`
/// into sorted `(knot_value, target_multiplicity)` pairs, snapping knots within `1e-9`.
fn merged_interior_knots(lists: &[&[f64]]) -> Vec<(f64, usize)> {
    let mut raw: Vec<f64> = Vec::new();
    for ks in lists {
        for &t in *ks {
            if t > 1e-9 && t < 1.0 - 1e-9 {
                raw.push(t);
            }
        }
    }
    raw.sort_by(f64::total_cmp);
    let mut unique: Vec<f64> = Vec::new();
    for t in raw {
        if unique.last().is_none_or(|&prev| (t - prev).abs() > 1e-9) {
            unique.push(t);
        }
    }
    let mult_in =
        |ks: &[f64], t: f64| -> usize { ks.iter().filter(|&&k| (k - t).abs() <= 1e-9).count() };
    unique
        .into_iter()
        .map(|t| {
            let m = lists
                .iter()
                .map(|ks| mult_in(ks, t))
                .max()
                .unwrap_or(1)
                .min(DEG);
            (t, m)
        })
        .collect()
}

/// Refines `curve` so every `(t, mult)` in `targets` appears with at least `mult` multiplicity.
fn refine_curve_to<const D: usize>(
    mut curve: NurbsCurve<D>,
    targets: &[(f64, usize)],
) -> Option<NurbsCurve<D>> {
    for &(t, want) in targets {
        let have = curve
            .knots()
            .iter()
            .filter(|&&k| (k - t).abs() <= 1e-9)
            .count();
        if want > have {
            curve = curve.insert_knot(t, want - have).ok()?;
        }
    }
    Some(curve)
}

/// Refines `surface` along `axis` so every `(t, mult)` in `targets` appears with at least `mult`.
fn refine_surface_to(
    mut surface: NurbsSurface<3>,
    axis: ParamAxis,
    targets: &[(f64, usize)],
) -> Option<NurbsSurface<3>> {
    for &(t, want) in targets {
        let have = surface
            .knots(axis)
            .iter()
            .filter(|&&k| (k - t).abs() <= 1e-9)
            .count();
        if want > have {
            surface = surface.insert_knot(axis, t, want - have).ok()?;
        }
    }
    Some(surface)
}

/// Builds the scalar cubic Hermite basis curve `H_0(t) = [1, 1, 0, 0]` or `H_1(t) = [0, 0, 1, 1]`
/// refined onto `targets`.
fn hermite_basis_weights(pts: [[f64; 1]; 4], targets: &[(f64, usize)]) -> Option<Vec<f64>> {
    let kv = KnotVector::new(DEG, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).ok()?;
    let c = NurbsCurve::new(kv, pts.to_vec(), None).ok()?;
    let c = refine_curve_to(c, targets)?;
    Some(c.points().iter().map(|p| p[0]).collect())
}

/// Solves the variational bicubic B-spline 3x2 patch and applies exact Hermite C0 boundary
/// residual correction onto the exact input curves `[ne, np, nc, nl]`.
#[allow(clippy::too_many_lines)]
fn solve_variational(
    sides: [&Crv; 4],
    on: &On,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsSurface<3>, CornerError> {
    let undef = || fill_err(MixedStep::FieldUndefined);
    let bad_tbl = || fill_err(MixedStep::Table);
    let bad_solve = || fill_err(MixedStep::ConditionsUndecided);
    let [side_e, _, side_c, side_l] = sides;
    let crv_e = to_cubic_curve(side_e).ok_or_else(bad_tbl)?;
    let crv_c = to_cubic_curve(side_c).ok_or_else(bad_tbl)?;
    let crv_l = to_cubic_curve(side_l).ok_or_else(bad_tbl)?;

    let fv0 = eval_pt(&crv_c, 1.0).ok_or_else(undef)?;
    let lu = curve_length(&crv_e).ok_or_else(undef)?;
    let lv =
        0.5 * (curve_length(&crv_c).ok_or_else(undef)? + curve_length(&crv_l).ok_or_else(undef)?);
    let l_ref = (lu * lv).sqrt();
    if !(l_ref.is_finite() && l_ref > 1e-9) {
        return Err(undef());
    }

    let ku = uniform_cubic_knots(N_SPANS_U);
    let kv = apex_graded_cubic_knots(N_SPANS_V);
    let nu = ku.len().checked_sub(DEG + 1).ok_or_else(bad_tbl)?;
    let nv = kv.len().checked_sub(DEG + 1).ok_or_else(bad_tbl)?;
    let gu = greville_abscissas(&ku).ok_or_else(bad_tbl)?;
    let gv = greville_abscissas(&kv).ok_or_else(bad_tbl)?;

    // Charge proportional work for boundary curve fits and 1D Gauss-Legendre Gram assembly.
    let quad_cost = ((ku.len().saturating_sub(1)) + 5 * (kv.len().saturating_sub(1)))
        .saturating_mul(GL_X.len())
        .max(1) as u64;
    charge(budget, stop, quad_cost)?;

    let p_ne = fit_curve_exact_ends(&crv_e, &ku).ok_or_else(bad_solve)?;
    let p_nc = fit_curve_exact_ends(&crv_c, &kv).ok_or_else(bad_solve)?;
    let p_nl = fit_curve_exact_ends(&crv_l, &kv).ok_or_else(bad_solve)?;

    // Fixed boundary grid (`None` for free interior `(1..nu-1, 1..nv-1)`).
    let mut p_fix: Vec<Option<Point3>> = vec![None; nu * nv];
    for i in 0..nu {
        *p_fix.get_mut(i * nv).ok_or_else(bad_tbl)? = Some(*p_ne.get(i).ok_or_else(bad_tbl)?);
        *p_fix.get_mut(i * nv + (nv - 1)).ok_or_else(bad_tbl)? = Some(fv0);
    }
    for j in 0..nv {
        *p_fix.get_mut(j).ok_or_else(bad_tbl)? = Some(*p_nc.get(j).ok_or_else(bad_tbl)?);
        *p_fix.get_mut((nu - 1) * nv + j).ok_or_else(bad_tbl)? =
            Some(*p_nl.get(j).ok_or_else(bad_tbl)?);
    }

    let in_u = nu - 2;
    let in_v = nv - 2;
    let nfree = in_u * in_v;
    let var_of = |i: usize, j: usize| -> Option<usize> {
        if i >= 1 && i <= in_u && j >= 1 && j <= in_v {
            Some((i - 1) * in_v + (j - 1))
        } else {
            None
        }
    };

    // Exact 1D Gauss-Legendre Gram matrices weighted by the collapsed-triangle arc-length metric.
    // Terms with `L_u(v)` in the denominator floor at `EPS_V`; terms with `L_u(v)` in the
    // numerator (`E_vv` and `E_mv`) use the exact vanishing triangle width `lu * (1 - v)` so
    // fourth-order `S_vv` stiffness vanishes cleanly at the collapsed apex `v = 1`.
    let scale_e = W_BEND * l_ref * l_ref;
    let (gu0, gu1, gu2) = gram_1d(&ku, |_| 1.0).ok_or_else(bad_tbl)?;
    let (gv0_uu, _, _) = gram_1d(&kv, |v| {
        let luv = lu * (1.0 - v + EPS_V);
        scale_e * lv / (luv * luv * luv)
    })
    .ok_or_else(bad_tbl)?;
    let (_, gv1_uv, _) = gram_1d(&kv, |v| {
        let luv = lu * (1.0 - v + EPS_V);
        scale_e * 2.0 / (luv * lv)
    })
    .ok_or_else(bad_tbl)?;
    let (_, _, gv2_vv) = gram_1d(&kv, |v| {
        let luv = lu * (1.0 - v);
        scale_e * luv / (lv * lv * lv)
    })
    .ok_or_else(bad_tbl)?;
    let (gv0_mu, _, _) = gram_1d(&kv, |v| {
        let luv = lu * (1.0 - v + EPS_V);
        W_MEM * lv / luv
    })
    .ok_or_else(bad_tbl)?;
    let (_, gv1_mv, _) = gram_1d(&kv, |v| {
        let luv = lu * (1.0 - v);
        W_MEM * luv / lv
    })
    .ok_or_else(bad_tbl)?;

    // Row-major ordering `(i - 1) * in_v + (j - 1)` has strict half-bandwidth `DEG * in_v + DEG`.
    let bw = DEG * in_v + DEG;
    let mut h_band = Band::new(nfree, bw).map_err(|_| bad_solve())?;
    let mut rhs_s = [
        vec![0.0_f64; nfree],
        vec![0.0_f64; nfree],
        vec![0.0_f64; nfree],
    ];
    for i in 1..=in_u {
        let a_lo = i.saturating_sub(DEG);
        let a_hi = (i + DEG).min(nu - 1);
        for j in 1..=in_v {
            let vi = var_of(i, j).ok_or_else(bad_tbl)?;
            let b_lo = j.saturating_sub(DEG);
            let b_hi = (j + DEG).min(nv - 1);
            for a in a_lo..=a_hi {
                let ua = i * nu + a;
                let (e_u0, e_u1, e_u2) = (
                    *gu0.get(ua).ok_or_else(bad_tbl)?,
                    *gu1.get(ua).ok_or_else(bad_tbl)?,
                    *gu2.get(ua).ok_or_else(bad_tbl)?,
                );
                for b in b_lo..=b_hi {
                    let vb = j * nv + b;
                    let e = e_u2 * *gv0_uu.get(vb).ok_or_else(bad_tbl)?
                        + e_u1 * *gv1_uv.get(vb).ok_or_else(bad_tbl)?
                        + e_u0 * *gv2_vv.get(vb).ok_or_else(bad_tbl)?
                        + e_u1 * *gv0_mu.get(vb).ok_or_else(bad_tbl)?
                        + e_u0 * *gv1_mv.get(vb).ok_or_else(bad_tbl)?;
                    if e == 0.0 {
                        continue;
                    }
                    if let Some(va) = var_of(a, b) {
                        if vi <= va {
                            h_band.add(vi, va, e);
                        }
                    } else if let Some(pf) = *p_fix.get(a * nv + b).ok_or_else(bad_tbl)? {
                        *rhs_s[0].get_mut(vi).ok_or_else(bad_tbl)? -= e * pf.x;
                        *rhs_s[1].get_mut(vi).ok_or_else(bad_tbl)? -= e * pf.y;
                        *rhs_s[2].get_mut(vi).ok_or_else(bad_tbl)? -= e * pf.z;
                    }
                }
            }
        }
    }

    // Charge for banded Cholesky factorization (`nfree * bw * bw`).
    let factor_cost = (nfree as u64)
        .saturating_mul(bw as u64)
        .saturating_mul(bw as u64);
    charge(budget, stop, factor_cost)?;

    let h_fac = h_band.factor_rows().map_err(|_| bad_solve())?;
    let x0 = [
        h_fac
            .substitute(rhs_s[0].clone())
            .map_err(|_| bad_solve())?,
        h_fac
            .substitute(rhs_s[1].clone())
            .map_err(|_| bad_solve())?,
        h_fac
            .substitute(rhs_s[2].clone())
            .map_err(|_| bad_solve())?,
    ];

    // Exact G1 linear equality constraints at the Greville abscissas of the three real sides.
    let mut eqs: Vec<LinRow> = Vec::with_capacity(in_u + 2 * in_v);

    // Side 2 (u = 0, cross round `rc`): `S_u(0, gv[j]) . n_rc(gv[j]) = 0`.
    for j in 1..=in_v {
        let t = *gv.get(j).ok_or_else(bad_tbl)?;
        let CubicBasisD2 { span, b0: nb, .. } = cubic_basis_d2(&kv, t).ok_or_else(bad_tbl)?;
        let nrc = support_normal(on, 2, t).ok_or_else(undef)?;
        let nc_arr = [nrc.x, nrc.y, nrc.z];
        let mut terms = Vec::with_capacity(12);
        let mut dval = 0.0;
        for (loc, &w) in nb.iter().enumerate() {
            if w.abs() < 1e-14 {
                continue;
            }
            let jj = span - DEG + loc;
            let p0 = (*p_fix.get(jj).ok_or_else(bad_tbl)?).ok_or_else(bad_tbl)?;
            dval += w * (p0.x * nrc.x + p0.y * nrc.y + p0.z * nrc.z);
            if let Some(vj) = var_of(1, jj) {
                for (c, &nc_c) in nc_arr.iter().enumerate() {
                    terms.push((vj, c, w * nc_c));
                }
            } else {
                let p1 = (*p_fix.get(nv + jj).ok_or_else(bad_tbl)?).ok_or_else(bad_tbl)?;
                dval -= w * (p1.x * nrc.x + p1.y * nrc.y + p1.z * nrc.z);
            }
        }
        if !terms.is_empty() {
            eqs.push(LinRow { terms, rhs: dval });
        }
    }

    // Side 3 (u = 1, contact face `F_ext`): `S_u(1, gv[j]) . n_ext(gv[j]) = 0`.
    for j in 1..=in_v {
        let t = *gv.get(j).ok_or_else(bad_tbl)?;
        let CubicBasisD2 { span, b0: nb, .. } = cubic_basis_d2(&kv, t).ok_or_else(bad_tbl)?;
        let next = support_normal(on, 3, t).ok_or_else(undef)?;
        let nx_arr = [next.x, next.y, next.z];
        let mut terms = Vec::with_capacity(12);
        let mut dval = 0.0;
        for (loc, &w) in nb.iter().enumerate() {
            if w.abs() < 1e-14 {
                continue;
            }
            let jj = span - DEG + loc;
            let p_edge =
                (*p_fix.get((nu - 1) * nv + jj).ok_or_else(bad_tbl)?).ok_or_else(bad_tbl)?;
            dval += w * (p_edge.x * next.x + p_edge.y * next.y + p_edge.z * next.z);
            if let Some(vj) = var_of(nu - 2, jj) {
                for (c, &nx_c) in nx_arr.iter().enumerate() {
                    terms.push((vj, c, w * nx_c));
                }
            } else {
                let p_in =
                    (*p_fix.get((nu - 2) * nv + jj).ok_or_else(bad_tbl)?).ok_or_else(bad_tbl)?;
                dval -= w * (p_in.x * next.x + p_in.y * next.y + p_in.z * next.z);
            }
        }
        if !terms.is_empty() {
            eqs.push(LinRow { terms, rhs: dval });
        }
    }

    // Side 0 (v = 0, extended round `re`): `S_v(gu[i], 0) . n_re(gu[i]) = 0`.
    for i in 1..=in_u {
        let t = *gu.get(i).ok_or_else(bad_tbl)?;
        let CubicBasisD2 { span, b0: nb, .. } = cubic_basis_d2(&ku, t).ok_or_else(bad_tbl)?;
        let nre = support_normal(on, 0, t).ok_or_else(undef)?;
        let nr_arr = [nre.x, nre.y, nre.z];
        let mut terms = Vec::with_capacity(12);
        let mut dval = 0.0;
        for (loc, &w) in nb.iter().enumerate() {
            if w.abs() < 1e-14 {
                continue;
            }
            let ii = span - DEG + loc;
            let p0 = (*p_fix.get(ii * nv).ok_or_else(bad_tbl)?).ok_or_else(bad_tbl)?;
            dval += w * (p0.x * nre.x + p0.y * nre.y + p0.z * nre.z);
            if let Some(vi) = var_of(ii, 1) {
                for (c, &nr_c) in nr_arr.iter().enumerate() {
                    terms.push((vi, c, w * nr_c));
                }
            } else {
                let p1 = (*p_fix.get(ii * nv + 1).ok_or_else(bad_tbl)?).ok_or_else(bad_tbl)?;
                dval -= w * (p1.x * nre.x + p1.y * nre.y + p1.z * nre.z);
            }
        }
        if !terms.is_empty() {
            eqs.push(LinRow { terms, rhs: dval });
        }
    }

    // Monotone inward ramp half-space inequalities along `inw` (perpendicular to `nl` inside
    // `F_ext`, oriented toward `nc`):
    // `P[i, j] . inw >= y_edge + 0.35 * (1 - gu[i]) * w_ctrl` for `i = 2..=nu - 2`, where
    // `w_ctrl = ((P[0, j] - P[nu - 1, j]) . inw).max(0)`.
    // Every inequality touches a single distinct control point `(i, j)` (mutually orthogonal,
    // zero overlap with side-2 `i = 1` G1 equalities, orthogonal to side-3 `i = nu - 2` G1
    // equalities since `inw . n_ext == 0`), never activates in the fair interior where
    // `y(u) >= 1 - u >> 0.35 (1 - u)`, and catches any fourth-order `S_vv` Gibbs overshoot
    // near the collapsed `fv0` apex onto a strictly monotone inward ramp.
    let mut ineqs: Vec<LinRow> = Vec::with_capacity((in_u - 1) * in_v);
    let mut ineq_scales: Vec<f64> = Vec::with_capacity((in_u - 1) * in_v);
    let mut contact_inw: Vec<Option<(usize, Vec3, f64)>> = vec![None; nv];
    for j in 1..=in_v {
        let t = *gv.get(j).ok_or_else(bad_tbl)?;
        let next = support_normal(on, 3, t).ok_or_else(undef)?;
        let d_nl = eval_deriv(&crv_l, t).ok_or_else(undef)?;
        let raw_inw = next.cross(d_nl);
        let Some(mut inw) = raw_inw.normalized().map(UnitVec3::as_vec) else {
            continue;
        };
        let pc_t = eval_pt(&crv_c, t).ok_or_else(undef)?;
        let pl_t = eval_pt(&crv_l, t).ok_or_else(undef)?;
        let diff_t = pc_t - pl_t;
        if diff_t.dot(inw) < 0.0 {
            inw = -inw;
        }
        let w_true = diff_t.dot(inw);
        if w_true <= 1e-12 {
            continue;
        }
        let p_c_ctrl = (*p_fix.get(j).ok_or_else(bad_tbl)?).ok_or_else(bad_tbl)?;
        let p_edge = (*p_fix.get((nu - 1) * nv + j).ok_or_else(bad_tbl)?).ok_or_else(bad_tbl)?;
        let y_edge = p_edge.x * inw.x + p_edge.y * inw.y + p_edge.z * inw.z;
        let y_c = p_c_ctrl.x * inw.x + p_c_ctrl.y * inw.y + p_c_ctrl.z * inw.z;
        let w_ctrl = (y_c - y_edge).max(0.0);
        for i in 2..=in_u {
            let vi = var_of(i, j).ok_or_else(bad_tbl)?;
            let frac = 1.0 - *gu.get(i).ok_or_else(bad_tbl)?;
            let margin = 0.35 * frac * w_ctrl;
            ineqs.push(LinRow {
                terms: vec![(vi, 0, inw.x), (vi, 1, inw.y), (vi, 2, inw.z)],
                rhs: y_edge + margin,
            });
            ineq_scales.push(margin.max(1e-9));
        }
        let v_m2 = var_of(nu - 2, j).ok_or_else(bad_tbl)?;
        if let Some(slot) = contact_inw.get_mut(j) {
            *slot = Some((v_m2, inw, y_edge));
        }
    }

    // Precompute `Z_k = H^{-1} C_k^T` and `r_k = C_k x0 - d_k` for equality rows eagerly, and
    // lazily on demand for any inequality row that is violated during the primal-dual active set.
    let n_eq = eqs.len();
    let n_ineq = ineqs.len();
    let mut all_rows: Vec<LinRow> = Vec::with_capacity(n_eq + n_ineq);
    all_rows.extend(eqs);
    all_rows.extend(ineqs);

    let compute_z = |row: &LinRow| -> Result<([Vec<f64>; 3], f64), CornerError> {
        let mut b = [
            vec![0.0_f64; nfree],
            vec![0.0_f64; nfree],
            vec![0.0_f64; nfree],
        ];
        let mut cx0 = 0.0;
        for &(vi, c, val) in &row.terms {
            if let Some(slot) = b.get_mut(c).and_then(|v| v.get_mut(vi)) {
                *slot += val;
            }
            cx0 += val * *x0.get(c).ok_or_else(bad_tbl)?.get(vi).ok_or_else(bad_tbl)?;
        }
        let z = [
            h_fac.substitute(b[0].clone()).map_err(|_| bad_solve())?,
            h_fac.substitute(b[1].clone()).map_err(|_| bad_solve())?,
            h_fac.substitute(b[2].clone()).map_err(|_| bad_solve())?,
        ];
        Ok((z, cx0 - row.rhs))
    };

    let mut z_cache: Vec<Option<([Vec<f64>; 3], f64)>> = Vec::with_capacity(all_rows.len());
    for (idx, row) in all_rows.iter().enumerate() {
        if idx < n_eq {
            charge(budget, stop, 1)?;
            z_cache.push(Some(compute_z(row)?));
        } else {
            z_cache.push(None);
        }
    }

    let mut active: Vec<usize> = Vec::new();
    let mut x = x0.clone();

    for _iter in 0..64 {
        let m = n_eq + active.len();
        if m == 0 {
            break;
        }
        // Poll stop and charge each Schur active-set iteration proportionally.
        let iter_cost = (m as u64).saturating_mul(m as u64).max(1);
        charge(budget, stop, iter_cost)?;

        let mut sel: Vec<usize> = Vec::with_capacity(m);
        sel.extend(0..n_eq);
        sel.extend(active.iter().map(|&idx| n_eq + idx));

        let mut s_band = Band::new(m, m.saturating_sub(1)).map_err(|_| bad_solve())?;
        let mut s_rhs = Vec::with_capacity(m);
        for (a_pos, &ia) in sel.iter().enumerate() {
            let row_a = all_rows.get(ia).ok_or_else(bad_tbl)?;
            let (_, ra) = z_cache
                .get(ia)
                .ok_or_else(bad_tbl)?
                .as_ref()
                .ok_or_else(bad_tbl)?;
            s_rhs.push(*ra);
            for (b_pos, &ib) in sel.iter().enumerate().skip(a_pos) {
                let (z_b, _) = z_cache
                    .get(ib)
                    .ok_or_else(bad_tbl)?
                    .as_ref()
                    .ok_or_else(bad_tbl)?;
                let mut dot = 0.0;
                for &(vi, c, val) in &row_a.terms {
                    dot += val
                        * *z_b
                            .get(c)
                            .ok_or_else(bad_tbl)?
                            .get(vi)
                            .ok_or_else(bad_tbl)?;
                }
                if a_pos == b_pos {
                    dot += 1e-14;
                }
                s_band.add(a_pos, b_pos, dot);
            }
        }
        let lam = s_band.solve(s_rhs).map_err(|_| bad_solve())?;
        for (xc, x0c) in x.iter_mut().zip(&x0) {
            xc.clone_from(x0c);
        }
        for (a_pos, &ia) in sel.iter().enumerate() {
            let lk = *lam.get(a_pos).ok_or_else(bad_tbl)?;
            let (z_a, _) = z_cache
                .get(ia)
                .ok_or_else(bad_tbl)?
                .as_ref()
                .ok_or_else(bad_tbl)?;
            for (xc, zc) in x.iter_mut().zip(z_a) {
                for (xi, &zi) in xc.iter_mut().zip(zc) {
                    *xi -= lk * zi;
                }
            }
        }

        // Check for violated inactive inequalities (`C_i x < rhs_i`), normalized by local
        // column scale. Because every inequality constrains a distinct interior control point
        // `(i, j)` (mutually orthogonal rows), we can safely activate up to 16 worst-violated
        // rows per iteration so the active set converges in a handful of Schur solves.
        let mut violated: Vec<(f64, usize)> = Vec::new();
        for idx in 0..n_ineq {
            if active.contains(&idx) {
                continue;
            }
            let row = all_rows.get(n_eq + idx).ok_or_else(bad_tbl)?;
            let scale = *ineq_scales.get(idx).ok_or_else(bad_tbl)?;
            let mut val = -row.rhs;
            for &(vi, c, coeff) in &row.terms {
                val += coeff * *x.get(c).ok_or_else(bad_tbl)?.get(vi).ok_or_else(bad_tbl)?;
            }
            if val >= -1e-14 {
                continue;
            }
            let rel = val / scale;
            if rel < -1e-10 {
                violated.push((rel, idx));
            }
        }
        if !violated.is_empty() {
            violated.sort_by(|a, b| a.0.total_cmp(&b.0));
            for &(_, idx) in violated.iter().take(16) {
                let slot = z_cache.get_mut(n_eq + idx).ok_or_else(bad_tbl)?;
                if slot.is_none() {
                    charge(budget, stop, 1)?;
                    *slot = Some(compute_z(all_rows.get(n_eq + idx).ok_or_else(bad_tbl)?)?);
                }
                active.push(idx);
            }
            continue;
        }
        // Drop any active inequality whose multiplier pulls inward past its bound (`lam > 0`).
        let mut drop_pos = None;
        let mut worst_lam = 1e-10;
        for (pos, _) in active.iter().enumerate() {
            let lk = *lam.get(n_eq + pos).ok_or_else(bad_tbl)?;
            if lk > worst_lam {
                worst_lam = lk;
                drop_pos = Some(pos);
            }
        }
        if let Some(pos) = drop_pos {
            active.remove(pos);
        } else {
            break;
        }
    }

    // Clamp any sub-epsilon regularization dust (`< 0`) on `P[nu - 2, j] . inw` back to
    // `y_edge` strictly within `F_ext`'s tangent plane (`inw . n_ext == 0`), so `S_u(1, v)`
    // never flips sign by `1e-14` near the collapsed `fv0` apex.
    for entry in contact_inw.into_iter().flatten() {
        let (v_m2, inw, y_edge) = entry;
        let cur = *x[0].get(v_m2).ok_or_else(bad_tbl)? * inw.x
            + *x[1].get(v_m2).ok_or_else(bad_tbl)? * inw.y
            + *x[2].get(v_m2).ok_or_else(bad_tbl)? * inw.z;
        if cur < y_edge {
            let delta = y_edge - cur;
            *x[0].get_mut(v_m2).ok_or_else(bad_tbl)? += delta * inw.x;
            *x[1].get_mut(v_m2).ok_or_else(bad_tbl)? += delta * inw.y;
            *x[2].get_mut(v_m2).ok_or_else(bad_tbl)? += delta * inw.z;
        }
    }

    // Assemble compact variational surface `s_var`.
    let mut var_pts: Vec<[f64; 3]> = Vec::with_capacity(nu * nv);
    for i in 0..nu {
        for j in 0..nv {
            let p = if let Some(vi) = var_of(i, j) {
                [
                    *x[0].get(vi).ok_or_else(bad_tbl)?,
                    *x[1].get(vi).ok_or_else(bad_tbl)?,
                    *x[2].get(vi).ok_or_else(bad_tbl)?,
                ]
            } else {
                let pf = (*p_fix.get(i * nv + j).ok_or_else(bad_tbl)?).ok_or_else(bad_tbl)?;
                [pf.x, pf.y, pf.z]
            };
            if !(p[0].is_finite() && p[1].is_finite() && p[2].is_finite()) {
                return Err(bad_solve());
            }
            var_pts.push(p);
        }
    }
    let s_var = NurbsSurface::new(
        KnotVector::new(DEG, ku.clone()).map_err(|_| bad_tbl())?,
        KnotVector::new(DEG, kv.clone()).map_err(|_| bad_tbl())?,
        Net::new(nu, nv, var_pts).map_err(|_| bad_tbl())?,
        None,
    )
    .map_err(|_| bad_tbl())?;

    // Exact C0 boundary residual correction in homogeneous coordinates:
    // `Q_exact = [S_var, 1] + H_0(v) de_h(u) + H_0(u) dc_h(v) + H_1(u) dl_h(v)`.
    // Because `S_var` already matches exact endpoints and exact end tangents of `ne`, `nc`, `nl`,
    // and `H_0'(0) = H_0'(1) = H_1'(0) = H_1'(1) = 0`, cross-boundary tangent directions are
    // preserved identically (`W_v(u, 0) = 0`, `S_exact_v(u, 0) = S_var_v(u, 0) / w_e(u)`) while
    // all four boundary curves — including rational G1 circular/conic ribs in mixed G1+G2
    // corners — are matched to machine precision (`G0 = 0`).
    let u_targets = merged_interior_knots(&[&ku, crv_e.knots()]);
    let v_targets = merged_interior_knots(&[&kv, crv_c.knots(), crv_l.knots()]);

    let s_ref = refine_surface_to(s_var, ParamAxis::U, &u_targets).ok_or_else(bad_tbl)?;
    let s_ref = refine_surface_to(s_ref, ParamAxis::V, &v_targets).ok_or_else(bad_tbl)?;
    let ne_ref = refine_curve_to(crv_e, &u_targets).ok_or_else(bad_tbl)?;
    let nc_ref = refine_curve_to(crv_c, &v_targets).ok_or_else(bad_tbl)?;
    let nl_ref = refine_curve_to(crv_l, &v_targets).ok_or_else(bad_tbl)?;

    let h0_u =
        hermite_basis_weights([[1.0], [1.0], [0.0], [0.0]], &u_targets).ok_or_else(bad_tbl)?;
    let h1_u =
        hermite_basis_weights([[0.0], [0.0], [1.0], [1.0]], &u_targets).ok_or_else(bad_tbl)?;
    let h0_v =
        hermite_basis_weights([[1.0], [1.0], [0.0], [0.0]], &v_targets).ok_or_else(bad_tbl)?;

    let net = s_ref.points();
    let (rnu, rnv) = (net.nrows(), net.ncols());
    if ne_ref.points().len() != rnu
        || nc_ref.points().len() != rnv
        || nl_ref.points().len() != rnv
        || h0_u.len() != rnu
        || h1_u.len() != rnu
        || h0_v.len() != rnv
    {
        return Err(bad_tbl());
    }

    let unit_weights = |crv: &NurbsCurve<3>, len: usize| -> Result<Vec<f64>, CornerError> {
        let Some(ws) = crv.weights() else {
            return Ok(vec![1.0; len]);
        };
        if ws.len() != len {
            return Err(bad_tbl());
        }
        let w0 = *ws.first().ok_or_else(bad_tbl)?;
        if !w0.is_finite() || w0 <= 1e-12 {
            return Err(bad_solve());
        }
        Ok(ws.iter().map(|&w| w / w0).collect())
    };
    let we = unit_weights(&ne_ref, rnu)?;
    let wc = unit_weights(&nc_ref, rnv)?;
    let wl = unit_weights(&nl_ref, rnv)?;
    let is_rational = we
        .iter()
        .chain(&wc)
        .chain(&wl)
        .any(|&w| (w - 1.0).abs() > 1e-12);

    let mut de = Vec::with_capacity(rnu);
    for i in 0..rnu {
        let a = *ne_ref.points().get(i).ok_or_else(bad_tbl)?;
        let w = *we.get(i).ok_or_else(bad_tbl)?;
        let b = *net.get(i, 0).ok_or_else(bad_tbl)?;
        de.push([w * a[0] - b[0], w * a[1] - b[1], w * a[2] - b[2], w - 1.0]);
    }
    let mut dc = Vec::with_capacity(rnv);
    let mut dl = Vec::with_capacity(rnv);
    for j in 0..rnv {
        let ac = *nc_ref.points().get(j).ok_or_else(bad_tbl)?;
        let wcj = *wc.get(j).ok_or_else(bad_tbl)?;
        let bc = *net.get(0, j).ok_or_else(bad_tbl)?;
        dc.push([
            wcj * ac[0] - bc[0],
            wcj * ac[1] - bc[1],
            wcj * ac[2] - bc[2],
            wcj - 1.0,
        ]);
        let al = *nl_ref.points().get(j).ok_or_else(bad_tbl)?;
        let wlj = *wl.get(j).ok_or_else(bad_tbl)?;
        let bl = *net.get(rnu - 1, j).ok_or_else(bad_tbl)?;
        dl.push([
            wlj * al[0] - bl[0],
            wlj * al[1] - bl[1],
            wlj * al[2] - bl[2],
            wlj - 1.0,
        ]);
    }

    let mut exact_pts = Vec::with_capacity(rnu * rnv);
    let mut exact_ws = is_rational.then(|| Vec::with_capacity(rnu * rnv));
    for i in 0..rnu {
        let wu0 = *h0_u.get(i).ok_or_else(bad_tbl)?;
        let wu1 = *h1_u.get(i).ok_or_else(bad_tbl)?;
        let dei = *de.get(i).ok_or_else(bad_tbl)?;
        for j in 0..rnv {
            if j == rnv - 1 {
                // Keep the collapsed pole row bit-identical to `fv0` with unit weight.
                exact_pts.push([fv0.x, fv0.y, fv0.z]);
                if let Some(ws) = exact_ws.as_mut() {
                    ws.push(1.0);
                }
                continue;
            }
            let wv0 = *h0_v.get(j).ok_or_else(bad_tbl)?;
            let dcj = *dc.get(j).ok_or_else(bad_tbl)?;
            let dlj = *dl.get(j).ok_or_else(bad_tbl)?;
            let base = *net.get(i, j).ok_or_else(bad_tbl)?;
            let w = 1.0 + wv0 * dei[3] + wu0 * dcj[3] + wu1 * dlj[3];
            if !w.is_finite() || w <= 1e-6 {
                return Err(bad_solve());
            }
            let qx = base[0] + wv0 * dei[0] + wu0 * dcj[0] + wu1 * dlj[0];
            let qy = base[1] + wv0 * dei[1] + wu0 * dcj[1] + wu1 * dlj[1];
            let qz = base[2] + wv0 * dei[2] + wu0 * dcj[2] + wu1 * dlj[2];
            exact_pts.push([qx / w, qy / w, qz / w]);
            if let Some(ws) = exact_ws.as_mut() {
                ws.push(w);
            }
        }
    }
    let pts_net = Net::new(rnu, rnv, exact_pts).map_err(|_| bad_tbl())?;
    let w_net = match exact_ws {
        Some(ws) => Some(Net::new(rnu, rnv, ws).map_err(|_| bad_tbl())?),
        None => None,
    };
    let ku_out = KnotVector::new(DEG, s_ref.knots(ParamAxis::U).to_vec()).map_err(|_| bad_tbl())?;
    let kv_out = KnotVector::new(DEG, s_ref.knots(ParamAxis::V).to_vec()).map_err(|_| bad_tbl())?;
    NurbsSurface::new(ku_out, kv_out, pts_net, w_net).map_err(|_| bad_tbl())
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::{Curve2, Line2};
    use scx_num::frame::Frame;
    use scx_num::vector2d::Vec2;
    use scx_surface::{Plane, Surface};

    use super::*;

    fn unit_triangle_inputs() -> ([Crv; 4], On) {
        let p00 = Point3::new(0.0, 0.0, 0.0);
        let p10 = Point3::new(1.0, 0.0, 0.0);
        let p01 = Point3::new(0.0, 1.0, 0.0);
        let seg = |a: Point3, b: Point3| Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![algebra::point(a, 1.0), algebra::point(b, 1.0)]],
        };
        let sides = [seg(p00, p10), seg(p01, p01), seg(p00, p01), seg(p10, p01)];
        let plane = Arc::new(Surface::Plane(Plane::new(Frame::WORLD)));
        let uv = Curve2::Line(
            Line2::new(
                scx_num::vector2d::Point2::new(0.0, 0.0),
                Vec2::new(1.0, 0.0),
            )
            .unwrap(),
        );
        let on = [
            Some((plane.clone(), uv.clone())),
            None,
            Some((plane.clone(), uv.clone())),
            Some((plane, uv)),
        ];
        (sides, on)
    }

    #[test]
    fn can_variational_checks_degree_and_supports() {
        let (sides, on) = unit_triangle_inputs();
        let refs = [&sides[0], &sides[1], &sides[2], &sides[3]];
        assert!(can_variational_three_two(refs, &on));

        let missing_on: On = [None, None, None, None];
        assert!(!can_variational_three_two(refs, &missing_on));

        let deg4 = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![[0.0, 0.0, 0.0, 1.0]; 5]],
        };
        assert!(!can_variational_three_two(
            [&deg4, &sides[1], &sides[2], &sides[3]],
            &on
        ));
    }

    #[test]
    fn variational_respects_stop_and_budget() {
        let (sides, on) = unit_triangle_inputs();
        let refs = [&sides[0], &sides[1], &sides[2], &sides[3]];

        let stop = Stop::new();
        stop.set();
        let err = fill_variational_three_two(
            refs,
            &on,
            MixedPatch::Current,
            &mut Budget::unlimited(),
            &stop,
        );
        assert!(matches!(err, Err(CornerError::Stopped)), "{err:?}");

        let mut tiny = Budget::new(10);
        let err =
            fill_variational_three_two(refs, &on, MixedPatch::Current, &mut tiny, &Stop::new());
        assert!(matches!(err, Err(CornerError::Exhausted(_))), "{err:?}");
    }
}
