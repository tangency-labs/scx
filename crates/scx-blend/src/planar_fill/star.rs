// Written for solidcorex. Apache-2.0.
//! Radial star (`2n`-patch) G2 setback corner fill matching Fusion 360's `2n`-quad topology
//! meeting at a single `2n`-valent central apex `C`.
//!
//! For an `n`-edge corner, `2n` rational Bézier quads `Q_0 .. Q_{2n-1}` tile the canonical
//! regular `2n`-gon `Ω_{2n}` around `C = (0, 0)`:
//! - Even quad `Q_{2m}` spans `C -> M_m` (`u = 1, v = 0`) to `V_{2m} = R_{m,1}` (`u = 1, v = 1`)
//!   to `B_{m+1}` (`u = 0, v = 1`). Its `u = 1` side meets round `m`'s right half (`s in [0.5, 1]`),
//!   and its `v = 1` side is the reversed first half of face `(m + 1) % n`'s spring curve.
//! - Odd quad `Q_{2m+1}` spans `C -> B_{m+1}` (`u = 1, v = 0`) to `V_{2m+1} = R_{m+1,0}`
//!   (`u = 1, v = 1`) to `M_{m+1}` (`u = 0, v = 1`). Its `u = 1` side is the second half of face
//!   `(m + 1) % n`'s spring curve, and its `v = 1` side meets round `(m + 1) % n`'s reversed left
//!   half (`s in [0, 0.5]`).
//!
//! All `2n` radial spokes carry exact polynomial `C0`, `C1`, and `C2` continuity constraints in
//! every homogeneous channel `(w x, w y, w z, w)`, automatically guaranteeing `C2` compatibility
//! at the `2n`-valent apex `C`. Round pullback jets on the last 3 rows/columns match each round
//! to exact `G2` (`O(u^3)` / `O(v^3)`) and agree with the pinned symmetric quintic spring halves
//! to machine precision at every rail corner.
//!
//! The scalar weight channel `W` is solved first (harmonic + bending energy on `Ω_{2n}`),
//! decoupling the 3D coordinate solve `(w x, w y, w z)` into a single scalar spoke-continuity
//! nullspace followed by a minimum-norm QR solve enforcing exact face-plane contact.

// `!(x > 0.0)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::PI;

use scx_algo::bernstein::binomial;
use scx_num::dense::{AffineFactor, triangular_factor};
use scx_num::fmath;
use scx_num::matrix::Matrix;
use scx_num::qp::{DenseRows, QpOutcome, dual_qp};
use scx_num::vector3d::{Point3, Vec3, sqrt};

use super::{
    FacePlane, FillSide, FillTopology, HomNet, PlanarFill, PlanarFillRefusal, Work, certify, graph,
    saddle,
};
use crate::fill::{FillError, defect};

/// Minimum-bending-energy symmetric quintic spring parameter (`5/16`, `w_x ≈ 0.4883`).
const ALPHA_MIN_BEND: f64 = 5.0 / 16.0;
/// Fusion-style symmetric quintic spring parameter (`16/25 * (sqrt(2) - 1) ≈ 0.2651`, `w_x ≈ 0.4142`).
const ALPHA_FUSION: f64 = 16.0 / 25.0 * (core::f64::consts::SQRT_2 - 1.0);
/// Fuller symmetric quintic spring parameter (`7/16`) tried if tight one-convexity corners need it.
const ALPHA_TIGHT: f64 = 7.0 / 16.0;

/// Computes `m`-point Gauss-Legendre nodes and weights on `[0, 1]` to machine precision.
fn gauss_legendre(m: usize) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(m);
    let mf = m as f64;
    let half = m.div_ceil(2);
    for i in 0..half {
        // Initial Chebyshev approximation on [-1, 1]
        let mut x = fmath::cos(PI * (i as f64 + 0.75) / (mf + 0.5));
        let mut dp = 0.0_f64;
        for _ in 0..32 {
            let mut p0 = 1.0_f64;
            let mut p1 = x;
            for k in 2..=m {
                let kf = k as f64;
                let p2 = ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf;
                p0 = p1;
                p1 = p2;
            }
            dp = mf * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() <= 1.0e-15 {
                break;
            }
        }
        let w = 2.0 / ((1.0 - x * x) * dp * dp);
        out.push((0.5 * (1.0 - x), 0.5 * w));
        if 2 * i + 1 != m {
            out.push((0.5 * (1.0 + x), 0.5 * w));
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}

/// Bending vs triharmonic energy weights for mixed-convexity corners.
const MIXED_W2: f64 = 1.0;
const MIXED_W3: f64 = 0.02;
/// Bending vs triharmonic energy weights for one-convexity corners.
const CONVEX_W2: f64 = 1.0;
const CONVEX_W3: f64 = 0.02;

type P2 = [f64; 2];

fn refuse(why: PlanarFillRefusal) -> FillError {
    FillError::Planar(why)
}

fn at<T>(v: &[T], i: usize) -> Result<&T, FillError> {
    v.get(i).ok_or(defect("an index of the radial star fill"))
}

fn at_mut<T>(v: &mut [T], i: usize) -> Result<&mut T, FillError> {
    v.get_mut(i)
        .ok_or(defect("an index of the radial star fill"))
}

fn offset(h: &[f64; 4], face: &FacePlane) -> f64 {
    let p = face.point - Point3::ORIGIN;
    let d = Vec3::new(h[0] - h[3] * p.x, h[1] - h[3] * p.y, h[2] - h[3] * p.z);
    d.dot(face.normal)
}

fn snap(h: &mut [f64; 4], face: &FacePlane) {
    let g = offset(h, face);
    h[0] -= g * face.normal.x;
    h[1] -= g * face.normal.y;
    h[2] -= g * face.normal.z;
}

/// Returns the highest plane-contact column count (`4`, `3`, or `2`) satisfied by a single
/// side's end section on BOTH adjacent face planes.
///
/// Degree-7 G2 sections carry 3 (or 4) columns on each plane; degree-2 exact circular arcs
/// `[p0, w*m, p2]` share their middle control point `m` on both planes and carry 2 columns
/// on each plane.
fn side_face_cols(side: &FillSide, next: &FillSide, tolerance: f64) -> usize {
    let Some(q) = side.section.len().checked_sub(1) else {
        return 0;
    };
    for cols in (2..=4).rev() {
        let min_len = if cols == 2 { 3 } else { 2 * cols };
        if q + 1 < min_len {
            continue;
        }
        let ok = [&side.face, &next.face]
            .into_iter()
            .enumerate()
            .all(|(k, face)| {
                (0..cols).all(|c| {
                    let col = if k == 0 { c } else { q - c };
                    side.section
                        .get(col)
                        .is_some_and(|h| offset(h, face).abs() <= tolerance * h[3].abs().max(1.0))
                })
            });
        if ok {
            return cols;
        }
    }
    0
}

/// Projects `h` onto the intersection of two non-parallel planes (used for the shared apex
/// control point `col == 1` of a degree-2 circular arc on oblique corners).
fn snap_two_planes(h: &mut [f64; 4], f0: &FacePlane, f1: &FacePlane) {
    let g0 = offset(h, f0);
    let g1 = offset(h, f1);
    let d = f0.normal.dot(f1.normal);
    let det = 1.0 - d * d;
    if det > 1.0e-12 {
        let a0 = (g0 - d * g1) / det;
        let a1 = (g1 - d * g0) / det;
        h[0] -= a0 * f0.normal.x + a1 * f1.normal.x;
        h[1] -= a0 * f0.normal.y + a1 * f1.normal.y;
        h[2] -= a0 * f0.normal.z + a1 * f1.normal.z;
    } else {
        snap(h, f0);
    }
}

/// Univariate Bernstein polynomial helpers (all on `[0, 1]`).
fn poly1_elevate(c: &[f64], target: usize) -> Vec<f64> {
    let mut cur = c.to_vec();
    while cur.len() <= target {
        let d = cur.len() - 1;
        let dp1 = (d + 1) as f64;
        let mut next = vec![0.0; d + 2];
        for i in 0..=d + 1 {
            let t = i as f64 / dp1;
            let a = if i > 0 { cur[i - 1] } else { 0.0 };
            let b = if i <= d { cur[i] } else { 0.0 };
            next[i] = t * a + (1.0 - t) * b;
        }
        cur = next;
    }
    cur
}

fn poly1_mul(a: &[f64], b: &[f64]) -> Vec<f64> {
    if a.is_empty() || b.is_empty() {
        return vec![0.0];
    }
    let da = a.len() - 1;
    let db = b.len() - 1;
    let d = da + db;
    let mut out = vec![0.0; d + 1];
    for (i, &ai) in a.iter().enumerate() {
        let c_a = binomial(da, i);
        for (j, &bj) in b.iter().enumerate() {
            let c_b = binomial(db, j);
            let c_ab = binomial(d, i + j);
            out[i + j] += ai * bj * (c_a * c_b / c_ab);
        }
    }
    out
}

fn poly1_add(a: &[f64], b: &[f64]) -> Vec<f64> {
    let target = a.len().max(b.len()).saturating_sub(1);
    let aa = poly1_elevate(a, target);
    let bb = poly1_elevate(b, target);
    aa.iter().zip(&bb).map(|(x, y)| x + y).collect()
}

/// De Casteljau split of a univariate Bernstein polynomial at `t = 0.5`.
fn poly1_split_half(a: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let n = a.len();
    let mut tri = a.to_vec();
    let mut left = Vec::with_capacity(n);
    let mut right = vec![0.0; n];
    left.push(tri[0]);
    right[n - 1] = tri[n - 1];
    for k in 1..n {
        for i in 0..n - k {
            tri[i] = 0.5 * (tri[i] + tri[i + 1]);
        }
        left.push(tri[0]);
        right[n - 1 - k] = tri[n - 1 - k];
    }
    (left, right)
}

/// Univariate Bernstein polynomial of homogeneous points `[f64; 4]`.
fn hom1_split_half(pts: &[[f64; 4]]) -> (Vec<[f64; 4]>, Vec<[f64; 4]>) {
    let n = pts.len();
    let mut left = vec![[0.0; 4]; n];
    let mut right = vec![[0.0; 4]; n];
    for c in 0..4 {
        let ch: Vec<f64> = pts.iter().map(|h| h[c]).collect();
        let (l, r) = poly1_split_half(&ch);
        for i in 0..n {
            left[i][c] = l[i];
            right[i][c] = r[i];
        }
    }
    (left, right)
}

fn hom1_reverse(pts: &[[f64; 4]]) -> Vec<[f64; 4]> {
    pts.iter().copied().rev().collect()
}

fn hom1_deriv(pts: &[[f64; 4]]) -> Vec<[f64; 4]> {
    if pts.len() <= 1 {
        return vec![[0.0; 4]];
    }
    let d = (pts.len() - 1) as f64;
    pts.windows(2)
        .map(|w| {
            [
                d * (w[1][0] - w[0][0]),
                d * (w[1][1] - w[0][1]),
                d * (w[1][2] - w[0][2]),
                d * (w[1][3] - w[0][3]),
            ]
        })
        .collect()
}

fn hom1_elevate(pts: &[[f64; 4]], target: usize) -> Vec<[f64; 4]> {
    let n = target + 1;
    let mut out = vec![[0.0; 4]; n];
    for c in 0..4 {
        let ch: Vec<f64> = pts.iter().map(|h| h[c]).collect();
        let e = poly1_elevate(&ch, target);
        for i in 0..n {
            out[i][c] = e[i];
        }
    }
    out
}

fn hom1_mul_scalar(pts: &[[f64; 4]], s: &[f64]) -> Vec<[f64; 4]> {
    let d = pts.len().saturating_sub(1) + s.len().saturating_sub(1);
    let mut out = vec![[0.0; 4]; d + 1];
    for c in 0..4 {
        let ch: Vec<f64> = pts.iter().map(|h| h[c]).collect();
        let p = poly1_mul(&ch, s);
        for i in 0..=d {
            out[i][c] = p[i];
        }
    }
    out
}

fn hom1_add(a: &[[f64; 4]], b: &[[f64; 4]]) -> Vec<[f64; 4]> {
    let target = a.len().max(b.len()).saturating_sub(1);
    let aa = hom1_elevate(a, target);
    let bb = hom1_elevate(b, target);
    aa.iter()
        .zip(&bb)
        .map(|(x, y)| [x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3]])
        .collect()
}

fn bern_val(deg: usize, t: f64) -> Vec<f64> {
    let s = 1.0 - t;
    #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
    (0..=deg)
        .map(|i| binomial(deg, i) * fmath::powi(t, i as i32) * fmath::powi(s, (deg - i) as i32))
        .collect()
}

fn bern_deriv(deg: usize, t: f64, k: usize) -> Vec<f64> {
    let Some(low) = deg.checked_sub(k) else {
        return vec![0.0; deg + 1];
    };
    let mut b = bern_val(low, t);
    for step in 1..=k {
        #[allow(clippy::cast_precision_loss)]
        let scale = (low + step) as f64;
        let mut prev = 0.0;
        b = b
            .iter()
            .chain(core::iter::once(&0.0))
            .map(|&bi| {
                let d = scale * (prev - bi);
                prev = bi;
                d
            })
            .collect();
    }
    b
}

/// Bilinear chart geometry for quad `k` of the regular `2n`-gon `Ω_{2n}`.
#[derive(Clone, Copy)]
struct QuadChart {
    mu_k: P2,
    mu_k1: P2,
    v_k: P2,
}

impl QuadChart {
    /// Jacobian `[ [x_u, x_v], [y_u, y_v] ]` and Hessian `[ x_uv, y_uv ]` (all other 2nd derivs are 0).
    fn jet(&self, u: f64, v: f64) -> ([[f64; 2]; 2], [f64; 2]) {
        let xu = (1.0 - v) * self.mu_k[0] + v * (self.v_k[0] - self.mu_k1[0]);
        let yu = (1.0 - v) * self.mu_k[1] + v * (self.v_k[1] - self.mu_k1[1]);
        let xv = (1.0 - u) * self.mu_k1[0] + u * (self.v_k[0] - self.mu_k[0]);
        let yv = (1.0 - u) * self.mu_k1[1] + u * (self.v_k[1] - self.mu_k[1]);
        let xuv = self.v_k[0] - self.mu_k[0] - self.mu_k1[0];
        let yuv = self.v_k[1] - self.mu_k[1] - self.mu_k1[1];
        ([[xu, xv], [yu, yv]], [xuv, yuv])
    }
}

/// Computes the exact minimum-norm solution `w` to `B w = rhs` (minimizing `||w||^2`) and returns
/// `(w, q_basis)` where `q_basis` is an orthonormal basis for the row space of `B`.
fn min_norm_solve(
    rows: &[Vec<f64>],
    rhs: &[f64],
    ncols: usize,
    tol: f64,
) -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
    let m = rows.len();
    if m == 0 {
        return Some((vec![0.0; ncols], Vec::new()));
    }
    if rhs.len() != m || ncols == 0 {
        return None;
    }

    // Store scaled rows of `B` as orthonormalization basis via pivoted MGS with reorthogonalization.
    // Specifically, `q_rows[r]` are orthonormal vectors in R^ncols spanning the row space of `B`,
    // and we track `piv[r]` (original row index) and lower-triangular `L` such that `B_piv = L Q`.
    // Wait: to check consistency of skipped rows cleanly and remain numerically rock-solid,
    // use row-pivoted Modified Gram-Schmidt with full reorthogonalization (two passes).
    let mut row_norms: Vec<f64> = rows
        .iter()
        .map(|r| r.iter().map(|x| x * x).sum::<f64>().sqrt())
        .collect();
    let max_row_norm = row_norms.iter().copied().fold(0.0_f64, f64::max);
    let abs_tol = tol * (1.0 + max_row_norm);

    let mut used = vec![false; m];
    let mut q_basis: Vec<Vec<f64>> = Vec::new();
    let mut l_rows: Vec<Vec<f64>> = Vec::new();
    let mut piv_rhs: Vec<f64> = Vec::new();

    // Also maintain residual norm squared of each unused row for pivoting.
    let mut rem: Vec<Vec<f64>> = rows.to_vec();

    while q_basis.len() < ncols {
        let mut best_i = None;
        let mut best_norm = abs_tol;
        for (i, &rn) in row_norms.iter().enumerate() {
            if !used[i] && rn > best_norm {
                best_norm = rn;
                best_i = Some(i);
            }
        }
        let Some(pi) = best_i else {
            break;
        };
        used[pi] = true;

        // Reorthogonalize chosen row once more against existing Q for full machine precision.
        let mut v = rem[pi].clone();
        let rank = q_basis.len();
        let mut l_row = vec![0.0; rank + 1];
        for (j, qj) in q_basis.iter().enumerate() {
            let dot1: f64 = rows[pi].iter().zip(qj).map(|(a, b)| a * b).sum();
            l_row[j] = dot1;
        }
        // Build v directly from rows[pi] with two passes of MGS.
        v.copy_from_slice(&rows[pi]);
        for pass in 0..2 {
            for (j, qj) in q_basis.iter().enumerate() {
                let d: f64 = v.iter().zip(qj).map(|(a, b)| a * b).sum();
                if pass == 1 {
                    l_row[j] += d;
                }
                for (vi, &qji) in v.iter_mut().zip(qj) {
                    *vi -= d * qji;
                }
            }
        }
        let vnorm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if vnorm <= abs_tol {
            row_norms[pi] = 0.0;
            continue;
        }
        let inv = 1.0 / vnorm;
        for vi in &mut v {
            *vi *= inv;
        }
        l_row[rank] = vnorm;
        q_basis.push(v);
        l_rows.push(l_row);
        piv_rhs.push(rhs[pi]);

        // Project new q out of all remaining rows.
        let q_new = q_basis.last()?;
        for i in 0..m {
            if used[i] {
                continue;
            }
            let d: f64 = rem[i].iter().zip(q_new).map(|(a, b)| a * b).sum();
            let mut nsq = 0.0;
            for (ri, &qi) in rem[i].iter_mut().zip(q_new) {
                let nv = *ri - d * qi;
                *ri = nv;
                nsq += nv * nv;
            }
            row_norms[i] = nsq.sqrt();
        }
    }

    // Forward solve `L y = piv_rhs`.
    let rank = q_basis.len();
    let mut y = vec![0.0; rank];
    for i in 0..rank {
        let mut s = piv_rhs[i];
        for j in 0..i {
            s -= l_rows[i][j] * y[j];
        }
        y[i] = s / l_rows[i][i];
    }

    // Reconstruct minimum-norm `w = Q^T y`.
    let mut w = vec![0.0; ncols];
    for (yi, qi) in y.iter().zip(&q_basis) {
        for (wi, &qij) in w.iter_mut().zip(qi) {
            *wi += yi * qij;
        }
    }

    // Verify consistency on ALL rows (including linearly dependent ones).
    for (row, &b) in rows.iter().zip(rhs) {
        let r_norm = row.iter().map(|x| x * x).sum::<f64>().sqrt();
        let dot: f64 = row.iter().zip(&w).map(|(a, c)| a * c).sum();
        if (dot - b).abs() > 1.0e-7 * (1.0 + r_norm + b.abs()) {
            return None;
        }
    }
    Some((w, q_basis))
}

/// Returns each side's convexity (`Some(true)` convex, `Some(false)` concave, `None` sharp edge).
fn side_convexities(sides: &[FillSide]) -> Vec<Option<bool>> {
    sides
        .iter()
        .map(|side| {
            if side.section.len() <= 1 {
                return None;
            }
            let q = side.section.len().checked_sub(1)?;
            let half = (0..q).fold(1.0, |h, _| h * 0.5);
            let mut mid = [0.0; 4];
            for (c, h) in side.section.iter().enumerate() {
                let s = binomial(q, c) * half;
                for (m, x) in mid.iter_mut().zip(h) {
                    *m += s * x;
                }
            }
            let [x, y, z, w] = mid;
            Some(side.face.distance(Point3::new(x / w, y / w, z / w)) < 0.0)
        })
        .collect()
}

/// Evaluates the unit outward normal of round `round` at section parameter `s in [0, 1]`.
fn round_outward_normal(
    round: &RoundData,
    toward: Vec3,
    f0_normal: Vec3,
    f1_normal: Vec3,
    s: f64,
) -> Option<Vec3> {
    let q = round.h0.len().checked_sub(1)?;
    let bs = bern_val(q, s);
    let bs1 = bern_deriv(q, s, 1);
    let mut h = [0.0; 4];
    let mut hd = [0.0; 4];
    for ((&pt, &b0), &b1) in round.h0.iter().zip(&bs).zip(&bs1) {
        for c in 0..4 {
            h[c] += b0 * pt[c];
            hd[c] += b1 * pt[c];
        }
    }
    let w = h[3];
    if w.abs() < 1e-12 {
        return None;
    }
    let p = Vec3::new(h[0] / w, h[1] / w, h[2] / w);
    let dp = Vec3::new(
        (hd[0] - p.x * hd[3]) / w,
        (hd[1] - p.y * hd[3]) / w,
        (hd[2] - p.z * hd[3]) / w,
    );
    let n = toward.cross(dp);
    let ref_dir = f0_normal + f1_normal;
    let n = if n.dot(ref_dir) >= 0.0 { n } else { -n };
    n.normalized().map(scx_num::math::UnitVec3::as_vec)
}

/// Solves `R z = b` for upper-triangular `R` stored row-major (`k x k`).
fn back_sub(r: &[f64], k: usize, b: &[f64]) -> Vec<f64> {
    let mut z = b.to_vec();
    for i in (0..k).rev() {
        let mut s = z[i];
        for j in i + 1..k {
            s -= r[i * k + j] * z[j];
        }
        z[i] = s / r[i * k + i];
    }
    z
}

/// Solves `R^T y = c` for upper-triangular `R` stored row-major (`k x k`).
fn forward_sub_t(r: &[f64], k: usize, c: &[f64]) -> Vec<f64> {
    let mut y = c.to_vec();
    for i in 0..k {
        let val = y[i] / r[i * k + i];
        y[i] = val;
        for j in i + 1..k {
            y[j] -= r[i * k + j] * val;
        }
    }
    y
}

/// Factors the least-squares energy rows `[E | C]` (`stride = k + RHS`, `m` rows) into
/// upper-triangular `R` (`k x k`, `R^T R = E^T E`) and `r0[c] = R^{-T} (E^T C_c)` via
/// contiguous normal-equation accumulation + [`scx_num::dense::cholesky_factor`].
///
/// Returns `None` if the Gram matrix is not strictly positive definite so the caller can
/// fall back to full Householder QR (`triangular_factor`).
fn normal_cholesky_factor<const RHS: usize>(
    rows: &[f64],
    k: usize,
) -> Option<(Vec<f64>, [Vec<f64>; RHS])> {
    let stride = k + RHS;
    if k == 0 || !rows.len().is_multiple_of(stride) || rows.len() < k * stride {
        return None;
    }
    let mut g = vec![0.0_f64; k * k];
    let mut atb: [Vec<f64>; RHS] = core::array::from_fn(|_| vec![0.0_f64; k]);
    for row in rows.chunks_exact(stride) {
        let e = &row[..k];
        let rhs = &row[k..];
        for (i, &ri) in e.iter().enumerate() {
            if ri == 0.0 {
                continue;
            }
            let g_row = &mut g[i * k + i..(i + 1) * k];
            for (dst, &rj) in g_row.iter_mut().zip(&e[i..]) {
                *dst += ri * rj;
            }
            for c in 0..RHS {
                atb[c][i] += ri * rhs[c];
            }
        }
    }
    // Mirror upper triangle into lower triangle for `cholesky_factor` (which reads lower).
    for i in 0..k {
        for j in i + 1..k {
            g[j * k + i] = g[i * k + j];
        }
    }
    scx_num::dense::cholesky_factor(&mut g, k).ok()?;
    let mut r_tri = vec![0.0_f64; k * k];
    for i in 0..k {
        for j in 0..=i {
            r_tri[j * k + i] = g[i * k + j];
        }
    }
    let r0: [Vec<f64>; RHS] = core::array::from_fn(|c| forward_sub_t(&r_tri, k, &atb[c]));
    if r0.iter().any(|v| v.iter().any(|x| !x.is_finite())) {
        return None;
    }
    Some((r_tri, r0))
}

struct RoundData {
    h0: Vec<[f64; 4]>,
    h1: Vec<[f64; 4]>,
    ends: [Point3; 2],
    dirs: [Vec3; 2],
    speeds: [f64; 2],
}

fn rail_end(
    h0: &[[f64; 4]],
    h1: &[[f64; 4]],
    col: usize,
) -> Result<(Point3, Vec3, f64), FillError> {
    let (&a, &b) = (at(h0, col)?, at(h1, col)?);
    let p = Point3::new(a[0] / a[3], a[1] / a[3], a[2] / a[3]);
    let d = Vec3::new(
        (b[0] - p.x * b[3]) / a[3],
        (b[1] - p.y * b[3]) / a[3],
        (b[2] - p.z * b[3]) / a[3],
    );
    let dir = d.normalized().ok_or(defect("a rail's direction"))?.as_vec();
    Ok((p, dir, d.length()))
}

fn build_round(
    side: &FillSide,
    faces: [&FacePlane; 2],
    face_cols: usize,
    tolerance: f64,
) -> Result<RoundData, FillError> {
    let mut h0 = side.section.clone();
    let t = side.toward;
    let mut h1: Vec<[f64; 4]> = h0
        .iter()
        .map(|&[.., w]| [w * t.x, w * t.y, w * t.z, 0.0])
        .collect();
    let q = h0.len().checked_sub(1).ok_or(defect("an empty section"))?;
    if q < 2 {
        return Err(defect("a G2 section of degree below 2"));
    }
    for (k, face) in faces.into_iter().enumerate() {
        for c in 0..face_cols {
            let col = if k == 0 { c } else { q - c };
            let w0 = at(&h0, col)?[3];
            for h in [&mut h0, &mut h1] {
                let pt = at_mut(h, col)?;
                if offset(pt, face).abs() > tolerance * w0.abs().max(1.0) {
                    return Err(refuse(PlanarFillRefusal::RoundOffFaces));
                }
                if face_cols == 2 && c == 1 && col == q - col {
                    snap_two_planes(pt, faces[0], faces[1]);
                } else {
                    snap(pt, face);
                }
            }
        }
    }
    let (p0, d0, s0) = rail_end(&h0, &h1, 0)?;
    let (p1, d1, s1) = rail_end(&h0, &h1, q)?;
    Ok(RoundData {
        h0,
        h1,
        ends: [p0, p1],
        dirs: [d0, d1],
        speeds: [s0, s1],
    })
}

/// Precomputed Gauss-point physical derivative operators per quad (shared by W, XYZ, and
/// across all retry candidates sharing `(n, deg)`).
struct GaussOp {
    s_area: f64,
    d0_idx: Vec<(usize, f64)>,
    d1_idx: [Vec<(usize, f64)>; 2], // [dx, dy]
    d2_idx: [Vec<(usize, f64)>; 3], // [dxx, dxy, dyy]
    d3_uv: [Vec<(usize, f64)>; 4],  // [duuu, duuv, duvv, dvvv]
}

/// Quantities in `star_fill_g2_one` that depend only on `(n, deg)` and are reused across all
/// `(alpha, face_cols, w2, w3, s_q_reg, refine_qp)` candidates.
struct StarCache {
    a_factor: AffineFactor,
    tol_spoke: f64,
    /// Row-major `nfree x k_null` transpose of the spoke null-space basis `u_basis`.
    u_rows: Vec<f64>,
    g_ops: Vec<GaussOp>,
}

/// Entry point for the `2n`-patch radial star G2 fill.
pub(crate) fn star_fill_g2(
    sides: &[FillSide],
    vertex: Point3,
    tolerance: f64,
    work: &mut Work<'_>,
) -> Result<PlanarFill, FillError> {
    if sides.len() < 3 || sides.iter().any(|s| s.section.len() < 3) {
        return super::mvs::mvs_fill_g2(sides, vertex, tolerance, work);
    }
    let is_mixed = certify::axis(sides).is_none();
    let round_fc: Vec<usize> = sides
        .iter()
        .zip(sides.iter().cycle().skip(1))
        .map(|(side, next)| side_face_cols(side, next, tolerance))
        .collect();
    let min_fc = round_fc.iter().copied().min().unwrap_or(0);
    let has_g3 = min_fc >= 4;
    let mixed_with_circle = min_fc == 2;
    let (mut min_chord, mut max_chord) = (f64::INFINITY, 0.0_f64);
    for side in sides {
        if let (Some(a), Some(b)) = (side.section.first(), side.section.last())
            && a[3].abs() > 1.0e-12
            && b[3].abs() > 1.0e-12
        {
            let pa = Vec3::new(a[0] / a[3], a[1] / a[3], a[2] / a[3]);
            let pb = Vec3::new(b[0] / b[3], b[1] / b[3], b[2] / b[3]);
            let c = (pb - pa).length();
            min_chord = min_chord.min(c);
            max_chord = max_chord.max(c);
        }
    }
    let strongly_asymmetric = min_chord > 1.0e-9 && max_chord / min_chord > 1.5;
    let mut cache: Option<StarCache> = None;

    if is_mixed {
        // Mixed-convexity corners: try minimum-bending alpha first (fewer folds on asymmetric
        // mixed corners), then Fusion's spring alpha, using face_cols=4 when available else 3
        // (each round caps itself at its own `round_fc[m]`, so G1 circles use 2).
        let face_cols = if has_g3 { 4 } else { 3 };
        let mut last = Err(refuse(PlanarFillRefusal::NoInteriorMap));
        for &(alpha, fc, w2, w3, s_q_reg) in &[
            (ALPHA_MIN_BEND, face_cols, MIXED_W2, MIXED_W3, 0.03),
            (ALPHA_FUSION, face_cols, MIXED_W2, MIXED_W3, 0.03),
            (ALPHA_MIN_BEND, 3, MIXED_W2, MIXED_W3, 0.03),
            (ALPHA_FUSION, 3, MIXED_W2, 0.005, 0.03),
            // Stronger discrete control-net stabilizer when asymmetric radii or mixed G1+G2
            // rounds cause a high-degree Bernstein row to wiggle backward despite a smooth surface.
            (ALPHA_MIN_BEND, 3, MIXED_W2, 0.0, 0.15),
            (ALPHA_FUSION, 3, MIXED_W2, 0.0, 0.25),
            (ALPHA_MIN_BEND, 3, MIXED_W2, 0.0, 0.6),
            (ALPHA_TIGHT, 3, MIXED_W2, 0.0, 0.6),
        ] {
            match star_fill_g2_one(
                sides, &round_fc, vertex, tolerance, work, alpha, fc, w2, w3, s_q_reg, false,
                false, &mut cache,
            ) {
                Err(FillError::Planar(
                    why @ (PlanarFillRefusal::NetTurnsBack
                    | PlanarFillRefusal::MayFold
                    | PlanarFillRefusal::ReachesFace
                    | PlanarFillRefusal::NoInteriorMap),
                )) => {
                    last = Err(refuse(why));
                    continue;
                }
                other => {
                    last = other;
                    break;
                }
            }
        }
        return last;
    }

    // One-convexity corners: try certified fills preferring smooth highlight + minimal alpha.
    // The original `(fc=4, s_q_reg=0.12, refine_qp=false)` candidates run first so existing
    // equal-radius G2 corners remain bit-for-bit identical; adaptive fine-grid refinement and
    // exact-G2 (`fc=3`) / stronger-stabilizer candidates run only if those do not certify.
    let mut fallback: Option<PlanarFill> = None;
    let candidates: &[(f64, usize, f64, f64, f64, bool)] = if has_g3 && strongly_asymmetric {
        // Strongly asymmetric unequal-radius corners (e.g. 4.5:2:2 or 4:2:1): try the
        // stabilized `fc=4` adaptive-QP candidate first (certifies both 4.5:2:2 and 4:2:1 on
        // the first pass), then fall back to exact G2 (`fc=3`) if O(v^4) over-constrains a rail.
        &[
            (ALPHA_FUSION, 4, CONVEX_W2, CONVEX_W3, 0.5, true),
            (ALPHA_MIN_BEND, 4, CONVEX_W2, CONVEX_W3, 0.5, true),
            (ALPHA_MIN_BEND, 3, CONVEX_W2, CONVEX_W3, 0.25, true),
            (ALPHA_FUSION, 3, CONVEX_W2, CONVEX_W3, 0.25, true),
            (ALPHA_MIN_BEND, 3, CONVEX_W2, 0.0, 0.5, true),
            (ALPHA_FUSION, 3, CONVEX_W2, 0.0, 0.5, true),
            (ALPHA_TIGHT, 3, CONVEX_W2, 0.0, 0.5, true),
        ]
    } else if has_g3 {
        &[
            (ALPHA_MIN_BEND, 4, 1.0, 0.0, 0.12, false),
            (ALPHA_TIGHT, 4, 1.0, 0.0, 0.12, false),
            (0.47, 4, 1.0, 0.0, 0.12, false),
            (0.50, 4, 1.0, 0.0, 0.12, false),
            (ALPHA_FUSION, 4, 1.0, 0.0, 0.12, false),
            (ALPHA_MIN_BEND, 4, CONVEX_W2, CONVEX_W3, 0.12, false),
            (ALPHA_TIGHT, 4, CONVEX_W2, CONVEX_W3, 0.12, false),
            (ALPHA_FUSION, 4, CONVEX_W2, CONVEX_W3, 0.12, false),
            // Stronger control-net stabilizer + adaptive fine-grid QP when unequal radii
            // certify convexity with slight Bernstein wiggle under `s_q_reg = 0.12`.
            (ALPHA_FUSION, 4, CONVEX_W2, CONVEX_W3, 0.5, true),
            (ALPHA_MIN_BEND, 4, CONVEX_W2, CONVEX_W3, 0.5, true),
            // Exact G2 (3 plane cols) fallback when O(v^4) plane matching over-constrains
            // strongly asymmetric unequal-radius corners (e.g. 1:3 or 4-edge unequal).
            (ALPHA_MIN_BEND, 3, CONVEX_W2, CONVEX_W3, 0.25, true),
            (ALPHA_FUSION, 3, CONVEX_W2, CONVEX_W3, 0.25, true),
            (ALPHA_MIN_BEND, 3, CONVEX_W2, 0.0, 0.5, true),
            (ALPHA_FUSION, 3, CONVEX_W2, 0.0, 0.5, true),
            (ALPHA_TIGHT, 3, CONVEX_W2, 0.0, 0.5, true),
        ]
    } else if mixed_with_circle {
        // Mixed G1+G2: allow G2 halves to keep O(v^3) (3 cols) or O(v^4) (4 cols) contact
        // while circular rounds keep exact G1 (2 cols) contact on their adjacent planes.
        &[
            (ALPHA_MIN_BEND, 3, CONVEX_W2, CONVEX_W3, 0.12, true),
            (ALPHA_FUSION, 3, CONVEX_W2, CONVEX_W3, 0.12, true),
            (ALPHA_TIGHT, 3, CONVEX_W2, CONVEX_W3, 0.12, true),
            (ALPHA_MIN_BEND, 3, CONVEX_W2, 0.0, 0.5, true),
            (ALPHA_FUSION, 3, CONVEX_W2, 0.0, 0.5, true),
            (ALPHA_TIGHT, 3, CONVEX_W2, 0.0, 0.5, true),
            (ALPHA_MIN_BEND, 4, CONVEX_W2, CONVEX_W3, 0.25, true),
            (ALPHA_TIGHT, 4, CONVEX_W2, CONVEX_W3, 0.25, true),
        ]
    } else {
        &[
            (ALPHA_MIN_BEND, 3, CONVEX_W2, CONVEX_W3, 0.12, false),
            (ALPHA_FUSION, 3, CONVEX_W2, CONVEX_W3, 0.12, false),
            (ALPHA_TIGHT, 3, CONVEX_W2, CONVEX_W3, 0.12, false),
            (ALPHA_MIN_BEND, 3, CONVEX_W2, 0.0, 0.5, true),
        ]
    };

    let mut last_err = PlanarFillRefusal::NoInteriorMap;
    for &(alpha, fc, w2, w3, s_q_reg, refine_qp) in candidates {
        match star_fill_g2_one(
            sides, &round_fc, vertex, tolerance, work, alpha, fc, w2, w3, s_q_reg, refine_qp, true,
            &mut cache,
        ) {
            Ok(fill) if fill.shaped => return Ok(fill),
            Ok(fill) => {
                if fallback.is_none() {
                    fallback = Some(fill);
                }
            }
            Err(FillError::Planar(why)) => {
                last_err = why;
            }
            Err(e) => return Err(e),
        }
    }
    fallback.ok_or(refuse(last_err))
}

#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
fn star_fill_g2_one(
    sides: &[FillSide],
    round_fc: &[usize],
    vertex: Point3,
    tolerance: f64,
    work: &mut Work<'_>,
    alpha: f64,
    face_cols: usize,
    w2: f64,
    w3: f64,
    s_q_reg: f64,
    refine_qp: bool,
    check_convex: bool,
    cache_slot: &mut Option<StarCache>,
) -> Result<PlanarFill, FillError> {
    let n = sides.len();
    let m2 = 2 * n;
    work.unit()?;
    let eff_fc: Vec<usize> = (0..n).map(|m| round_fc[m].min(face_cols).max(2)).collect();

    let q_max = sides
        .iter()
        .map(|s| s.section.len().saturating_sub(1))
        .max()
        .ok_or(defect("an empty fill"))?;
    let deg = (q_max + 3).max(8);
    let dp1 = deg + 1;

    // 1. Shift to corner-centered, scale-normalized local coordinates.
    let mut sum_o = Vec3::ZERO;
    let mut count_o = 0.0_f64;
    for s in sides {
        if let (Some(a), Some(b)) = (s.section.first(), s.section.last()) {
            sum_o += Vec3::new(a[0] / a[3], a[1] / a[3], a[2] / a[3]);
            sum_o += Vec3::new(b[0] / b[3], b[1] / b[3], b[2] / b[3]);
            count_o += 2.0;
        }
    }
    let origin_w = Point3::ORIGIN + sum_o * (1.0 / count_o.max(1.0));

    // First build unscaled shifted rounds to measure mean rail-to-crossing length.
    let shifted: Vec<FillSide> = sides
        .iter()
        .map(|s| FillSide {
            section: s
                .section
                .iter()
                .map(|&[x, y, z, w]| {
                    [
                        x - w * origin_w.x,
                        y - w * origin_w.y,
                        z - w * origin_w.z,
                        w,
                    ]
                })
                .collect(),
            toward: s.toward,
            face: FacePlane {
                point: Point3::ORIGIN + (s.face.point - origin_w),
                normal: s.face.normal,
            },
        })
        .collect();
    let shifted_rounds: Vec<RoundData> = shifted
        .iter()
        .zip(shifted.iter().cycle().skip(1))
        .enumerate()
        .map(|(m, (side, next))| build_round(side, [&side.face, &next.face], eff_fc[m], tolerance))
        .collect::<Result<Vec<_>, _>>()?;

    let mut sum_len = 0.0_f64;
    let mut crossings_raw = Vec::with_capacity(n);
    for f in 0..n {
        let ra = at(&shifted_rounds, (f + n - 1) % n)?;
        let rb = at(&shifted_rounds, f)?;
        let (sa, sb, xf) = graph::rails_cross(ra.ends[1], ra.dirs[1], rb.ends[0], rb.dirs[0])?;
        sum_len += 0.5 * (sa + sb);
        crossings_raw.push((sa, sb, xf));
    }
    #[allow(clippy::cast_precision_loss)]
    let scale_w = (sum_len / n as f64).max(1.0e-9);
    let inv_scale = 1.0 / scale_w;
    let tol_local = tolerance * inv_scale;
    let vertex_local = Point3::ORIGIN + (vertex - origin_w) * inv_scale;

    let local: Vec<FillSide> = shifted
        .iter()
        .map(|s| FillSide {
            section: s
                .section
                .iter()
                .map(|&[x, y, z, w]| [x * inv_scale, y * inv_scale, z * inv_scale, w])
                .collect(),
            toward: s.toward,
            face: FacePlane {
                point: Point3::ORIGIN + (s.face.point - Point3::ORIGIN) * inv_scale,
                normal: s.face.normal,
            },
        })
        .collect();
    let rounds: Vec<RoundData> = local
        .iter()
        .zip(local.iter().cycle().skip(1))
        .enumerate()
        .map(|(m, (side, next))| build_round(side, [&side.face, &next.face], eff_fc[m], tol_local))
        .collect::<Result<Vec<_>, _>>()?;

    // 2. Canonical regular 2n-gon chart constants.
    #[allow(clippy::cast_precision_loss)]
    let ang_step = PI / n as f64;
    let cos_p = fmath::cos(ang_step);
    let sin_p = fmath::sin(ang_step);
    let gamma = 2.0 * cos_p;
    let h_side = fmath::tan(0.5 * ang_step);
    let lam = 1.0 / (1.0 + cos_p);
    let beta0 = cos_p / (2.0 * (1.0 - cos_p));
    let gamma0 = (cos_p / (1.0 - cos_p)) * (cos_p / (1.0 - cos_p));
    let f1 = 1.0 - cos_p;

    let mus: Vec<P2> = (0..m2)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let ang = k as f64 * ang_step;
            [fmath::cos(ang), fmath::sin(ang)]
        })
        .collect();
    let charts: Vec<QuadChart> = (0..m2)
        .map(|k| {
            let mu_k = mus[k];
            let mu_k1 = mus[(k + 1) % m2];
            let v_k = [lam * (mu_k[0] + mu_k1[0]), lam * (mu_k[1] + mu_k1[1])];
            QuadChart { mu_k, mu_k1, v_k }
        })
        .collect();

    // 3. Allocate 2n homogeneous Bézier nets (D+1) x (D+1), tracking fixed entries.
    let per_quad = dp1 * dp1;
    let mut fixed_pts = vec![[0.0_f64; 4]; m2 * per_quad];
    let mut is_fixed = vec![false; m2 * per_quad];
    let q_idx = |k: usize, i: usize, j: usize| k * per_quad + i * dp1 + j;

    // 3a. Symmetric quintic spring curves on each planar face f = 0..n-1.
    // Face f sits between round (f+n-1)%n at R_a = ends[1] and round f at R_b = ends[0].
    let mut rail_s_to_x = vec![[0.0_f64; 2]; n];
    for f in 0..n {
        let m_prev = (f + n - 1) % n;
        let ra = at(&rounds, m_prev)?;
        let rb = at(&rounds, f)?;
        let r_a = ra.ends[1] - Point3::ORIGIN;
        let r_b = rb.ends[0] - Point3::ORIGIN;
        let (sa, sb, xf) = (
            crossings_raw[f].0 * inv_scale,
            crossings_raw[f].1 * inv_scale,
            (crossings_raw[f].2) * inv_scale,
        );
        rail_s_to_x[m_prev][1] = sa / ra.speeds[1];
        rail_s_to_x[f][0] = sb / rb.speeds[0];

        let ctrl = [
            r_a,
            r_a + (xf - r_a) * alpha,
            r_a + (xf - r_a) * (2.0 * alpha),
            r_b + (xf - r_b) * (2.0 * alpha),
            r_b + (xf - r_b) * alpha,
            r_b,
        ];
        let spring_hom: Vec<[f64; 4]> = ctrl.iter().map(|p| [p.x, p.y, p.z, 1.0]).collect();
        let (s_first, s_second) = hom1_split_half(&spring_hom);
        // First half reversed: B_f (u=0) -> R_a (u=1) pinned to v=1 (j=D) of even quad Q_{2*m_prev}.
        let even_k = 2 * m_prev;
        let s_even = hom1_elevate(&hom1_reverse(&s_first), deg);
        for (i, &h) in s_even.iter().enumerate() {
            let idx = q_idx(even_k, i, deg);
            fixed_pts[idx] = h;
            is_fixed[idx] = true;
        }
        // Second half: B_f (v=0) -> R_b (v=1) pinned to u=1 (i=D) of odd quad Q_{2*m_prev+1}.
        let odd_k = 2 * m_prev + 1;
        let s_odd = hom1_elevate(&s_second, deg);
        for (j, &h) in s_odd.iter().enumerate() {
            let idx = q_idx(odd_k, deg, j);
            fixed_pts[idx] = h;
            is_fixed[idx] = true;
        }
    }

    // 3b. Exact rational round pullback jets (last 3 rows on even Q_{2m}, last 3 cols on odd Q_{2m-1}).
    let d_f = deg as f64;
    let inv_d = 1.0 / d_f;
    let inv_dd1 = 1.0 / (d_f * (d_f - 1.0));
    let f_poly = [1.0, 1.0 - cos_p]; // f(t) = 1 - t*cos_p
    let g_poly = [0.0, cos_p]; // g(t) = t*cos_p
    let t_id = [0.0, 1.0];
    let one_minus_t = [1.0, 0.0];

    let su_even = poly1_add(
        &poly1_mul(&[-0.5], &g_poly),
        &poly1_mul(&[beta0], &poly1_mul(&f_poly, &t_id)),
    );
    let suu_even = poly1_add(
        &poly1_mul(&[-2.0 * beta0], &poly1_mul(&f_poly, &g_poly)),
        &poly1_mul(&[gamma0], &poly1_mul(&poly1_mul(&f_poly, &f_poly), &t_id)),
    );
    let sv_odd = poly1_mul(&[-1.0], &su_even);
    let svv_odd = poly1_mul(&[-1.0], &suu_even);

    for (m, round) in rounds.iter().enumerate() {
        let h_d1 = hom1_deriv(&round.h0);
        let h_d2 = hom1_deriv(&h_d1);
        let t_d1 = hom1_deriv(&round.h1);

        let (hl, hr) = hom1_split_half(&round.h0);
        let (h1l, h1r) = hom1_split_half(&h_d1);
        let (h2l, h2r) = hom1_split_half(&h_d2);
        let (tl, tr) = hom1_split_half(&round.h1);
        let (t1l, t1r) = hom1_split_half(&t_d1);

        let a0 = (5.0 * alpha / (2.0 * f1)) * rail_s_to_x[m][0];
        let a1 = (5.0 * alpha / (2.0 * f1)) * rail_s_to_x[m][1];
        let a_mid = 0.5 * (a0 + a1);
        let da = a1 - a0;

        // Even quad Q_{2m}, u = 1, s = (1 + v) / 2.
        let a_even = [a_mid, a1];
        let k_even = poly1_mul(&[-(cos_p / f1) * da], &t_id);
        let tu_even = poly1_mul(&[-1.0], &poly1_mul(&f_poly, &a_even));
        let tuu_even = poly1_add(
            &poly1_mul(&poly1_mul(&f_poly, &f_poly), &k_even),
            &poly1_mul(&poly1_mul(&f_poly, &g_poly), &[da]),
        );

        let q0_e = hom1_elevate(&hr, deg);
        let qu_e = hom1_elevate(
            &hom1_add(
                &hom1_mul_scalar(&h1r, &su_even),
                &hom1_mul_scalar(&tr, &tu_even),
            ),
            deg,
        );
        let quu_e = hom1_elevate(
            &hom1_add(
                &hom1_add(
                    &hom1_mul_scalar(&h2r, &poly1_mul(&su_even, &su_even)),
                    &hom1_mul_scalar(&h1r, &suu_even),
                ),
                &hom1_add(
                    &hom1_mul_scalar(&tr, &tuu_even),
                    &hom1_mul_scalar(&t1r, &poly1_mul(&[2.0], &poly1_mul(&tu_even, &su_even))),
                ),
            ),
            deg,
        );

        let even_k = 2 * m;
        for j in 0..=deg {
            let p_d = q0_e[j];
            let p_d1 = [
                p_d[0] - qu_e[j][0] * inv_d,
                p_d[1] - qu_e[j][1] * inv_d,
                p_d[2] - qu_e[j][2] * inv_d,
                p_d[3] - qu_e[j][3] * inv_d,
            ];
            let p_d2 = [
                p_d[0] - 2.0 * qu_e[j][0] * inv_d + quu_e[j][0] * inv_dd1,
                p_d[1] - 2.0 * qu_e[j][1] * inv_d + quu_e[j][1] * inv_dd1,
                p_d[2] - 2.0 * qu_e[j][2] * inv_d + quu_e[j][2] * inv_dd1,
                p_d[3] - 2.0 * qu_e[j][3] * inv_d + quu_e[j][3] * inv_dd1,
            ];
            for (i, pt) in [(deg, p_d), (deg - 1, p_d1), (deg - 2, p_d2)] {
                let idx = q_idx(even_k, i, j);
                if is_fixed[idx] {
                    // Check exact agreement with pinned spring curve at j == deg.
                    for c in 0..4 {
                        if (fixed_pts[idx][c] - pt[c]).abs() > 1.0e-11 {
                            return Err(defect("star pullback/spring mismatch on even quad"));
                        }
                    }
                } else {
                    fixed_pts[idx] = pt;
                    is_fixed[idx] = true;
                }
            }
        }

        // Odd quad Q_{(2m + 2n - 1) % 2n}, v = 1, s = (1 - u) / 2.
        let a_odd = [a_mid, a0];
        let k_odd = poly1_mul(&[(cos_p / f1) * da], &t_id);
        let tv_odd = poly1_mul(&[-1.0], &poly1_mul(&f_poly, &a_odd));
        let tvv_odd = poly1_add(
            &poly1_mul(&poly1_mul(&f_poly, &f_poly), &k_odd),
            &poly1_mul(&poly1_mul(&f_poly, &g_poly), &[-da]),
        );

        let hl_r = hom1_reverse(&hl);
        let h1l_r = hom1_reverse(&h1l);
        let h2l_r = hom1_reverse(&h2l);
        let tl_r = hom1_reverse(&tl);
        let t1l_r = hom1_reverse(&t1l);

        let q0_o = hom1_elevate(&hl_r, deg);
        let qv_o = hom1_elevate(
            &hom1_add(
                &hom1_mul_scalar(&h1l_r, &sv_odd),
                &hom1_mul_scalar(&tl_r, &tv_odd),
            ),
            deg,
        );
        let qvv_o = hom1_elevate(
            &hom1_add(
                &hom1_add(
                    &hom1_mul_scalar(&h2l_r, &poly1_mul(&sv_odd, &sv_odd)),
                    &hom1_mul_scalar(&h1l_r, &svv_odd),
                ),
                &hom1_add(
                    &hom1_mul_scalar(&tl_r, &tvv_odd),
                    &hom1_mul_scalar(&t1l_r, &poly1_mul(&[2.0], &poly1_mul(&tv_odd, &sv_odd))),
                ),
            ),
            deg,
        );

        let odd_k = (2 * m + m2 - 1) % m2;
        for i in 0..=deg {
            let p_d = q0_o[i];
            let p_d1 = [
                p_d[0] - qv_o[i][0] * inv_d,
                p_d[1] - qv_o[i][1] * inv_d,
                p_d[2] - qv_o[i][2] * inv_d,
                p_d[3] - qv_o[i][3] * inv_d,
            ];
            let p_d2 = [
                p_d[0] - 2.0 * qv_o[i][0] * inv_d + qvv_o[i][0] * inv_dd1,
                p_d[1] - 2.0 * qv_o[i][1] * inv_d + qvv_o[i][1] * inv_dd1,
                p_d[2] - 2.0 * qv_o[i][2] * inv_d + qvv_o[i][2] * inv_dd1,
                p_d[3] - 2.0 * qv_o[i][3] * inv_d + qvv_o[i][3] * inv_dd1,
            ];
            for (j, pt) in [(deg, p_d), (deg - 1, p_d1), (deg - 2, p_d2)] {
                let idx = q_idx(odd_k, i, j);
                if is_fixed[idx] {
                    for c in 0..4 {
                        if (fixed_pts[idx][c] - pt[c]).abs() > 1.0e-11 {
                            return Err(defect("star pullback/spring mismatch on odd quad"));
                        }
                    }
                } else {
                    fixed_pts[idx] = pt;
                    is_fixed[idx] = true;
                }
            }
        }
    }

    // Map free scalar control points to compact indices `0..nfree`.
    let mut var_of = vec![None::<usize>; m2 * per_quad];
    let mut nfree = 0usize;
    for idx in 0..m2 * per_quad {
        if !is_fixed[idx] {
            var_of[idx] = Some(nfree);
            nfree += 1;
        }
    }

    // 4. Assemble exact C0, C1, C2 spoke linear constraints in a single scalar channel.
    // Along spoke k: v=0 of Q_k meeting u'=0 of Q_{k-1}.
    let s_poly = [sin_p, h_side];
    let s_prime = [h_side - sin_p];
    let neg_g_1mt = poly1_mul(&[-gamma], &one_minus_t); // -gamma * (1 - t)
    let g_1mt = poly1_mul(&[gamma], &one_minus_t); // +gamma * (1 - t)
    let g_1mt_s = poly1_mul(&g_1mt, &s_poly);
    let g_1mt_sp = poly1_mul(&g_1mt, &s_prime);

    // Accumulate a linear constraint row `coeffs[var] * x_var = rhs`, subtracting fixed contributions.
    let mut spoke_rows: Vec<(Vec<(usize, f64)>, [f64; 4])> = Vec::new();
    let push_eq = |out: &mut Vec<(Vec<(usize, f64)>, [f64; 4])>, terms: &[(usize, f64)]| {
        let mut free_terms: Vec<(usize, f64)> = Vec::new();
        let mut rhs = [0.0; 4];
        for &(idx, coef) in terms {
            if coef == 0.0 {
                continue;
            }
            if let Some(v) = var_of[idx] {
                if let Some(existing) = free_terms.iter_mut().find(|(ev, _)| *ev == v) {
                    existing.1 += coef;
                } else {
                    free_terms.push((v, coef));
                }
            } else {
                for c in 0..4 {
                    rhs[c] -= coef * fixed_pts[idx][c];
                }
            }
        }
        free_terms.retain(|(_, c)| c.abs() > 1.0e-15);
        out.push((free_terms, rhs));
    };

    // Basis polynomial helper: univariate Bernstein `B_{r, deg}` as coefficient vector.
    let unit_b = |d: usize, r: usize| -> Vec<f64> {
        let mut v = vec![0.0; d + 1];
        v[r] = 1.0;
        v
    };
    let dd1 = d_f * (d_f - 1.0);

    for k in 0..m2 {
        let kp = (k + m2 - 1) % m2;
        // C0 (deg D): Q_k(t, 0) - Q_{kp}(0, t) = 0
        for r in 0..=deg {
            push_eq(
                &mut spoke_rows,
                &[(q_idx(k, r, 0), 1.0), (q_idx(kp, 0, r), -1.0)],
            );
        }
        // C1 (deg D): Q_{k,v}(t, 0) + Q_{kp,u'}(0, t) - gamma*(1-t)*Q_{k,u}(t, 0) = 0
        // Using exact Bernstein identity: (1-t)*B_{r,D-1}(t) = ((D-r)/D)*B_{r,D}(t).
        for r in 0..=deg {
            let mut terms = vec![
                (q_idx(k, r, 1), d_f),
                (q_idx(k, r, 0), -d_f),
                (q_idx(kp, 1, r), d_f),
                (q_idx(kp, 0, r), -d_f),
            ];
            if r < deg {
                let w = -gamma * (deg - r) as f64;
                terms.push((q_idx(k, r + 1, 0), w));
                terms.push((q_idx(k, r, 0), -w));
            }
            push_eq(&mut spoke_rows, &terms);
        }
        // C2 (deg D + 1):
        // s(t)*(Q_{kp,u'u'} - Q_{k,vv}) - gamma*(1-t)*(s(t)*(Q_{kp,u'v'} - Q_{k,uv}) - s'(t)*(Q_{kp,u'} - Q_{k,v})) = 0
        let mut c2_terms: Vec<Vec<(usize, f64)>> = vec![Vec::new(); deg + 2];
        let mut add_poly_term = |idx: usize, poly: &[f64]| {
            let pe = poly1_elevate(poly, deg + 1);
            for (r, &val) in pe.iter().enumerate() {
                if val != 0.0 {
                    c2_terms[r].push((idx, val));
                }
            }
        };

        // Precompute s(t)*B_{r,D}(t), g_1mt_s*B_{r,D-1}(t), g_1mt_sp*B_{r,D}(t).
        for r in 0..=deg {
            let br_d = unit_b(deg, r);
            let s_br_d = poly1_mul(&s_poly, &br_d);
            let neg_s_br_d = poly1_mul(&[-1.0], &s_br_d);
            let gsp_br_d = poly1_mul(&g_1mt_sp, &br_d);
            let neg_gsp_br_d = poly1_mul(&[-1.0], &gsp_br_d);

            // Q_{kp,u'u'}(0, t) = D(D-1)(P[2,r] - 2 P[1,r] + P[0,r])
            add_poly_term(q_idx(kp, 2, r), &poly1_mul(&[dd1], &s_br_d));
            add_poly_term(q_idx(kp, 1, r), &poly1_mul(&[-2.0 * dd1], &s_br_d));
            add_poly_term(q_idx(kp, 0, r), &poly1_mul(&[dd1], &s_br_d));

            // -Q_{k,vv}(t, 0) = -D(D-1)(P[r,2] - 2 P[r,1] + P[r,0])
            add_poly_term(q_idx(k, r, 2), &poly1_mul(&[dd1], &neg_s_br_d));
            add_poly_term(q_idx(k, r, 1), &poly1_mul(&[-2.0 * dd1], &neg_s_br_d));
            add_poly_term(q_idx(k, r, 0), &poly1_mul(&[dd1], &neg_s_br_d));

            // +gamma*(1-t)*s'(t)*(Q_{kp,u'} - Q_{k,v})
            add_poly_term(q_idx(kp, 1, r), &poly1_mul(&[d_f], &gsp_br_d));
            add_poly_term(q_idx(kp, 0, r), &poly1_mul(&[-d_f], &gsp_br_d));
            add_poly_term(q_idx(k, r, 1), &poly1_mul(&[d_f], &neg_gsp_br_d));
            add_poly_term(q_idx(k, r, 0), &poly1_mul(&[-d_f], &neg_gsp_br_d));
        }
        // -gamma*(1-t)*s(t)*(Q_{kp,u'v'} - Q_{k,uv})
        for r in 0..deg {
            let br_d1 = unit_b(deg - 1, r);
            let gs_br = poly1_mul(&g_1mt_s, &br_d1);
            let d2 = d_f * d_f;
            let pos = poly1_mul(&[d2], &gs_br);
            let neg = poly1_mul(&[-d2], &gs_br);
            // -Q_{kp,u'v'}: -D^2(P[1,r+1] - P[1,r] - P[0,r+1] + P[0,r])
            add_poly_term(q_idx(kp, 1, r + 1), &neg);
            add_poly_term(q_idx(kp, 1, r), &pos);
            add_poly_term(q_idx(kp, 0, r + 1), &pos);
            add_poly_term(q_idx(kp, 0, r), &neg);
            // +Q_{k,uv}: +D^2(P[r+1,1] - P[r+1,0] - P[r,1] + P[r,0])
            add_poly_term(q_idx(k, r + 1, 1), &pos);
            add_poly_term(q_idx(k, r + 1, 0), &neg);
            add_poly_term(q_idx(k, r, 1), &neg);
            add_poly_term(q_idx(k, r, 0), &pos);
        }
        for terms in &c2_terms {
            push_eq(&mut spoke_rows, terms);
        }
    }
    let _ = neg_g_1mt;

    // Build `StarCache` ONCE across all candidates sharing `(n, deg)`:
    // - factored spoke constraint matrix `a_factor` and `tol_spoke`,
    // - row-major transpose `u_rows` of the null-space basis `u_basis`,
    // - Gauss-point physical derivative operators `g_ops`.
    let cache = if let Some(c) = cache_slot.as_ref() {
        c
    } else {
        let nrows = spoke_rows.len();
        let mut a_flat = vec![0.0; nrows * nfree];
        let mut max_a = 0.0_f64;
        for (ri, (terms, _)) in spoke_rows.iter().enumerate() {
            for &(v, c) in terms {
                a_flat[ri * nfree + v] = c;
                max_a = max_a.max(c.abs());
            }
        }
        let a_mat = Matrix::from_row_major(nrows, nfree, a_flat)
            .map_err(|_| defect("the radial star fill's spoke matrix"))?;
        let tol_spoke = 1.0e-9 * (1.0 + max_a);
        let a_factor =
            AffineFactor::factor(&a_mat).ok_or(refuse(PlanarFillRefusal::NoInteriorMap))?;
        let k_null = a_factor.directions().len();
        if k_null == 0 {
            return Err(refuse(PlanarFillRefusal::NoInteriorMap));
        }
        let mut u_rows = vec![0.0_f64; nfree * k_null];
        for (j, dir) in a_factor.directions().iter().enumerate() {
            for (v, &dv) in dir.iter().enumerate() {
                u_rows[v * k_null + j] = dv;
            }
        }

        // Precompute exact Gauss-Legendre quadrature (degree-exact for |grad Q|^2 and |D^2 Q|^2).
        let gauss = gauss_legendre(deg.max(8));
        let mut g_ops: Vec<GaussOp> = Vec::with_capacity(m2 * gauss.len() * gauss.len());
        for (k, chart) in charts.iter().enumerate() {
            for &(u, wu) in &gauss {
                let bu0 = bern_val(deg, u);
                let bu1 = bern_deriv(deg, u, 1);
                let bu2 = bern_deriv(deg, u, 2);
                let bu3 = bern_deriv(deg, u, 3);
                for &(v, wv) in &gauss {
                    let bv0 = bern_val(deg, v);
                    let bv1 = bern_deriv(deg, v, 1);
                    let bv2 = bern_deriv(deg, v, 2);
                    let bv3 = bern_deriv(deg, v, 3);
                    let ([[xu, xv], [yu, yv]], [xuv, yuv]) = chart.jet(u, v);
                    let det = xu * yv - xv * yu;
                    let inv_det = 1.0 / det;
                    let j_inv = [[yv * inv_det, -xv * inv_det], [-yu * inv_det, xu * inv_det]];
                    let s_area = sqrt((wu * wv * det.abs()).max(0.0));

                    let mut d0_idx: Vec<(usize, f64)> = Vec::new();
                    let mut d1_idx: [Vec<(usize, f64)>; 2] = [Vec::new(), Vec::new()];
                    let mut d2_idx: [Vec<(usize, f64)>; 3] = [Vec::new(), Vec::new(), Vec::new()];
                    let mut d3_uv: [Vec<(usize, f64)>; 4] =
                        [Vec::new(), Vec::new(), Vec::new(), Vec::new()];

                    let ux = j_inv[0][0];
                    let vx = j_inv[1][0];
                    let uy = j_inv[0][1];
                    let vy = j_inv[1][1];
                    let cu_corr = xuv * ux + yuv * uy;
                    let cv_corr = xuv * vx + yuv * vy;

                    let h_coef = |ax: f64, ay: f64, bx: f64, by: f64| -> [f64; 5] {
                        let c_uu = ax * bx;
                        let c_uv = ax * by + ay * bx;
                        let c_vv = ay * by;
                        [-c_uv * cu_corr, -c_uv * cv_corr, c_uu, c_uv, c_vv]
                    };
                    let hxx = h_coef(ux, vx, ux, vx);
                    let hxy = h_coef(ux, vx, uy, vy);
                    let hyy = h_coef(uy, vy, uy, vy);

                    for i in 0..=deg {
                        let (u0, u1, u2, u3) = (bu0[i], bu1[i], bu2[i], bu3[i]);
                        for j in 0..=deg {
                            let (v0, v1, v2, v3) = (bv0[j], bv1[j], bv2[j], bv3[j]);
                            let idx = q_idx(k, i, j);
                            let p_u = u1 * v0;
                            let p_v = u0 * v1;
                            let p_uu = u2 * v0;
                            let p_uv = u1 * v1;
                            let p_vv = u0 * v2;

                            let p00 = u0 * v0;
                            if p00.abs() > 1.0e-15 {
                                d0_idx.push((idx, p00));
                            }
                            let gx = ux * p_u + vx * p_v;
                            let gy = uy * p_u + vy * p_v;
                            if gx.abs() > 1.0e-15 {
                                d1_idx[0].push((idx, gx));
                            }
                            if gy.abs() > 1.0e-15 {
                                d1_idx[1].push((idx, gy));
                            }
                            for (slot, hc) in d2_idx.iter_mut().zip([hxx, hxy, hyy]) {
                                let val = hc[0] * p_u
                                    + hc[1] * p_v
                                    + hc[2] * p_uu
                                    + hc[3] * p_uv
                                    + hc[4] * p_vv;
                                if val.abs() > 1.0e-15 {
                                    slot.push((idx, val));
                                }
                            }
                            for (slot, val) in
                                d3_uv.iter_mut().zip([u3 * v0, u2 * v1, u1 * v2, u0 * v3])
                            {
                                if val.abs() > 1.0e-15 {
                                    slot.push((idx, val));
                                }
                            }
                        }
                    }
                    g_ops.push(GaussOp {
                        s_area,
                        d0_idx,
                        d1_idx,
                        d2_idx,
                        d3_uv,
                    });
                }
            }
        }
        cache_slot.insert(StarCache {
            a_factor,
            tol_spoke,
            u_rows,
            g_ops,
        })
    };

    let u_basis = cache.a_factor.directions();
    let u_rows = &cache.u_rows;
    let g_ops = &cache.g_ops;
    let k_null = u_basis.len();
    let rhs_of = |c: usize| -> Vec<f64> { spoke_rows.iter().map(|(_, r)| r[c]).collect() };

    let o_w = cache
        .a_factor
        .solve(&rhs_of(3), cache.tol_spoke)
        .ok_or(refuse(PlanarFillRefusal::NoInteriorMap))?;

    // 5. Step 4a: Solve scalar weight channel W (harmonic + gentle bending energy on Ω_{2n}).
    let mut ew_rows: Vec<f64> = Vec::new();
    let w_cols = k_null + 1;
    let sqrt2 = sqrt(2.0);
    let sqrt3 = sqrt(3.0);

    // Reusable scratch buffer for sparse operator accumulation (zero per-row heap allocs).
    let mut row_buf = vec![0.0_f64; k_null];
    let mut push_op_row =
        |e_flat: &mut Vec<f64>, op: &[(usize, f64)], mult: f64, o_ch: &[f64], ch: usize| {
            if mult == 0.0 {
                return;
            }
            row_buf.fill(0.0);
            let mut o_val = 0.0_f64;
            for &(idx, coef) in op {
                if coef == 0.0 {
                    continue;
                }
                if let Some(v) = var_of[idx] {
                    o_val += coef * o_ch[v];
                    let u_r = &u_rows[v * k_null..(v + 1) * k_null];
                    for (rb, &uv) in row_buf.iter_mut().zip(u_r) {
                        *rb += coef * uv;
                    }
                } else {
                    o_val += coef * fixed_pts[idx][ch];
                }
            }
            for &d in &row_buf {
                e_flat.push(mult * d);
            }
            e_flat.push(mult * o_val);
        };

    // Solve W with harmonic + 0.25 * bending energy: int (|grad W|^2 + 0.25 |D^2 W|^2) dx dy,
    // plus a small discrete control-net 2nd-difference stabilizer (Δ_uu, √2 Δ_uv, Δ_vv) to
    // suppress high-frequency (-1)^{i+j} Bernstein checkerboard modes at degree D >= 8.
    for g in g_ops {
        let s1 = g.s_area;
        let s2 = 0.5 * g.s_area; // sqrt(0.25) = 0.5
        push_op_row(&mut ew_rows, &g.d1_idx[0], s1, &o_w, 3);
        push_op_row(&mut ew_rows, &g.d1_idx[1], s1, &o_w, 3);
        push_op_row(&mut ew_rows, &g.d2_idx[0], s2, &o_w, 3);
        push_op_row(&mut ew_rows, &g.d2_idx[1], sqrt2 * s2, &o_w, 3);
        push_op_row(&mut ew_rows, &g.d2_idx[2], s2, &o_w, 3);
    }
    let s_w_reg = 0.5;
    for k in 0..m2 {
        for i in 0..=deg - 2 {
            for j in 0..=deg {
                let op = [
                    (q_idx(k, i, j), 1.0),
                    (q_idx(k, i + 1, j), -2.0),
                    (q_idx(k, i + 2, j), 1.0),
                ];
                push_op_row(&mut ew_rows, &op, s_w_reg, &o_w, 3);
            }
        }
        for i in 0..=deg {
            for j in 0..=deg - 2 {
                let op = [
                    (q_idx(k, i, j), 1.0),
                    (q_idx(k, i, j + 1), -2.0),
                    (q_idx(k, i, j + 2), 1.0),
                ];
                push_op_row(&mut ew_rows, &op, s_w_reg, &o_w, 3);
            }
        }
        for i in 0..=deg - 1 {
            for j in 0..=deg - 1 {
                let op = [
                    (q_idx(k, i, j), 1.0),
                    (q_idx(k, i + 1, j), -1.0),
                    (q_idx(k, i, j + 1), -1.0),
                    (q_idx(k, i + 1, j + 1), 1.0),
                ];
                push_op_row(&mut ew_rows, &op, sqrt2 * s_w_reg, &o_w, 3);
            }
        }
    }
    let (mw_flat, rw_rhs, mut zw) =
        if let Some((r_tri, [r0_w])) = normal_cholesky_factor::<1>(&ew_rows, k_null) {
            let rw: Vec<f64> = r0_w.iter().map(|&v| -v).collect();
            let z: Vec<f64> = back_sub(&r_tri, k_null, &r0_w)
                .into_iter()
                .map(|v| -v)
                .collect();
            (r_tri, rw, z)
        } else {
            let ew_mat = Matrix::from_row_major(ew_rows.len() / w_cols, w_cols, ew_rows)
                .map_err(|_| defect("the radial star weight energy matrix"))?;
            let ew_tri =
                triangular_factor(&ew_mat).ok_or(defect("the radial star weight QR factor"))?;
            let mut mw_flat = Vec::with_capacity(k_null * k_null);
            let mut rw_rhs = Vec::with_capacity(k_null);
            for row in ew_tri.as_slice().chunks(w_cols).take(k_null) {
                mw_flat.extend_from_slice(&row[..k_null]);
                rw_rhs.push(-row[k_null]);
            }
            let mw_mat = Matrix::from_row_major(k_null, k_null, mw_flat.clone())
                .map_err(|_| defect("the radial star weight reduced matrix"))?;
            let zw = scx_num::dense::least_squares(&mw_mat, &rw_rhs, 1.0e-12)
                .ok_or(refuse(PlanarFillRefusal::NoInteriorMap))?;
            (mw_flat, rw_rhs, zw)
        };
    let mut xw = o_w.clone();
    for (dir, &z) in u_basis.iter().zip(&zw) {
        for (xi, &di) in xw.iter_mut().zip(dir) {
            *xi += di * z;
        }
    }
    let fw_min_raw = (0..m2 * per_quad)
        .filter(|&idx| var_of[idx].is_none())
        .map(|idx| fixed_pts[idx][3])
        .fold(f64::INFINITY, f64::min);
    let mut w_min_raw = xw.iter().copied().fold(f64::INFINITY, f64::min);
    if !(w_min_raw > 0.05 * fw_min_raw.max(1.0e-3)) {
        // Clamp every free weight control point strictly positive via dual QP so the
        // NURBS homogeneous net and rational Bernstein plane proofs stay strictly positive.
        let (mut gw_mat, mut gw_vec) = (vec![0.0; k_null * k_null], vec![0.0; k_null]);
        for (row, &rr) in mw_flat.chunks(k_null).zip(&rw_rhs) {
            for ((gi, gmi), &ri) in gw_vec.iter_mut().zip(gw_mat.chunks_mut(k_null)).zip(row) {
                *gi -= ri * rr;
                for (gij, &rj) in gmi.iter_mut().zip(row) {
                    *gij += ri * rj;
                }
            }
        }
        let h_qp = Matrix::from_row_major(k_null, k_null, gw_mat)
            .map_err(|_| defect("the radial star weight QP Hessian"))?;
        let mut c_flat = Vec::with_capacity(nfree * k_null);
        for v in 0..nfree {
            for dir in u_basis {
                c_flat.push(dir[v]);
            }
        }
        let c_mat = Matrix::from_row_major(nfree, k_null, c_flat)
            .map_err(|_| defect("the radial star weight QP matrix"))?;
        for frac in [0.5_f64, 0.25, 0.1, 0.02] {
            let floor = (frac * fw_min_raw).max(1.0e-3);
            let c_rhs: Vec<f64> = (0..nfree).map(|v| floor - o_w[v]).collect();
            let Some(rows) = DenseRows::new(&c_mat, &c_rhs) else {
                continue;
            };
            if let Ok(res) = dual_qp(&h_qp, &gw_vec, &rows, 1.0e-11)
                && let QpOutcome::Solved(z_sol) = res.outcome
            {
                zw = z_sol;
                xw = o_w.clone();
                for (dir, &z) in u_basis.iter().zip(&zw) {
                    for (xi, &di) in xw.iter_mut().zip(dir) {
                        *xi += di * z;
                    }
                }
                w_min_raw = xw.iter().copied().fold(f64::INFINITY, f64::min);
                break;
            }
        }
    }
    let _ = w_min_raw;
    let mut weights = vec![0.0_f64; m2 * per_quad];
    let mut w_min = f64::INFINITY;
    for idx in 0..m2 * per_quad {
        let wv = if let Some(v) = var_of[idx] {
            xw[v]
        } else {
            fixed_pts[idx][3]
        };
        weights[idx] = wv;
        w_min = w_min.min(wv);
    }
    if !(w_min > 1.0e-4) {
        return Err(refuse(PlanarFillRefusal::NoInteriorMap));
    }

    // 6. Step 4b: Solve 3D homogeneous coordinates (w*x, w*y, w*z) in the SAME spoke nullspace.
    let mut o_xyz: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for (c, slot) in o_xyz.iter_mut().enumerate() {
        *slot = cache
            .a_factor
            .solve(&rhs_of(c), cache.tol_spoke)
            .ok_or(refuse(PlanarFillRefusal::NoInteriorMap))?;
    }

    // Build the fairness operator E ONCE in the scalar nullspace U (`n_e x k_null`)!
    // Uses the EXACT rational Euclidean Hessian (P_xx, P_xy, P_yy) of P = Q / W (linear in Q
    // because W is already fixed!), eliminating weight-dip distortion!
    let sw2 = sqrt(w2);
    let sw3 = sqrt(w3);
    let e_cols = k_null + 3;
    let mut e_rows: Vec<f64> = Vec::new();
    let eval_w = |op: &[(usize, f64)]| -> f64 { op.iter().map(|&(idx, c)| c * weights[idx]).sum() };
    let mut push_linear_combo = |terms: &[(&[(usize, f64)], f64)], mult: f64| {
        if mult == 0.0 {
            return;
        }
        row_buf.fill(0.0);
        let mut o_vals = [0.0_f64; 3];
        let mut any = false;
        for &(op_map, scale) in terms {
            if scale == 0.0 || op_map.is_empty() {
                continue;
            }
            any = true;
            for &(idx, coef) in op_map {
                let c_sc = coef * scale;
                if let Some(v) = var_of[idx] {
                    o_vals[0] += c_sc * o_xyz[0][v];
                    o_vals[1] += c_sc * o_xyz[1][v];
                    o_vals[2] += c_sc * o_xyz[2][v];
                    let u_r = &u_rows[v * k_null..(v + 1) * k_null];
                    for (rb, &uv) in row_buf.iter_mut().zip(u_r) {
                        *rb += c_sc * uv;
                    }
                } else {
                    o_vals[0] += c_sc * fixed_pts[idx][0];
                    o_vals[1] += c_sc * fixed_pts[idx][1];
                    o_vals[2] += c_sc * fixed_pts[idx][2];
                }
            }
        }
        if !any {
            return;
        }
        for &d in &row_buf {
            e_rows.push(mult * d);
        }
        e_rows.push(mult * o_vals[0]);
        e_rows.push(mult * o_vals[1]);
        e_rows.push(mult * o_vals[2]);
    };
    for g in g_ops {
        let w00 = eval_w(&g.d0_idx);
        let wx = eval_w(&g.d1_idx[0]);
        let wy = eval_w(&g.d1_idx[1]);
        let wxx = eval_w(&g.d2_idx[0]);
        let wxy = eval_w(&g.d2_idx[1]);
        let wyy = eval_w(&g.d2_idx[2]);
        let inv_w = 1.0 / w00.max(1.0e-6);
        let lx = wx * inv_w;
        let ly = wy * inv_w;
        let s2 = sw2 * g.s_area;
        let s3 = sw3 * g.s_area;

        push_linear_combo(
            &[
                (&g.d2_idx[0], inv_w),
                (&g.d1_idx[0], -2.0 * lx * inv_w),
                (&g.d0_idx, (2.0 * lx * lx - wxx * inv_w) * inv_w),
            ],
            s2,
        );
        push_linear_combo(
            &[
                (&g.d2_idx[1], inv_w),
                (&g.d1_idx[0], -ly * inv_w),
                (&g.d1_idx[1], -lx * inv_w),
                (&g.d0_idx, (2.0 * lx * ly - wxy * inv_w) * inv_w),
            ],
            sqrt2 * s2,
        );
        push_linear_combo(
            &[
                (&g.d2_idx[2], inv_w),
                (&g.d1_idx[1], -2.0 * ly * inv_w),
                (&g.d0_idx, (2.0 * ly * ly - wyy * inv_w) * inv_w),
            ],
            s2,
        );
        if s3 > 0.0 {
            push_linear_combo(&[(&g.d3_uv[0], 1.0)], s3 * inv_w);
            push_linear_combo(&[(&g.d3_uv[1], 1.0)], sqrt3 * s3 * inv_w);
            push_linear_combo(&[(&g.d3_uv[2], 1.0)], sqrt3 * s3 * inv_w);
            push_linear_combo(&[(&g.d3_uv[3], 1.0)], s3 * inv_w);
        }
    }
    // Suppress degree-D Bernstein (-1)^{i+j} checkerboard modes in the 3D control net too.
    for k in 0..m2 {
        for i in 0..=deg - 2 {
            for j in 0..=deg {
                let op = [
                    (q_idx(k, i, j), 1.0 / weights[q_idx(k, i, j)]),
                    (q_idx(k, i + 1, j), -2.0 / weights[q_idx(k, i + 1, j)]),
                    (q_idx(k, i + 2, j), 1.0 / weights[q_idx(k, i + 2, j)]),
                ];
                push_linear_combo(&[(&op, 1.0)], s_q_reg);
            }
        }
        for i in 0..=deg {
            for j in 0..=deg - 2 {
                let op = [
                    (q_idx(k, i, j), 1.0 / weights[q_idx(k, i, j)]),
                    (q_idx(k, i, j + 1), -2.0 / weights[q_idx(k, i, j + 1)]),
                    (q_idx(k, i, j + 2), 1.0 / weights[q_idx(k, i, j + 2)]),
                ];
                push_linear_combo(&[(&op, 1.0)], s_q_reg);
            }
        }
        for i in 0..=deg - 1 {
            for j in 0..=deg - 1 {
                let op = [
                    (q_idx(k, i, j), 1.0 / weights[q_idx(k, i, j)]),
                    (q_idx(k, i + 1, j), -1.0 / weights[q_idx(k, i + 1, j)]),
                    (q_idx(k, i, j + 1), -1.0 / weights[q_idx(k, i, j + 1)]),
                    (
                        q_idx(k, i + 1, j + 1),
                        1.0 / weights[q_idx(k, i + 1, j + 1)],
                    ),
                ];
                push_linear_combo(&[(&op, 1.0)], sqrt2 * s_q_reg);
            }
        }
    }

    // Extract upper-triangular `R` (k_null x k_null) and `r0` (3 vectors of length k_null).
    // Energy = sum_c ||R z_c + r0_c||^2. Prefer Cholesky on the SPD Gram matrix `E^T E`
    // (auto-vectorized rank-1 accumulation + `cholesky_factor`, ~10x faster than full QR),
    // falling back to Householder `triangular_factor` if ill-conditioned.
    let (mut r_tri, r0) = if let Some((r_tri, r0)) = normal_cholesky_factor::<3>(&e_rows, k_null) {
        (r_tri, r0)
    } else {
        let e_mat = Matrix::from_row_major(e_rows.len() / e_cols, e_cols, e_rows)
            .map_err(|_| defect("the radial star fairness energy matrix"))?;
        let e_tri =
            triangular_factor(&e_mat).ok_or(defect("the radial star fairness QR factor"))?;
        let mut r_tri = vec![0.0_f64; k_null * k_null];
        let mut r0 = [
            vec![0.0_f64; k_null],
            vec![0.0_f64; k_null],
            vec![0.0_f64; k_null],
        ];
        for (i, row) in e_tri.as_slice().chunks(e_cols).take(k_null).enumerate() {
            r_tri[i * k_null..(i + 1) * k_null].copy_from_slice(&row[..k_null]);
            for c in 0..3 {
                r0[c][i] = row[k_null + c];
            }
        }
        (r_tri, r0)
    };
    let mut r_max_diag = 0.0_f64;
    for i in 0..k_null {
        r_max_diag = r_max_diag.max(r_tri[i * k_null + i].abs());
    }
    if !(r_max_diag > 0.0) {
        return Err(refuse(PlanarFillRefusal::NoInteriorMap));
    }
    // Check diagonal is nonsingular (add tiny ridge only if numerically near-zero).
    for i in 0..k_null {
        if r_tri[i * k_null + i].abs() < 1.0e-12 * r_max_diag {
            r_tri[i * k_null + i] = 1.0e-12 * r_max_diag;
        }
    }
    // Unconstrained minimizers: z_star_c = -R^{-1} r0_c.
    let z_star: [Vec<f64>; 3] = [
        back_sub(&r_tri, k_null, &r0[0])
            .into_iter()
            .map(|v| -v)
            .collect(),
        back_sub(&r_tri, k_null, &r0[1])
            .into_iter()
            .map(|v| -v)
            .collect(),
        back_sub(&r_tri, k_null, &r0[2])
            .into_iter()
            .map(|v| -v)
            .collect(),
    ];

    // Precompute `R^{-T} U[v,:]^T` and `o_xyz[c][v] + U[v,:] . z_star[c]` ONCE per free
    // variable `v` instead of repeating `forward_sub_t` on every plane/inequality row.
    let mut rt_u_of = vec![0.0_f64; nfree * k_null];
    let mut val_star_of = [
        vec![0.0_f64; nfree],
        vec![0.0_f64; nfree],
        vec![0.0_f64; nfree],
    ];
    for v in 0..nfree {
        let u_r = &u_rows[v * k_null..(v + 1) * k_null];
        let rt_u = forward_sub_t(&r_tri, k_null, u_r);
        rt_u_of[v * k_null..(v + 1) * k_null].copy_from_slice(&rt_u);
        for c in 0..3 {
            let s: f64 = u_r.iter().zip(&z_star[c]).map(|(a, b)| a * b).sum();
            val_star_of[c][v] = o_xyz[c][v] + s;
        }
    }

    // Coupled face-plane contact constraints:
    // On even quad Q_{2m}, face f = (m+1)%n sits at v=1 (j=D): constrain j = D-face_cols+1 ..= D-1.
    // On odd quad Q_{2m+1}, face f = (m+1)%n sits at u=1 (i=D): constrain i = D-face_cols+1 ..= D-1.
    // With substitution w_c = R (z_c - z_star_c), energy = sum_c ||w_c||^2, and each plane row
    // sum_c n_c (o_c[v] + U[v,:] z_c) = W[idx] * (p_f . n_f) becomes:
    //   sum_c (n_c * (R^{-T} U[v,:]^T)^T) w_c = W[idx]*(p_f.n_f) - sum_c n_c*(o_c[v] + U[v,:].z_star_c).
    let mut b_rows: Vec<Vec<f64>> = Vec::new();
    let mut b_rhs: Vec<f64> = Vec::new();
    let n_w = 3 * k_null;

    let mut push_plane_row = |idx: usize, face: &FacePlane| {
        let Some(v) = var_of[idx] else {
            return;
        };
        let n_arr = face.normal.to_array();
        let target = weights[idx] * (face.point - Point3::ORIGIN).dot(face.normal);
        let rt_u = &rt_u_of[v * k_null..(v + 1) * k_null];
        let mut brow = vec![0.0_f64; n_w];
        let mut base = 0.0_f64;
        for c in 0..3 {
            let nc = n_arr[c];
            if nc == 0.0 {
                continue;
            }
            base += nc * val_star_of[c][v];
            let dst = &mut brow[c * k_null..(c + 1) * k_null];
            for (slot, &rv) in dst.iter_mut().zip(rt_u) {
                *slot = nc * rv;
            }
        }
        b_rows.push(brow);
        b_rhs.push(target - base);
    };

    for f in 0..n {
        let m_prev = (f + n - 1) % n;
        let even_k = 2 * m_prev;
        let odd_k = 2 * m_prev + 1;
        let face = &at(&local, f)?.face;
        let fc_e = eff_fc[m_prev];
        let fc_o = eff_fc[f];
        for off in 1..fc_e {
            let j_plane = deg - off;
            for i in 0..=deg {
                push_plane_row(q_idx(even_k, i, j_plane), face);
            }
        }
        for off in 1..fc_o {
            let i_plane = deg - off;
            for j in 0..=deg {
                push_plane_row(q_idx(odd_k, i_plane, j), face);
            }
        }
    }

    let (mut w_sol, q_b) = min_norm_solve(&b_rows, &b_rhs, n_w, 1.0e-11)
        .ok_or(refuse(PlanarFillRefusal::NoInteriorMap))?;

    // For mixed-convexity corners, enforce exact non-recoil (no undercut) along every
    // odd-convexity round via the exact ker(B)-projected dual QP:
    //   min 0.5 ||w - w0||^2  s.t.  B w = b_rhs,  C w >= c_rhs
    // <=> min 0.5 lam^T (C P_perp C^T) lam - (c_rhs - C w0)^T lam  s.t.  lam >= 0.
    // Retain the ker(B)-projected rows so any subsequent face-clearance QP preserves them
    // jointly and verifies them on the final net.
    const NON_RECOIL_TOL: f64 = 1.0e-8;
    let mut non_recoil_rows: Vec<(Vec<f64>, Vec<f64>, f64)> = Vec::new();
    if !check_convex {
        let conv = side_convexities(&local);
        let mut c_ineq: Vec<Vec<f64>> = Vec::new();
        let mut c_rhs: Vec<f64> = Vec::new();
        // Helper to push `sum (coef_a * P[idx_a]) . dir >= 0` as a row in `w`.
        let mut push_p_ineq = |terms: &[(usize, f64)], dir: Vec3| {
            let d_arr = dir.to_array();
            let mut crow = vec![0.0_f64; n_w];
            let mut base = 0.0_f64;
            for &(idx, coef) in terms {
                let scale = coef / weights[idx];
                if let Some(v) = var_of[idx] {
                    let rt_u = &rt_u_of[v * k_null..(v + 1) * k_null];
                    for c in 0..3 {
                        let dc = d_arr[c] * scale;
                        if dc == 0.0 {
                            continue;
                        }
                        base += dc * val_star_of[c][v];
                        let dst = &mut crow[c * k_null..(c + 1) * k_null];
                        for (slot, &rv) in dst.iter_mut().zip(rt_u) {
                            *slot += dc * rv;
                        }
                    }
                } else {
                    for c in 0..3 {
                        base += d_arr[c] * scale * fixed_pts[idx][c];
                    }
                }
            }
            c_ineq.push(crow);
            c_rhs.push(-base);
        };
        for m in 0..n {
            let (Some(cm), Some(cp), Some(cn)) =
                (conv[m], conv[(m + n - 1) % n], conv[(m + 1) % n])
            else {
                continue;
            };
            if cm == cp || cm == cn {
                continue;
            }
            let flare_sign = if cm { 1.0 } else { -1.0 };
            let f0n = local[m].face.normal;
            let f1n = local[(m + 1) % n].face.normal;
            let even_k = 2 * m;
            let odd_k = (2 * m + m2 - 1) % m2;
            let max_t = deg.saturating_sub(eff_fc[m]);
            for step_in in (0..=deg - 3).rev() {
                for tt in 0..=max_t {
                    let s_even = 0.5 + 0.5 * (tt as f64) / (deg as f64);
                    if let Some(nv) =
                        round_outward_normal(&rounds[m], local[m].toward, f0n, f1n, s_even)
                    {
                        let d_vec = nv * flare_sign;
                        push_p_ineq(
                            &[
                                (q_idx(even_k, step_in, tt), 1.0),
                                (q_idx(even_k, step_in + 1, tt), -1.0),
                            ],
                            d_vec,
                        );
                    }
                    let s_odd = 0.5 - 0.5 * (tt as f64) / (deg as f64);
                    if let Some(nv) =
                        round_outward_normal(&rounds[m], local[m].toward, f0n, f1n, s_odd)
                    {
                        let d_vec = nv * flare_sign;
                        push_p_ineq(
                            &[
                                (q_idx(odd_k, tt, step_in), 1.0),
                                (q_idx(odd_k, tt, step_in + 1), -1.0),
                            ],
                            d_vec,
                        );
                    }
                }
            }
        }
        let m_ineq = c_ineq.len();
        if m_ineq > 0 {
            // Project each row of C into ker(B): p_i = c_i - Q_B^T (Q_B c_i).
            let mut p_c: Vec<Vec<f64>> = Vec::with_capacity(m_ineq);
            let mut d_vec: Vec<f64> = Vec::with_capacity(m_ineq);
            for (row, &b) in c_ineq.iter().zip(&c_rhs) {
                let cw0: f64 = row.iter().zip(&w_sol).map(|(a, x)| a * x).sum();
                d_vec.push(b - cw0);
                let mut p = row.clone();
                for qb in &q_b {
                    let dot: f64 = p.iter().zip(qb).map(|(a, q)| a * q).sum();
                    for (pi, &qi) in p.iter_mut().zip(qb) {
                        *pi -= dot * qi;
                    }
                }
                p_c.push(p);
            }
            let violated = d_vec.iter().any(|&d| d > 1.0e-10);
            if violated {
                let mut g_mat = vec![0.0_f64; m_ineq * m_ineq];
                let mut tr = 0.0_f64;
                for i in 0..m_ineq {
                    for j in i..m_ineq {
                        let dot: f64 = p_c[i].iter().zip(&p_c[j]).map(|(a, b)| a * b).sum();
                        g_mat[i * m_ineq + j] = dot;
                        g_mat[j * m_ineq + i] = dot;
                    }
                    tr += g_mat[i * m_ineq + i];
                }
                let ridge = 1.0e-9 * (tr / m_ineq as f64).max(1.0);
                for i in 0..m_ineq {
                    g_mat[i * m_ineq + i] += ridge;
                }
                let g_qp = Matrix::from_row_major(m_ineq, m_ineq, g_mat)
                    .map_err(|_| defect("the radial star non-recoil dual Hessian"))?;
                let g_lin: Vec<f64> = d_vec.iter().map(|&v| -v).collect();
                let mut eye = vec![0.0_f64; m_ineq * m_ineq];
                for i in 0..m_ineq {
                    eye[i * m_ineq + i] = 1.0;
                }
                let eye_m = Matrix::from_row_major(m_ineq, m_ineq, eye)
                    .map_err(|_| defect("the radial star non-recoil dual eye"))?;
                let zero_rhs = vec![0.0_f64; m_ineq];
                let Some(rows) = DenseRows::new(&eye_m, &zero_rhs) else {
                    return Err(refuse(PlanarFillRefusal::MayFold));
                };
                let Ok(res) = dual_qp(&g_qp, &g_lin, &rows, 1.0e-11) else {
                    return Err(refuse(PlanarFillRefusal::MayFold));
                };
                let QpOutcome::Solved(lam) = res.outcome else {
                    return Err(refuse(PlanarFillRefusal::MayFold));
                };
                for (li, p) in lam.iter().zip(&p_c) {
                    if *li != 0.0 {
                        for (wi, &pi) in w_sol.iter_mut().zip(p) {
                            *wi += li * pi;
                        }
                    }
                }
                let still_violated = c_ineq.iter().zip(&c_rhs).any(|(row, &b)| {
                    row.iter().zip(&w_sol).map(|(a, x)| a * x).sum::<f64>() < b - NON_RECOIL_TOL
                });
                if still_violated {
                    return Err(refuse(PlanarFillRefusal::MayFold));
                }
            }
            for ((row, p), b) in c_ineq.into_iter().zip(p_c).zip(c_rhs) {
                non_recoil_rows.push((row, p, b));
            }
        }
    }

    // Check 3D non-folding (and convexity certificate on one-convexity corners).
    // On tight one-convexity corners (`face_cols == 4`), if the unconstrained bending minimizer
    // has a tiny negative saddle dimple (e.g. K_min ≈ -1e-4 near an O(v^4) plane transition),
    // run up to 3 active-set passes of the ker(B)-projected dual QP enforcing positive 2nd
    // differences along u, v, u+v, u-v in the local inward normal direction `n_in` (`n_in . e > 0`).
    let build_nets_from_w = |w_vec: &[f64]| -> Vec<HomNet> {
        let mut x_xyz: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        for c in 0..3 {
            let wc = &w_vec[c * k_null..(c + 1) * k_null];
            let dz = back_sub(&r_tri, k_null, wc);
            let mut xc = o_xyz[c].clone();
            for (k, dir) in u_basis.iter().enumerate() {
                let zc = z_star[c][k] + dz[k];
                for (xi, &di) in xc.iter_mut().zip(dir) {
                    *xi += di * zc;
                }
            }
            x_xyz[c] = xc;
        }
        let mut out: Vec<HomNet> = Vec::with_capacity(m2);
        for k in 0..m2 {
            let mut pts = Vec::with_capacity(per_quad);
            for i in 0..=deg {
                for j in 0..=deg {
                    let idx = q_idx(k, i, j);
                    if let Some(v) = var_of[idx] {
                        pts.push([x_xyz[0][v], x_xyz[1][v], x_xyz[2][v], weights[idx]]);
                    } else {
                        pts.push(fixed_pts[idx]);
                    }
                }
            }
            out.push(HomNet {
                p: deg,
                q: deg,
                pts,
            });
        }
        for f in 0..n {
            let m_prev = (f + n - 1) % n;
            let even_k = 2 * m_prev;
            let odd_k = 2 * m_prev + 1;
            let face = &local[f].face;
            for off in 0..eff_fc[m_prev] {
                for i in 0..=deg {
                    snap(&mut out[even_k].pts[i * dp1 + (deg - off)], face);
                }
            }
            for off in 0..eff_fc[f] {
                for j in 0..=deg {
                    snap(&mut out[odd_k].pts[(deg - off) * dp1 + j], face);
                }
            }
        }
        out
    };

    let check_star_convex =
        |nets_c: &[HomNet], e: Vec3, w_ctx: &mut Work<'_>| -> Result<bool, FillError> {
            let mut oriented = Vec::with_capacity(m2);
            let mut plane_sides = vec![false; 2 * m2];
            for (k, net) in nets_c.iter().enumerate() {
                if k % 2 == 0 {
                    oriented.push(net.clone());
                } else {
                    let mut pts = vec![[0.0; 4]; per_quad];
                    for i in 0..=deg {
                        for j in 0..=deg {
                            pts[j * dp1 + i] = net.pts[i * dp1 + j];
                        }
                    }
                    oriented.push(HomNet {
                        p: deg,
                        q: deg,
                        pts,
                    });
                }
                plane_sides[2 * k + 1] = true;
            }
            let ok = certify::certified_convex(&oriented, &plane_sides, e, w_ctx)?;
            Ok(ok)
        };

    let mut x_xyz: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for c in 0..3 {
        let wc = &w_sol[c * k_null..(c + 1) * k_null];
        let dz = back_sub(&r_tri, k_null, wc);
        let mut xc = o_xyz[c].clone();
        for (k, dir) in u_basis.iter().enumerate() {
            let zc = z_star[c][k] + dz[k];
            for (xi, &di) in xc.iter_mut().zip(dir) {
                *xi += di * zc;
            }
        }
        x_xyz[c] = xc;
    }

    // 7. Reconstruct the 2n homogeneous Bézier nets.
    let mut nets: Vec<HomNet> = Vec::with_capacity(m2);
    for k in 0..m2 {
        let mut pts = Vec::with_capacity(per_quad);
        for i in 0..=deg {
            for j in 0..=deg {
                let idx = q_idx(k, i, j);
                if let Some(v) = var_of[idx] {
                    pts.push([x_xyz[0][v], x_xyz[1][v], x_xyz[2][v], weights[idx]]);
                } else {
                    pts.push(fixed_pts[idx]);
                }
            }
        }
        nets.push(HomNet {
            p: deg,
            q: deg,
            pts,
        });
    }

    // Verify face-plane residuals (before snapping) on local coordinates.
    for f in 0..n {
        let m_prev = (f + n - 1) % n;
        let even_k = 2 * m_prev;
        let odd_k = 2 * m_prev + 1;
        let face = &at(&local, f)?.face;
        for off in 0..eff_fc[m_prev] {
            for i in 0..=deg {
                let h = &mut nets[even_k].pts[i * dp1 + (deg - off)];
                if offset(h, face).abs() > tol_local * h[3].abs().max(1.0) {
                    return Err(refuse(PlanarFillRefusal::NoInteriorMap));
                }
                snap(h, face);
            }
        }
        for off in 0..eff_fc[f] {
            for j in 0..=deg {
                let h = &mut nets[odd_k].pts[(deg - off) * dp1 + j];
                if offset(h, face).abs() > tol_local * h[3].abs().max(1.0) {
                    return Err(refuse(PlanarFillRefusal::NoInteriorMap));
                }
                snap(h, face);
            }
        }
    }

    // 8. Check 3D non-folding (and convexity certificate on one-convexity corners).
    if !saddle::star_faces_one_way(&local, &nets, work)? {
        return Err(refuse(PlanarFillRefusal::MayFold));
    }
    let mut shaped = if check_convex {
        match certify::axis(&local) {
            Some(e) => check_star_convex(&nets, e, work)?,
            None => true,
        }
    } else {
        true
    };

    // Shared ker(B)-projected linear inequality builder (`sum_j c_j * Q_j . dir >= rhs`
    // in homogeneous coordinates) + dual-QP solver, used by both the one-convexity
    // curvature-certification QP and the mixed-convexity same-side face-clearance QP.
    let w_orig = w_sol.clone();
    let push_q_row = |terms: &[(usize, f64)],
                      dir: Vec3,
                      rhs_v: f64,
                      p_c: &mut Vec<Vec<f64>>,
                      d_vec: &mut Vec<f64>| {
        let d_arr = dir.to_array();
        let mut crow = vec![0.0_f64; n_w];
        let mut base = 0.0_f64;
        for &(idx, coef) in terms {
            if coef.abs() <= 1.0e-15 {
                continue;
            }
            if let Some(v) = var_of[idx] {
                let rt_u = &rt_u_of[v * k_null..(v + 1) * k_null];
                for c in 0..3 {
                    let dc = d_arr[c] * coef;
                    if dc == 0.0 {
                        continue;
                    }
                    base += dc * val_star_of[c][v];
                    let dst = &mut crow[c * k_null..(c + 1) * k_null];
                    for (slot, &rv) in dst.iter_mut().zip(rt_u) {
                        *slot += dc * rv;
                    }
                }
            } else {
                for c in 0..3 {
                    base += d_arr[c] * coef * fixed_pts[idx][c];
                }
            }
        }
        let cw0: f64 = crow.iter().zip(&w_orig).map(|(a, x)| a * x).sum();
        let mut p = crow;
        for qb in &q_b {
            let dot: f64 = p.iter().zip(qb).map(|(a, q)| a * q).sum();
            for (pi, &qi) in p.iter_mut().zip(qb) {
                *pi -= dot * qi;
            }
        }
        let pnorm: f64 = p.iter().map(|v| v * v).sum::<f64>().sqrt();
        if pnorm > 1.0e-12 {
            p_c.push(p);
            d_vec.push(rhs_v - base - cw0);
        }
    };

    let solve_ker_b_qp = |p_c: &[Vec<f64>], d_vec: &[f64]| -> Option<Vec<f64>> {
        let m_ineq = p_c.len();
        if m_ineq == 0 {
            return None;
        }
        let mut g_mat = vec![0.0_f64; m_ineq * m_ineq];
        let mut tr = 0.0_f64;
        for ii in 0..m_ineq {
            for jj in ii..m_ineq {
                let dot: f64 = p_c[ii].iter().zip(&p_c[jj]).map(|(a, b)| a * b).sum();
                g_mat[ii * m_ineq + jj] = dot;
                g_mat[jj * m_ineq + ii] = dot;
            }
            tr += g_mat[ii * m_ineq + ii];
        }
        let ridge = 1.0e-10 * (tr / m_ineq as f64).max(1.0);
        for ii in 0..m_ineq {
            g_mat[ii * m_ineq + ii] += ridge;
        }
        let g_qp = Matrix::from_row_major(m_ineq, m_ineq, g_mat).ok()?;
        let g_lin: Vec<f64> = d_vec.iter().map(|&v| -v).collect();
        let mut eye = vec![0.0_f64; m_ineq * m_ineq];
        for ii in 0..m_ineq {
            eye[ii * m_ineq + ii] = 1.0;
        }
        let eye_m = Matrix::from_row_major(m_ineq, m_ineq, eye).ok()?;
        let zero_rhs = vec![0.0_f64; m_ineq];
        let rows = DenseRows::new(&eye_m, &zero_rhs)?;
        let res = dual_qp(&g_qp, &g_lin, &rows, 1.0e-11).ok()?;
        let QpOutcome::Solved(lam) = res.outcome else {
            return None;
        };
        let mut w_try = w_orig.clone();
        for (li, p) in lam.iter().zip(p_c) {
            if *li != 0.0 {
                for (wi, &pi) in w_try.iter_mut().zip(p) {
                    *wi += li * pi;
                }
            }
        }
        Some(w_try)
    };

    // Mixed-convexity corners: if an asymmetric radius ratio causes the unconstrained MVS
    // surface to dip slightly past a same-convexity floor/ceiling face (e.g. a base plane
    // shared by two concave rounds of unequal radius), project the minimum-energy correction
    // onto ker(B) via the dual QP so spoke C2 and face/round G2 stay exact.
    let mut cleared_local = false;
    if !check_convex {
        if saddle::star_clear_of_faces(&local, &nets, vertex_local, tol_local, work)? {
            cleared_local = true;
        } else {
            let conv_sides = local
                .iter()
                .enumerate()
                .map(|(m, s)| Ok(s.face.distance(nets[2 * m].first(1.0, 0.0)?.0) < 0.0))
                .collect::<Result<Vec<bool>, FillError>>()?;
            let mut same_faces: Vec<(usize, Vec3, f64)> = Vec::new();
            for f in 0..n {
                let before = conv_sides[(f + n - 1) % n];
                let after = conv_sides[f];
                if before == after {
                    let d_in = local[f].face.normal * if after { -1.0 } else { 1.0 };
                    let f_off = (local[f].face.point - Point3::ORIGIN).dot(d_in);
                    same_faces.push((f, d_in, f_off));
                }
            }
            if !same_faces.is_empty() {
                const MIX_GRID: usize = 16;
                let b_mix: Vec<Vec<f64>> = (0..=MIX_GRID)
                    .map(|t| bern_val(deg, t as f64 / MIX_GRID as f64))
                    .collect();
                let margin = (4.0 * tol_local).max(1.0e-5);
                let mut p_c: Vec<Vec<f64>> = Vec::new();
                let mut d_vec: Vec<f64> = Vec::new();
                let mut nr_added = vec![false; non_recoil_rows.len()];
                let mut cur_w = w_orig.clone();
                let mut cur_nets = nets.clone();
                for _round in 0..8 {
                    let mut round_cands: Vec<(f64, Vec<(usize, f64)>, Vec3, f64)> = Vec::new();
                    for &(_f, d_in, f_off) in &same_faces {
                        for (k, net) in cur_nets.iter().enumerate() {
                            for bu in &b_mix {
                                for bv in &b_mix {
                                    let mut h = [0.0_f64; 4];
                                    for i in 0..=deg {
                                        let bi = bu[i];
                                        for j in 0..=deg {
                                            let a = bi * bv[j];
                                            let pt = net.pts[i * dp1 + j];
                                            for c in 0..4 {
                                                h[c] += a * pt[c];
                                            }
                                        }
                                    }
                                    let w0 = h[3];
                                    if w0 < 1.0e-6 {
                                        continue;
                                    }
                                    let dist = Vec3::new(h[0] / w0, h[1] / w0, h[2] / w0).dot(d_in)
                                        - f_off;
                                    if dist < 0.0 {
                                        let inv_w = 1.0 / w0;
                                        let mut terms = Vec::with_capacity(per_quad);
                                        for i in 0..=deg {
                                            for j in 0..=deg {
                                                let a = bu[i] * bv[j] * inv_w;
                                                if a > 1.0e-12 {
                                                    terms.push((q_idx(k, i, j), a));
                                                }
                                            }
                                        }
                                        round_cands.push((dist, terms, d_in, f_off + margin));
                                    }
                                }
                            }
                            for i in 0..=deg {
                                for j in 0..=deg {
                                    let idx = q_idx(k, i, j);
                                    if var_of[idx].is_none() {
                                        continue;
                                    }
                                    let pt = net.pts[i * dp1 + j];
                                    let w0 = pt[3];
                                    if w0 < 1.0e-6 {
                                        continue;
                                    }
                                    let dist = Vec3::new(pt[0] / w0, pt[1] / w0, pt[2] / w0)
                                        .dot(d_in)
                                        - f_off;
                                    if dist < -0.5 * tol_local {
                                        round_cands.push((
                                            dist,
                                            vec![(idx, 1.0 / w0)],
                                            d_in,
                                            f_off + margin,
                                        ));
                                    }
                                }
                            }
                        }
                    }
                    // Include any non-recoil rows violated by the current iterate so the
                    // face-clearance QP preserves non-recoil jointly rather than overwriting it.
                    let mut nr_new = 0usize;
                    let mut nr_violated: Vec<(f64, usize)> = Vec::new();
                    for (idx, (row, _p, b)) in non_recoil_rows.iter().enumerate() {
                        if nr_added[idx] {
                            continue;
                        }
                        let val: f64 = row.iter().zip(&cur_w).map(|(a, x)| a * x).sum();
                        if val < *b - NON_RECOIL_TOL {
                            nr_violated.push((val - *b, idx));
                        }
                    }
                    nr_violated.sort_by(|a, b| a.0.total_cmp(&b.0));
                    for (_, idx) in nr_violated.into_iter().take(24) {
                        let (row, p, b) = &non_recoil_rows[idx];
                        let pnorm: f64 = p.iter().map(|v| v * v).sum::<f64>().sqrt();
                        if pnorm > 1.0e-12 {
                            let cw0: f64 = row.iter().zip(&w_orig).map(|(a, x)| a * x).sum();
                            p_c.push(p.clone());
                            d_vec.push(*b - cw0);
                            nr_added[idx] = true;
                            nr_new += 1;
                        }
                    }
                    if round_cands.is_empty() && nr_new == 0 {
                        break;
                    }
                    round_cands.sort_by(|a, b| a.0.total_cmp(&b.0));
                    let before_len = p_c.len();
                    for (_dist, terms, d_in, rhs) in round_cands.into_iter().take(24) {
                        if p_c.len() >= 160 + nr_added.iter().filter(|&&f| f).count() {
                            break;
                        }
                        push_q_row(&terms, d_in, rhs, &mut p_c, &mut d_vec);
                    }
                    if p_c.len() == before_len && nr_new == 0 {
                        break;
                    }
                    let Some(w_try) = solve_ker_b_qp(&p_c, &d_vec) else {
                        break;
                    };
                    let nets_try = build_nets_from_w(&w_try);
                    if !saddle::star_faces_one_way(&local, &nets_try, work)? {
                        break;
                    }
                    cur_w = w_try;
                    cur_nets = nets_try;
                    // Only accept when all grid samples, the full face-clearance certificate,
                    // AND every non-recoil constraint are simultaneously satisfied.
                    let nr_ok = non_recoil_rows.iter().all(|(row, _p, b)| {
                        row.iter().zip(&cur_w).map(|(a, x)| a * x).sum::<f64>()
                            >= *b - NON_RECOIL_TOL
                    });
                    if !nr_ok {
                        continue;
                    }
                    let grid_clear = same_faces.iter().all(|&(_f, d_in, f_off)| {
                        cur_nets.iter().all(|net| {
                            b_mix.iter().all(|bu| {
                                b_mix.iter().all(|bv| {
                                    let mut h = [0.0_f64; 4];
                                    for i in 0..=deg {
                                        let bi = bu[i];
                                        for j in 0..=deg {
                                            let a = bi * bv[j];
                                            let pt = net.pts[i * dp1 + j];
                                            for c in 0..4 {
                                                h[c] += a * pt[c];
                                            }
                                        }
                                    }
                                    h[3] < 1.0e-6
                                        || Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
                                            .dot(d_in)
                                            >= f_off - tol_local
                                })
                            })
                        })
                    });
                    if grid_clear
                        && saddle::star_clear_of_faces(
                            &local,
                            &cur_nets,
                            vertex_local,
                            tol_local,
                            work,
                        )?
                    {
                        w_sol = cur_w;
                        nets = cur_nets;
                        cleared_local = true;
                        break;
                    }
                }
            }
        }
    }

    if check_convex
        && !shaped
        && face_cols >= 3
        && let Some(e_axis) = certify::axis(&local)
    {
        // First run a single-shot exact ker(B)-projected dual QP using the exact rational
        // second fundamental form II(k, u, v) along each failing principal curvature direction
        // (plus `d_in >= 1e-4` along `off_row` so `n >= 0` holds up to v = 1), iterating active-set
        // rounds symmetrically across all 2n quads until `certify::certified_convex` proves K >= 0.
        let conv_flags = side_convexities(&local);
        let f_dists: Vec<(Vec3, f64)> = (0..n)
            .map(|f| {
                let d_sign = if conv_flags[f].unwrap_or(true) {
                    -1.0
                } else {
                    1.0
                };
                let d_in = local[f].face.normal * d_sign;
                (d_in, (local[f].face.point - Point3::ORIGIN).dot(d_in))
            })
            .collect();

        const GRID_COARSE: usize = 12;
        const GRID_REFINE: usize = 16;
        const GRID_FINE: usize = 32;
        let base_grid = if refine_qp { GRID_REFINE } else { GRID_COARSE };
        let max_rounds = if refine_qp { 24usize } else { 10usize };
        let min_t_plane = if refine_qp { 0.02 } else { 0.06 };
        let max_ineq = if refine_qp { 320usize } else { 260usize };
        let build_bgrid = |g: usize| -> Vec<(f64, Vec<f64>, Vec<f64>, Vec<f64>)> {
            (0..=g)
                .map(|t| {
                    let s = (t as f64) / (g as f64);
                    (
                        s,
                        bern_val(deg, s),
                        bern_deriv(deg, s, 1),
                        bern_deriv(deg, s, 2),
                    )
                })
                .collect()
        };
        let b_grid = build_bgrid(base_grid);
        let b_fine = if refine_qp {
            build_bgrid(GRID_FINE)
        } else {
            Vec::new()
        };

        // Accumulate permanent `d_in(i_0, off_row) >= 2e-4` guards + active principal-curvature rows.
        // Deduplicate by slot `(k, iu, iv)` so repeated rounds tighten the RHS instead of
        // duplicating near-collinear rows in the Gram matrix (preserving exact symmetry to <1e-13).
        let slot_dim = if refine_qp { GRID_FINE } else { base_grid };
        let mut p_c: Vec<Vec<f64>> = Vec::new();
        let mut d_vec: Vec<f64> = Vec::new();
        let mut slot_of: Vec<Option<usize>> = vec![None; m2 * (slot_dim + 1) * (slot_dim + 1)];
        let g_slot =
            |k: usize, iu: usize, iv: usize| (k * (slot_dim + 1) + iu) * (slot_dim + 1) + iv;
        for f in 0..n {
            let m_prev = (f + n - 1) % n;
            let (d_in, f_off) = f_dists[f];
            let i0_e = q_idx(2 * m_prev, 0, deg - eff_fc[m_prev]);
            let i0_o = q_idx(2 * m_prev + 1, deg - eff_fc[f], 0);
            for idx in [i0_e, i0_o] {
                push_q_row(
                    &[(idx, 1.0 / weights[idx])],
                    d_in,
                    f_off + 2.0e-4,
                    &mut p_c,
                    &mut d_vec,
                );
            }
        }
        let mut best_try: Option<Vec<HomNet>> = None;
        let mut cur_nets = nets.clone();
        let margin_k = 0.005_f64;
        let mut use_fine = false;

        for round in 0..max_rounds {
            let mut added = 0usize;
            let mut worst_k = f64::INFINITY;
            let (active_g, active_b, stride): (usize, &[_], usize) = if use_fine {
                (GRID_FINE, &b_fine, 1)
            } else {
                (base_grid, &b_grid, slot_dim / base_grid)
            };
            // Collect violating (score, slot, terms, n_in, target) symmetrically per quad.
            let mut round_cands: Vec<(f64, usize, Vec<(usize, f64)>, Vec3, f64)> = Vec::new();
            for k in 0..m2 {
                let is_even = k % 2 == 0;
                let mut quad_cands: Vec<(f64, usize, Vec<(usize, f64)>, Vec3, f64)> = Vec::new();
                for iu in 0..active_g {
                    let (_u, bu0, bu1, bu2) = &active_b[iu];
                    for iv in 0..active_g {
                        let (_v, bv0, bv1, bv2) = &active_b[iv];
                        let t_plane = if is_even { 1.0 - *_v } else { 1.0 - *_u };
                        if t_plane < min_t_plane {
                            continue;
                        }
                        let (mut h00, mut hu, mut hv) = ([0.0; 4], [0.0; 4], [0.0; 4]);
                        let (mut huu, mut huv, mut hvv) = ([0.0; 4], [0.0; 4], [0.0; 4]);
                        for i in 0..=deg {
                            for j in 0..=deg {
                                let p = cur_nets[k].pts[i * dp1 + j];
                                let a00 = bu0[i] * bv0[j];
                                let au = bu1[i] * bv0[j];
                                let av = bu0[i] * bv1[j];
                                let auu = bu2[i] * bv0[j];
                                let auv = bu1[i] * bv1[j];
                                let avv = bu0[i] * bv2[j];
                                for c in 0..4 {
                                    h00[c] += a00 * p[c];
                                    hu[c] += au * p[c];
                                    hv[c] += av * p[c];
                                    huu[c] += auu * p[c];
                                    huv[c] += auv * p[c];
                                    hvv[c] += avv * p[c];
                                }
                            }
                        }
                        let w00 = h00[3];
                        if w00 < 1.0e-6 {
                            continue;
                        }
                        let inv_w = 1.0 / w00;
                        let p00 = Vec3::new(h00[0] * inv_w, h00[1] * inv_w, h00[2] * inv_w);
                        let pu = (Vec3::new(hu[0], hu[1], hu[2]) - p00 * hu[3]) * inv_w;
                        let pv = (Vec3::new(hv[0], hv[1], hv[2]) - p00 * hv[3]) * inv_w;
                        let puu =
                            (Vec3::new(huu[0], huu[1], huu[2]) - pu * (2.0 * hu[3]) - p00 * huu[3])
                                * inv_w;
                        let puv = (Vec3::new(huv[0], huv[1], huv[2])
                            - pu * hv[3]
                            - pv * hu[3]
                            - p00 * huv[3])
                            * inv_w;
                        let pvv =
                            (Vec3::new(hvv[0], hvv[1], hvv[2]) - pv * (2.0 * hv[3]) - p00 * hvv[3])
                                * inv_w;
                        let n_raw = pu.cross(pv);
                        let nl = n_raw.length();
                        if nl < 1.0e-8 {
                            continue;
                        }
                        let n_in = if n_raw.dot(e_axis) >= 0.0 {
                            n_raw / nl
                        } else {
                            -(n_raw / nl)
                        };
                        let e1 = pu.dot(pu);
                        let f1 = pu.dot(pv);
                        let g1 = pv.dot(pv);
                        let det_i = e1 * g1 - f1 * f1;
                        if det_i < 1.0e-12 {
                            continue;
                        }
                        let l2 = puu.dot(n_in);
                        let m2c = puv.dot(n_in);
                        let n2 = pvv.dot(n_in);
                        let hm = (e1 * n2 - 2.0 * f1 * m2c + g1 * l2) / (2.0 * det_i);
                        let kg = (l2 * n2 - m2c * m2c) / det_i;
                        let k_min = hm - (hm * hm - kg).max(0.0).sqrt();
                        if k_min < worst_k {
                            worst_k = k_min;
                        }
                        let target =
                            margin_k * t_plane * t_plane * (1.0 + 0.25 * round.min(12) as f64);
                        if k_min < target {
                            let (a11, a12, a22) =
                                (l2 - k_min * e1, m2c - k_min * f1, n2 - k_min * g1);
                            let (v0, v1) = if a11.abs() + a12.abs() >= a12.abs() + a22.abs() {
                                (-a12, a11)
                            } else {
                                (a22, -a12)
                            };
                            let vn = (e1 * v0 * v0 + 2.0 * f1 * v0 * v1 + g1 * v1 * v1)
                                .max(0.0)
                                .sqrt();
                            let (au, av) = if vn > 1.0e-12 {
                                (v0 / vn, v1 / vn)
                            } else {
                                (1.0 / e1.max(1.0e-12).sqrt(), 0.0)
                            };
                            let inv_w2 = inv_w * inv_w;
                            let inv_w3 = inv_w2 * inv_w;
                            let c_uu = au * au * inv_w;
                            let c_uv = 2.0 * au * av * inv_w;
                            let c_vv = av * av * inv_w;
                            let c_u = -(2.0 * au * au * hu[3] + 2.0 * au * av * hv[3]) * inv_w2;
                            let c_v = -(2.0 * av * av * hv[3] + 2.0 * au * av * hu[3]) * inv_w2;
                            let c_0 = (au * au * (2.0 * hu[3] * hu[3] - w00 * huu[3])
                                + 2.0 * au * av * (2.0 * hu[3] * hv[3] - w00 * huv[3])
                                + av * av * (2.0 * hv[3] * hv[3] - w00 * hvv[3]))
                                * inv_w3;
                            let mut terms = Vec::with_capacity(per_quad);
                            for i in 0..=deg {
                                for j in 0..=deg {
                                    let coef = c_uu * bu2[i] * bv0[j]
                                        + c_uv * bu1[i] * bv1[j]
                                        + c_vv * bu0[i] * bv2[j]
                                        + c_u * bu1[i] * bv0[j]
                                        + c_v * bu0[i] * bv1[j]
                                        + c_0 * bu0[i] * bv0[j];
                                    if coef.abs() > 1.0e-14 {
                                        terms.push((q_idx(k, i, j), coef));
                                    }
                                }
                            }
                            quad_cands.push((
                                k_min - target,
                                g_slot(k, iu * stride, iv * stride),
                                terms,
                                n_in,
                                target,
                            ));
                        }
                    }
                }
                quad_cands.sort_by(|a, b| a.0.total_cmp(&b.0));
                if let Some(cutoff) = quad_cands
                    .get(3)
                    .map(|c| c.0)
                    .or_else(|| quad_cands.last().map(|c| c.0))
                {
                    let lim = cutoff + 1.0e-7;
                    for c in quad_cands.into_iter().filter(|c| c.0 <= lim).take(8) {
                        round_cands.push(c);
                    }
                }
            }
            if refine_qp && !use_fine && worst_k >= -5.0e-5 {
                use_fine = true;
            }
            let new_count = round_cands
                .iter()
                .filter(|c| slot_of[c.1].is_none())
                .count();
            // Never truncate mid-round across quads: preserve exact rotational/mirror symmetry.
            if p_c.len() + new_count > max_ineq {
                break;
            }
            for (_, slot, terms, n_in, target) in round_cands {
                if let Some(row_i) = slot_of[slot] {
                    // Replace existing constraint at this (k, iu, iv) with the updated direction/target.
                    let prev_len = p_c.len();
                    push_q_row(&terms, n_in, target, &mut p_c, &mut d_vec);
                    if p_c.len() > prev_len
                        && let (Some(new_p), Some(new_d)) = (p_c.pop(), d_vec.pop())
                    {
                        p_c[row_i] = new_p;
                        d_vec[row_i] = new_d;
                        added += 1;
                    }
                } else {
                    let prev_len = p_c.len();
                    push_q_row(&terms, n_in, target, &mut p_c, &mut d_vec);
                    if p_c.len() > prev_len {
                        slot_of[slot] = Some(prev_len);
                        added += 1;
                    }
                }
            }
            if p_c.is_empty() || (round > 0 && added == 0) {
                break;
            }
            if let Some(w_try) = solve_ker_b_qp(&p_c, &d_vec) {
                let nets_try = build_nets_from_w(&w_try);
                if saddle::star_faces_one_way(&local, &nets_try, work)? {
                    let ok = check_star_convex(&nets_try, e_axis, work)?;
                    cur_nets = nets_try;
                    if ok {
                        nets = cur_nets;
                        shaped = true;
                        break;
                    }
                    best_try = Some(cur_nets.clone());
                } else {
                    break;
                }
            } else {
                break;
            }
        }
        if !shaped && let Some(bt) = best_try {
            nets = bt;
        }
    }

    // Final safety guard: every returned mixed-convexity radial star net must satisfy
    // all of its non-recoil constraints.
    if !check_convex
        && non_recoil_rows.iter().any(|(row, _p, b)| {
            row.iter().zip(&w_sol).map(|(a, x)| a * x).sum::<f64>() < *b - NON_RECOIL_TOL
        })
    {
        return Err(refuse(PlanarFillRefusal::MayFold));
    }

    // 9. Scale & shift back to world coordinates and snap plane-contact CPs to machine precision.
    for net in &mut nets {
        for h in &mut net.pts {
            h[0] = h[0] * scale_w + h[3] * origin_w.x;
            h[1] = h[1] * scale_w + h[3] * origin_w.y;
            h[2] = h[2] * scale_w + h[3] * origin_w.z;
        }
    }
    for f in 0..n {
        let m_prev = (f + n - 1) % n;
        let even_k = 2 * m_prev;
        let odd_k = 2 * m_prev + 1;
        let face = &at(sides, f)?.face;
        for off in 0..eff_fc[m_prev] {
            for i in 0..=deg {
                let h = &mut nets[even_k].pts[i * dp1 + (deg - off)];
                snap(h, face);
            }
        }
        for off in 0..eff_fc[f] {
            for j in 0..=deg {
                let h = &mut nets[odd_k].pts[(deg - off) * dp1 + j];
                snap(h, face);
            }
        }
    }

    let surfaces: Vec<_> = nets.iter().map(HomNet::surface).collect::<Result<_, _>>()?;
    if surfaces.iter().any(scx_surface::net_turns_back) {
        return Err(refuse(PlanarFillRefusal::NetTurnsBack));
    }
    if !cleared_local && !saddle::star_clear_of_faces(sides, &nets, vertex, tolerance, work)? {
        return Err(refuse(PlanarFillRefusal::ReachesFace));
    }

    Ok(PlanarFill {
        nets,
        surfaces,
        degree: deg,
        shaped,
        topology: FillTopology::RadialStar,
    })
}
