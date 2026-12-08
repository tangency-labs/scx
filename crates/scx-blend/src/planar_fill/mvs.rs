// Written for solidcorex. Apache-2.0.
//! 3D variational Minimum-Variation Surface (MVS) order-2 (G2) corner fill for planar corners of
//! arbitrary convexity (all-convex, all-concave, or mixed).
//!
//! Unlike a scalar height-field graph over a single projection axis, this solves a vector-valued
//! polynomial map `F: R^2 -> R^3` of degree 6 over the canonical regular n-gon together with `n`
//! rational setback patches (`W(u, v) = w_m(v)` constant in `u`, eliminating rational weight-jump
//! shear). On every adjacent face, the boundary is pinned to the unique minimum-bending-energy
//! symmetric quintic spring curve (`alpha = 5/16`), which is strictly convex inside `triangle(Pa, X, Pb)`
//! with zero face hooks. The interior 3D control points minimize the scale-invariant third-derivative
//! Minimum-Variation Surface energy (`|S_uuu|^2 + 3|S_uuv|^2 + 3|S_uvv|^2 + |S_vvv|^2`), solved
//! directly via QR (`affine_solutions` + `triangular_factor` + `least_squares`), preserving exact
//! corner symmetries and eliminating S-curve oscillations in the setback bands.

use scx_algo::bernstein::Bernstein2;
use scx_num::dense::{AffineSolutions, affine_solutions, least_squares, triangular_factor};
use scx_num::fmath;
use scx_num::matrix::Matrix;
use scx_num::vector3d::{Point3, Vec3, sqrt};

use super::{
    FacePlane, FillSide, HomNet, PlanarFill, PlanarFillRefusal, Work, algebra, certify, line,
    monomials, powers, product, raised, saddle,
};
use crate::fill::{FillError, defect};

/// Degree of the setback patches along `u` (`2 k + 1` for order `k = 2`).
const ACROSS_G2: usize = 5;
/// Degree of the 3D central polynomial map `F: R^2 -> R^3`.
const MVS_DEGREE: usize = 6;
/// Minimum-bending-energy symmetric quintic spring curve parameter (`5/16`) for one-convexity corners.
const ALPHA_ONE_CONVEXITY: f64 = 5.0 / 16.0;
/// Symmetric quintic spring curve parameter (`1/2`, inner control points at rail crossing `X`)
/// for mixed-convexity corners.
const ALPHA_MIXED: f64 = 0.5;
/// Columns per side constrained to lie on each adjacent face plane (G2 contact).
const FACE_COLS: usize = 3;

/// 5-point Gauss-Legendre rule on `[0, 1]`.
const GAUSS5: [(f64, f64); 5] = [
    (0.046_910_077_030_668_004, 0.118_463_442_528_094_54),
    (0.230_765_344_947_158_45, 0.239_314_335_249_683_24),
    (0.5, 0.284_444_444_444_444_44),
    (0.769_234_655_052_841_5, 0.239_314_335_249_683_24),
    (0.953_089_922_969_332, 0.118_463_442_528_094_54),
];

type P2 = [f64; 2];

fn refuse(why: PlanarFillRefusal) -> FillError {
    FillError::Planar(why)
}

fn offset(h: &[f64; 4], face: &FacePlane) -> f64 {
    let p = Point3::ORIGIN + (face.point - Point3::ORIGIN);
    let d = Vec3::new(h[0] - h[3] * p.x, h[1] - h[3] * p.y, h[2] - h[3] * p.z);
    d.dot(face.normal)
}

fn snap(h: &mut [f64; 4], face: &FacePlane) {
    let g = offset(h, face);
    h[0] -= g * face.normal.x;
    h[1] -= g * face.normal.y;
    h[2] -= g * face.normal.z;
}

fn binom(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.0;
    }
    let mut c = 1.0_f64;
    for i in 1..=k {
        c = c * (n - k + i) as f64 / i as f64;
    }
    c
}

fn bern_val(deg: usize, t: f64) -> Vec<f64> {
    let s = 1.0 - t;
    (0..=deg)
        .map(|i| binom(deg, i) * fmath::powi(t, i as i32) * fmath::powi(s, (deg - i) as i32))
        .collect()
}

fn bern_d1(deg: usize, t: f64) -> Vec<f64> {
    let mut out = vec![0.0; deg + 1];
    if deg == 0 {
        return out;
    }
    let b = bern_val(deg - 1, t);
    let df = deg as f64;
    for (i, &bi) in b.iter().enumerate() {
        out[i] -= df * bi;
        out[i + 1] += df * bi;
    }
    out
}

fn bern_d2(deg: usize, t: f64) -> Vec<f64> {
    let mut out = vec![0.0; deg + 1];
    if deg < 2 {
        return out;
    }
    let b = bern_val(deg - 2, t);
    let c = (deg * (deg - 1)) as f64;
    for (i, &bi) in b.iter().enumerate() {
        out[i] += c * bi;
        out[i + 1] -= 2.0 * c * bi;
        out[i + 2] += c * bi;
    }
    out
}

fn bern_d3(deg: usize, t: f64) -> Vec<f64> {
    let mut out = vec![0.0; deg + 1];
    if deg < 3 {
        return out;
    }
    let b = bern_val(deg - 3, t);
    let c = (deg * (deg - 1) * (deg - 2)) as f64;
    for (i, &bi) in b.iter().enumerate() {
        out[i] -= c * bi;
        out[i + 1] += 3.0 * c * bi;
        out[i + 2] -= 3.0 * c * bi;
        out[i + 3] += c * bi;
    }
    out
}

struct Rail {
    h0: Vec<[f64; 4]>,
    h1: Vec<[f64; 4]>,
    ends: [Point3; 2],
    dirs: [Vec3; 2],
    speeds: [f64; 2],
}

fn build_rail(side: &FillSide, faces: [&FacePlane; 2], tolerance: f64) -> Result<Rail, FillError> {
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
    let mut ends = [Point3::ORIGIN; 2];
    let mut dirs = [Vec3::ZERO; 2];
    let mut speeds = [0.0; 2];
    for (k, face) in faces.into_iter().enumerate() {
        for c in 0..FACE_COLS {
            let col = if k == 0 { c } else { q - c };
            let w0 = h0.get(col).ok_or(defect("a section's end"))?[3];
            for h in [&mut h0, &mut h1] {
                let h = h.get_mut(col).ok_or(defect("a section's end"))?;
                if offset(h, face).abs() > tolerance * w0.abs().max(1.0) {
                    return Err(refuse(PlanarFillRefusal::RoundOffFaces));
                }
                snap(h, face);
            }
        }
        let col = if k == 0 { 0 } else { q };
        let (&a, &b) = (
            h0.get(col).ok_or(defect("a section's end"))?,
            h1.get(col).ok_or(defect("a section's end"))?,
        );
        let p = Point3::new(a[0] / a[3], a[1] / a[3], a[2] / a[3]);
        let d = Vec3::new(
            (b[0] - p.x * b[3]) / a[3],
            (b[1] - p.y * b[3]) / a[3],
            (b[2] - p.z * b[3]) / a[3],
        );
        let speed = d.length();
        ends[k] = p;
        dirs[k] = d.normalized().ok_or(defect("a rail's direction"))?.as_vec();
        speeds[k] = speed;
    }
    Ok(Rail {
        h0,
        h1,
        ends,
        dirs,
        speeds,
    })
}

struct Springs {
    b3d: Vec<Vec3>,
    d1_3d: Vec<Vec3>,
    d2_3d: Vec<Vec3>,
    to_x: Vec<[f64; 2]>,
}

fn build_springs(rails: &[Rail], alpha: f64) -> Result<Springs, FillError> {
    let n = rails.len();
    let mut b3d = vec![Vec3::ZERO; n];
    let mut d1_3d = vec![Vec3::ZERO; n];
    let mut d2_3d = vec![Vec3::ZERO; n];
    let mut to_x = vec![[0.0; 2]; n];
    let w_x = 25.0 * alpha / 16.0;
    let c_sig = 5.0 * (6.0 - 7.0 * alpha) / 32.0;
    let c_tau = 15.0 * alpha / 4.0;
    for m in 0..n {
        let mp = (m + n - 1) % n;
        let (ra, rb) = (&rails[m], &rails[mp]);
        let (pa, pb) = (ra.ends[0], rb.ends[1]);
        let (ta, tb) = (ra.dirs[0], rb.dirs[1]);
        let a11 = ta.dot(ta);
        let a12 = -ta.dot(tb);
        let a22 = tb.dot(tb);
        let d = pb - pa;
        let b1 = ta.dot(d);
        let b2 = -tb.dot(d);
        let det = a11 * a22 - a12 * a12;
        if det.abs() <= 1.0e-12 {
            return Err(refuse(PlanarFillRefusal::RailsParallel));
        }
        let s = (b1 * a22 - a12 * b2) / det;
        let t = (a11 * b2 - a12 * b1) / det;
        if !(s > 0.0 && t > 0.0) {
            return Err(refuse(PlanarFillRefusal::RailsCrossBehind));
        }
        let x = ((pa - Point3::ORIGIN) + ta * s + (pb - Point3::ORIGIN) + tb * t) * 0.5;
        let mid = ((pa - Point3::ORIGIN) + (pb - Point3::ORIGIN)) * 0.5;
        b3d[m] = mid * (1.0 - w_x) + x * w_x;
        d1_3d[m] = (pa - pb) * c_sig;
        d2_3d[m] = (mid - x) * c_tau;
        to_x[m][0] = s / ra.speeds[0];
        to_x[mp][1] = t / rb.speeds[1];
    }
    Ok(Springs {
        b3d,
        d1_3d,
        d2_3d,
        to_x,
    })
}

struct SetbackBuild {
    qv: usize,
    w_row: Vec<f64>,
    /// Fixed rows 0..=2 (and weights on rows 3..=5), stored as `(ACROSS_G2 + 1) * (qv + 1)`.
    base: Vec<[f64; 4]>,
    /// For each monomial `j`, its `(ACROSS_G2 + 1) * (qv + 1)` homogeneous contribution (nonzero on rows 3..=5).
    z_mono: Vec<Vec<f64>>,
    /// Physical patch lengths along `u` and `v`.
    lu: f64,
    lv: f64,
}

/// 3D variational Minimum-Variation Surface (MVS) order-2 (G2) fill for a planar corner of
/// arbitrary convexity.
#[allow(clippy::too_many_lines)]
pub(crate) fn mvs_fill_g2(
    sides: &[FillSide],
    tolerance: f64,
    work: &mut Work<'_>,
) -> Result<PlanarFill, FillError> {
    let n = sides.len();
    if n < 3 {
        return Err(defect("a fill of fewer than three rounds"));
    }
    work.unit()?;

    // Shift to a symmetric local origin (mean of all rail endpoints) for numerical conditioning.
    let mut sum_o = Vec3::ZERO;
    let mut count_o = 0.0_f64;
    for s in sides {
        if let (Some(a), Some(b)) = (s.section.first(), s.section.last()) {
            sum_o += Vec3::new(a[0] / a[3], a[1] / a[3], a[2] / a[3]);
            sum_o += Vec3::new(b[0] / b[3], b[1] / b[3], b[2] / b[3]);
            count_o += 2.0;
        }
    }
    let o = Point3::ORIGIN + sum_o * (1.0 / count_o.max(1.0));
    let local: Vec<FillSide> = sides
        .iter()
        .map(|s| FillSide {
            section: s
                .section
                .iter()
                .map(|&[x, y, z, w]| [x - w * o.x, y - w * o.y, z - w * o.z, w])
                .collect(),
            toward: s.toward,
            face: FacePlane {
                point: Point3::ORIGIN + (s.face.point - o),
                normal: s.face.normal,
            },
        })
        .collect();

    let rails: Vec<Rail> = local
        .iter()
        .enumerate()
        .map(|(m, side)| build_rail(side, [&local[m].face, &local[(m + 1) % n].face], tolerance))
        .collect::<Result<Vec<_>, _>>()?;
    let alpha = if certify::axis(&local).is_some() {
        ALPHA_ONE_CONVEXITY
    } else {
        ALPHA_MIXED
    };
    let springs = build_springs(&rails, alpha)?;

    // Canonical regular n-gon in R^2 with isometric domain tangent/acceleration fields.
    #[allow(clippy::cast_precision_loss)]
    let verts: Vec<P2> = (0..n)
        .map(|m| {
            let ang = 2.0 * core::f64::consts::PI * (m as f64) / (n as f64);
            [fmath::cos(ang), fmath::sin(ang)]
        })
        .collect();
    let chord_2d = fmath::hypot(verts[1][0] - verts[0][0], verts[1][1] - verts[0][1]);
    let mut sigma: Vec<P2> = Vec::with_capacity(n);
    let mut tau: Vec<P2> = Vec::with_capacity(n);
    for m in 0..n {
        let next = (m + 1) % n;
        let prev = (m + n - 1) % n;
        let c3 = 0.5
            * ((springs.b3d[next] - springs.b3d[m]).length()
                + (springs.b3d[m] - springs.b3d[prev]).length());
        if !(c3 > 1.0e-12) {
            return Err(refuse(PlanarFillRefusal::BasePointsCoincide));
        }
        let scale_2d = chord_2d / c3;
        let dx = verts[next][0] - verts[prev][0];
        let dy = verts[next][1] - verts[prev][1];
        let dlen = fmath::hypot(dx, dy);
        if !(dlen > 1.0e-12) {
            return Err(refuse(PlanarFillRefusal::BasePointsCoincide));
        }
        let s_mag = springs.d1_3d[m].length() * scale_2d;
        let t_mag = springs.d2_3d[m].length() * scale_2d;
        sigma.push([(dx / dlen) * s_mag, (dy / dlen) * s_mag]);
        tau.push([verts[m][0] * t_mag, verts[m][1] * t_mag]);
    }

    let d = MVS_DEGREE;
    let mono: Vec<(usize, usize)> = monomials(d).collect();
    let nm = mono.len();
    let nvars = 3 * nm;

    // Build setback patches and linear constraints (pinned spring curves + G2 face flatness).
    let mut sb_builds: Vec<SetbackBuild> = Vec::with_capacity(n);
    let mut a_rows: Vec<Vec<f64>> = Vec::new();
    let mut b_rows: Vec<f64> = Vec::new();

    for (m, rail) in rails.iter().enumerate() {
        let q = rail.h0.len().saturating_sub(1);
        let qv = (q + d).max(q + 1);
        let w_poly =
            Bernstein2::new(0, q, rail.h0.iter().map(|h| h[3]).collect()).map_err(algebra)?;
        let w_row_b = w_poly.elevate(0, qv).map_err(algebra)?;
        let w_row = w_row_b.coefficients().to_vec();
        let to_x = springs.to_x[m];
        let lam = Bernstein2::new(0, 1, vec![0.5 * alpha * to_x[0], 0.5 * alpha * to_x[1]])
            .map_err(algebra)?;
        let row0 = raised(&rail.h0, qv)?;
        let mut moved = vec![[0.0; 4]; qv + 1];
        for c in 0..4 {
            let part: Vec<f64> = rail.h1.iter().map(|h| h[c]).collect();
            let s1 = Bernstein2::new(0, q, part)
                .and_then(|s| s.mul(&lam))
                .and_then(|s| s.elevate(0, qv))
                .map_err(algebra)?;
            for (slot, &val) in moved.iter_mut().zip(s1.coefficients()) {
                slot[c] = val;
            }
        }
        let row1: Vec<[f64; 4]> = row0
            .iter()
            .zip(&moved)
            .map(|(a, b)| [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]])
            .collect();
        let row2: Vec<[f64; 4]> = row0
            .iter()
            .zip(&moved)
            .map(|(a, b)| {
                [
                    a[0] + 2.0 * b[0],
                    a[1] + 2.0 * b[1],
                    a[2] + 2.0 * b[2],
                    a[3] + 2.0 * b[3],
                ]
            })
            .collect();
        let mut base = Vec::with_capacity((ACROSS_G2 + 1) * (qv + 1));
        base.extend_from_slice(&row0);
        base.extend_from_slice(&row1);
        base.extend_from_slice(&row2);
        for _ in 3..=ACROSS_G2 {
            for &w in &w_row {
                base.push([0.0, 0.0, 0.0, w]);
            }
        }

        let next = (m + 1) % n;
        let (xm, xn) = (verts[m], verts[next]);
        let (d0, d1) = (sigma[m], [-sigma[next][0], -sigma[next][1]]);
        let (t0, t1) = (tau[m], tau[next]);
        let (px, py) = (
            powers(&line([xm[0], xn[0]])?, d)?,
            powers(&line([xm[1], xn[1]])?, d)?,
        );
        let (d1x, d1y) = (line([d0[0], d1[0]])?, line([d0[1], d1[1]])?);
        let (d2x, d2y) = (line([t0[0], t1[0]])?, line([t0[1], t1[1]])?);
        let xx = d1x.mul(&d1x).map_err(algebra)?;
        let xy = d1x.mul(&d1y).map_err(algebra)?;
        let yy = d1y.mul(&d1y).map_err(algebra)?;

        let mut z_mono = Vec::with_capacity(nm);
        #[allow(clippy::cast_precision_loss)]
        for &(a, b) in &mono {
            let (fa, fb) = (a as f64, b as f64);
            let sum_terms =
                |terms: &[(f64, usize, usize, &Bernstein2)]| -> Result<Bernstein2, FillError> {
                    let mut s = Bernstein2::constant(0.0);
                    for &(coef, da, db, along) in terms {
                        if let (Some(aa), Some(bb)) = (a.checked_sub(da), b.checked_sub(db)) {
                            let t = product(&px, &py, aa, bb)?.mul(along).map_err(algebra)?;
                            s = s.add_scaled(&t, coef).map_err(algebra)?;
                        }
                    }
                    s.mul(&w_poly)
                        .and_then(|s| s.elevate(0, qv))
                        .map_err(algebra)
                };
            let v0 = product(&px, &py, a, b)?
                .mul(&w_poly)
                .and_then(|s| s.elevate(0, qv))
                .map_err(algebra)?;
            let v1 = sum_terms(&[(fa, 1, 0, &d1x), (fb, 0, 1, &d1y)])?;
            let v2 = sum_terms(&[
                (fa * (fa - 1.0), 2, 0, &xx),
                (2.0 * fa * fb, 1, 1, &xy),
                (fb * (fb - 1.0), 0, 2, &yy),
                (fa, 1, 0, &d2x),
                (fb, 0, 1, &d2y),
            ])?;
            let mut z = vec![0.0; (ACROSS_G2 + 1) * (qv + 1)];
            for (jj, ((&vv, &dv1), &dv2)) in v0
                .coefficients()
                .iter()
                .zip(v1.coefficients())
                .zip(v2.coefficients())
                .enumerate()
            {
                z[3 * (qv + 1) + jj] = vv + 0.4 * dv1 + 0.05 * dv2;
                z[4 * (qv + 1) + jj] = vv + 0.2 * dv1;
                z[5 * (qv + 1) + jj] = vv;
            }
            z_mono.push(z);
        }

        // 1) Pin the exact 3D spring curve at col 0 of rows 3, 4, 5.
        let w0 = w_row[0];
        let bm = springs.b3d[m];
        let targets = [
            (5usize, bm),
            (4usize, bm + springs.d1_3d[m] * 0.2),
            (
                3usize,
                bm + springs.d1_3d[m] * 0.4 + springs.d2_3d[m] * 0.05,
            ),
        ];
        for (ri, tgt) in targets {
            let idx = ri * (qv + 1);
            let tc = tgt.to_array();
            for c in 0..3 {
                let mut row = vec![0.0; nvars];
                for j in 0..nm {
                    row[c * nm + j] = z_mono[j][idx];
                }
                a_rows.push(row);
                b_rows.push(w0 * tc[c]);
            }
        }

        // 2) Exact G2 face flatness on cols 0..3 (face m) and qv-2..=qv (face next).
        for ri in 3..=ACROSS_G2 {
            for col_off in 0..FACE_COLS {
                for (high, ci) in [(0usize, col_off), (1usize, qv - col_off)] {
                    let face = &local[(m + high) % n].face;
                    let fn_arr = face.normal.to_array();
                    let idx = ri * (qv + 1) + ci;
                    let mut row = vec![0.0; nvars];
                    for c in 0..3 {
                        if fn_arr[c] != 0.0 {
                            for j in 0..nm {
                                row[c * nm + j] = fn_arr[c] * z_mono[j][idx];
                            }
                        }
                    }
                    a_rows.push(row);
                    b_rows.push(w_row[ci] * (face.point - Point3::ORIGIN).dot(face.normal));
                }
            }
        }

        let pa = rail.ends[0] - Point3::ORIGIN;
        let pb = rail.ends[1] - Point3::ORIGIN;
        let lu = (0.5 * ((springs.b3d[m] - pa).length() + (springs.b3d[next] - pb).length()))
            .max(1.0e-6);
        let lv = (0.5 * ((pb - pa).length() + (springs.b3d[next] - springs.b3d[m]).length()))
            .max(1.0e-6);

        sb_builds.push(SetbackBuild {
            qv,
            w_row,
            base,
            z_mono,
            lu,
            lv,
        });
    }

    let size = a_rows
        .iter()
        .flat_map(|r| r.iter())
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let a_flat: Vec<f64> = a_rows.into_iter().flatten().collect();
    let a_constraints = Matrix::from_row_major(b_rows.len(), nvars, a_flat)
        .map_err(|_| defect("the MVS fill's constraint matrix"))?;
    let Some(AffineSolutions { origin, directions }) =
        affine_solutions(&a_constraints, &b_rows, 1.0e-9 * (1.0 + size))
    else {
        return Err(refuse(PlanarFillRefusal::NoInteriorMap));
    };
    if directions.is_empty() {
        return Err(refuse(PlanarFillRefusal::NoInteriorMap));
    }

    // Assemble scale-invariant 3rd-derivative MVS energy rows in the affine subspace.
    let free = directions.len();
    let cols = free + 1;
    let mut e_flat: Vec<f64> = Vec::new();
    let sqrt3 = sqrt(3.0);

    let push_energy_row =
        |e_flat: &mut Vec<f64>, c: usize, coeffs: &[f64], e0_val: f64, mult: f64| {
            let mut dot_o = e0_val;
            for j in 0..nm {
                dot_o += coeffs[j] * origin[c * nm + j];
            }
            for dir in &directions {
                let mut d_val = 0.0;
                for j in 0..nm {
                    d_val += coeffs[j] * dir[c * nm + j];
                }
                e_flat.push(mult * d_val);
            }
            e_flat.push(mult * dot_o);
        };

    // Setback patch MVS energy (physical-length third-derivative seminorm: int |D^3 S|^2 dA).
    for sb in &sb_builds {
        let qv = sb.qv;
        let area_rt = sqrt(sb.lu * sb.lv);
        let w_uuu = area_rt / (sb.lu * sb.lu * sb.lu);
        let w_uuv = sqrt3 * area_rt / (sb.lu * sb.lu * sb.lv);
        let w_uvv = sqrt3 * area_rt / (sb.lu * sb.lv * sb.lv);
        let w_vvv = area_rt / (sb.lv * sb.lv * sb.lv);
        for &(u, wu) in &GAUSS5 {
            let bu = bern_val(ACROSS_G2, u);
            let bu1 = bern_d1(ACROSS_G2, u);
            let bu2 = bern_d2(ACROSS_G2, u);
            let bu3 = bern_d3(ACROSS_G2, u);
            for &(v, wv) in &GAUSS5 {
                let bv = bern_val(qv, v);
                let bv1 = bern_d1(qv, v);
                let bv2 = bern_d2(qv, v);
                let bv3 = bern_d3(qv, v);
                let mut w00 = 0.0;
                let mut w01 = 0.0;
                let mut w02 = 0.0;
                let mut w03 = 0.0;
                for k in 0..=qv {
                    w00 += bv[k] * sb.w_row[k];
                    w01 += bv1[k] * sb.w_row[k];
                    w02 += bv2[k] * sb.w_row[k];
                    w03 += bv3[k] * sb.w_row[k];
                }
                let inv_w = 1.0 / w00;
                let inv_w2 = inv_w * inv_w;
                let inv_w3 = inv_w2 * inv_w;
                let inv_w4 = inv_w2 * inv_w2;
                let s = sqrt(wu * wv);

                // Precompute 1D v-weights for the 4 third-derivative functionals:
                let mut kv0 = vec![0.0; qv + 1];
                let mut kv1 = vec![0.0; qv + 1];
                let mut kv2 = vec![0.0; qv + 1];
                let mut kv3 = vec![0.0; qv + 1];
                for k in 0..=qv {
                    kv0[k] = bv[k] * inv_w;
                    kv1[k] = (bv1[k] * w00 - bv[k] * w01) * inv_w2;
                    kv2[k] = (bv2[k] * w00 * w00 - 2.0 * bv1[k] * w00 * w01
                        + bv[k] * (2.0 * w01 * w01 - w00 * w02))
                        * inv_w3;
                    kv3[k] = (bv3[k] * w00 * w00 * w00 - 3.0 * bv2[k] * w00 * w00 * w01
                        + 3.0 * bv1[k] * w00 * (2.0 * w01 * w01 - w00 * w02)
                        + bv[k]
                            * (-6.0 * w01 * w01 * w01 + 6.0 * w00 * w01 * w02 - w00 * w00 * w03))
                        * inv_w4;
                }
                let ops: [(&[f64], &[f64], f64); 4] = [
                    (&bu3, &kv0, s * w_uuu),
                    (&bu2, &kv1, s * w_uuv),
                    (&bu1, &kv2, s * w_uvv),
                    (&bu, &kv3, s * w_vvv),
                ];
                let mut zv = vec![0.0; nm];
                for (u_op, v_op, mult) in ops {
                    for j in 0..nm {
                        let mut acc = 0.0;
                        let zj = &sb.z_mono[j];
                        for i in 3..=ACROSS_G2 {
                            let ui = u_op[i];
                            if ui == 0.0 {
                                continue;
                            }
                            let row_off = i * (qv + 1);
                            let mut row_acc = 0.0;
                            for k in 0..=qv {
                                row_acc += v_op[k] * zj[row_off + k];
                            }
                            acc += ui * row_acc;
                        }
                        zv[j] = acc;
                    }
                    for c in 0..3 {
                        let mut e0_val = 0.0;
                        for i in 0..3 {
                            let ui = u_op[i];
                            if ui == 0.0 {
                                continue;
                            }
                            let row_off = i * (qv + 1);
                            let mut row_acc = 0.0;
                            for k in 0..=qv {
                                row_acc += v_op[k] * sb.base[row_off + k][c];
                            }
                            e0_val += ui * row_acc;
                        }
                        push_energy_row(&mut e_flat, c, &zv, e0_val, mult);
                    }
                }
            }
        }
    }

    // Central patches MVS energy (rotation-invariant triharmonic seminorm on the regular n-gon).
    #[allow(clippy::cast_precision_loss)]
    let mean_chord: f64 = (0..n)
        .map(|m| (springs.b3d[(m + 1) % n] - springs.b3d[m]).length())
        .sum::<f64>()
        / (n as f64);
    let l_c = (mean_chord / chord_2d).max(1.0e-6);
    let wc_scale = 1.0 / (l_c * l_c);
    for qi in 0..n {
        let vq = verts[qi];
        let vnext = verts[(qi + 1) % n];
        let vprev = verts[(qi + n - 1) % n];
        let mq = [0.5 * (vq[0] + vnext[0]), 0.5 * (vq[1] + vnext[1])];
        let mp = [0.5 * (vq[0] + vprev[0]), 0.5 * (vq[1] + vprev[1])];
        for &(u, wu) in &GAUSS5 {
            for &(v, wv) in &GAUSS5 {
                let x = (1.0 - u) * v * mp[0] + u * (1.0 - v) * mq[0] + u * v * vq[0];
                let y = (1.0 - u) * v * mp[1] + u * (1.0 - v) * mq[1] + u * v * vq[1];
                let xu = (1.0 - v) * mq[0] + v * (vq[0] - mp[0]);
                let yu = (1.0 - v) * mq[1] + v * (vq[1] - mp[1]);
                let xv = (1.0 - u) * mp[0] + u * (vq[0] - mq[0]);
                let yv = (1.0 - u) * mp[1] + u * (vq[1] - mq[1]);
                let jac = (xu * yv - xv * yu).abs();
                let s = sqrt(wu * wv * jac) * wc_scale;
                let mut dxxx = vec![0.0; nm];
                let mut dxxy = vec![0.0; nm];
                let mut dxyy = vec![0.0; nm];
                let mut dyyy = vec![0.0; nm];
                #[allow(clippy::cast_precision_loss)]
                for (j, &(a, b)) in mono.iter().enumerate() {
                    let (fa, fb) = (a as f64, b as f64);
                    if a >= 3 {
                        dxxx[j] = fa
                            * (fa - 1.0)
                            * (fa - 2.0)
                            * fmath::powi(x, (a - 3) as i32)
                            * fmath::powi(y, b as i32);
                    }
                    if a >= 2 && b >= 1 {
                        dxxy[j] = fa
                            * (fa - 1.0)
                            * fb
                            * fmath::powi(x, (a - 2) as i32)
                            * fmath::powi(y, (b - 1) as i32);
                    }
                    if a >= 1 && b >= 2 {
                        dxyy[j] = fa
                            * fb
                            * (fb - 1.0)
                            * fmath::powi(x, (a - 1) as i32)
                            * fmath::powi(y, (b - 2) as i32);
                    }
                    if b >= 3 {
                        dyyy[j] = fb
                            * (fb - 1.0)
                            * (fb - 2.0)
                            * fmath::powi(x, a as i32)
                            * fmath::powi(y, (b - 3) as i32);
                    }
                }
                for (arr, mult) in [
                    (&dxxx, s),
                    (&dxxy, sqrt3 * s),
                    (&dxyy, sqrt3 * s),
                    (&dyyy, s),
                ] {
                    for c in 0..3 {
                        push_energy_row(&mut e_flat, c, arr, 0.0, mult);
                    }
                }
            }
        }
    }

    let a_mat = Matrix::from_row_major(e_flat.len() / cols, cols, e_flat)
        .map_err(|_| defect("the MVS fill's energy matrix"))?;
    let tri = triangular_factor(&a_mat).ok_or(defect("the MVS fill's QR factor"))?;
    let mut m_flat = Vec::new();
    let mut rhs = Vec::new();
    for row in tri.as_slice().chunks(cols) {
        m_flat.extend_from_slice(&row[..free]);
        rhs.push(-row[free]);
    }
    let m_mat = Matrix::from_row_major(rhs.len(), free, m_flat)
        .map_err(|_| defect("the MVS fill's reduced matrix"))?;
    let Some(t_sol) = least_squares(&m_mat, &rhs, 1.0e-12) else {
        return Err(refuse(PlanarFillRefusal::NoInteriorMap));
    };

    let mut x_sol = origin;
    for (dir, &tf) in directions.iter().zip(&t_sol) {
        for (xi, &di) in x_sol.iter_mut().zip(dir) {
            *xi += di * tf;
        }
    }

    // Reconstruct the 2n homogeneous Bézier nets (n setback patches + n central patches).
    let mut nets: Vec<HomNet> = Vec::with_capacity(2 * n);
    for (m, sb) in sb_builds.iter().enumerate() {
        let qv = sb.qv;
        let mut pts = sb.base.clone();
        for c in 0..3 {
            for j in 0..nm {
                let coeff = x_sol[c * nm + j];
                if coeff == 0.0 {
                    continue;
                }
                let zj = &sb.z_mono[j];
                for idx in 3 * (qv + 1)..(ACROSS_G2 + 1) * (qv + 1) {
                    pts[idx][c] += coeff * zj[idx];
                }
            }
        }
        // Verify and snap face-constrained control points onto local face planes.
        for ri in 3..=ACROSS_G2 {
            for col_off in 0..FACE_COLS {
                for (high, ci) in [(0usize, col_off), (1usize, qv - col_off)] {
                    let face = &local[(m + high) % n].face;
                    let idx = ri * (qv + 1) + ci;
                    if offset(&pts[idx], face).abs() > tolerance * pts[idx][3].abs().max(1.0) {
                        return Err(refuse(PlanarFillRefusal::NoInteriorMap));
                    }
                    snap(&mut pts[idx], face);
                }
            }
        }
        nets.push(HomNet {
            p: ACROSS_G2,
            q: qv,
            pts,
        });
    }

    // Central patches q = 0..n: F restricted to bilinear quad (0, mp, mq, vq).
    for qi in 0..n {
        let vq = verts[qi];
        let vnext = verts[(qi + 1) % n];
        let vprev = verts[(qi + n - 1) % n];
        let mq = [0.5 * (vq[0] + vnext[0]), 0.5 * (vq[1] + vnext[1])];
        let mp = [0.5 * (vq[0] + vprev[0]), 0.5 * (vq[1] + vprev[1])];
        let bilinear = |c: [f64; 4]| Bernstein2::new(1, 1, c.to_vec()).map_err(algebra);
        let sx = bilinear([0.0, mp[0], mq[0], vq[0]])?;
        let sy = bilinear([0.0, mp[1], mq[1], vq[1]])?;
        let (px, py) = (powers(&sx, d)?, powers(&sy, d)?);
        let mut pts = vec![[0.0, 0.0, 0.0, 1.0]; (d + 1) * (d + 1)];
        for (j, &(a, b)) in mono.iter().enumerate() {
            let z = product(&px, &py, a, b)?.elevate(d, d).map_err(algebra)?;
            for c in 0..3 {
                let coeff = x_sol[c * nm + j];
                if coeff == 0.0 {
                    continue;
                }
                for (slot, &zv) in pts.iter_mut().zip(z.coefficients()) {
                    slot[c] += coeff * zv;
                }
            }
        }
        nets.push(HomNet { p: d, q: d, pts });
    }

    // Check 3D non-folding (and convexity certificate when all rounds share one convexity).
    if !saddle::faces_one_way(&local, &nets, work)? {
        return Err(refuse(PlanarFillRefusal::MayFold));
    }
    let shaped = match certify::axis(&local) {
        Some(e) => {
            let marks = certify::sides_on_planes(&local, &nets);
            certify::certified_convex(&nets, &marks, e, work)?
        }
        None => true,
    };

    // Shift back to world coordinates and re-snap face columns onto the original face planes.
    for net in &mut nets {
        for h in &mut net.pts {
            h[0] += h[3] * o.x;
            h[1] += h[3] * o.y;
            h[2] += h[3] * o.z;
        }
    }
    for (m, net) in nets.iter_mut().take(n).enumerate() {
        let qv = net.q;
        for ri in 3..=ACROSS_G2 {
            for col_off in 0..FACE_COLS {
                for (high, ci) in [(0usize, col_off), (1usize, qv - col_off)] {
                    let face = &sides[(m + high) % n].face;
                    snap(&mut net.pts[ri * (qv + 1) + ci], face);
                }
            }
        }
    }

    let surfaces: Vec<_> = nets.iter().map(HomNet::surface).collect::<Result<_, _>>()?;
    if surfaces.iter().any(scx_surface::net_turns_back) {
        return Err(refuse(PlanarFillRefusal::NetTurnsBack));
    }
    Ok(PlanarFill {
        nets,
        surfaces,
        degree: d,
        shaped,
    })
}
