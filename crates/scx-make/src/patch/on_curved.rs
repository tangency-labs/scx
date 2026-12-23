// Written for solidcorex. Apache-2.0.
//! Cross derivatives exactly tangent to a curved neighbour ([`Neighbour::Cone`],
//! [`Neighbour::Sphere`], [`Neighbour::Ball`]) along a side of [`super::n_sided_tangent`].
//!
//! A plane's or a cylinder's tangency is linear and the same along a side, so a cubic
//! between tangent ends is tangent throughout. A cone's or a sphere's normal turns along the
//! side, so the derivative across it is built in a basis of homogeneous directions each
//! tangent at every point: for the side `C = (X, w)`,
//! - `C'`, whose point part `(w X' - w' X) / w^2` is the side's tangent;
//! - `(N x T, 0)`, `T = w X' - w' X` and `N` the neighbour's normal at `C` (homogeneous,
//!   linear in `C`, less `w` times the centre's cubic beside a rolling ball): square to the
//!   normal;
//! - `C`, whose point part is zero;
//!
//! `D = a C' + b (N x T, 0) + c C`, with `a`, `b` and `c` the cubics that take the given
//! derivative and twist at each end. These are the pin's Hahn connecting functions
//! (#2343 `curved.rs`, `alpha T1 + beta T2 + gamma H0`), with the side's own tangent and the
//! face's normal in place of the face's parametric partials. Its point part is
//! `(w D_xyz - D_w X) / w`, square to `N` at every point, every coefficient polynomial: G1
//! by construction.
//!
//! The twist at each end must agree with the side and the neighbour (the derivative of
//! `(w D_xyz - D_w X) . N` along the side is zero there): [`twist_on`] moves a twist along
//! the normal until it does.

use scx_algo::bernstein::{Bernstein2, Bernstein3};
use scx_nurbs::NurbsCurve;

use scx_num::vector3d::{Point3, Vec3};

use super::hermite::bezier;
use super::{H, Neighbour, PatchError, defect};

/// The highest degree of a side beside a curved neighbour: the derivative across it is of
/// degree `3 d + 2`, at most a NURBS curve's ([`scx_nurbs::MAX_DEGREE`]).
pub(super) const MAX_SIDE_DEGREE: usize = (scx_nurbs::MAX_DEGREE - 2) / 3;

/// A Bernstein operation's refusal, which these forms never reach: the operations refuse only
/// a degree past [`scx_algo::bernstein::MAX_DEGREE`] (128) or coefficients that do not fit
/// their degree. A side here is of degree `d` at most [`MAX_SIDE_DEGREE`] (checked in
/// [`components`] before any operation), so the highest degree made is the field's `3 d + 2`,
/// at most 29; every polynomial is built from `d + 1` control points or 4 cubic coefficients,
/// and every sum and elevation is to a degree at least each term's own.
fn bern(_: scx_num::NumError) -> PatchError {
    defect("a Bernstein operation")
}

/// Whether the side, homogeneous `side`, is shown to keep off the apex and the other nappe of
/// the cone `nb`: the cone's radius at each point, times the weight, is
/// `radius w + slope (X - w O) . a`, linear in the control points, so where it is positive at
/// every control point it is positive along the whole side (the convex hull). `true` for
/// every other neighbour: a sphere's normal vanishes only at its centre, which a side on a
/// sphere of any radius never reaches, and the other kinds' normals are given.
pub(super) fn off_apex(side: &NurbsCurve<4>, nb: &Neighbour) -> bool {
    let Neighbour::Cone {
        origin,
        axis,
        radius,
        slope,
    } = *nb
    else {
        return true;
    };
    side.points().iter().all(|&[x, y, z, w]| {
        let h =
            (x - w * origin.x) * axis.x + (y - w * origin.y) * axis.y + (z - w * origin.z) * axis.z;
        radius * w + slope * h > 0.0
    })
}

/// The neighbour's normal at the homogeneous point `h`, times its weight (or its weight
/// squared for the constant part): linear in `h`, so it maps a curve's control points to
/// the normal's. `None` for a plane, a cylinder or a sweep.
pub(super) fn normal_h(nb: &Neighbour, h: H) -> Option<[f64; 3]> {
    let [x, y, z, w] = h;
    match *nb {
        Neighbour::Sphere { centre } => {
            Some([x - w * centre.x, y - w * centre.y, z - w * centre.z])
        }
        Neighbour::Cone {
            origin,
            axis,
            radius,
            slope,
        } => {
            let q = [x - w * origin.x, y - w * origin.y, z - w * origin.z];
            let along = (1.0 + slope * slope) * (q[0] * axis.x + q[1] * axis.y + q[2] * axis.z)
                + slope * radius * w;
            Some([
                q[0] - along * axis.x,
                q[1] - along * axis.y,
                q[2] - along * axis.z,
            ])
        }
        Neighbour::Plane { .. }
        | Neighbour::Cylinder { .. }
        | Neighbour::Sweep { .. }
        | Neighbour::Ball { .. } => None,
    }
}

/// The blossom of the cubic Bezier `c` at `t`: its value where all three are one.
fn blossom(c: &[Point3; 4], t: [f64; 3]) -> Point3 {
    let mix = |a: Point3, b: Point3, t: f64| {
        Point3::new(
            (1.0 - t) * a.x + t * b.x,
            (1.0 - t) * a.y + t * b.y,
            (1.0 - t) * a.z + t * b.z,
        )
    };
    let [c0, c1, c2, c3] = *c;
    let [r, s, t] = t;
    let (a, b, d) = (mix(c0, c1, r), mix(c1, c2, r), mix(c2, c3, r));
    mix(mix(a, b, s), mix(b, d, s), t)
}

/// The cubic Bezier `c`'s point and derivative at `t`.
pub(super) fn centre_at(c: &[Point3; 4], t: f64) -> (Point3, Vec3) {
    let d = (blossom(c, [t, t, 1.0]) - blossom(c, [t, t, 0.0])) * 3.0;
    (blossom(c, [t; 3]), d)
}

/// The neighbour's normal at the side's homogeneous point `p` of parameter `t`, and its
/// derivative along the side, whose own is `dp`: [`normal_h`] of each, or beside a ball
/// `X - w C` and its derivative. `None` as [`normal_h`]'s.
fn normal_jet(nb: &Neighbour, t: f64, p: H, dp: H) -> Option<[[f64; 3]; 2]> {
    let Neighbour::Ball { centre } = nb else {
        return Some([normal_h(nb, p)?, normal_h(nb, dp)?]);
    };
    let (c, dc) = centre_at(centre, t);
    let (w, dw) = (p[3], dp[3]);
    Some([
        [p[0] - w * c.x, p[1] - w * c.y, p[2] - w * c.z],
        [
            dp[0] - dw * c.x - w * dc.x,
            dp[1] - dw * c.y - w * dc.y,
            dp[2] - dw * c.z - w * dc.z,
        ],
    ])
}

/// The neighbour's normal along the one-piece side of homogeneous parts `xyz` and `w` and
/// control points `pts`, as a polynomial: [`normal_h`] of the control points, or beside a ball
/// `X - w C`, three degrees higher.
fn normal_along(
    nb: &Neighbour,
    pts: &[H],
    xyz: &Bernstein3,
    w: &Bernstein2,
) -> Result<Option<Bernstein3>, PatchError> {
    let poly = |d: usize, c: Vec<f64>| Bernstein2::new(d, 0, c).map_err(bern);
    if let Neighbour::Ball { centre } = nb {
        let part = |f: fn(&Point3) -> f64| poly(3, centre.iter().map(f).collect());
        let c = Bernstein3::new(part(|c| c.x)?, part(|c| c.y)?, part(|c| c.z)?);
        let wc = c.mul_each(w).map_err(bern)?;
        return Ok(Some(xyz.sub(&wc).map_err(bern)?));
    }
    let Some(normals) = pts
        .iter()
        .map(|&q| normal_h(nb, q))
        .collect::<Option<Vec<[f64; 3]>>>()
    else {
        return Ok(None);
    };
    let d = pts.len().saturating_sub(1);
    let part = |f: fn(&[f64; 3]) -> f64| poly(d, normals.iter().map(f).collect());
    Ok(Some(Bernstein3::new(
        part(|q| q[0])?,
        part(|q| q[1])?,
        part(|q| q[2])?,
    )))
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `w a - s x`: the point part of a homogeneous `a` against the point `(x, w)`, times `w`.
fn against(a: H, p: H) -> [f64; 3] {
    let [x, y, z, w] = p;
    [
        w * a[0] - a[3] * x,
        w * a[1] - a[3] * y,
        w * a[2] - a[3] * z,
    ]
}

/// The twist `tau` at an end of a side beside the curved `nb` moved along the normal there so
/// that the derivative across the side, `d` at that end, stays tangent to first order along
/// it: `p` and `dp` the side's homogeneous point and derivative there, at the parameter `t`
/// of the side (module docs). `tau`
/// unchanged where the neighbour is not curved or its normal vanishes there.
pub(super) fn twist_on(nb: &Neighbour, t: f64, p: H, dp: H, d: H, tau: H) -> H {
    let Some([n, dn]) = normal_jet(nb, t, p, dp) else {
        return tau;
    };
    let w = p[3];
    let nn = dot(n, n);
    let scale = w * nn;
    if !(scale.abs() > 0.0 && scale.is_finite()) {
        return tau;
    }
    // d/dt (w D - D_w X) . N = (w tau - tau_w X) . N + (w' D - D_w X') . N + (w D - D_w X) . N'
    let rest = dot(against(d, dp), n) + dot(against(d, p), dn);
    let phi = dot(against(tau, p), n) + rest;
    let lambda = -phi / scale;
    [
        tau[0] + lambda * n[0],
        tau[1] + lambda * n[1],
        tau[2] + lambda * n[2],
        tau[3],
    ]
}

/// The four homogeneous components of a single Bezier piece on `[0, 1]`, `None` where the
/// curve has interior knots or is of degree past [`MAX_SIDE_DEGREE`].
fn components(c: &NurbsCurve<4>) -> Result<Option<[Bernstein2; 4]>, PatchError> {
    let pts = c.points();
    let Some(d) = pts.len().checked_sub(1) else {
        return Ok(None);
    };
    if d == 0 || d > MAX_SIDE_DEGREE || c.knots().len() != 2 * d + 2 || c.weights().is_some() {
        return Ok(None);
    }
    let comp = |k: usize| {
        Bernstein2::new(
            d,
            0,
            pts.iter()
                .map(|q| q.get(k).copied().unwrap_or(0.0))
                .collect(),
        )
        .map_err(bern)
    };
    Ok(Some([comp(0)?, comp(1)?, comp(2)?, comp(3)?]))
}

/// A polynomial's value and derivative at `t` (0 or 1).
fn jet(f: &Bernstein2, t: f64) -> [f64; 2] {
    [f.eval(t, 0.0), f.deriv_u().eval(t, 0.0)]
}

/// The least-squares solution of `[g1 g2 g3] x = r` (4 by 3) by its normal equations, `None`
/// where the columns are dependent.
fn solve(g: [H; 3], r: H) -> Option<[f64; 3]> {
    let d4 = |a: H, b: H| a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
    let m: [[f64; 3]; 3] = g.map(|a| g.map(|b| d4(a, b)));
    let b: [f64; 3] = g.map(|a| d4(a, r));
    let det3 = |m: [[f64; 3]; 3]| {
        let [[a, b, c], [d, e, f], [g, h, i]] = m;
        a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    };
    let det = det3(m);
    if !(det.abs() > 0.0 && det.is_finite()) {
        return None;
    }
    let x: [f64; 3] = core::array::from_fn(|k| {
        let mut mk = m;
        for (row, &bi) in mk.iter_mut().zip(&b) {
            if let Some(slot) = row.get_mut(k) {
                *slot = bi;
            }
        }
        det3(mk) / det
    });
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// The derivative across `side` (one Bezier piece on `[0, 1]`) beside the curved `nb`,
/// exactly tangent to it at every point (module docs): `ends` its values at `0` and `1`,
/// `twists` its derivatives there. `None` where the side is not one piece of degree at most
/// [`MAX_SIDE_DEGREE`], or where the basis is dependent at an end (the neighbour's normal or
/// the side's tangent vanishes).
pub(super) fn tangent_field(
    side: &NurbsCurve<4>,
    nb: &Neighbour,
    ends: [H; 2],
    twists: [H; 2],
) -> Result<Option<NurbsCurve<4>>, PatchError> {
    let Some([x, y, z, w]) = components(side)? else {
        return Ok(None);
    };
    let pts = side.points();
    // beside a ball the normal's degree is three more than the side's, and so is the field's
    if matches!(nb, Neighbour::Ball { .. }) && 3 * (pts.len() - 1) + 5 > scx_nurbs::MAX_DEGREE {
        return Ok(None);
    }
    let xyz = Bernstein3::new(x.clone(), y.clone(), z.clone());
    let Some(n) = normal_along(nb, pts, &xyz, &w)? else {
        return Ok(None);
    };
    let dxyz = xyz.deriv_u();
    let dw = w.deriv_u();
    // T = w X' - w' X
    let t = dxyz
        .mul_each(&w)
        .map_err(bern)?
        .sub(&xyz.mul_each(&dw).map_err(bern)?)
        .map_err(bern)?;
    let g2 = n.cross(&t).map_err(bern)?;
    let zero = Bernstein2::constant(0.0);
    // the three basis directions, each as four polynomials
    let g1 = [x.deriv_u(), y.deriv_u(), z.deriv_u(), dw];
    let g2 = [g2.x, g2.y, g2.z, zero];
    let g3 = [x, y, z, w];
    let at = |g: &[Bernstein2; 4], t: f64| -> [H; 2] {
        let j: [[f64; 2]; 4] = core::array::from_fn(|k| g.get(k).map_or([0.0; 2], |f| jet(f, t)));
        [
            [j[0][0], j[1][0], j[2][0], j[3][0]],
            [j[0][1], j[1][1], j[2][1], j[3][1]],
        ]
    };
    // each end's coefficients and their derivatives
    let mut coef = [[[0.0; 2]; 2]; 3];
    for (e, ((&t, &v), &tau)) in [0.0, 1.0].iter().zip(&ends).zip(&twists).enumerate() {
        let ([v1, d1], [v2, d2], [v3, d3]) = (at(&g1, t), at(&g2, t), at(&g3, t));
        let Some(c) = solve([v1, v2, v3], v) else {
            return Ok(None);
        };
        let [a, b, cc] = c;
        let r: H = core::array::from_fn(|k| {
            tau.get(k).copied().unwrap_or(0.0)
                - a * d1.get(k).copied().unwrap_or(0.0)
                - b * d2.get(k).copied().unwrap_or(0.0)
                - cc * d3.get(k).copied().unwrap_or(0.0)
        });
        let Some(dc) = solve([v1, v2, v3], r) else {
            return Ok(None);
        };
        for (k, slot) in coef.iter_mut().enumerate() {
            if let (Some(s), Some(&cv), Some(&dv)) = (slot.get_mut(e), c.get(k), dc.get(k)) {
                *s = [cv, dv];
            }
        }
    }
    // each coefficient the cubic Hermite of its ends, in Bernstein form
    let cubic = |[[v0, d0], [v1, d1]]: [[f64; 2]; 2]| {
        Bernstein2::new(3, 0, vec![v0, v0 + d0 / 3.0, v1 - d1 / 3.0, v1]).map_err(bern)
    };
    let mut out: [Bernstein2; 4] = core::array::from_fn(|_| Bernstein2::constant(0.0));
    for (g, c) in [g1, g2, g3].iter().zip(coef) {
        let f = cubic(c)?;
        for (o, gk) in out.iter_mut().zip(g) {
            *o = o.add(&f.mul(gk).map_err(bern)?).map_err(bern)?;
        }
    }
    let deg = out.iter().map(|f| f.degrees().0).max().unwrap_or(0);
    let mut cols = Vec::with_capacity(4);
    for f in &out {
        cols.push(f.elevate(deg, 0).map_err(bern)?);
    }
    let points: Vec<H> = (0..=deg)
        .map(|i| {
            core::array::from_fn(|k| {
                cols.get(k)
                    .and_then(|f| f.coefficients().get(i))
                    .copied()
                    .unwrap_or(0.0)
            })
        })
        .collect();
    Ok(Some(bezier(points)?))
}
