// Written for solidcorex. Apache-2.0.
//! Milestone `H1` — cheaper certified no-fold proof over `\Omega_N` using rounded interval
//! arithmetic (`scx_num::interval::Ivl`).
//!
//! Proves `\mathbf{a} \cdot (P_x(p) \times P_y(p)) > 0` for all `p \in \Omega_N` using four
//! structural tightenings over naive domain subdivision:
//!
//! 1. **Sector quad partition + Duffy corner desingularization:** `\Omega_N` is partitioned
//!    into `N` corner quads `Q_k = (O, M_k, V_k, M_{k+1})` so every non-incident edge distance
//!    `d_j` (`j \neq k, k+1`) is uniformly bounded away from zero across `Q_k`, and every
//!    affine distance `d_i(p_k(u, v))` achieves its exact range on the 4 corners of any
//!    sub-box. Where Gregory corner twists differ, corner boxes touching `V_k` split into
//!    two Duffy triangles `(r, r t)` to eliminate the `0/0` rational twist ratio.
//! 2. **Monotone partition-of-unity weight enclosure:** `\mu_k = w_k / (w_k + S_{\neq k})` is
//!    bounded monotonically in `[0, 1]`.
//! 3. **Centered-difference derivative formula with self-term cancellation:**
//!    `\nabla P = \sum_k \mu_k \nabla I_k + \sum_k (\nabla \mu_k)(I_k - P_{\text{mid}})`,
//!    using algebraic self-term cancellation in `\nabla \mu_k` and mean-value narrowing of
//!    `I_k(B) - P_{\text{mid}}` (sound because `d_i` is affine over the convex hull of the
//!    4 corners of `p_k(B)`).
//! 4. **Early `f64` midpoint refutation + adaptive binary subdivision:** refutes folded
//!    surfaces immediately on midpoint evaluation, tracks `steps`, charges `budget`
//!    proportionally to side count, and polls `stop` on every box.
//!
//! For the built `N`-sector degree-`(5, 5)` rational NURBS sheet ([`super::sheet`]),
//! [`certify_sheet_no_fold`] proves `\mathbf{a} \cdot (S_u \times S_v) > 0` directly on the
//! exact homogeneous control nets via outward-rounded de Casteljau subdivision and Bernstein
//! convex-hull bounds.

use std::sync::Arc;

use scx_algo::bernstein::{Bernstein2, Bounded, Half, Nonneg, binomial};
use scx_curve::Curve;
use scx_make::G1_ANGLE;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::{Ivl, round_up};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Aim, GapError, Short, Surface, SurfaceError, curve_curve_gap};

use crate::planar_fill::HomNet;
use crate::planar_fill::certify::fundamentals;

use super::eval::{HoleEvaluator, enclose_ratio_v_over_uv, pow_ivl, vec3_ivl};
use super::{
    BulgeCert, BulgeOutcome, GeneralHoleError, GeneralHoleInput, HoleSide, NoFoldCert,
    OuterSeamCert, SideHalf, SideOrder,
};

/// Minimum subdivision box width before declaring the no-fold proof inconclusive.
const MIN_BOX_WIDTH: f64 = 1.0e-10;

/// Which triangle of a Duffy split around corner `V_k` (`u = 1, v = 1`).
#[derive(Debug, Clone, Copy)]
enum DuffyTri {
    /// `1 - u = r`, `1 - v = r t` (`r \in [r_0, r_1], t \in [t_0, t_1] \subseteq [0, 1]`).
    Upper,
    /// `1 - u = r t`, `1 - v = r`.
    Lower,
}

/// A work item in the adaptive subdivision stack on sector `Q_k`.
#[derive(Debug, Clone, Copy)]
enum BoxItem {
    /// Axis-aligned sub-box `[u_0, u_1] \times [v_0, v_1] \subseteq [0, 1]^2`.
    Quad { u0: f64, u1: f64, v0: f64, v1: f64 },
    /// Duffy triangle box `[r_0, r_1] \times [t_0, t_1]` anchored at corner `(1, 1)`.
    Duffy {
        tri: DuffyTri,
        r0: f64,
        r1: f64,
        t0: f64,
        t1: f64,
    },
}

/// Certifies whether the general hole surface for `input` is fold-free
/// (`\mathbf{a} \cdot (P_x \times P_y) > 0`) everywhere on `\Omega_N`.
///
/// Returns `Ok(NoFoldCert { proved: true, steps, min_dot_lo })` when certified, or
/// `Ok(NoFoldCert { proved: false, steps, min_dot_lo })` when a fold or singularity is
/// detected (or subdivision reaches [`MIN_BOX_WIDTH`] without proving positivity).
pub fn certify_no_fold(
    input: &GeneralHoleInput,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NoFoldCert, GeneralHoleError> {
    let eval = HoleEvaluator::new(input)?;
    certify_evaluator(&eval, budget, stop)
}

/// Certifies a prebuilt [`HoleEvaluator`] fold-free over all `N` sectors of `\Omega_N`.
pub fn certify_evaluator(
    eval: &HoleEvaluator,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NoFoldCert, GeneralHoleError> {
    let n = eval.domain().n;
    let side_cost = n as u64;
    let axis = eval.axis().as_vec();
    let mut steps: u64 = 0;
    let mut min_dot_lo = f64::INFINITY;

    // Fast 1-pass midpoint check across all N sectors before any interval work, so an
    // obviously folded or inverted border fails in at most N steps.
    for k in 0..n {
        stop.check()?;
        budget.charge(side_cost)?;
        steps += 1;
        let sample = eval.eval_sector(k, 0.5, 0.5);
        // Sector Jacobian det > 0 everywhere on [0,1]^2, so sign of pu x pv == sign of px x py.
        let p_mid = eval.domain().sector_point(k, 0.5, 0.5);
        let ev = eval.eval(p_mid);
        let dot = axis.dot(ev.px.cross(ev.py));
        let sector_dot = axis.dot(sample.pu.cross(sample.pv));
        if !dot.is_finite() || dot <= 0.0 || !sector_dot.is_finite() || sector_dot <= 0.0 {
            return Ok(NoFoldCert {
                proved: false,
                steps,
                min_dot_lo: dot,
            });
        }
    }

    // Certify each sector quad Q_k = [0, 1]^2 independently via LIFO binary subdivision.
    let mut stack = Vec::with_capacity(64);
    for k in 0..n {
        stack.clear();
        stack.push(BoxItem::Quad {
            u0: 0.0,
            u1: 1.0,
            v0: 0.0,
            v1: 1.0,
        });

        let twists_differ = eval.corners().get(k).is_some_and(|c| c.twists_differ);

        while let Some(item) = stack.pop() {
            stop.check()?;
            budget.charge(side_cost)?;
            steps += 1;

            let (u_mid, v_mid) = item_midpoint(item);
            let p_mid = eval.domain().sector_point(k, u_mid, v_mid);
            let ev_mid = eval.eval(p_mid);
            let dot_mid = axis.dot(ev_mid.px.cross(ev_mid.py));
            if !dot_mid.is_finite() || dot_mid <= 0.0 {
                return Ok(NoFoldCert {
                    proved: false,
                    steps,
                    min_dot_lo: dot_mid,
                });
            }

            let dot_ivl = enclose_dot_on_box(eval, k, item, p_mid, ev_mid.point);

            if dot_ivl.lo > 0.0 {
                min_dot_lo = min_dot_lo.min(dot_ivl.lo);
                continue;
            }
            if dot_ivl.hi <= 0.0 {
                return Ok(NoFoldCert {
                    proved: false,
                    steps,
                    min_dot_lo: dot_ivl.hi,
                });
            }

            // Subdivide!
            match item {
                BoxItem::Quad { u0, u1, v0, v1 } => {
                    let du = u1 - u0;
                    let dv = v1 - v0;
                    if du.max(dv) <= MIN_BOX_WIDTH {
                        return Ok(NoFoldCert {
                            proved: false,
                            steps,
                            min_dot_lo: dot_ivl.lo,
                        });
                    }
                    // If this quad touches the singular Gregory corner (1, 1) with differing
                    // twists and has shrunk to <= 0.125, switch to Duffy coordinates so
                    // beta = v_c / (u_c + v_c) is bounded tightly without 0/0 blowup.
                    if twists_differ && u1 == 1.0 && v1 == 1.0 && du == dv && du <= 0.125 {
                        stack.push(BoxItem::Duffy {
                            tri: DuffyTri::Lower,
                            r0: 0.0,
                            r1: du,
                            t0: 0.0,
                            t1: 1.0,
                        });
                        stack.push(BoxItem::Duffy {
                            tri: DuffyTri::Upper,
                            r0: 0.0,
                            r1: du,
                            t0: 0.0,
                            t1: 1.0,
                        });
                    } else if du >= dv {
                        let um = 0.5 * (u0 + u1);
                        stack.push(BoxItem::Quad { u0: um, u1, v0, v1 });
                        stack.push(BoxItem::Quad { u0, u1: um, v0, v1 });
                    } else {
                        let vm = 0.5 * (v0 + v1);
                        stack.push(BoxItem::Quad { u0, u1, v0: vm, v1 });
                        stack.push(BoxItem::Quad { u0, u1, v0, v1: vm });
                    }
                }
                BoxItem::Duffy {
                    tri,
                    r0,
                    r1,
                    t0,
                    t1,
                } => {
                    let dr = r1 - r0;
                    let dt = t1 - t0;
                    if dr.max(dt) <= MIN_BOX_WIDTH {
                        return Ok(NoFoldCert {
                            proved: false,
                            steps,
                            min_dot_lo: dot_ivl.lo,
                        });
                    }
                    // Prioritize shrinking r over t since spatial width scales with r.
                    if dr >= 0.25 * dt {
                        let rm = 0.5 * (r0 + r1);
                        stack.push(BoxItem::Duffy {
                            tri,
                            r0: rm,
                            r1,
                            t0,
                            t1,
                        });
                        stack.push(BoxItem::Duffy {
                            tri,
                            r0,
                            r1: rm,
                            t0,
                            t1,
                        });
                    } else {
                        let tm = 0.5 * (t0 + t1);
                        stack.push(BoxItem::Duffy {
                            tri,
                            r0,
                            r1,
                            t0: tm,
                            t1,
                        });
                        stack.push(BoxItem::Duffy {
                            tri,
                            r0,
                            r1,
                            t0,
                            t1: tm,
                        });
                    }
                }
            }
        }
    }

    Ok(NoFoldCert {
        proved: true,
        steps,
        min_dot_lo,
    })
}

/// Returns a representative interior `(u, v)` midpoint of `item`.
#[inline]
fn item_midpoint(item: BoxItem) -> (f64, f64) {
    match item {
        BoxItem::Quad { u0, u1, v0, v1 } => (0.5 * (u0 + u1), 0.5 * (v0 + v1)),
        BoxItem::Duffy {
            tri,
            r0,
            r1,
            t0,
            t1,
        } => {
            let rm = 0.5 * (r0 + r1);
            let tm = 0.5 * (t0 + t1);
            match tri {
                DuffyTri::Upper => (1.0 - rm, 1.0 - rm * tm),
                DuffyTri::Lower => (1.0 - rm * tm, 1.0 - rm),
            }
        }
    }
}

/// Exact sound enclosure of a linear-fractional function `a(p) / b(p)` over the convex hull
/// of 4 corners where `a_c[i]` and `b_c[i] > 0` are the sound interval values at the 4 corners.
/// Because `a(p) / b(p)` is both quasiconvex and quasiconcave when `b(p) > 0`, its exact
/// minimum and maximum over `conv(p_0..p_3)` are attained at the 4 corners!
#[inline]
fn enclose_linfrac_4(a_c: [Ivl; 4], b_c: [Ivl; 4]) -> Option<Ivl> {
    if !(b_c[0].lo > 0.0 && b_c[1].lo > 0.0 && b_c[2].lo > 0.0 && b_c[3].lo > 0.0) {
        return None;
    }
    let mut out = a_c[0] / b_c[0];
    for c in 1..4 {
        let ac = a_c.get(c).copied().unwrap_or(Ivl::whole());
        let bc = b_c.get(c).copied().unwrap_or(Ivl::whole());
        out = out.hull(ac / bc);
    }
    Some(out)
}

/// Computes a sound interval enclosure of `\mathbf{a} \cdot (P_x(p) \times P_y(p))` over
/// `item` on sector `Q_k`.
fn enclose_dot_on_box(
    eval: &HoleEvaluator,
    sector: usize,
    item: BoxItem,
    p_mid: [f64; 2],
    pt_mid: Point3,
) -> Ivl {
    let dom = eval.domain();
    let n = dom.n;

    // 1. Obtain the 4 corners of the enclosing quad in Omega_N, plus (u_ivl, v_ivl) and
    //    any Duffy beta hint for the sector's own corner `sector`.
    let (u_ivl, v_ivl, duffy_tri_t) = match item {
        BoxItem::Quad { u0, u1, v0, v1 } => (Ivl::new(u0, u1), Ivl::new(v0, v1), None),
        BoxItem::Duffy {
            tri,
            r0,
            r1,
            t0,
            t1,
        } => {
            let r = Ivl::new(r0, r1);
            let t = Ivl::new(t0, t1);
            let rt = (r * t).narrowed(Ivl::new(0.0, 1.0));
            let one = Ivl::from(1.0);
            let (u_i, v_i) = match tri {
                DuffyTri::Upper => (
                    (one - r).narrowed(Ivl::new(0.0, 1.0)),
                    (one - rt).narrowed(Ivl::new(0.0, 1.0)),
                ),
                DuffyTri::Lower => (
                    (one - rt).narrowed(Ivl::new(0.0, 1.0)),
                    (one - r).narrowed(Ivl::new(0.0, 1.0)),
                ),
            };
            (u_i, v_i, Some((tri, t)))
        }
    };

    // Exact sound enclosure of the 4 corners of p_k(u_ivl, v_ivl) in Omega_N.
    let corners_uv = [
        (u_ivl.lo, v_ivl.lo),
        (u_ivl.hi, v_ivl.lo),
        (u_ivl.lo, v_ivl.hi),
        (u_ivl.hi, v_ivl.hi),
    ];
    let mut x_ivl = Ivl::from(p_mid[0]);
    let mut y_ivl = Ivl::from(p_mid[1]);
    let mut corner_pts = [[Ivl::from(0.0); 2]; 4];
    for (idx, &(uc, vc)) in corners_uv.iter().enumerate() {
        let p = enclose_sector_point(dom, sector, Ivl::from(uc), Ivl::from(vc));
        if let Some(slot) = corner_pts.get_mut(idx) {
            *slot = p;
        }
        x_ivl = x_ivl.hull(p[0]);
        y_ivl = y_ivl.hull(p[1]);
    }
    let dx_mid = x_ivl - Ivl::from(p_mid[0]);
    let dy_mid = y_ivl - Ivl::from(p_mid[1]);

    // 2. Exact affine corner values and hull range of each edge distance d_i.
    let mut d_corners: Vec<[Ivl; 4]> = Vec::with_capacity(n);
    let mut d = Vec::with_capacity(n);
    for i in 0..n {
        let ni = dom.inward_normals.get(i).copied().unwrap_or([0.0; 2]);
        let nix = Ivl::from(ni[0]);
        let niy = Ivl::from(ni[1]);
        let one = Ivl::from(1.0);
        let mut vals = [Ivl::from(0.0); 4];
        for (c, cp) in corner_pts.iter().enumerate() {
            let v = one + nix * cp[0] + niy * cp[1];
            let lo = v.lo.max(0.0);
            let hi = v.hi.max(lo);
            if let Some(slot) = vals.get_mut(c) {
                *slot = Ivl::new(lo, hi);
            }
        }
        let di = vals[0].hull(vals[1]).hull(vals[2]).hull(vals[3]);
        d_corners.push(vals);
        d.push(di);
    }

    // 3. Exact 4-corner linear-fractional enclosures of s_i = d_{i-1} / (d_{i-1} + d_{i+1})
    //    and single-denominator gradients nabla s_i = ((1 - s_i) n_{i-1} - s_i n_{i+1}) / (d_{i-1} + d_{i+1}).
    //    For N = 3 on a box touching V_sector, the opposite side i_opp = (sector + 2) % 3 has
    //    both adjacent distances d_sector and d_{sector+1} vanishing simultaneously; we enclose
    //    s_{i_opp} monotonically in [0, 1] and cancel its 1/(d_0 + d_1)^2 gradient singularity
    //    algebraically against the vanishing weights w_{sector+1} = d_sector^m and
    //    w_{sector+2} = d_{sector+1}^m below.
    let opp_tri_side = if n == 3 { Some((sector + 2) % 3) } else { None };
    let mut tri_opp_singular = false;
    let mut s = Vec::with_capacity(n);
    let mut s_grad = Vec::with_capacity(n);
    for i in 0..n {
        let dc_m = d_corners
            .get((i + n - 1) % n)
            .copied()
            .unwrap_or([Ivl::whole(); 4]);
        let dc_p = d_corners
            .get((i + 1) % n)
            .copied()
            .unwrap_or([Ivl::whole(); 4]);
        let sum_c = [
            dc_m[0] + dc_p[0],
            dc_m[1] + dc_p[1],
            dc_m[2] + dc_p[2],
            dc_m[3] + dc_p[3],
        ];
        let sum_affine = sum_c[0].hull(sum_c[1]).hull(sum_c[2]).hull(sum_c[3]);
        if opp_tri_side == Some(i) {
            let si = if sum_affine.lo.is_finite() && sum_affine.lo > 0.0 {
                enclose_linfrac_4(dc_m, sum_c)
                    .map_or(Ivl::new(0.0, 1.0), |r| r.narrowed(Ivl::new(0.0, 1.0)))
            } else {
                let d_m = d.get((i + n - 1) % n).copied().unwrap_or(Ivl::whole());
                let d_p = d.get((i + 1) % n).copied().unwrap_or(Ivl::whole());
                enclose_ratio_v_over_uv(d_p, d_m, None)
            };
            s.push(si);
            s_grad.push([Ivl::from(0.0), Ivl::from(0.0)]);
            tri_opp_singular = true;
            continue;
        }
        if !sum_affine.lo.is_finite() || sum_affine.lo <= 0.0 {
            return Ivl::whole();
        }
        let Some(si_raw) = enclose_linfrac_4(dc_m, sum_c) else {
            return Ivl::whole();
        };
        let si = si_raw.narrowed(Ivl::new(0.0, 1.0));
        let one_minus_s = (Ivl::from(1.0) - si).narrowed(Ivl::new(0.0, 1.0));
        s.push(si);

        let nm = dom
            .inward_normals
            .get((i + n - 1) % n)
            .copied()
            .unwrap_or([0.0; 2]);
        let np = dom
            .inward_normals
            .get((i + 1) % n)
            .copied()
            .unwrap_or([0.0; 2]);
        let gx = (one_minus_s * Ivl::from(nm[0]) - si * Ivl::from(np[0])) / sum_affine;
        let gy = (one_minus_s * Ivl::from(nm[1]) - si * Ivl::from(np[1])) / sum_affine;
        s_grad.push([gx, gy]);
    }

    // Optional Duffy beta_hint for corner `sector` when using a Duffy box.
    let sector_beta_hint = duffy_tri_t.map(|(tri, t_ivl)| {
        let cos_a = Ivl::from(dom.cos_alpha);
        let one = Ivl::from(1.0);
        let dk_m1 = d.get((sector + n - 1) % n).copied().unwrap_or(Ivl::whole());
        let dk_p1 = d.get((sector + 1) % n).copied().unwrap_or(Ivl::whole());
        let dk = d.get(sector).copied().unwrap_or(Ivl::whole());
        let dk_p2 = d.get((sector + 2) % n).copied().unwrap_or(Ivl::whole());
        let num = (one - v_ivl * cos_a) * (dk_m1 + dk_p1);
        let den = (one - u_ivl * cos_a) * (dk + dk_p2);
        let q = num / den;
        if !(q.lo > 0.0 && q.is_finite()) {
            return Ivl::new(0.0, 1.0);
        }
        match tri {
            DuffyTri::Upper => enclose_ratio_v_over_uv(t_ivl, q, None),
            DuffyTri::Lower => enclose_ratio_v_over_uv(one, t_ivl * q, None),
        }
    });

    // 4. Corner interpolants I_k(B) - P_mid and gradients nabla I_k(B), with outward-rounded
    //    mean-value narrowing.
    let mut d_mid = Vec::with_capacity(n);
    let mut d_mid_ivl = Vec::with_capacity(n);
    let p_mid_x = Ivl::from(p_mid[0]);
    let p_mid_y = Ivl::from(p_mid[1]);
    for i in 0..n {
        d_mid.push(dom.distance(i, p_mid));
        let ni = dom.inward_normals.get(i).copied().unwrap_or([0.0; 2]);
        let di_m = Ivl::from(1.0) + Ivl::from(ni[0]) * p_mid_x + Ivl::from(ni[1]) * p_mid_y;
        let lo = di_m.lo.max(0.0);
        let hi = di_m.hi.max(lo);
        d_mid_ivl.push(Ivl::new(lo, hi));
    }

    let unit = Ivl::new(0.0, 1.0);
    let mut ik_rel = Vec::with_capacity(n);
    let mut ik_dx = Vec::with_capacity(n);
    let mut ik_dy = Vec::with_capacity(n);
    let mut tri_du_k2 = Vec3::new(Ivl::from(0.0), Ivl::from(0.0), Ivl::from(0.0));
    let mut tri_dv_k1 = Vec3::new(Ivl::from(0.0), Ivl::from(0.0), Ivl::from(0.0));

    let k0 = sector;
    let k1 = (sector + 1) % n;
    let km1 = (sector + n - 1) % n;
    let kp2 = (sector + 2) % n;

    for k in 0..n {
        let sk = s.get(k).copied().unwrap_or(Ivl::whole());
        let sk1 = s.get((k + 1) % n).copied().unwrap_or(Ivl::whole());
        let gk = s_grad.get(k).copied().unwrap_or([Ivl::whole(); 2]);
        let gk1 = s_grad
            .get((k + 1) % n)
            .copied()
            .unwrap_or([Ivl::whole(); 2]);

        let u_c = (Ivl::from(1.0) - sk).narrowed(unit);
        let v_c = sk1;
        let u_gx = -gk[0];
        let u_gy = -gk[1];
        let v_gx = gk1[0];
        let v_gy = gk1[1];

        let beta_hint = if k == sector { sector_beta_hint } else { None };
        let (pt_direct, du, dv) = eval.enclose_corner(k, u_c, v_c, pt_mid, beta_hint);

        // When N = 3 and the opposite side touches V_sector, s_grad[opp_tri_side] is zeroed
        // above and its singular part is added below after multiplying by mu_{k1}, mu_{k2}.
        let uses_tri_opp = tri_opp_singular && (k == k1 || k == kp2);
        if tri_opp_singular && k == k1 {
            tri_dv_k1 = dv;
        } else if tri_opp_singular && k == kp2 {
            tri_du_k2 = du;
        }

        let dx = du * u_gx + dv * v_gx;
        let dy = du * u_gy + dv * v_gy;

        let narrowed = if uses_tri_opp {
            pt_direct
        } else {
            let dm_k = d_mid_ivl
                .get((k + n - 1) % n)
                .copied()
                .unwrap_or(Ivl::whole());
            let dp_k = d_mid_ivl.get((k + 1) % n).copied().unwrap_or(Ivl::whole());
            let dm_k1 = d_mid_ivl.get(k).copied().unwrap_or(Ivl::whole());
            let dp_k1 = d_mid_ivl.get((k + 2) % n).copied().unwrap_or(Ivl::whole());
            let sk_mid_ivl = enclose_ratio_v_over_uv(dp_k, dm_k, None);
            let sk1_mid_ivl = enclose_ratio_v_over_uv(dp_k1, dm_k1, None);
            let u_mid_ivl = (Ivl::from(1.0) - sk_mid_ivl).narrowed(unit);
            let (ik_mid_rel, _, _) = eval.enclose_corner(k, u_mid_ivl, sk1_mid_ivl, pt_mid, None);
            let mv_rel = ik_mid_rel + dx * dx_mid + dy * dy_mid;
            Vec3::new(
                pt_direct.x.narrowed(mv_rel.x),
                pt_direct.y.narrowed(mv_rel.y),
                pt_direct.z.narrowed(mv_rel.z),
            )
        };
        ik_rel.push(narrowed);
        ik_dx.push(dx);
        ik_dy.push(dy);
    }

    // 5. Sector-normalized weight ratios q_r = w_r / w_sector using exact 4-corner
    //    linear-fractional ratios and single-denominator gradients nabla(a/b) = (n_a - r n_b)/b!
    let m = eval.power();
    let mf = Ivl::from(m as f64);

    let dck = d_corners.get(k0).copied().unwrap_or([Ivl::whole(); 4]);
    let dck1 = d_corners.get(k1).copied().unwrap_or([Ivl::whole(); 4]);
    let nk = dom.inward_normals.get(k0).copied().unwrap_or([0.0; 2]);
    let nk1 = dom.inward_normals.get(k1).copied().unwrap_or([0.0; 2]);

    let ratio_and_grad = |num_c: [Ivl; 4],
                          n_num: [f64; 2],
                          den_c: [Ivl; 4],
                          den_hull: Ivl,
                          n_den: [f64; 2]|
     -> Option<(Ivl, [Ivl; 2])> {
        let r_raw = enclose_linfrac_4(num_c, den_c)?;
        let r = Ivl::new(r_raw.lo.max(0.0), r_raw.hi.max(0.0));
        let gx = (Ivl::from(n_num[0]) - r * Ivl::from(n_den[0])) / den_hull;
        let gy = (Ivl::from(n_num[1]) - r * Ivl::from(n_den[1])) / den_hull;
        Some((r, [gx, gy]))
    };

    let mut q = Vec::with_capacity(n);
    let mut q_gx = Vec::with_capacity(n);
    let mut q_gy = Vec::with_capacity(n);

    for r in 0..n {
        if r == k0 {
            q.push(Ivl::from(1.0));
            q_gx.push(Ivl::from(0.0));
            q_gy.push(Ivl::from(0.0));
        } else if r == km1 {
            let dcm1 = d_corners.get(km1).copied().unwrap_or([Ivl::whole(); 4]);
            let dm1 = d.get(km1).copied().unwrap_or(Ivl::whole());
            let nm1 = dom.inward_normals.get(km1).copied().unwrap_or([0.0; 2]);
            let Some((rho, gr)) = ratio_and_grad(dck1, nk1, dcm1, dm1, nm1) else {
                return Ivl::whole();
            };
            let qr = pow_ivl(rho, m);
            let coeff = mf * pow_ivl(rho, m - 1);
            q.push(qr);
            q_gx.push(coeff * gr[0]);
            q_gy.push(coeff * gr[1]);
        } else if r == k1 {
            let dcp2 = d_corners.get(kp2).copied().unwrap_or([Ivl::whole(); 4]);
            let dp2 = d.get(kp2).copied().unwrap_or(Ivl::whole());
            let np2 = dom.inward_normals.get(kp2).copied().unwrap_or([0.0; 2]);
            let Some((rho, gr)) = ratio_and_grad(dck, nk, dcp2, dp2, np2) else {
                return Ivl::whole();
            };
            let qr = pow_ivl(rho, m);
            let coeff = mf * pow_ivl(rho, m - 1);
            q.push(qr);
            q_gx.push(coeff * gr[0]);
            q_gy.push(coeff * gr[1]);
        } else {
            let r1 = (r + 1) % n;
            let dcr = d_corners.get(r).copied().unwrap_or([Ivl::whole(); 4]);
            let dcr1 = d_corners.get(r1).copied().unwrap_or([Ivl::whole(); 4]);
            let dr = d.get(r).copied().unwrap_or(Ivl::whole());
            let dr1 = d.get(r1).copied().unwrap_or(Ivl::whole());
            let nr = dom.inward_normals.get(r).copied().unwrap_or([0.0; 2]);
            let nr1 = dom.inward_normals.get(r1).copied().unwrap_or([0.0; 2]);
            let Some((a, ga)) = ratio_and_grad(dck, nk, dcr, dr, nr) else {
                return Ivl::whole();
            };
            let Some((b, gb)) = ratio_and_grad(dck1, nk1, dcr1, dr1, nr1) else {
                return Ivl::whole();
            };
            let ab = a * b;
            let qr = pow_ivl(ab, m);
            let coeff = mf * pow_ivl(ab, m - 1);
            q.push(qr);
            q_gx.push(coeff * (b * ga[0] + a * gb[0]));
            q_gy.push(coeff * (b * ga[1] + a * gb[1]));
        }
    }

    // Total normalized denominator Q = 1 + sum_{r != sector} q_r >= 1.
    let mut denom = Ivl::from(0.0);
    for &qr in &q {
        denom = denom + qr;
    }
    denom = Ivl::new(denom.lo.max(1.0), denom.hi.max(1.0));
    if !denom.is_finite() {
        return Ivl::whole();
    }

    // 6. Monotone mu_r, single-Q self-term-cancelled nabla mu_r, and centered PoU nabla P.
    let mut w_mid = Vec::with_capacity(n);
    for k in 0..n {
        let k1_idx = (k + 1) % n;
        let mut prod = 1.0;
        for (j, &dj) in d_mid.iter().enumerate() {
            if j != k && j != k1_idx {
                prod *= super::eval::pow_m(dj, m);
            }
        }
        w_mid.push(prod);
    }
    let w_mid_sum: f64 = w_mid.iter().copied().sum();
    let inv_w_mid_sum = if w_mid_sum > 0.0 {
        1.0 / w_mid_sum
    } else {
        0.0
    };
    let mut vx_mid = Vec3::ZERO;
    let mut vy_mid = Vec3::ZERO;
    for k in 0..n {
        let mu_m = w_mid.get(k).copied().unwrap_or(0.0) * inv_w_mid_sum;
        let dx_m = ik_dx
            .get(k)
            .map_or(Vec3::ZERO, |v| Vec3::new(v.x.mid(), v.y.mid(), v.z.mid()));
        let dy_m = ik_dy
            .get(k)
            .map_or(Vec3::ZERO, |v| Vec3::new(v.x.mid(), v.y.mid(), v.z.mid()));
        vx_mid += dx_m * mu_m;
        vy_mid += dy_m * mu_m;
    }

    let vx_ivl = vec3_ivl(vx_mid);
    let vy_ivl = vec3_ivl(vy_mid);
    let mut px = vx_ivl;
    let mut py = vy_ivl;

    for k in 0..n {
        let qk = q.get(k).copied().unwrap_or(Ivl::whole());
        let gqk_x = q_gx.get(k).copied().unwrap_or(Ivl::whole());
        let gqk_y = q_gy.get(k).copied().unwrap_or(Ivl::whole());

        let mut s_neq = Ivl::from(0.0);
        let mut gs_neq_x = Ivl::from(0.0);
        let mut gs_neq_y = Ivl::from(0.0);
        for r in 0..n {
            if r != k {
                s_neq = s_neq + q.get(r).copied().unwrap_or(Ivl::whole());
                gs_neq_x = gs_neq_x + q_gx.get(r).copied().unwrap_or(Ivl::whole());
                gs_neq_y = gs_neq_y + q_gy.get(r).copied().unwrap_or(Ivl::whole());
            }
        }
        s_neq = Ivl::new(s_neq.lo.max(0.0), s_neq.hi.max(0.0));

        // Monotone partition-of-unity weight enclosure mu_k in [0, 1].
        let mu_k = enclose_ratio_v_over_uv(s_neq, qk, None);
        let one_minus_mu = (Ivl::from(1.0) - mu_k).narrowed(unit);

        // Single-Q algebraic self-term cancellation:
        //   nabla mu_k = ((nabla q_k) * (1 - mu_k) - mu_k * nabla S_{!=k}) / Q.
        let (mu_x, mu_y) = if k == k0 {
            ((-(mu_k * gs_neq_x)) / denom, (-(mu_k * gs_neq_y)) / denom)
        } else {
            (
                (gqk_x * one_minus_mu - mu_k * gs_neq_x) / denom,
                (gqk_y * one_minus_mu - mu_k * gs_neq_y) / denom,
            )
        };

        let rel = ik_rel.get(k).copied().unwrap_or_default();
        let dxk = ik_dx.get(k).copied().unwrap_or_default();
        let dyk = ik_dy.get(k).copied().unwrap_or_default();

        px = px + (dxk - vx_ivl) * mu_k + rel * mu_x;
        py = py + (dyk - vy_ivl) * mu_k + rel * mu_y;
    }

    // Add algebraically cancelled N = 3 opposite-side gradient terms:
    //   mu_{k1} nabla s_{k2} = (d_{k0}^{m-2} (1 - s_{k2})^2 / (d_{k2}^m Q)) (d_{k0} n_{k1} - d_{k1} n_{k0}),
    //   mu_{k2} nabla s_{k2} = (d_{k1}^{m-2} s_{k2}^2 / (d_{k2}^m Q)) (d_{k0} n_{k1} - d_{k1} n_{k0}).
    if tri_opp_singular {
        let dk0 = d.get(k0).copied().unwrap_or(Ivl::whole());
        let dk1 = d.get(k1).copied().unwrap_or(Ivl::whole());
        let dk2 = d.get(kp2).copied().unwrap_or(Ivl::whole());
        let s_opp = s.get(kp2).copied().unwrap_or(unit);
        let one_minus_s_opp = (Ivl::from(1.0) - s_opp).narrowed(unit);
        let w_total = pow_ivl(dk2, m) * denom;
        let num_x = dk0 * Ivl::from(nk1[0]) - dk1 * Ivl::from(nk[0]);
        let num_y = dk0 * Ivl::from(nk1[1]) - dk1 * Ivl::from(nk[1]);
        let f_k1 = pow_ivl(dk0, m - 2) * one_minus_s_opp.square() / w_total;
        let f_k2 = pow_ivl(dk1, m - 2) * s_opp.square() / w_total;
        px = px + tri_dv_k1 * (f_k1 * num_x) - tri_du_k2 * (f_k2 * num_x);
        py = py + tri_dv_k1 * (f_k1 * num_y) - tri_du_k2 * (f_k2 * num_y);
    }

    enclose_dot_cross_centred(vec3_ivl(eval.axis().as_vec()), px, py)
}

/// Outward-rounded centered cross-product enclosure of `a . (px x py)`.
///
/// Uses `a . ((a0 + dx) x (b0 + dy)) = a.(a0 x b0) + (b0 x a).dx + (a x a0).dy + a.(dx x dy)`
/// with every cross product evaluated in outward-rounded [`Ivl`] arithmetic.
fn enclose_dot_cross_centred(a_ivl: Vec3<Ivl>, px: Vec3<Ivl>, py: Vec3<Ivl>) -> Ivl {
    let a0_ivl = vec3_ivl(Vec3::new(px.x.mid(), px.y.mid(), px.z.mid()));
    let b0_ivl = vec3_ivl(Vec3::new(py.x.mid(), py.y.mid(), py.z.mid()));
    let dx = px - a0_ivl;
    let dy = py - b0_ivl;
    let c0 = a_ivl.dot(a0_ivl.cross(b0_ivl));
    let c1 = b0_ivl.cross(a_ivl).dot(dx);
    let c2 = a_ivl.cross(a0_ivl).dot(dy);
    let c3 = a_ivl.dot(dx.cross(dy));
    (c0 + c1 + c2 + c3).narrowed(a_ivl.dot(px.cross(py)))
}

/// Sound interval evaluation of the bilinear map `p_k(u, v) \in \Omega_N`.
fn enclose_sector_point(dom: &super::eval::PolygonDomain, k: usize, u: Ivl, v: Ivl) -> [Ivl; 2] {
    let mk = dom.midpoints.get(k % dom.n).copied().unwrap_or([0.0; 2]);
    let mk1 = dom
        .midpoints
        .get((k + 1) % dom.n)
        .copied()
        .unwrap_or([0.0; 2]);
    let vk = dom.corners.get(k % dom.n).copied().unwrap_or([0.0; 2]);
    let one = Ivl::from(1.0);
    let w10 = u * (one - v);
    let w01 = (one - u) * v;
    let w11 = u * v;
    [
        w10 * Ivl::from(mk[0]) + w01 * Ivl::from(mk1[0]) + w11 * Ivl::from(vk[0]),
        w10 * Ivl::from(mk[1]) + w01 * Ivl::from(mk1[1]) + w11 * Ivl::from(vk[1]),
    ]
}

/// Outward-rounded homogeneous control point `[Ax, Ay, Az, w]` for a rational Bézier net.
type HomIvl = [Ivl; 4];

/// An interval homogeneous control net of degree `(p, q)` (`(p + 1) x (q + 1)` row-major points)
/// representing a rational Bézier sub-patch over `[u0, u1] x [v0, v1]`.
#[derive(Clone)]
struct BezierIvlNet {
    p: usize,
    q: usize,
    pts: Vec<HomIvl>,
}

impl BezierIvlNet {
    #[inline]
    fn get(&self, i: usize, j: usize) -> Option<HomIvl> {
        self.pts.get(i * (self.q + 1) + j).copied()
    }
}

/// Checks that `knots` is a single-span clamped Bézier knot vector of degree `deg` on `[0, 1]`.
fn is_single_span_bezier_knots(knots: &[f64], deg: usize) -> bool {
    deg >= 1
        && knots.len() == 2 * (deg + 1)
        && knots.iter().take(deg + 1).all(|&k| k == 0.0)
        && knots.iter().skip(deg + 1).all(|&k| k == 1.0)
}

/// Certifies directly on the built single-span rational [`NurbsSurface<3>`] sector nets
/// that `axis . (S_u(u, v) x S_v(u, v)) > 0` for all `(u, v) in [0, 1]^2` on every sector.
///
/// Uses outward-rounded [`Ivl`] arithmetic throughout:
/// - reads each surface's stored homogeneous control points `(w_ij P_ij, w_ij)` directly,
/// - shifts each sector by its midpoint `O_k` via the exact derivative-preserving identity
///   `A_tilde = A - w O_k` (eliminating coordinate-offset cancellation far from the origin),
/// - applies exact outward-rounded de Casteljau midpoint subdivision and Bernstein convex-hull
///   bounds on `(W, A_tilde, A_tilde_u, A_tilde_v, W_u, W_v)` to bound
///   `a . (S_u x S_v) = a . ((W A_u - W_u A) x (W A_v - W_v A)) / (W^4 du dv)`,
/// - charges `budget` and polls `stop` on every midpoint check and every sub-patch box.
pub fn certify_sheet_no_fold(
    surfaces: &[NurbsSurface<3>],
    axis: UnitVec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NoFoldCert, GeneralHoleError> {
    if surfaces.is_empty() {
        return Err(GeneralHoleError::TooFewSides { count: 0 });
    }
    let axis_vec = axis.as_vec();
    let axis_ivl = vec3_ivl(axis_vec);
    let mut steps: u64 = 0;
    let mut min_dot_lo = f64::INFINITY;

    // 1. Validate single-span Bézier structure and run fast midpoint check across all sectors.
    let mut sector_origins = Vec::with_capacity(surfaces.len());
    for (k, surf) in surfaces.iter().enumerate() {
        stop.check()?;
        budget.charge(1)?;
        steps += 1;

        let du_deg = surf.degree(ParamAxis::U);
        let dv_deg = surf.degree(ParamAxis::V);
        if !is_single_span_bezier_knots(surf.knots(ParamAxis::U), du_deg)
            || !is_single_span_bezier_knots(surf.knots(ParamAxis::V), dv_deg)
        {
            return Err(GeneralHoleError::DegenerateBoundary { side: k });
        }

        let Ok(jet) = surf.jet::<1>([0.5, 0.5], [Approach::Above; 2]) else {
            return Ok(NoFoldCert {
                proved: false,
                steps,
                min_dot_lo: f64::NEG_INFINITY,
            });
        };
        let p_mid = Point3::from_array(jet.point());
        let su = Vec3::from_array(jet.get(1, 0).unwrap_or([0.0; 3]));
        let sv = Vec3::from_array(jet.get(0, 1).unwrap_or([0.0; 3]));
        let dot = axis_vec.dot(su.cross(sv));
        if !dot.is_finite() || dot <= 0.0 {
            return Ok(NoFoldCert {
                proved: false,
                steps,
                min_dot_lo: dot,
            });
        }
        sector_origins.push(p_mid);
    }

    // 2. Certify each sector net via LIFO outward-rounded de Casteljau subdivision.
    let mut stack: Vec<(f64, f64, f64, f64, BezierIvlNet)> = Vec::with_capacity(64);

    for (k, surf) in surfaces.iter().enumerate() {
        let origin = sector_origins.get(k).copied().unwrap_or(Point3::ORIGIN);
        let Some(root_net) = extract_shifted_bezier_net(surf, origin) else {
            return Err(GeneralHoleError::DegenerateBoundary { side: k });
        };
        let is_cusp_corner = sector_has_corner_cusp(surf);

        stack.clear();
        stack.push((0.0, 1.0, 0.0, 1.0, root_net));

        while let Some((u0, u1, v0, v1, net)) = stack.pop() {
            stop.check()?;
            budget.charge(1)?;
            steps += 1;

            let u_mid = 0.5 * (u0 + u1);
            let v_mid = 0.5 * (v0 + v1);
            let Ok(jet) = surf.jet::<1>([u_mid, v_mid], [Approach::Above; 2]) else {
                return Ok(NoFoldCert {
                    proved: false,
                    steps,
                    min_dot_lo: f64::NEG_INFINITY,
                });
            };
            let pt_mid = Point3::from_array(jet.point());
            let su = Vec3::from_array(jet.get(1, 0).unwrap_or([0.0; 3]));
            let sv = Vec3::from_array(jet.get(0, 1).unwrap_or([0.0; 3]));
            let dot_mid = axis_vec.dot(su.cross(sv));
            if !dot_mid.is_finite() || dot_mid <= 0.0 {
                return Ok(NoFoldCert {
                    proved: false,
                    steps,
                    min_dot_lo: dot_mid,
                });
            }

            let du = u1 - u0;
            let dv = v1 - v0;
            let local_shift = pt_mid - origin;
            let dot_ivl = enclose_bezier_dot(&net, local_shift, du, dv, axis_ivl);

            if dot_ivl.lo > 0.0 {
                min_dot_lo = min_dot_lo.min(dot_ivl.lo);
                continue;
            }
            if is_cusp_corner
                && u1 == 1.0
                && v1 == 1.0
                && prove_cusp_corner_positive(&net, local_shift, axis_vec)
            {
                min_dot_lo = min_dot_lo.min(0.0);
                continue;
            }
            if dot_ivl.hi <= 0.0 {
                return Ok(NoFoldCert {
                    proved: false,
                    steps,
                    min_dot_lo: dot_ivl.hi,
                });
            }
            if du.max(dv) <= MIN_BOX_WIDTH {
                return Ok(NoFoldCert {
                    proved: false,
                    steps,
                    min_dot_lo: dot_ivl.lo,
                });
            }

            if du >= dv {
                let (left, right) = split_bezier_u(&net);
                stack.push((u_mid, u1, v0, v1, right));
                stack.push((u0, u_mid, v0, v1, left));
            } else {
                let (left, right) = split_bezier_v(&net);
                stack.push((u0, u1, v_mid, v1, right));
                stack.push((u0, u1, v0, v_mid, left));
            }
        }
    }

    Ok(NoFoldCert {
        proved: true,
        steps,
        min_dot_lo,
    })
}

/// Returns `true` iff sector `surf` has a sharp-edge cusp corner (`SpringForm::Crease`) at
/// `(u, v) = (1, 1)`, where the two outer boundary tangents `P_{p,q} - P_{p-1,q}` and
/// `P_{p,q} - P_{p,q-1}` are collinear and same-sense along the sharp edge (`S_u x S_v = 0`).
fn sector_has_corner_cusp(surf: &NurbsSurface<3>) -> bool {
    let p = surf.degree(ParamAxis::U);
    let q = surf.degree(ParamAxis::V);
    if p == 0 || q == 0 {
        return false;
    }
    let (Some((p_pq, _)), Some((p_u, _)), Some((p_v, _))) = (
        surface_control_pw(surf, p, q),
        surface_control_pw(surf, p - 1, q),
        surface_control_pw(surf, p, q - 1),
    ) else {
        return false;
    };
    let tu = p_pq - p_u;
    let tv = p_pq - p_v;
    let lu = tu.length();
    let lv = tv.length();
    lu > 1.0e-12 && lv > 1.0e-12 && tu.dot(tv) > 0.0 && tu.cross(tv).length() <= 1.0e-7 * lu * lv
}

/// Proves `axis . (S_u x S_v) > 0` strictly everywhere on a sub-patch touching a crease cusp
/// `(u, v) = (1, 1)` except at the cusp corner itself: computes the exact 2D Bernstein
/// polynomial `o = det([h, h_u, h_v, [axis, 0]])` on the sub-patch and verifies that the
/// `(deg_u, deg_v)` corner coefficient vanishes to rounding while every other Bernstein
/// coefficient is strictly positive above the rounding bound.
fn prove_cusp_corner_positive(net: &BezierIvlNet, local_shift: Vec3, axis: Vec3) -> bool {
    let mut pts = Vec::with_capacity(net.pts.len());
    for h in &net.pts {
        let w = 0.5 * (h[3].lo + h[3].hi);
        if !(w.is_finite() && w > 0.0) {
            return false;
        }
        let ax = 0.5 * (h[0].lo + h[0].hi) - w * local_shift.x;
        let ay = 0.5 * (h[1].lo + h[1].hi) - w * local_shift.y;
        let az = 0.5 * (h[2].lo + h[2].hi) - w * local_shift.z;
        pts.push([ax, ay, az, w]);
    }
    let hom = HomNet {
        p: net.p,
        q: net.q,
        pts,
    };
    let Ok([_, _, _, o]) = fundamentals(&hom, axis) else {
        return false;
    };
    let o_mid = o.f.eval(0.5, 0.5);
    if !o_mid.is_finite() || o_mid == 0.0 {
        return false;
    }
    let o_signed = if o_mid > 0.0 { o } else { o.scale(-1.0) };
    let max_c = o_signed.f.max_abs_coefficient();
    let tol = o_signed.err.max(CURVATURE_REL_SLACK * max_c);
    let Some((&corner_c, rest)) = o_signed.f.coefficients().split_last() else {
        return false;
    };
    corner_c.abs() <= tol && rest.iter().all(|&c| c > tol)
}

/// Extracts the `(p + 1) x (q + 1)` interval homogeneous control net `[w_ij (P_ij - origin), w_ij]`
/// directly from `surf`'s stored homogeneous or Cartesian control points.
fn extract_shifted_bezier_net(surf: &NurbsSurface<3>, origin: Point3) -> Option<BezierIvlNet> {
    let p = surf.degree(ParamAxis::U);
    let q = surf.degree(ParamAxis::V);
    let ox = Ivl::from(origin.x);
    let oy = Ivl::from(origin.y);
    let oz = Ivl::from(origin.z);
    let mut pts = Vec::with_capacity((p + 1) * (q + 1));

    if let (Some(wp), Some(ws)) = (surf.weighted_points(), surf.weights()) {
        for i in 0..=p {
            for j in 0..=q {
                let &[wx, wy, wz] = wp.get(i, j)?;
                let &w = ws.get(i, j)?;
                if !w.is_finite() || w <= 0.0 {
                    return None;
                }
                let wi = Ivl::from(w);
                pts.push([
                    Ivl::from(wx) - wi * ox,
                    Ivl::from(wy) - wi * oy,
                    Ivl::from(wz) - wi * oz,
                    wi,
                ]);
            }
        }
    } else {
        let ctrl = surf.points();
        let one = Ivl::from(1.0);
        for i in 0..=p {
            for j in 0..=q {
                let &[px, py, pz] = ctrl.get(i, j)?;
                pts.push([
                    Ivl::from(px) - ox,
                    Ivl::from(py) - oy,
                    Ivl::from(pz) - oz,
                    one,
                ]);
            }
        }
    }
    Some(BezierIvlNet { p, q, pts })
}

/// Outward-rounded Bernstein convex-hull enclosure of `axis . (S_u x S_v)` over a degree-`(p, q)`
/// rational Bézier sub-patch spanning `[u0, u0 + du] x [v0, v0 + dv]`.
fn enclose_bezier_dot(
    net: &BezierIvlNet,
    local_shift: Vec3,
    du: f64,
    dv: f64,
    axis_ivl: Vec3<Ivl>,
) -> Ivl {
    let p = net.p;
    let q = net.q;
    let cols = q + 1;
    let sx = Ivl::from(local_shift.x);
    let sy = Ivl::from(local_shift.y);
    let sz = Ivl::from(local_shift.z);

    // Shift A_tilde = A - w * local_shift in outward-rounded Ivl (preserves w A_u - w_u A identically).
    let mut a_loc: Vec<[Ivl; 3]> = Vec::with_capacity(net.pts.len());
    let mut w_hull: Option<Ivl> = None;
    let mut ax_hull: Option<Ivl> = None;
    let mut ay_hull: Option<Ivl> = None;
    let mut az_hull: Option<Ivl> = None;

    for h in &net.pts {
        let w = h[3];
        let ax = h[0] - w * sx;
        let ay = h[1] - w * sy;
        let az = h[2] - w * sz;
        a_loc.push([ax, ay, az]);
        w_hull = Some(w_hull.map_or(w, |acc| acc.hull(w)));
        ax_hull = Some(ax_hull.map_or(ax, |acc| acc.hull(ax)));
        ay_hull = Some(ay_hull.map_or(ay, |acc| acc.hull(ay)));
        az_hull = Some(az_hull.map_or(az, |acc| acc.hull(az)));
    }

    let (Some(w_h), Some(ax_h), Some(ay_h), Some(az_h)) = (w_hull, ax_hull, ay_hull, az_hull)
    else {
        return Ivl::whole();
    };
    if !w_h.lo.is_finite() || w_h.lo <= 0.0 {
        return Ivl::whole();
    }

    let pf = Ivl::from(p as f64);
    let qf = Ivl::from(q as f64);

    // Local u-derivative hulls: p * (P_{i+1,j} - P_{i,j}).
    let mut aux_h: Option<Ivl> = None;
    let mut auy_h: Option<Ivl> = None;
    let mut auz_h: Option<Ivl> = None;
    let mut wu_h: Option<Ivl> = None;
    for i in 0..p {
        for j in 0..=q {
            let Some(&c0) = a_loc.get(i * cols + j) else {
                return Ivl::whole();
            };
            let Some(&c1) = a_loc.get((i + 1) * cols + j) else {
                return Ivl::whole();
            };
            let dx = pf * (c1[0] - c0[0]);
            let dy = pf * (c1[1] - c0[1]);
            let dz = pf * (c1[2] - c0[2]);
            aux_h = Some(aux_h.map_or(dx, |acc| acc.hull(dx)));
            auy_h = Some(auy_h.map_or(dy, |acc| acc.hull(dy)));
            auz_h = Some(auz_h.map_or(dz, |acc| acc.hull(dz)));
            let (Some(h0), Some(h1)) = (net.get(i, j), net.get(i + 1, j)) else {
                return Ivl::whole();
            };
            let dw = pf * (h1[3] - h0[3]);
            wu_h = Some(wu_h.map_or(dw, |acc| acc.hull(dw)));
        }
    }

    // Local v-derivative hulls: q * (P_{i,j+1} - P_{i,j}).
    let mut avx_h: Option<Ivl> = None;
    let mut avy_h: Option<Ivl> = None;
    let mut avz_h: Option<Ivl> = None;
    let mut wv_h: Option<Ivl> = None;
    for i in 0..=p {
        for j in 0..q {
            let Some(&c0) = a_loc.get(i * cols + j) else {
                return Ivl::whole();
            };
            let Some(&c1) = a_loc.get(i * cols + j + 1) else {
                return Ivl::whole();
            };
            let dx = qf * (c1[0] - c0[0]);
            let dy = qf * (c1[1] - c0[1]);
            let dz = qf * (c1[2] - c0[2]);
            avx_h = Some(avx_h.map_or(dx, |acc| acc.hull(dx)));
            avy_h = Some(avy_h.map_or(dy, |acc| acc.hull(dy)));
            avz_h = Some(avz_h.map_or(dz, |acc| acc.hull(dz)));
            let (Some(h0), Some(h1)) = (net.get(i, j), net.get(i, j + 1)) else {
                return Ivl::whole();
            };
            let dw = qf * (h1[3] - h0[3]);
            wv_h = Some(wv_h.map_or(dw, |acc| acc.hull(dw)));
        }
    }

    let (Some(aux), Some(auy), Some(auz), Some(wu), Some(avx), Some(avy), Some(avz), Some(wv)) =
        (aux_h, auy_h, auz_h, wu_h, avx_h, avy_h, avz_h, wv_h)
    else {
        return Ivl::whole();
    };

    let a_vec = Vec3::new(ax_h, ay_h, az_h);
    let au_vec = Vec3::new(aux, auy, auz);
    let av_vec = Vec3::new(avx, avy, avz);

    // Local derivative numerators: Nu = W A_u - W_u A = W^2 du S_u, Nv = W A_v - W_v A = W^2 dv S_v.
    let nu = au_vec * w_h - a_vec * wu;
    let nv = av_vec * w_h - a_vec * wv;

    let dot_num = enclose_dot_cross_centred(axis_ivl, nu, nv);
    let denom = w_h.square().square() * (Ivl::from(du) * Ivl::from(dv));
    if !denom.lo.is_finite() || denom.lo <= 0.0 {
        return Ivl::whole();
    }
    dot_num / denom
}

/// Midpoint average `(a + b) * 0.5` of two interval homogeneous 4-vectors.
#[inline]
fn hom_mid(a: HomIvl, b: HomIvl) -> HomIvl {
    let half = Ivl::from(0.5);
    [
        (a[0] + b[0]) * half,
        (a[1] + b[1]) * half,
        (a[2] + b[2]) * half,
        (a[3] + b[3]) * half,
    ]
}

/// Outward-rounded de Casteljau midpoint split (`t = 0.5`) of a degree-`(m - 1)` homogeneous curve.
fn split_bezier_ivl(pts: &[HomIvl]) -> (Vec<HomIvl>, Vec<HomIvl>) {
    let m = pts.len();
    let mut work = pts.to_vec();
    let mut left = Vec::with_capacity(m);
    let mut right = vec![[Ivl::from(0.0); 4]; m];
    if let Some(&first) = work.first() {
        left.push(first);
    }
    if let (Some(last_dst), Some(&last_src)) = (right.last_mut(), work.last()) {
        *last_dst = last_src;
    }
    for r in 1..m {
        let len = m - r;
        for i in 0..len {
            if let (Some(&a), Some(&b)) = (work.get(i), work.get(i + 1))
                && let Some(slot) = work.get_mut(i)
            {
                *slot = hom_mid(a, b);
            }
        }
        if let Some(&first) = work.first() {
            left.push(first);
        }
        if let (Some(dst), Some(&src)) = (right.get_mut(m - 1 - r), work.get(len - 1)) {
            *dst = src;
        }
    }
    (left, right)
}

/// Splits a degree-`(p, q)` interval homogeneous net in `v` at `v = 0.5`.
fn split_bezier_v(net: &BezierIvlNet) -> (BezierIvlNet, BezierIvlNet) {
    let cols = net.q + 1;
    let mut l_pts = Vec::with_capacity(net.pts.len());
    let mut r_pts = Vec::with_capacity(net.pts.len());
    for row in net.pts.chunks(cols) {
        let (l, r) = split_bezier_ivl(row);
        l_pts.extend_from_slice(&l);
        r_pts.extend_from_slice(&r);
    }
    (
        BezierIvlNet {
            p: net.p,
            q: net.q,
            pts: l_pts,
        },
        BezierIvlNet {
            p: net.p,
            q: net.q,
            pts: r_pts,
        },
    )
}

/// Splits a degree-`(p, q)` interval homogeneous net in `u` at `u = 0.5`.
fn split_bezier_u(net: &BezierIvlNet) -> (BezierIvlNet, BezierIvlNet) {
    let rows = net.p + 1;
    let cols = net.q + 1;
    let mut l_pts = vec![[Ivl::from(0.0); 4]; net.pts.len()];
    let mut r_pts = vec![[Ivl::from(0.0); 4]; net.pts.len()];
    let mut col_buf = Vec::with_capacity(rows);
    for j in 0..cols {
        col_buf.clear();
        for i in 0..rows {
            col_buf.push(net.get(i, j).unwrap_or_else(|| [Ivl::from(0.0); 4]));
        }
        let (l, r) = split_bezier_ivl(&col_buf);
        for i in 0..rows {
            if let (Some(dst), Some(&lv)) = (l_pts.get_mut(i * cols + j), l.get(i)) {
                *dst = lv;
            }
            if let (Some(dst), Some(&rv)) = (r_pts.get_mut(i * cols + j), r.get(i)) {
                *dst = rv;
            }
        }
    }
    (
        BezierIvlNet {
            p: net.p,
            q: net.q,
            pts: l_pts,
        },
        BezierIvlNet {
            p: net.p,
            q: net.q,
            pts: r_pts,
        },
    )
}

/// Bernstein halving depth for local curvature nonnegativity checks.
pub(super) const BULGE_BERNSTEIN_DEPTH: usize = 8;
/// Relative floating-point slack (`1e-12` of the largest coefficient) accepted in Pass 1's
/// homogeneous curvature nonnegativity checks (alongside [`Bounded`]'s carried arithmetic error).
pub(super) const CURVATURE_REL_SLACK: f64 = 1.0e-12;
/// Minimum `(u, v)` box width for the supporting-plane fallback bound.
const MIN_BULGE_BOX: f64 = 1.0e-3;
/// Maximum de Casteljau subdivision depth for the global hull upper bound in Pass 2.
const MAX_HULL_DEPTH: u8 = 18;
/// Maximum de Casteljau sub-patch visits per [`prove_global_support_bound`] call.
const MAX_HULL_POPS: usize = 256;
/// Maximum outer sub-patch visits in Pass 2 before returning [`BulgeOutcome::Undecided`].
const MAX_PASS2_BOXES: usize = 4096;

/// Metered, stoppable version of [`Bounded::nonneg`]: certifies whether `b >= -eps` (accounting
/// for carried arithmetic rounding `b.err` at every [`Bounded::quarter`] split) over `[0, 1]^2`
/// up to subdivision depth `depth`, charging `budget` and polling `stop` on every visited piece.
pub(super) fn bounded_nonneg_metered(
    b: &Bounded,
    eps: f64,
    depth: usize,
    steps: &mut u64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Nonneg, GeneralHoleError> {
    if !b.is_finite() || !eps.is_finite() {
        return Ok(Nonneg::Undecided);
    }
    let mut stack: Vec<(usize, Bounded)> = Vec::with_capacity(64);
    stack.push((depth, b.clone()));
    let mut any_undecided = false;

    while let Some((d, cur)) = stack.pop() {
        stop.check()?;
        budget.charge(1)?;
        *steps += 1;

        let tol = eps.max(cur.err);
        let coeffs = cur.f.coefficients();
        let (du, dv) = cur.f.degrees();
        let cols = dv + 1;
        let corner_idxs = [0, dv, du * cols, du * cols + dv];
        for ci in corner_idxs {
            if let Some(&cv) = coeffs.get(ci)
                && (cv < -tol || !cv.is_finite())
            {
                return Ok(Nonneg::Refuted);
            }
        }

        let mut min_c = f64::INFINITY;
        for &c in coeffs {
            if !c.is_finite() {
                return Ok(Nonneg::Undecided);
            }
            if c < min_c {
                min_c = c;
            }
        }
        if min_c >= -tol {
            continue;
        }
        if d == 0 {
            any_undecided = true;
            continue;
        }
        stack.push((d - 1, cur.quarter(Half::Upper, Half::Upper)));
        stack.push((d - 1, cur.quarter(Half::Upper, Half::Lower)));
        stack.push((d - 1, cur.quarter(Half::Lower, Half::Upper)));
        stack.push((d - 1, cur.quarter(Half::Lower, Half::Lower)));
    }

    Ok(if any_undecided {
        Nonneg::Undecided
    } else {
        Nonneg::Proved
    })
}

/// Certifies via metered Bernstein subdivision that the 2x2 symmetric second fundamental form
/// `[[l_s, m], [m, n_s]]` (with `disc = l_s * n_s - m^2`) is positive semidefinite over
/// `[0, 1]^2` down to [`CURVATURE_REL_SLACK`].
///
/// Checks `disc >= -eps_d` first, then `l_s >= -eps_l` and `n_s >= -eps_n`. When `disc` is proved
/// and one diagonal form is `Undecided` (not `Refuted`) — e.g. touching zero tangentially at a
/// developable corner while the orthogonal curvature stays strictly positive — falls back to
/// Sylvester's trace-and-determinant criterion: proving `trace = l_s + n_s >= floor > 0`
/// continuously over `[0, 1]^2` certifies both eigenvalues are nonnegative down to
/// `-(eps_d + disc.err) / (0.5 * floor)`.
pub(super) fn prove_second_form_psd_metered(
    l_s: &Bounded,
    n_s: &Bounded,
    disc: &Bounded,
    steps: &mut u64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GeneralHoleError> {
    let disc_eps = CURVATURE_REL_SLACK * disc.f.max_abs_coefficient();
    if bounded_nonneg_metered(disc, disc_eps, BULGE_BERNSTEIN_DEPTH, steps, budget, stop)?
        != Nonneg::Proved
    {
        return Ok(false);
    }
    let l_eps = CURVATURE_REL_SLACK * l_s.f.max_abs_coefficient();
    let n_eps = CURVATURE_REL_SLACK * n_s.f.max_abs_coefficient();
    let l_res = bounded_nonneg_metered(l_s, l_eps, BULGE_BERNSTEIN_DEPTH, steps, budget, stop)?;
    if l_res == Nonneg::Refuted {
        return Ok(false);
    }
    let n_res = bounded_nonneg_metered(n_s, n_eps, BULGE_BERNSTEIN_DEPTH, steps, budget, stop)?;
    if n_res == Nonneg::Refuted {
        return Ok(false);
    }
    if l_res == Nonneg::Proved && n_res == Nonneg::Proved {
        return Ok(true);
    }
    // Sylvester fallback: `disc >= -disc_tol` is proved and neither diagonal is refuted.
    // Proving `trace = l_s + n_s >= floor > 0` continuously on `[0, 1]^2` certifies PSD everywhere.
    let Ok(trace) = l_s.add_scaled(n_s, 1.0) else {
        return Ok(false);
    };
    let trace_scale = trace.f.max_abs_coefficient();
    if !(trace_scale.is_finite() && trace_scale > 0.0) {
        return Ok(false);
    }
    let disc_tol = disc_eps + disc.err;
    let floor = (1.0e-5 * trace_scale).max(2.0e6 * (disc_tol / trace_scale));
    let (p, q) = trace.f.degrees();
    let shifted_coeffs: Vec<f64> = trace.f.coefficients().iter().map(|&c| c - floor).collect();
    let Ok(shifted_f) = Bernstein2::new(p, q, shifted_coeffs) else {
        return Ok(false);
    };
    let shifted_err = trace.err + f64::EPSILON * (trace_scale + floor);
    if !(floor > 1.0e3 * shifted_err && shifted_err.is_finite()) {
        return Ok(false);
    }
    let shifted = Bounded {
        f: shifted_f,
        err: shifted_err,
    };
    Ok(
        bounded_nonneg_metered(&shifted, 0.0, BULGE_BERNSTEIN_DEPTH, steps, budget, stop)?
            == Nonneg::Proved,
    )
}

/// Certifies directly on the built single-span rational [`NurbsSurface<3>`] sector nets
/// that a same-sign corner bends away from `bulge_away_from` with no hollow strictly deeper than
/// `limit` (typically [`super::BULGE_HOLLOW_LIMIT`], `1e-5 mm`; depths up to and including
/// `limit` are accepted).
///
/// Runs in two charged, stoppable passes:
/// 1. **Metered Bernstein curvature check (`s l, s n, l n - m^2 >= -1e-12 * max_coeff`):**
///    evaluates the homogeneous fundamental forms `l, m, n, o` with rigorous rounding bounds
///    ([`Bounded`]) on every shifted/scaled sector net and checks via [`bounded_nonneg_metered`]
///    that `o` keeps one sign `s` and `s l`, `s n`, `l n - m^2` stay nonnegative down to
///    `-1e-12` of each polynomial's largest coefficient (plus carried [`Bounded`] rounding error)
///    over `[0, 1]^2`. Every subdivided polynomial piece is charged to `budget` and checked
///    against `stop`.
/// 2. **Outward-rounded supporting-plane depth bound:** if Pass 1 does not prove (e.g. a tiny
///    inflection spot or a genuine hollow), subdivides each sector via outward-rounded de
///    Casteljau to either prove `depth(q, conv(S)) <= limit` everywhere ([`BulgeOutcome::Proved`]),
///    certify a surface point strictly inside a tetrahedron of surface points by more than
///    `limit` ([`BulgeOutcome::Hollow`]), or stop cleanly at `MIN_BULGE_BOX` with
///    [`BulgeOutcome::Undecided`] without reporting a fabricated hollow depth.
pub fn certify_sheet_bulge(
    surfaces: &[NurbsSurface<3>],
    bulge_away_from: UnitVec3,
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BulgeCert, GeneralHoleError> {
    if surfaces.is_empty() {
        return Err(GeneralHoleError::TooFewSides { count: 0 });
    }
    let mut sum = Vec3::ZERO;
    let mut count: usize = 0;
    for (k, surf) in surfaces.iter().enumerate() {
        stop.check()?;
        budget.charge(1)?;
        let p = surf.degree(ParamAxis::U);
        let q = surf.degree(ParamAxis::V);
        if p == 0
            || q == 0
            || !is_single_span_bezier_knots(surf.knots(ParamAxis::U), p)
            || !is_single_span_bezier_knots(surf.knots(ParamAxis::V), q)
        {
            return Err(GeneralHoleError::DegenerateBoundary { side: k });
        }
        for i in 0..=p {
            for j in 0..=q {
                let Some((pt, w)) = surface_control_pw(surf, i, j) else {
                    return Err(GeneralHoleError::DegenerateBoundary { side: k });
                };
                if !(w.is_finite() && w > 0.0) {
                    return Err(GeneralHoleError::DegenerateBoundary { side: k });
                }
                sum += pt.to_vec();
                count += 1;
            }
        }
    }
    let origin = Point3::ORIGIN + sum * (1.0 / (count.max(1) as f64));
    let mut scale = 0.0_f64;
    for surf in surfaces {
        let p = surf.degree(ParamAxis::U);
        let q = surf.degree(ParamAxis::V);
        for i in 0..=p {
            for j in 0..=q {
                if let Some((pt, _)) = surface_control_pw(surf, i, j) {
                    scale = scale.max((pt - origin).length());
                }
            }
        }
    }
    let inv_scale = if scale > 1.0e-12 { 1.0 / scale } else { 1.0 };
    let mut local_nets = Vec::with_capacity(surfaces.len());
    for (k, surf) in surfaces.iter().enumerate() {
        let Some(net) = extract_scaled_hom_net(surf, origin, inv_scale) else {
            return Err(GeneralHoleError::DegenerateBoundary { side: k });
        };
        local_nets.push(net);
    }
    certify_sheet_bulge_with_local(
        surfaces,
        &local_nets,
        origin,
        0.0,
        bulge_away_from,
        limit,
        budget,
        stop,
    )
}

/// Same-sign bulge certification using the full-precision pre-world-shift `local_nets` for
/// Pass 1, carrying the certified outward-rounded displacement `world_shift_err` (in mm)
/// introduced when shifting `local_nets` back into world-space `surfaces`.
///
/// By the convex-hull property of rational Bézier surfaces, moving every point of a surface by at
/// most `world_shift_err` can increase its depth below its own convex hull by at most
/// `2 * world_shift_err`. Thus whenever Pass 1 proves `local_nets` convex and
/// `round_up(2 * world_shift_err) <= limit`, the stitched world-space `surfaces` are certified
/// hollow by at most `round_up(2 * world_shift_err) <= limit` even when the corner sits tens of
/// metres from the world origin.
#[allow(clippy::too_many_arguments)]
pub(crate) fn certify_sheet_bulge_with_local(
    surfaces: &[NurbsSurface<3>],
    local_nets: &[HomNet],
    origin: Point3,
    world_shift_err: f64,
    bulge_away_from: UnitVec3,
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BulgeCert, GeneralHoleError> {
    if surfaces.is_empty() || local_nets.len() != surfaces.len() {
        return Err(GeneralHoleError::TooFewSides { count: 0 });
    }
    let tol = limit.max(0.0);
    let mut steps: u64 = 0;

    // 1. Validate single-span Bézier structure and positive weights on every world surface.
    for (k, surf) in surfaces.iter().enumerate() {
        stop.check()?;
        budget.charge(1)?;
        steps += 1;
        let p = surf.degree(ParamAxis::U);
        let q = surf.degree(ParamAxis::V);
        if p == 0
            || q == 0
            || !is_single_span_bezier_knots(surf.knots(ParamAxis::U), p)
            || !is_single_span_bezier_knots(surf.knots(ParamAxis::V), q)
        {
            return Err(GeneralHoleError::DegenerateBoundary { side: k });
        }
        for i in 0..=p {
            for j in 0..=q {
                let Some((_, w)) = surface_control_pw(surf, i, j) else {
                    return Err(GeneralHoleError::DegenerateBoundary { side: k });
                };
                if !(w.is_finite() && w > 0.0) {
                    return Err(GeneralHoleError::DegenerateBoundary { side: k });
                }
            }
        }
    }

    // 2. Pass 1: metered Bernstein local curvature check on every full-precision corner-local
    //    sector net (within `CURVATURE_REL_SLACK = 1e-12` of each polynomial's largest
    //    coefficient). Only accepted when the certified world-shift hull-depth slack
    //    `2 * world_shift_err` fits inside `tol`.
    let shift_slack = if world_shift_err > 0.0 {
        round_up(2.0 * world_shift_err)
    } else {
        0.0
    };
    let e_vec = bulge_away_from.as_vec();
    let mut all_bernstein_convex = shift_slack.is_finite() && shift_slack <= tol;

    if all_bernstein_convex {
        for net in local_nets {
            stop.check()?;
            budget.charge(1)?;
            steps += 1;

            let Ok([mut l, mut m, mut n, o]) = fundamentals(net, e_vec) else {
                all_bernstein_convex = false;
                break;
            };

            // Zero rounding noise on any outer boundary that lies on a constant-normal plane
            // (normal is constant along that boundary, so the tangential second derivatives vanish).
            if rows_coplanar(net, net.p.saturating_sub(1), net.p) {
                zero_last_row(&mut m);
                zero_last_row(&mut n);
            }
            if cols_coplanar(net, net.q.saturating_sub(1), net.q) {
                zero_last_col(&mut l);
                zero_last_col(&mut m);
            }

            let o_scale = o.f.max_abs_coefficient();
            let o_eps = CURVATURE_REL_SLACK * o_scale;
            let sign = if bounded_nonneg_metered(
                &o,
                o_eps,
                BULGE_BERNSTEIN_DEPTH,
                &mut steps,
                budget,
                stop,
            )? == Nonneg::Proved
            {
                1.0
            } else if bounded_nonneg_metered(
                &o.scale(-1.0),
                o_eps,
                BULGE_BERNSTEIN_DEPTH,
                &mut steps,
                budget,
                stop,
            )? == Nonneg::Proved
            {
                -1.0
            } else {
                all_bernstein_convex = false;
                break;
            };

            let Ok(disc) = l.mul(&n).and_then(|ln| ln.add_scaled(&m.mul(&m)?, -1.0)) else {
                all_bernstein_convex = false;
                break;
            };

            if !prove_second_form_psd_metered(
                &l.scale(sign),
                &n.scale(sign),
                &disc,
                &mut steps,
                budget,
                stop,
            )? {
                all_bernstein_convex = false;
                break;
            }
        }
    }

    if all_bernstein_convex {
        return Ok(BulgeCert {
            proved: true,
            outcome: BulgeOutcome::Proved,
            steps,
            max_hollow_depth: shift_slack,
            worst_at: origin,
        });
    }

    // 3. Pass 2: outward-rounded supporting-plane hull-depth bound and certified refutation.
    //    Sample actual evaluated surface points (shifted by `origin`) for witness search and
    //    rigorous tetrahedron refutation, and extract outward-rounded Bézier nets for sound
    //    upper bounds over the entire continuous surface S.
    let mut root_nets = Vec::with_capacity(surfaces.len());
    let mut samples: Vec<Vec3> = Vec::with_capacity(surfaces.len() * 25);
    for (k, surf) in surfaces.iter().enumerate() {
        stop.check()?;
        budget.charge(1)?;
        steps += 1;
        let Some(net) = extract_shifted_bezier_net(surf, origin) else {
            return Err(GeneralHoleError::DegenerateBoundary { side: k });
        };
        root_nets.push(net);
        for iu in 0..=4 {
            let u = f64::from(iu) * 0.25;
            for iv in 0..=4 {
                let v = f64::from(iv) * 0.25;
                if let Ok(jet) = surf.jet::<0>([u, v], [Approach::Above; 2]) {
                    let pt = Point3::from_array(jet.point());
                    samples.push(pt - origin);
                }
            }
        }
    }

    let outward_hint = -e_vec;
    let mut max_proved_depth = 0.0_f64;
    let mut stack: Vec<(f64, f64, f64, f64, BezierIvlNet)> = Vec::with_capacity(64);
    let mut hull_stack: Vec<(u8, BezierIvlNet)> = Vec::with_capacity(64);
    let mut outer_boxes: usize = 0;

    for (k, surf) in surfaces.iter().enumerate() {
        let Some(root_net) = root_nets.get(k).cloned() else {
            return Err(GeneralHoleError::DegenerateBoundary { side: k });
        };
        stack.clear();
        stack.push((0.0, 1.0, 0.0, 1.0, root_net));

        while let Some((u0, u1, v0, v1, net)) = stack.pop() {
            stop.check()?;
            budget.charge(1)?;
            steps += 1;
            outer_boxes += 1;

            let u_mid = 0.5 * (u0 + u1);
            let v_mid = 0.5 * (v0 + v1);
            let Ok(jet) = surf.jet::<1>([u_mid, v_mid], [Approach::Above; 2]) else {
                return Ok(BulgeCert {
                    proved: false,
                    outcome: BulgeOutcome::Undecided,
                    steps,
                    max_hollow_depth: 0.0,
                    worst_at: origin,
                });
            };
            let q_mid_world = Point3::from_array(jet.point());
            let q_mid = q_mid_world - origin;
            let su = Vec3::from_array(jet.get(1, 0).unwrap_or([0.0; 3]));
            let sv = Vec3::from_array(jet.get(0, 1).unwrap_or([0.0; 3]));
            let n_raw = su.cross(sv);
            let n_init = if let Some(nu) = n_raw.normalized() {
                if nu.as_vec().dot(outward_hint) >= 0.0 {
                    nu.as_vec()
                } else {
                    -nu.as_vec()
                }
            } else {
                outward_hint
            };

            // Search for the best supporting unit direction `u_best` at `q_mid`, collecting
            // extreme sample points along the way for rigorous tetrahedron refutation.
            let (u_best, sample_depth, witness_pts) =
                find_supporting_direction(q_mid, n_init, &samples);

            // Fast rigorous refutation: if `q_mid` lies strictly inside a tetrahedron of 4
            // actual surface points at distance strictly greater than `tol` from all 4 faces,
            // `q_mid` is certified hollow by at least `tet_depth` (exact `tol` stays accepted).
            if sample_depth > tol
                && let Some(tet_depth) = certified_tetrahedron_depth(q_mid, &witness_pts)
                && tet_depth > tol
            {
                return Ok(BulgeCert {
                    proved: false,
                    outcome: BulgeOutcome::Hollow,
                    steps,
                    max_hollow_depth: tet_depth,
                    worst_at: q_mid_world,
                });
            }

            // Sound interval upper bound on `max_{q in B, p in S} (p - q) . u_best`:
            // since `q_mid in S`, `max_{p in S} (p . u_best) >= q_mid . u_best`, so the global
            // bound can only be `<= tol` once `q_mid . u_best - q_dot_lo <= tol`.
            if sample_depth <= tol {
                let u_ivl = vec3_ivl(u_best);
                let q_dot_lo = bezier_dot_range(&net, u_ivl).lo;
                let q_dot_mid = q_mid.dot(u_best);
                if q_dot_lo.is_finite() && q_dot_mid - q_dot_lo <= tol {
                    let bound = prove_global_support_bound(
                        &root_nets,
                        u_ivl,
                        q_dot_lo,
                        tol,
                        &mut hull_stack,
                        &mut steps,
                        budget,
                        stop,
                    )?;
                    if bound <= tol {
                        max_proved_depth = max_proved_depth.max(bound.max(0.0));
                        continue;
                    }
                }
            }

            let du = u1 - u0;
            let dv = v1 - v0;
            if du.max(dv) <= MIN_BULGE_BOX || outer_boxes >= MAX_PASS2_BOXES {
                return Ok(BulgeCert {
                    proved: false,
                    outcome: BulgeOutcome::Undecided,
                    steps,
                    max_hollow_depth: 0.0,
                    worst_at: q_mid_world,
                });
            }

            if du >= dv {
                let (left, right) = split_bezier_u(&net);
                stack.push((u_mid, u1, v0, v1, right));
                stack.push((u0, u_mid, v0, v1, left));
            } else {
                let (left, right) = split_bezier_v(&net);
                stack.push((u0, u1, v_mid, v1, right));
                stack.push((u0, u1, v0, v_mid, left));
            }
        }
    }

    Ok(BulgeCert {
        proved: true,
        outcome: BulgeOutcome::Proved,
        steps,
        max_hollow_depth: max_proved_depth,
        worst_at: Point3::ORIGIN,
    })
}

/// Reads Cartesian `(point, weight)` at `(i, j)` of a rational or polynomial [`NurbsSurface<3>`].
fn surface_control_pw(surf: &NurbsSurface<3>, i: usize, j: usize) -> Option<(Point3, f64)> {
    if let (Some(wp), Some(ws)) = (surf.weighted_points(), surf.weights()) {
        let &[wx, wy, wz] = wp.get(i, j)?;
        let &w = ws.get(i, j)?;
        if !(w.is_finite() && w > 0.0) {
            return None;
        }
        Some((Point3::new(wx / w, wy / w, wz / w), w))
    } else {
        let &[px, py, pz] = surf.points().get(i, j)?;
        Some((Point3::new(px, py, pz), 1.0))
    }
}

/// Extracts a single-span degree-`(p, q)` [`HomNet`] shifted by `origin` and scaled by
/// `inv_scale`.
fn extract_scaled_hom_net(
    surf: &NurbsSurface<3>,
    origin: Point3,
    inv_scale: f64,
) -> Option<HomNet> {
    let p = surf.degree(ParamAxis::U);
    let q = surf.degree(ParamAxis::V);
    let mut pts = Vec::with_capacity((p + 1) * (q + 1));
    for i in 0..=p {
        for j in 0..=q {
            let (pt, w) = surface_control_pw(surf, i, j)?;
            let x = (pt.x - origin.x) * inv_scale;
            let y = (pt.y - origin.y) * inv_scale;
            let z = (pt.z - origin.z) * inv_scale;
            pts.push([x * w, y * w, z * w, w]);
        }
    }
    Some(HomNet { p, q, pts })
}

/// Checks whether rows `r0` and `r1` of a scaled [`HomNet`] all lie on one plane within
/// construction rounding (`1e-13`).
pub(super) fn rows_coplanar(net: &HomNet, r0: usize, r1: usize) -> bool {
    let cols = net.q + 1;
    let mut pts = Vec::with_capacity(2 * cols);
    for r in [r0, r1] {
        for j in 0..cols {
            let Some(&[x, y, z, w]) = net.pts.get(r * cols + j) else {
                return false;
            };
            if !(w.is_finite() && w > 0.0) {
                return false;
            }
            pts.push(Vec3::new(x / w, y / w, z / w));
        }
    }
    points_coplanar(&pts)
}

/// Checks whether columns `c0` and `c1` of a scaled [`HomNet`] all lie on one plane
/// within construction rounding (`1e-13`).
pub(super) fn cols_coplanar(net: &HomNet, c0: usize, c1: usize) -> bool {
    let rows = net.p + 1;
    let cols = net.q + 1;
    let mut pts = Vec::with_capacity(2 * rows);
    for c in [c0, c1] {
        for i in 0..rows {
            let Some(&[x, y, z, w]) = net.pts.get(i * cols + c) else {
                return false;
            };
            if !(w.is_finite() && w > 0.0) {
                return false;
            }
            pts.push(Vec3::new(x / w, y / w, z / w));
        }
    }
    points_coplanar(&pts)
}

/// Tests whether a set of scaled points lies on a single plane within `1e-13`.
fn points_coplanar(pts: &[Vec3]) -> bool {
    let Some(&p0) = pts.first() else {
        return false;
    };
    let mut best_n = Vec3::ZERO;
    let mut best_len = 0.0_f64;
    for (i, &a) in pts.iter().enumerate().skip(1) {
        let da = a - p0;
        for &b in pts.iter().skip(i + 1) {
            let c = da.cross(b - p0);
            let len = c.length();
            if len > best_len {
                best_len = len;
                best_n = c;
            }
        }
    }
    let Some(normal) = best_n.normalized() else {
        return false;
    };
    let n = normal.as_vec();
    pts.iter().all(|&p| (p - p0).dot(n).abs() <= 1.0e-13)
}

/// Zeros the last `u`-row (`i = p`) of a [`Bounded`] Bernstein polynomial when those
/// coefficients are pure rounding noise (`<= CURVATURE_REL_SLACK * max_abs`, i.e. `1e-12`).
pub(super) fn zero_last_row(b: &mut Bounded) {
    let (p, q) = b.f.degrees();
    let max_c = b.f.max_abs_coefficient();
    let tol = (CURVATURE_REL_SLACK * max_c).max(b.err);
    let mut c = b.f.coefficients().to_vec();
    let start = p * (q + 1);
    let Some(row) = c.get_mut(start..start + q + 1) else {
        return;
    };
    if row.iter().all(|x| x.abs() <= tol) {
        row.fill(0.0);
        if let Ok(f) = Bernstein2::new(p, q, c) {
            b.f = f;
        }
    }
}

/// Zeros the last `v`-column (`j = q`) of a [`Bounded`] Bernstein polynomial when those
/// coefficients are pure rounding noise (`<= CURVATURE_REL_SLACK * max_abs`, i.e. `1e-12`).
pub(super) fn zero_last_col(b: &mut Bounded) {
    let (p, q) = b.f.degrees();
    let max_c = b.f.max_abs_coefficient();
    let tol = (CURVATURE_REL_SLACK * max_c).max(b.err);
    let mut c = b.f.coefficients().to_vec();
    let all_small = (0..=p).all(|i| c.get(i * (q + 1) + q).is_some_and(|x| x.abs() <= tol));
    if all_small {
        for i in 0..=p {
            if let Some(slot) = c.get_mut(i * (q + 1) + q) {
                *slot = 0.0;
            }
        }
        if let Ok(f) = Bernstein2::new(p, q, c) {
            b.f = f;
        }
    }
}

/// Sound outward-rounded interval enclosure of `(A(u, v) / W(u, v)) . u_ivl` over a
/// degree-`(p, q)` homogeneous Bézier sub-net (convex hull of projective control-point dot
/// products, avoiding axis-aligned bounding-box wrapping overestimation).
fn bezier_dot_range(net: &BezierIvlNet, u_ivl: Vec3<Ivl>) -> Ivl {
    let Some(first) = net.pts.first() else {
        return Ivl::whole();
    };
    let w0 = first[3];
    if !(w0.lo > 0.0 && w0.is_finite()) {
        return Ivl::whole();
    }
    let mut range = (u_ivl.x * first[0] + u_ivl.y * first[1] + u_ivl.z * first[2]) / w0;
    for pt in net.pts.iter().skip(1) {
        let w = pt[3];
        if !(w.lo > 0.0 && w.is_finite()) {
            return Ivl::whole();
        }
        let val = (u_ivl.x * pt[0] + u_ivl.y * pt[1] + u_ivl.z * pt[2]) / w;
        range = range.hull(val);
    }
    range
}

/// Searches on the unit sphere (starting from `n_init`) for a supporting unit direction `u`
/// minimizing `h(u) = max_{x in samples} (x - q) . u`, returning `(u_best, h(u_best), witnesses)`.
fn find_supporting_direction(q: Vec3, n_init: Vec3, samples: &[Vec3]) -> (Vec3, f64, Vec<Vec3>) {
    let mut u = n_init.normalized().map_or(Vec3::Z, UnitVec3::as_vec);
    let mut best_u = u;
    let mut best_h = f64::INFINITY;
    let mut witnesses: Vec<Vec3> = Vec::with_capacity(8);

    for iter in 0..16 {
        let mut max_val = f64::NEG_INFINITY;
        let mut argmax = Vec3::ZERO;
        for &s in samples {
            let d = s - q;
            let v = d.dot(u);
            if v > max_val {
                max_val = v;
                argmax = d;
            }
        }
        if max_val < best_h {
            best_h = max_val;
            best_u = u;
        }
        if max_val <= 0.0 {
            break;
        }
        if witnesses.len() < 12 && witnesses.iter().all(|&w| (w - argmax).length() > 1.0e-9) {
            witnesses.push(argmax);
        }
        // Projected subgradient step on the unit sphere to decrease `argmax . u`.
        let tang = argmax - u * argmax.dot(u);
        let Some(t_dir) = tang.normalized() else {
            break;
        };
        let step = 0.5 / (f64::from(iter) + 1.0);
        let next = u - t_dir.as_vec() * step;
        let Some(nu) = next.normalized() else {
            break;
        };
        u = nu.as_vec();
    }
    (best_u, best_h, witnesses)
}

/// Rigorous lower bound on the Euclidean depth of the origin inside `conv(witnesses)`:
/// checks every 4-point tetrahedron in `witnesses` (at most 12 points -> <= 495 quads) and
/// returns the largest certified inscribed radius around the origin (`Some(r)` iff the origin
/// lies strictly inside a tetrahedron at distance `r > 0` from all 4 triangular faces).
fn certified_tetrahedron_depth(q: Vec3, rel_witnesses: &[Vec3]) -> Option<f64> {
    let _ = q;
    let m = rel_witnesses.len();
    if m < 4 {
        return None;
    }
    let mut best = 0.0_f64;
    for i in 0..m {
        let Some(&a) = rel_witnesses.get(i) else {
            continue;
        };
        for j in (i + 1)..m {
            let Some(&b) = rel_witnesses.get(j) else {
                continue;
            };
            for k in (j + 1)..m {
                let Some(&c) = rel_witnesses.get(k) else {
                    continue;
                };
                for l in (k + 1)..m {
                    let Some(&d) = rel_witnesses.get(l) else {
                        continue;
                    };
                    if let Some(r) = origin_in_tetrahedron_depth(a, b, c, d) {
                        best = best.max(r);
                    }
                }
            }
        }
    }
    (best > 0.0).then_some(best)
}

/// Returns `Some(min_face_dist)` if the origin lies strictly inside the tetrahedron `(a, b, c, d)`,
/// where `min_face_dist` is a sound lower bound on the distance from the origin to all 4 faces.
fn origin_in_tetrahedron_depth(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> Option<f64> {
    let faces = [(b, c, d, a), (a, c, d, b), (a, b, d, c), (a, b, c, d)];
    let mut min_dist = f64::INFINITY;
    for (p0, p1, p2, opp) in faces {
        let n = (p1 - p0).cross(p2 - p0);
        let len = n.length();
        if !(len.is_finite() && len > 1.0e-12) {
            return None;
        }
        let s_opp = (opp - p0).dot(n);
        let s_orig = (-p0).dot(n);
        // Origin must lie strictly on the same side of face (p0, p1, p2) as the opposite vertex.
        if s_opp * s_orig <= 0.0 {
            return None;
        }
        let dist = s_orig.abs() / len;
        // Conservative 1e-12 relative margin for f64 arithmetic on the witness check.
        let safe_dist = dist * (1.0 - 1.0e-12);
        min_dist = min_dist.min(safe_dist);
    }
    (min_dist.is_finite() && min_dist > 0.0).then_some(min_dist)
}

/// Sound outward-rounded upper bound on `max_{p in S} (p . u) - q_dot_lo` over all `N` sector
/// nets, subdividing lazily only where a sub-net's box exceeds `tol`.
#[allow(clippy::too_many_arguments)]
fn prove_global_support_bound(
    root_nets: &[BezierIvlNet],
    u_ivl: Vec3<Ivl>,
    q_dot_lo: f64,
    tol: f64,
    hull_stack: &mut Vec<(u8, BezierIvlNet)>,
    steps: &mut u64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, GeneralHoleError> {
    let mut worst = f64::NEG_INFINITY;
    let q_lo_ivl = Ivl::from(q_dot_lo);
    let mut local_pops: usize = 0;

    for root in root_nets {
        hull_stack.clear();
        hull_stack.push((0, root.clone()));

        while let Some((depth, net)) = hull_stack.pop() {
            stop.check()?;
            budget.charge(1)?;
            *steps += 1;
            local_pops += 1;

            let p_dot = bezier_dot_range(&net, u_ivl);
            let diff_hi = (p_dot - q_lo_ivl).hi;
            if !diff_hi.is_finite() {
                return Ok(f64::INFINITY);
            }
            if diff_hi <= tol {
                worst = worst.max(diff_hi);
                continue;
            }
            if depth >= MAX_HULL_DEPTH || local_pops >= MAX_HULL_POPS {
                return Ok(diff_hi);
            }
            let (left, right) = if depth.is_multiple_of(2) {
                split_bezier_u(&net)
            } else {
                split_bezier_v(&net)
            };
            // Push the child with the larger upper bound last so it pops first and fails fast.
            let l_hi = bezier_dot_range(&left, u_ivl).hi;
            let r_hi = bezier_dot_range(&right, u_ivl).hi;
            if l_hi >= r_hi {
                hull_stack.push((depth + 1, right));
                hull_stack.push((depth + 1, left));
            } else {
                hull_stack.push((depth + 1, left));
                hull_stack.push((depth + 1, right));
            }
        }
    }
    Ok(worst)
}

/// Maximum bisection depth along an outer half-side during continuous `G1` seam certification.
const MAX_G1_DEPTH: u8 = 12;

/// Maximum UV reach-box doublings when proving that all local neighbour feet over `[a, b]`
/// stay inside the certified UV box `B` via Weyl's singular-value inequality.
const MAX_UV_GROWTHS: u8 = 4;

/// Certifies every outer seam of the built `N`-sector sheet continuously along both halves:
///
/// 1. **Unsupported `G2` refusal:** any side requesting [`SideOrder::G2`] is refused explicitly
///    with [`GeneralHoleError::G2Unsupported`] (curvature-continuous seam certification is not
///    yet implemented).
/// 2. **Continuous `C0` boundary check** (for every side `k` where `!side_c0_exact[k]`, i.e.
///    boundaries fitted via quintic Hermite interpolation rather than exact rational degree
///    `<= 5` curves): proves via [`curve_curve_gap`] in both directions that the built outer
///    iso-curves stay within `input.tolerance` of `input.sides[k].curve`, refusing with
///    [`GeneralHoleError::OuterBoundaryGapExceeded`] otherwise.
/// 3. **Continuous `G1` tangency check** (for every side `k` with `order == SideOrder::G1`):
///    proves via outward-rounded 1D interval Bernstein / [`Surface::jet1_over`] +
///    [`Surface::normal_direction_over`] subdivision that the directed angle between the built
///    sector surface's normal and the neighbour surface's outward normal stays within
///    [`G1_ANGLE`] at every parameter `t \in [0, 1]` along each checked half (not merely at fit
///    stations), refusing with [`GeneralHoleError::OuterTangencyExceeded`] on any violation or
///    inconclusive interval.
///
///    **Chamfer-adjacent half-sides:** a half-side of a `G1` side that ends at a `G0` chamfer /
///    sharp side (where the chamfer meets the adjacent face at a non-tangent angle, e.g. 45 deg,
///    `BL14g`) cannot simultaneously be tangent to both faces at that corner and is skipped from
///    the `G1` angle check. Every skipped `(side, SideHalf)` is recorded explicitly in
///    [`OuterSeamCert::skipped_g1_halves`], and [`OuterSeamCert::all_g1`] is `false` whenever any
///    side is `G0` or any half-side was skipped.
///
/// Every piece charges `budget` and polls `stop`.
pub fn certify_outer_seams(
    input: &GeneralHoleInput,
    surfaces: &[NurbsSurface<3>],
    side_c0_exact: &[bool],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<OuterSeamCert, GeneralHoleError> {
    let n = input.sides.len();
    if n < 3 || surfaces.len() != n || side_c0_exact.len() != n {
        return Err(GeneralHoleError::TooFewSides { count: n });
    }
    for (k, side) in input.sides.iter().enumerate() {
        if side.order == SideOrder::G2 {
            return Err(GeneralHoleError::G2Unsupported {
                side: k,
                face: side.face,
                at: side.curve.point(side.over.mid()),
            });
        }
    }

    let tol = input.tolerance.mm();
    let all_g1_requested = input.sides.iter().all(|s| s.order == SideOrder::G1);
    let mut max_g1_angle = 0.0_f64;
    let mut max_c0_gap = 0.0_f64;
    let mut skipped_g1_halves = Vec::new();
    let mut steps = 0_u64;

    // The sheet's parameterization satisfies `input.axis . (S_u x S_v) > 0` across all sectors
    // (`certify_sheet_no_fold`), while `input.axis` aligns with the boundary loop's signed-area
    // normal (which can be either `+outward` or `-outward` on the solid; `add_fill` orients the
    // stitched sheet accordingly). Determine ONE global sign (`+1` or `-1`) for the whole sheet so
    // a consistently oriented sheet verifies to `0 deg`, while any single flipped or tilted side
    // still fails immediately.
    let mut align_sum = 0.0_f64;
    for side in &input.sides {
        if side.order == SideOrder::G0 {
            continue;
        }
        let s_out = if side.outward_flip { -1.0 } else { 1.0 };
        let n_out = if let Some(n) = side.proved_normal {
            n.normalized().map(|u| u.as_vec() * s_out)
        } else if let Surface::Plane(pl) = &side.neighbour {
            Some(pl.frame().z().as_vec() * s_out)
        } else {
            let p_mid = side.curve.point(side.over.mid());
            side.neighbour
                .invert(p_mid, None, None, budget, stop)
                .ok()
                .and_then(|inv| side.neighbour.normal(inv.foot().at, [Approach::Above; 2]))
                .map(|u| u.as_vec() * s_out)
        };
        if let Some(n) = n_out {
            align_sum += n.dot(input.axis.as_vec());
        }
    }
    let sheet_sign = if align_sum >= 0.0 { 1.0 } else { -1.0 };

    for (k, side) in input.sides.iter().enumerate() {
        stop.check()?;
        let prev = (k + n - 1) % n;
        let s_curr = surfaces
            .get(k)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let s_prev = surfaces
            .get(prev)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let exact_c0 = side_c0_exact.get(k).copied().unwrap_or(false);

        if !exact_c0 {
            let gap = verify_side_c0_gap(side, k, s_prev, s_curr, tol, &mut steps, budget, stop)?;
            max_c0_gap = max_c0_gap.max(gap);
        }

        if side.order == SideOrder::G1 {
            let sign = sheet_sign * if side.outward_flip { -1.0 } else { 1.0 };
            let next_is_g0 = input
                .sides
                .get((k + 1) % n)
                .is_some_and(|s| s.order == SideOrder::G0);
            let prev_is_g0 = input
                .sides
                .get(prev)
                .is_some_and(|s| s.order == SideOrder::G0);
            // A half-side meeting a `G0` chamfer/sharp side at its outer corner cannot
            // simultaneously be tangent to two faces meeting at an angle (`BL14g`); skip it
            // from the G1 check and record it explicitly on `OuterSeamCert::skipped_g1_halves`.
            if prev_is_g0 {
                skipped_g1_halves.push((k, SideHalf::Left));
            } else {
                let left_ang = verify_half_g1(
                    s_prev, false, side, k, sign, G1_ANGLE, &mut steps, budget, stop,
                )?;
                max_g1_angle = max_g1_angle.max(left_ang);
            }
            if next_is_g0 {
                skipped_g1_halves.push((k, SideHalf::Right));
            } else {
                let right_ang = verify_half_g1(
                    s_curr, true, side, k, sign, G1_ANGLE, &mut steps, budget, stop,
                )?;
                max_g1_angle = max_g1_angle.max(right_ang);
            }
        }
    }

    Ok(OuterSeamCert {
        all_g1: all_g1_requested && skipped_g1_halves.is_empty(),
        max_g1_angle,
        max_c0_gap,
        skipped_g1_halves,
        steps,
    })
}

/// Proves continuously via [`curve_curve_gap`] (in both directions on each half) that the built
/// outer iso-curves along side `side_idx` stay within `tol` of `side.curve`.
#[allow(clippy::too_many_arguments)]
fn verify_side_c0_gap(
    side: &HoleSide,
    side_idx: usize,
    s_prev: &NurbsSurface<3>,
    s_curr: &NurbsSurface<3>,
    tol: f64,
    steps: &mut u64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, GeneralHoleError> {
    let t0 = side.over.min();
    let tm = side.over.mid();
    let t1 = side.over.max();
    let at_mid = side.curve.point(tm);
    let unit =
        Extent1d::new(0.0, 1.0).ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
    let left_over =
        Extent1d::new(t0, tm).ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
    let right_over =
        Extent1d::new(tm, t1).ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;

    let left_iso = Curve::Nurbs(Arc::new(s_prev.iso(ParamAxis::V, 1.0)?));
    let right_iso = Curve::Nurbs(Arc::new(s_curr.iso(ParamAxis::U, 1.0)?));
    let aim = Aim::Against(tol);

    let mut worst = 0.0_f64;
    let pairs: [(&Curve, &Extent1d, &Curve, &Extent1d); 4] = [
        (&left_iso, &unit, &side.curve, &left_over),
        (&side.curve, &left_over, &left_iso, &unit),
        (&right_iso, &unit, &side.curve, &right_over),
        (&side.curve, &right_over, &right_iso, &unit),
    ];
    for (a, a_over, b, b_over) in pairs {
        stop.check()?;
        budget.charge(1)?;
        *steps += 1;
        match curve_curve_gap(a, a_over, b, b_over, aim, budget, stop) {
            Ok(bracket) => {
                if bracket.exceeds(tol) == Some(false) {
                    worst = worst.max(bracket.upper());
                } else {
                    return Err(GeneralHoleError::OuterBoundaryGapExceeded {
                        side: side_idx,
                        face: side.face,
                        gap: bracket.lower().max(bracket.upper()),
                        limit: tol,
                        at: worst_gap_witness(a, a_over, b, b_over, at_mid),
                    });
                }
            }
            Err(GapError::Undecided {
                why: Short::Exhausted(e),
                ..
            }) => return Err(GeneralHoleError::Exhausted(e)),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(GeneralHoleError::Stopped),
            Err(GapError::Undecided { reached, .. }) => {
                return Err(GeneralHoleError::OuterBoundaryGapExceeded {
                    side: side_idx,
                    face: side.face,
                    gap: reached.upper().max(reached.lower()),
                    limit: tol,
                    at: worst_gap_witness(a, a_over, b, b_over, at_mid),
                });
            }
            Err(_) => {
                return Err(GeneralHoleError::OuterBoundaryGapExceeded {
                    side: side_idx,
                    face: side.face,
                    gap: f64::INFINITY,
                    limit: tol,
                    at: worst_gap_witness(a, a_over, b, b_over, at_mid),
                });
            }
        }
    }
    Ok(worst)
}

/// Locates the approximate worst-gap point on `a` over `a_over` against `b` over `b_over` so
/// [`GeneralHoleError::OuterBoundaryGapExceeded::at`] points to where the boundary actually
/// strays rather than always the midpoint of the side.
fn worst_gap_witness(
    a: &Curve,
    a_over: &Extent1d,
    b: &Curve,
    b_over: &Extent1d,
    fallback: Point3,
) -> Point3 {
    const N_A: u32 = 32;
    const N_B: u32 = 64;
    let a0 = a_over.min();
    let a1 = a_over.max();
    let b0 = b_over.min();
    let b1 = b_over.max();

    let mut b_pts: Vec<(f64, Point3)> = Vec::with_capacity((N_B + 1) as usize);
    for j in 0..=N_B {
        let s = b0 + (f64::from(j) / f64::from(N_B)) * (b1 - b0);
        b_pts.push((s, b.point(s)));
    }
    let b_step = (b1 - b0) / f64::from(N_B);

    let dist_to_b = |pt: Point3| -> f64 {
        let mut best_sq = f64::INFINITY;
        let mut best_s = b0;
        for &(s, bp) in &b_pts {
            let d2 = (pt - bp).length_squared();
            if d2 < best_sq {
                best_sq = d2;
                best_s = s;
            }
        }
        // Golden-section refinement on `[best_s - b_step, best_s + b_step]` clamped to `[b0, b1]`.
        let mut lo = (best_s - b_step).max(b0);
        let mut hi = (best_s + b_step).min(b1);
        let phi = 0.381_966_011_250_105_1_f64;
        for _ in 0..14 {
            let m1 = lo + phi * (hi - lo);
            let m2 = hi - phi * (hi - lo);
            let d1 = (pt - b.point(m1)).length_squared();
            let d2 = (pt - b.point(m2)).length_squared();
            if d1 <= d2 {
                hi = m2;
                best_sq = best_sq.min(d1);
            } else {
                lo = m1;
                best_sq = best_sq.min(d2);
            }
        }
        best_sq
    };

    let mut best_d2 = -1.0_f64;
    let mut best_t = a0;
    let mut best_pt = fallback;
    for i in 0..=N_A {
        let t = a0 + (f64::from(i) / f64::from(N_A)) * (a1 - a0);
        let pt = a.point(t);
        let d2 = dist_to_b(pt);
        if d2.is_finite() && d2 > best_d2 {
            best_d2 = d2;
            best_t = t;
            best_pt = pt;
        }
    }

    // Refine the worst station `best_t` locally on `a` to pinpoint the peak witness.
    let a_step = (a1 - a0) / f64::from(N_A);
    let lo = (best_t - a_step).max(a0);
    let hi = (best_t + a_step).min(a1);
    for k in 1..16_u32 {
        let t = lo + (f64::from(k) / 16.0) * (hi - lo);
        let pt = a.point(t);
        let d2 = dist_to_b(pt);
        if d2.is_finite() && d2 > best_d2 {
            best_d2 = d2;
            best_pt = pt;
        }
    }

    best_pt
}

/// Certifies `G1` tangency along one outer half-edge of `surface`:
/// - `is_u1 == true`: `u = 1`, `v \in [0, 1]` (right half of side `side_idx`),
/// - `is_u1 == false`: `v = 1`, `u \in [0, 1]` (left half of side `side_idx`).
#[allow(clippy::too_many_arguments)]
fn verify_half_g1(
    surface: &NurbsSurface<3>,
    is_u1: bool,
    side: &HoleSide,
    side_idx: usize,
    sign: f64,
    limit: f64,
    steps: &mut u64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, GeneralHoleError> {
    let mid_uv = if is_u1 { [1.0, 0.5] } else { [0.5, 1.0] };
    let p_mid_hint = Point3::from_array(surface.point(mid_uv, [Approach::Above; 2])?);

    // Shift by `p_mid_hint` before computing `n_patch` so `W(X_u x X_v) + W_v(X x X_u) + W_u(X_v x X)`
    // stays O(side_length) with full precision even tens of metres from the world origin.
    let net_loc = extract_shifted_bezier_net(surface, p_mid_hint)
        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
    let (h_edge_loc, h_in_loc, cross_deg) = extract_edge_rows(&net_loc, is_u1)
        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
    let n_patch_raw = edge_normal_poly_ivl(&h_edge_loc, &h_in_loc, cross_deg, is_u1)
        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
    // At a crease cusp corner `(u, v) = (1, 1)`, `n_patch(1) = 0` linearly; factoring out
    // `(1 - t) > 0` yields the exact limiting normal direction all the way into the cusp.
    let n_patch = if sector_has_corner_cusp(surface) {
        deflate_cusp_t1(&n_patch_raw).unwrap_or(n_patch_raw)
    } else {
        n_patch_raw
    };

    // Exact polynomial neighbour normal path for Plane, constant-normal NURBS (`proved_normal`),
    // Cylinder, and Sphere: shared normal turning cancels algebraically inside `N_patch x N_nb`.
    // Uses `h_edge_loc` (shifted by `p_mid_hint`) so `X_loc - W (O_near - p_mid_hint)` stays
    // O(radius) even tens of metres from the world origin.
    if let Some(n_nb_poly) = exact_neighbour_normal_poly(side, &h_edge_loc, p_mid_hint, sign) {
        return certify_half_g1_poly(
            surface, is_u1, side, side_idx, sign, limit, &n_patch, &n_nb_poly, steps, budget, stop,
        );
    }

    // World-coordinate outer edge row for general neighbour surface evaluation.
    let net_world = extract_shifted_bezier_net(surface, Point3::ORIGIN)
        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
    let (h_edge, _, _) = extract_edge_rows(&net_world, is_u1)
        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;

    // General surface path (Cone, Torus, curved Surface::Nurbs, Surface::Procedural):
    // certified via outward-rounded UV reach box (`Surface::jet1_over`) +
    // `Surface::normal_direction_over` + interval de Casteljau halving.
    certify_half_g1_general(
        surface, is_u1, side, side_idx, sign, limit, h_edge, n_patch, steps, budget, stop,
    )
}

/// Factors `(1 - t)` out of a degree-`d` 1D interval Bernstein normal polynomial whose endpoint
/// coefficient at `t = 1` vanishes at a crease cusp corner:
/// `P(t) = (1 - t) * sum_{i=0}^{d-1} (d / (d - i)) c_i B_i^{d-1}(t)`.
fn deflate_cusp_t1(poly: &[Vec3<Ivl>]) -> Option<Vec<Vec3<Ivl>>> {
    let d = poly.len().checked_sub(1)?;
    if d == 0 {
        return None;
    }
    let mut max_c = 0.0_f64;
    for v in poly {
        max_c = max_c
            .max(v.x.lo.abs().max(v.x.hi.abs()))
            .max(v.y.lo.abs().max(v.y.hi.abs()))
            .max(v.z.lo.abs().max(v.z.hi.abs()));
    }
    let last = poly.last()?;
    let last_mag = last
        .x
        .lo
        .abs()
        .max(last.x.hi.abs())
        .max(last.y.lo.abs().max(last.y.hi.abs()))
        .max(last.z.lo.abs().max(last.z.hi.abs()));
    if !(max_c > 0.0 && last_mag <= 1.0e-10 * max_c) {
        return None;
    }
    let df = Ivl::from(d as f64);
    let mut out = Vec::with_capacity(d);
    for (i, &c) in poly.iter().take(d).enumerate() {
        let factor = df / Ivl::from((d - i) as f64);
        out.push(c * factor);
    }
    Some(out)
}

/// Outer boundary homogeneous row, adjacent interior row, and cross-boundary degree.
type EdgeRows = (Vec<HomIvl>, Vec<HomIvl>, f64);

/// Extracts the outer boundary homogeneous row `h_edge` and adjacent interior row `h_in`, plus
/// the cross-boundary degree `cross_deg`, for `u = 1` (`is_u1 == true`) or `v = 1` (`false`).
fn extract_edge_rows(net: &BezierIvlNet, is_u1: bool) -> Option<EdgeRows> {
    let p = net.p;
    let q = net.q;
    if p == 0 || q == 0 {
        return None;
    }
    let cols = q + 1;
    if is_u1 {
        let mut edge = Vec::with_capacity(cols);
        let mut inner = Vec::with_capacity(cols);
        for j in 0..=q {
            edge.push(*net.pts.get(p * cols + j)?);
            inner.push(*net.pts.get((p - 1) * cols + j)?);
        }
        Some((edge, inner, p as f64))
    } else {
        let mut edge = Vec::with_capacity(p + 1);
        let mut inner = Vec::with_capacity(p + 1);
        for i in 0..=p {
            edge.push(*net.pts.get(i * cols + q)?);
            inner.push(*net.pts.get(i * cols + (q - 1))?);
        }
        Some((edge, inner, q as f64))
    }
}

/// Exact 1D interval Bernstein polynomial of `W (X_u x X_v) + W_v (X x X_u) + W_u (X_v x X)`
/// along the outer edge `u = 1` (`is_u1 == true`) or `v = 1` (`false`), which is a strictly
/// positive multiple (`W^3 > 0`) of the patch normal `S_u x S_v`.
fn edge_normal_poly_ivl(
    h_edge: &[[Ivl; 4]],
    h_in: &[[Ivl; 4]],
    cross_deg: f64,
    is_u1: bool,
) -> Option<Vec<Vec3<Ivl>>> {
    let d = h_edge.len().checked_sub(1)?;
    if d == 0 || h_in.len() != d + 1 {
        return None;
    }
    let x: Vec<Vec3<Ivl>> = h_edge.iter().map(|h| Vec3::new(h[0], h[1], h[2])).collect();
    let w: Vec<Ivl> = h_edge.iter().map(|h| h[3]).collect();

    let c_scale = Ivl::from(cross_deg);
    let mut x_cross = Vec::with_capacity(d + 1);
    let mut w_cross = Vec::with_capacity(d + 1);
    for (he, hi) in h_edge.iter().zip(h_in) {
        x_cross.push(Vec3::new(
            c_scale * (he[0] - hi[0]),
            c_scale * (he[1] - hi[1]),
            c_scale * (he[2] - hi[2]),
        ));
        w_cross.push(c_scale * (he[3] - hi[3]));
    }

    let d_scale = Ivl::from(d as f64);
    let mut x_along = Vec::with_capacity(d);
    let mut w_along = Vec::with_capacity(d);
    for pair in h_edge.windows(2) {
        let [a, b] = *pair else {
            return None;
        };
        x_along.push(Vec3::new(
            d_scale * (b[0] - a[0]),
            d_scale * (b[1] - a[1]),
            d_scale * (b[2] - a[2]),
        ));
        w_along.push(d_scale * (b[3] - a[3]));
    }

    let (xu, wu, xv, wv) = if is_u1 {
        (x_cross, w_cross, x_along, w_along)
    } else {
        (x_along, w_along, x_cross, w_cross)
    };

    let t1 = mul_scalar_vec_bern1(&w, &cross_vec_bern1(&xu, &xv));
    let t2 = mul_scalar_vec_bern1(&wv, &cross_vec_bern1(&x, &xu));
    let t3 = mul_scalar_vec_bern1(&wu, &cross_vec_bern1(&xv, &x));
    add_vec_bern1(&add_vec_bern1(&t1, &t2)?, &t3)
}

/// Closed-form exact 1D interval Bernstein polynomial for a positive multiple of the outward
/// normal of `side.neighbour` evaluated at `X(t) / W(t)`, for constant-normal, cylindrical, and
/// spherical neighbours (`None` for Cone, Torus, curved NURBS, and Procedural).
fn exact_neighbour_normal_poly(
    side: &HoleSide,
    h_edge: &[[Ivl; 4]],
    p_mid_hint: Point3,
    sign: f64,
) -> Option<Vec<Vec3<Ivl>>> {
    if let Some(n) = side.proved_normal {
        let u = n.normalized()?.as_vec() * sign;
        return Some(vec![vec3_ivl(u)]);
    }
    match &side.neighbour {
        Surface::Plane(pl) => {
            let u = pl.frame().z().as_vec() * sign;
            Some(vec![vec3_ivl(u)])
        }
        Surface::Cylinder(cyl) => {
            let o = cyl.frame().origin();
            let z = cyl.frame().z().as_vec();
            // Shift the axis origin to the point on the cylinder axis closest to `p_mid_hint`,
            // expressed relative to `p_mid_hint`, so `X_loc - W O_rel` stays O(radius) even when
            // the hole lies tens of metres from the world origin.
            let h0 = (p_mid_hint - o).dot(z);
            let z_ivl = vec3_ivl(z);
            let o_rel = Vec3::new(
                Ivl::from(o.x) - Ivl::from(p_mid_hint.x),
                Ivl::from(o.y) - Ivl::from(p_mid_hint.y),
                Ivl::from(o.z) - Ivl::from(p_mid_hint.z),
            ) + z_ivl * Ivl::from(h0);
            let s_ivl = Ivl::from(cyl.sense().sign() * sign);
            let mut out = Vec::with_capacity(h_edge.len());
            for h in h_edge {
                let x = Vec3::new(h[0], h[1], h[2]);
                let w = h[3];
                let y = x - o_rel * w;
                let proj = y.x * z_ivl.x + y.y * z_ivl.y + y.z * z_ivl.z;
                let rad = y - z_ivl * proj;
                out.push(rad * s_ivl);
            }
            Some(out)
        }
        Surface::Sphere(sph) => {
            let c = sph.frame().origin();
            let c_rel = Vec3::new(
                Ivl::from(c.x) - Ivl::from(p_mid_hint.x),
                Ivl::from(c.y) - Ivl::from(p_mid_hint.y),
                Ivl::from(c.z) - Ivl::from(p_mid_hint.z),
            );
            let s_ivl = Ivl::from(sph.sense().sign() * sign);
            let mut out = Vec::with_capacity(h_edge.len());
            for h in h_edge {
                let x = Vec3::new(h[0], h[1], h[2]);
                let w = h[3];
                out.push((x - c_rel * w) * s_ivl);
            }
            Some(out)
        }
        _ => None,
    }
}

struct PolyG1Piece {
    a: f64,
    b: f64,
    depth: u8,
    cr_poly: Vec<Vec3<Ivl>>,
    dot_poly: Vec<Ivl>,
}

struct GeneralG1Piece {
    a: f64,
    b: f64,
    depth: u8,
    h_sub: Vec<HomIvl>,
    np_sub: Vec<Vec3<Ivl>>,
    uv_hint: Option<Point2>,
}

/// Polynomial `G1` outer-seam proof where `n_patch(t)` and `n_nb_poly(t)` are both exact 1D
/// interval Bernstein polynomials (`cross_poly = n_patch x n_nb`, `dot_poly = n_patch . n_nb`).
#[allow(clippy::too_many_arguments)]
fn certify_half_g1_poly(
    surface: &NurbsSurface<3>,
    is_u1: bool,
    side: &HoleSide,
    side_idx: usize,
    sign: f64,
    limit: f64,
    n_patch: &[Vec3<Ivl>],
    n_nb: &[Vec3<Ivl>],
    steps: &mut u64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, GeneralHoleError> {
    let cross_root = cross_vec_bern1(n_patch, n_nb);
    let dot_root = dot_vec_bern1(n_patch, n_nb);

    let mut stack = vec![PolyG1Piece {
        a: 0.0,
        b: 1.0,
        depth: 0,
        cr_poly: cross_root,
        dot_poly: dot_root,
    }];
    let mut proved_max = 0.0_f64;
    let mut worst_measured = 0.0_f64;
    let mut worst_at = side.curve.point(side.over.mid());

    while let Some(PolyG1Piece {
        a,
        b,
        depth,
        cr_poly,
        dot_poly,
    }) = stack.pop()
    {
        stop.check()?;
        budget.charge(1)?;
        *steps += 1;

        let m = 0.5 * (a + b);
        let (theta_m, p_m, _) = measure_outer_normal_angle(
            surface, is_u1, m, side, side_idx, sign, None, budget, stop,
        )?;
        if theta_m >= worst_measured {
            worst_measured = theta_m;
            worst_at = p_m;
        }
        if theta_m > limit {
            return Err(GeneralHoleError::OuterTangencyExceeded {
                side: side_idx,
                face: side.face,
                angle_rad: theta_m,
                limit_rad: limit,
                at: p_m,
            });
        }

        let cr_box = hull_vec_bern1(&cr_poly);
        let dot_ivl = hull_scalar_bern1(&dot_poly);
        if let Some(angle_hi) = cross_dot_angle_hi(cr_box, dot_ivl)
            && angle_hi <= limit
        {
            proved_max = proved_max.max(angle_hi);
            continue;
        }

        if depth < MAX_G1_DEPTH && a < m && m < b {
            let (cr_l, cr_r) = split_vec_bern1(&cr_poly);
            let (dot_l, dot_r) = split_scalar_bern1(&dot_poly);
            stack.push(PolyG1Piece {
                a: m,
                b,
                depth: depth + 1,
                cr_poly: cr_r,
                dot_poly: dot_r,
            });
            stack.push(PolyG1Piece {
                a,
                b: m,
                depth: depth + 1,
                cr_poly: cr_l,
                dot_poly: dot_l,
            });
        } else {
            return Err(GeneralHoleError::OuterTangencyExceeded {
                side: side_idx,
                face: side.face,
                angle_rad: worst_measured,
                limit_rad: limit,
                at: worst_at,
            });
        }
    }

    Ok(proved_max)
}

/// General surface-agnostic `G1` outer-seam proof (works natively for `Cone`, `Torus`, curved
/// `Surface::Nurbs`, `Surface::Procedural`, etc.) using certified UV reach boxes via
/// [`Surface::jet1_over`] and [`Surface::normal_direction_over`].
#[allow(clippy::too_many_arguments)]
fn certify_half_g1_general(
    surface: &NurbsSurface<3>,
    is_u1: bool,
    side: &HoleSide,
    side_idx: usize,
    sign: f64,
    limit: f64,
    h_root: Vec<HomIvl>,
    n_patch_root: Vec<Vec3<Ivl>>,
    steps: &mut u64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, GeneralHoleError> {
    let domain = side.neighbour.domain();
    let sign_ivl = Ivl::from(sign);
    let mut stack = vec![GeneralG1Piece {
        a: 0.0,
        b: 1.0,
        depth: 0,
        h_sub: h_root,
        np_sub: n_patch_root,
        uv_hint: None,
    }];
    let mut proved_max = 0.0_f64;
    let mut worst_measured = 0.0_f64;
    let mut worst_at = side.curve.point(side.over.mid());

    while let Some(GeneralG1Piece {
        a,
        b,
        depth,
        h_sub,
        np_sub,
        uv_hint,
    }) = stack.pop()
    {
        stop.check()?;
        budget.charge(1)?;
        *steps += 1;

        let m = 0.5 * (a + b);
        let (theta_m, p_m, uv_m) = measure_outer_normal_angle(
            surface, is_u1, m, side, side_idx, sign, uv_hint, budget, stop,
        )?;
        if theta_m >= worst_measured {
            worst_measured = theta_m;
            worst_at = p_m;
        }
        if theta_m > limit {
            return Err(GeneralHoleError::OuterTangencyExceeded {
                side: side_idx,
                face: side.face,
                angle_rad: theta_m,
                limit_rad: limit,
                at: p_m,
            });
        }

        if let Some(uv_m) = uv_m
            && let Some(p_box) = hom_curve_point_box(&h_sub)
            && let Some(n_nb_box) =
                enclose_neighbour_normal_over_box(&side.neighbour, &domain, uv_m, p_box, sign_ivl)
        {
            let n_p_box = hull_vec_bern1(&np_sub);
            let cr_box = n_p_box.cross(n_nb_box);
            let dot_ivl = n_p_box.x * n_nb_box.x + n_p_box.y * n_nb_box.y + n_p_box.z * n_nb_box.z;
            if let Some(angle_hi) = cross_dot_angle_hi(cr_box, dot_ivl)
                && angle_hi <= limit
            {
                proved_max = proved_max.max(angle_hi);
                continue;
            }
        }

        if depth < MAX_G1_DEPTH && a < m && m < b {
            let (hl, hr) = split_hom_bern1(&h_sub);
            let (nl, nr) = split_vec_bern1(&np_sub);
            stack.push(GeneralG1Piece {
                a: m,
                b,
                depth: depth + 1,
                h_sub: hr,
                np_sub: nr,
                uv_hint: uv_m,
            });
            stack.push(GeneralG1Piece {
                a,
                b: m,
                depth: depth + 1,
                h_sub: hl,
                np_sub: nl,
                uv_hint: uv_m,
            });
        } else {
            return Err(GeneralHoleError::OuterTangencyExceeded {
                side: side_idx,
                face: side.face,
                angle_rad: worst_measured,
                limit_rad: limit,
                at: worst_at,
            });
        }
    }

    Ok(proved_max)
}

/// Evaluates the exact directed normal angle between `surface` and `side.neighbour` at parameter
/// `t \in [0, 1]` along the outer edge `u = 1` (`is_u1 == true`) or `v = 1` (`false`).
#[allow(clippy::too_many_arguments)]
fn measure_outer_normal_angle(
    surface: &NurbsSurface<3>,
    is_u1: bool,
    t: f64,
    side: &HoleSide,
    side_idx: usize,
    sign: f64,
    uv_hint: Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, Point3, Option<Point2>), GeneralHoleError> {
    let (uv, approach) = if is_u1 {
        ([1.0, t], [Approach::Below, Approach::Above])
    } else {
        ([t, 1.0], [Approach::Above, Approach::Below])
    };
    let jet = surface.jet::<1>(uv, approach)?;
    let p_m = Point3::from_array(
        jet.get(0, 0)
            .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?,
    );
    let su = Vec3::from_array(
        jet.get(1, 0)
            .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?,
    );
    let sv = Vec3::from_array(
        jet.get(0, 1)
            .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?,
    );
    let n_p = su.cross(sv);
    if !(n_p.length().is_finite() && n_p.length() > 0.0) {
        return Ok((core::f64::consts::PI, p_m, None));
    }

    let (n_nb, uv_m) = if let Some(n) = side.proved_normal {
        (n * sign, None)
    } else if let Surface::Plane(pl) = &side.neighbour {
        (pl.frame().z().as_vec() * sign, None)
    } else {
        let inv = side
            .neighbour
            .invert(p_m, uv_hint, None, budget, stop)
            .map_err(|e| match e {
                SurfaceError::Exhausted(x) => GeneralHoleError::Exhausted(x),
                SurfaceError::Stopped => GeneralHoleError::Stopped,
                _ => GeneralHoleError::OuterTangencyExceeded {
                    side: side_idx,
                    face: side.face,
                    angle_rad: core::f64::consts::PI,
                    limit_rad: G1_ANGLE,
                    at: p_m,
                },
            })?;
        let uv_foot = inv.foot().at;
        let Some(n_nat) = side.neighbour.normal(uv_foot, [Approach::Above; 2]) else {
            return Ok((core::f64::consts::PI, p_m, Some(uv_foot)));
        };
        (n_nat.as_vec() * sign, Some(uv_foot))
    };

    let angle = fmath::atan2(n_p.cross(n_nb).length(), n_p.dot(n_nb));
    Ok((angle, p_m, uv_m))
}

/// Proves via Weyl's singular-value inequality and [`Surface::jet1_over`] that every local
/// nearest point on `neighbour` to any point in `p_box` lies inside a certified UV box `B` around
/// `uv_m`, and returns the outward-rounded outward normal enclosure over `B`.
fn enclose_neighbour_normal_over_box(
    neighbour: &Surface,
    domain: &scx_num::domain::UvDomain,
    uv_m: Point2,
    p_box: Vec3<Ivl>,
    sign_ivl: Ivl,
) -> Option<Vec3<Ivl>> {
    let foot_m = neighbour.point(uv_m);
    let foot_ivl = Vec3::new(
        Ivl::from(foot_m.x),
        Ivl::from(foot_m.y),
        Ivl::from(foot_m.z),
    );
    let r_box = (p_box - foot_ivl).norm().hi;
    if !(r_box.is_finite() && r_box >= 0.0) {
        return None;
    }

    let j1_m = neighbour.jet::<1>(uv_m, [Approach::Above; 2]);
    let su_m = j1_m.get(1, 0)?;
    let sv_m = j1_m.get(0, 1)?;
    let lu = su_m.length();
    let lv = sv_m.length();
    if !(lu.is_finite() && lv.is_finite() && lu > 1.0e-15 && lv > 1.0e-15) {
        return None;
    }
    let s_u = 1.0 / lu;
    let s_v = 1.0 / lv;
    let sigma0 = sigma_min_2col(su_m * s_u, sv_m * s_v);
    if !(sigma0.is_finite() && sigma0 > 1.0e-8) {
        return None;
    }

    let mut rho = (2.5 * r_box / sigma0).max(1.0e-9);
    let su_scale = Ivl::from(s_u);
    let sv_scale = Ivl::from(s_v);

    for _ in 0..MAX_UV_GROWTHS {
        let uv_box = uv_reach_box(domain, uv_m, s_u * rho, s_v * rho)?;
        let jet1 = neighbour.jet1_over(uv_box)?;
        let sigma_lo = sigma_min_ivl_lower_bound(jet1.su * su_scale, jet1.sv * sv_scale);
        let reach_hi = (Ivl::from(2.0) * Ivl::from(r_box) / Ivl::from(sigma_lo)).hi;
        if sigma_lo > 0.0 && reach_hi.is_finite() && reach_hi < rho {
            let n_nat = neighbour.normal_direction_over(uv_box)?;
            return Some(n_nat * sign_ivl);
        }
        rho *= 2.0;
    }
    None
}

/// Builds a UV box `[u_m - du, u_m + du] x [v_m - dv, v_m + dv]` respecting bounded and periodic
/// axes of `domain`. Returns `None` if a periodic axis span would exceed `0.45 * period`.
fn uv_reach_box(
    domain: &scx_num::domain::UvDomain,
    uv_m: Point2,
    du: f64,
    dv: f64,
) -> Option<Extent2d> {
    let clamp_axis = |axis: ParamDomain, mid: f64, half: f64| -> Option<(f64, f64)> {
        if !(half.is_finite() && half >= 0.0) {
            return None;
        }
        let lo = mid - half;
        let hi = mid + half;
        match axis {
            ParamDomain::Bounded(ext) => {
                let a = lo.max(ext.min()).min(ext.max());
                let b = hi.min(ext.max()).max(a);
                Some((a, b))
            }
            ParamDomain::AtLeast { from, .. } => {
                let a = lo.max(from);
                Some((a, hi.max(a)))
            }
            ParamDomain::AtMost { to, .. } => {
                let b = hi.min(to);
                Some((lo.min(b), b))
            }
            ParamDomain::Periodic { period, .. } => {
                if hi - lo >= 0.45 * period {
                    None
                } else {
                    Some((lo, hi))
                }
            }
            ParamDomain::Unbounded => Some((lo, hi)),
        }
    };
    let (u0, u1) = clamp_axis(domain.u, uv_m.x, du)?;
    let (v0, v1) = clamp_axis(domain.v, uv_m.y, dv)?;
    Extent2d::from_bounds(u0, v0, u1, v1)
}

/// Minimum singular value of a 3x2 matrix `[a, b]` via its 2x2 Gram matrix.
fn sigma_min_2col(a: Vec3, b: Vec3) -> f64 {
    let g11 = a.dot(a);
    let g22 = b.dot(b);
    let g12 = a.dot(b);
    let tr = g11 + g22;
    let diff = g11 - g22;
    let disc = scx_num::vector3d::sqrt((diff * diff + 4.0 * g12 * g12).max(0.0));
    let lam_min = (0.5 * (tr - disc)).max(0.0);
    scx_num::vector3d::sqrt(lam_min)
}

/// Outward-rounded Weyl lower bound on the minimum singular value of a 3x2 interval Jacobian
/// `[a, b]`: `sigma_min(mid([a, b])) - ||rad([a, b])||_F`.
fn sigma_min_ivl_lower_bound(a: Vec3<Ivl>, b: Vec3<Ivl>) -> f64 {
    if !([a.x, a.y, a.z, b.x, b.y, b.z].iter().all(|c| c.is_finite())) {
        return 0.0;
    }
    let am = Vec3::new(a.x.mid(), a.y.mid(), a.z.mid());
    let bm = Vec3::new(b.x.mid(), b.y.mid(), b.z.mid());
    let mut frob_sq = Ivl::from(0.0);
    for c in [a.x, a.y, a.z, b.x, b.y, b.z] {
        let r = (Ivl::from(c.hi) - Ivl::from(c.lo)) * Ivl::from(0.5);
        frob_sq = frob_sq + r * r;
    }
    let frob = Ivl::new(frob_sq.lo.max(0.0), frob_sq.hi.max(0.0)).sqrt();
    let am_ivl = vec3_ivl(am);
    let bm_ivl = vec3_ivl(bm);
    let g11 = am_ivl.x * am_ivl.x + am_ivl.y * am_ivl.y + am_ivl.z * am_ivl.z;
    let g22 = bm_ivl.x * bm_ivl.x + bm_ivl.y * bm_ivl.y + bm_ivl.z * bm_ivl.z;
    let g12 = am_ivl.x * bm_ivl.x + am_ivl.y * bm_ivl.y + am_ivl.z * bm_ivl.z;
    let tr = g11 + g22;
    let diff = g11 - g22;
    let disc_sq = diff * diff + Ivl::from(4.0) * g12 * g12;
    let disc = Ivl::new(disc_sq.lo.max(0.0), disc_sq.hi.max(0.0)).sqrt();
    let lam_lo = (Ivl::from(0.5) * (tr - disc)).lo.max(0.0);
    let sig_mid = Ivl::from(lam_lo).sqrt();
    (sig_mid - frob).lo.max(0.0)
}

/// Outward-rounded upper bound on the directed angle `atan(|cross| / dot)` when `dot.lo > 0`.
fn cross_dot_angle_hi(cr: Vec3<Ivl>, dot: Ivl) -> Option<f64> {
    if !(dot.lo > 0.0
        && dot.is_finite()
        && cr.x.is_finite()
        && cr.y.is_finite()
        && cr.z.is_finite())
    {
        return None;
    }
    let cr_hi = cr.norm().hi;
    if !cr_hi.is_finite() {
        return None;
    }
    let tan_hi = round_up(cr_hi / dot.lo);
    if !tan_hi.is_finite() {
        return None;
    }
    Some(round_up(fmath::atan(tan_hi)))
}

/// Convex-hull 3D point box of a homogeneous 1D interval Bézier curve `h[i] = [wx, wy, wz, w]`.
fn hom_curve_point_box(h: &[[Ivl; 4]]) -> Option<Vec3<Ivl>> {
    let first = h.first()?;
    if !(first[3].lo > 0.0 && first[3].is_finite()) {
        return None;
    }
    let mut bx = first[0] / first[3];
    let mut by = first[1] / first[3];
    let mut bz = first[2] / first[3];
    for pt in h.iter().skip(1) {
        if !(pt[3].lo > 0.0 && pt[3].is_finite()) {
            return None;
        }
        bx = bx.hull(pt[0] / pt[3]);
        by = by.hull(pt[1] / pt[3]);
        bz = bz.hull(pt[2] / pt[3]);
    }
    Some(Vec3::new(bx, by, bz))
}

/// Exact 1D interval Bernstein product of two scalar polynomials `a` (deg `m`) and `b` (deg `n`).
fn mul_scalar_bern1(a: &[Ivl], b: &[Ivl]) -> Vec<Ivl> {
    let (Some(m), Some(n)) = (a.len().checked_sub(1), b.len().checked_sub(1)) else {
        return Vec::new();
    };
    let deg = m + n;
    let mut out = vec![Ivl::from(0.0); deg + 1];
    for (k, slot) in out.iter_mut().enumerate() {
        let i_lo = k.saturating_sub(n);
        let i_hi = k.min(m);
        let denom = Ivl::from(binomial(deg, k));
        let mut acc = Ivl::from(0.0);
        for i in i_lo..=i_hi {
            let j = k - i;
            if let (Some(&ai), Some(&bj)) = (a.get(i), b.get(j)) {
                let c = Ivl::from(binomial(m, i)) * Ivl::from(binomial(n, j));
                acc = acc + c * ai * bj;
            }
        }
        *slot = acc / denom;
    }
    out
}

/// Exact 1D interval Bernstein product of scalar `s` and vector `v`.
fn mul_scalar_vec_bern1(s: &[Ivl], v: &[Vec3<Ivl>]) -> Vec<Vec3<Ivl>> {
    let vx: Vec<Ivl> = v.iter().map(|p| p.x).collect();
    let vy: Vec<Ivl> = v.iter().map(|p| p.y).collect();
    let vz: Vec<Ivl> = v.iter().map(|p| p.z).collect();
    let rx = mul_scalar_bern1(s, &vx);
    let ry = mul_scalar_bern1(s, &vy);
    let rz = mul_scalar_bern1(s, &vz);
    rx.into_iter()
        .zip(ry)
        .zip(rz)
        .map(|((x, y), z)| Vec3::new(x, y, z))
        .collect()
}

/// Exact 1D interval Bernstein cross product `a(t) x b(t)`.
fn cross_vec_bern1(a: &[Vec3<Ivl>], b: &[Vec3<Ivl>]) -> Vec<Vec3<Ivl>> {
    let ax: Vec<Ivl> = a.iter().map(|p| p.x).collect();
    let ay: Vec<Ivl> = a.iter().map(|p| p.y).collect();
    let az: Vec<Ivl> = a.iter().map(|p| p.z).collect();
    let bx: Vec<Ivl> = b.iter().map(|p| p.x).collect();
    let by: Vec<Ivl> = b.iter().map(|p| p.y).collect();
    let bz: Vec<Ivl> = b.iter().map(|p| p.z).collect();

    let rx = sub_scalar_bern1(&mul_scalar_bern1(&ay, &bz), &mul_scalar_bern1(&az, &by));
    let ry = sub_scalar_bern1(&mul_scalar_bern1(&az, &bx), &mul_scalar_bern1(&ax, &bz));
    let rz = sub_scalar_bern1(&mul_scalar_bern1(&ax, &by), &mul_scalar_bern1(&ay, &bx));
    rx.into_iter()
        .zip(ry)
        .zip(rz)
        .map(|((x, y), z)| Vec3::new(x, y, z))
        .collect()
}

/// Exact 1D interval Bernstein dot product `a(t) . b(t)`.
fn dot_vec_bern1(a: &[Vec3<Ivl>], b: &[Vec3<Ivl>]) -> Vec<Ivl> {
    let ax: Vec<Ivl> = a.iter().map(|p| p.x).collect();
    let ay: Vec<Ivl> = a.iter().map(|p| p.y).collect();
    let az: Vec<Ivl> = a.iter().map(|p| p.z).collect();
    let bx: Vec<Ivl> = b.iter().map(|p| p.x).collect();
    let by: Vec<Ivl> = b.iter().map(|p| p.y).collect();
    let bz: Vec<Ivl> = b.iter().map(|p| p.z).collect();

    let px = mul_scalar_bern1(&ax, &bx);
    let py = mul_scalar_bern1(&ay, &by);
    let pz = mul_scalar_bern1(&az, &bz);
    px.into_iter()
        .zip(py)
        .zip(pz)
        .map(|((x, y), z)| x + y + z)
        .collect()
}

fn sub_scalar_bern1(a: &[Ivl], b: &[Ivl]) -> Vec<Ivl> {
    a.iter().zip(b).map(|(&x, &y)| x - y).collect()
}

fn add_vec_bern1(a: &[Vec3<Ivl>], b: &[Vec3<Ivl>]) -> Option<Vec<Vec3<Ivl>>> {
    if a.len() != b.len() {
        return None;
    }
    Some(a.iter().zip(b).map(|(&x, &y)| x + y).collect())
}

fn hull_scalar_bern1(c: &[Ivl]) -> Ivl {
    let mut it = c.iter().copied();
    let Some(mut acc) = it.next() else {
        return Ivl::whole();
    };
    for v in it {
        acc = acc.hull(v);
    }
    acc
}

fn hull_vec_bern1(c: &[Vec3<Ivl>]) -> Vec3<Ivl> {
    let mut it = c.iter().copied();
    let Some(mut acc) = it.next() else {
        return Vec3::new(Ivl::whole(), Ivl::whole(), Ivl::whole());
    };
    for v in it {
        acc = Vec3::new(acc.x.hull(v.x), acc.y.hull(v.y), acc.z.hull(v.z));
    }
    acc
}

/// Exact outward-rounded midpoint de Casteljau split for a scalar 1D interval Bézier curve.
fn split_scalar_bern1(c: &[Ivl]) -> (Vec<Ivl>, Vec<Ivl>) {
    let m = c.len();
    let half = Ivl::from(0.5);
    let mut work = c.to_vec();
    let mut left = Vec::with_capacity(m);
    let mut right = vec![Ivl::from(0.0); m];
    if let Some(&first) = work.first() {
        left.push(first);
    }
    if let (Some(dst), Some(&last)) = (right.last_mut(), work.last()) {
        *dst = last;
    }
    for r in 1..m {
        let len = m - r;
        for i in 0..len {
            if let (Some(&a), Some(&b)) = (work.get(i), work.get(i + 1))
                && let Some(slot) = work.get_mut(i)
            {
                *slot = (a + b) * half;
            }
        }
        if let Some(&first) = work.first() {
            left.push(first);
        }
        if let (Some(dst), Some(&last)) = (right.get_mut(m - 1 - r), work.get(len - 1)) {
            *dst = last;
        }
    }
    (left, right)
}

/// Exact outward-rounded midpoint de Casteljau split for a 3D vector 1D interval Bézier curve.
fn split_vec_bern1(c: &[Vec3<Ivl>]) -> (Vec<Vec3<Ivl>>, Vec<Vec3<Ivl>>) {
    let cx: Vec<Ivl> = c.iter().map(|p| p.x).collect();
    let cy: Vec<Ivl> = c.iter().map(|p| p.y).collect();
    let cz: Vec<Ivl> = c.iter().map(|p| p.z).collect();
    let (lx, rx) = split_scalar_bern1(&cx);
    let (ly, ry) = split_scalar_bern1(&cy);
    let (lz, rz) = split_scalar_bern1(&cz);
    let left = lx
        .into_iter()
        .zip(ly)
        .zip(lz)
        .map(|((x, y), z)| Vec3::new(x, y, z))
        .collect();
    let right = rx
        .into_iter()
        .zip(ry)
        .zip(rz)
        .map(|((x, y), z)| Vec3::new(x, y, z))
        .collect();
    (left, right)
}

/// Exact outward-rounded midpoint de Casteljau split for a homogeneous 1D interval Bézier curve.
fn split_hom_bern1(c: &[[Ivl; 4]]) -> (Vec<[Ivl; 4]>, Vec<[Ivl; 4]>) {
    let c0: Vec<Ivl> = c.iter().map(|p| p[0]).collect();
    let c1: Vec<Ivl> = c.iter().map(|p| p[1]).collect();
    let c2: Vec<Ivl> = c.iter().map(|p| p[2]).collect();
    let c3: Vec<Ivl> = c.iter().map(|p| p[3]).collect();
    let (l0, r0) = split_scalar_bern1(&c0);
    let (l1, r1) = split_scalar_bern1(&c1);
    let (l2, r2) = split_scalar_bern1(&c2);
    let (l3, r3) = split_scalar_bern1(&c3);
    let left = l0
        .into_iter()
        .zip(l1)
        .zip(l2.into_iter().zip(l3))
        .map(|((a, b), (c, d))| [a, b, c, d])
        .collect();
    let right = r0
        .into_iter()
        .zip(r1)
        .zip(r2.into_iter().zip(r3))
        .map(|((a, b), (c, d))| [a, b, c, d])
        .collect();
    (left, right)
}
