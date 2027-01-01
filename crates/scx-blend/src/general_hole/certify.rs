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
//!    surfaces immediately on midpoint evaluation, tracks `steps`, charges `budget`, and polls
//!    `stop` on every box.
//!
//! ## Policy (Open Question #5 = A)
//!
//! By maintainer policy, `certify_no_fold` is strictly regularity-based
//! (`\mathbf{a} \cdot (P_x \times P_y) > 0`): fold-free fills are accepted even when a
//! strongly unequal radius ratio introduces a gentle inflection (`K < 0`) rather than
//! refusing on convexity/sign of Gaussian curvature.

use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use super::eval::{HoleEvaluator, enclose_ratio_v_over_uv, pow_ivl, vec3_ivl};
use super::{GeneralHoleError, GeneralHoleInput, NoFoldCert};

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
    let axis = eval.axis().as_vec();
    let mut steps: u64 = 0;
    let mut min_dot_lo = f64::INFINITY;

    // Fast 1-pass midpoint check across all N sectors before any interval work, so an
    // obviously folded or inverted border fails in at most N steps.
    for k in 0..n {
        stop.check()?;
        budget.charge(1)?;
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
            budget.charge(1)?;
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

    // 4. Corner interpolants I_k(B) - P_mid and gradients nabla I_k(B), with mean-value narrowing.
    let mut d_mid = Vec::with_capacity(n);
    for i in 0..n {
        d_mid.push(dom.distance(i, p_mid));
    }

    let mut ik_rel = Vec::with_capacity(n);
    let mut ik_dx = Vec::with_capacity(n);
    let mut ik_dy = Vec::with_capacity(n);

    for k in 0..n {
        let sk = s.get(k).copied().unwrap_or(Ivl::whole());
        let sk1 = s.get((k + 1) % n).copied().unwrap_or(Ivl::whole());
        let gk = s_grad.get(k).copied().unwrap_or([Ivl::whole(); 2]);
        let gk1 = s_grad
            .get((k + 1) % n)
            .copied()
            .unwrap_or([Ivl::whole(); 2]);

        let u_c = (Ivl::from(1.0) - sk).narrowed(Ivl::new(0.0, 1.0));
        let v_c = sk1;
        let u_gx = -gk[0];
        let u_gy = -gk[1];
        let v_gx = gk1[0];
        let v_gy = gk1[1];

        let beta_hint = if k == sector { sector_beta_hint } else { None };
        let (pt_direct, du, dv) = eval.enclose_corner(k, u_c, v_c, pt_mid, beta_hint);

        let dx = du * u_gx + dv * v_gx;
        let dy = du * u_gy + dv * v_gy;

        let dm_k = d_mid.get((k + n - 1) % n).copied().unwrap_or(0.0);
        let dp_k = d_mid.get((k + 1) % n).copied().unwrap_or(0.0);
        let sk_mid = dm_k / (dm_k + dp_k);
        let dm_k1 = d_mid.get(k).copied().unwrap_or(0.0);
        let dp_k1 = d_mid.get((k + 2) % n).copied().unwrap_or(0.0);
        let sk1_mid = dm_k1 / (dm_k1 + dp_k1);
        let (ik_mid_pt, _, _) = eval.eval_corner(k, 1.0 - sk_mid, sk1_mid);
        let mv_rel = vec3_ivl(ik_mid_pt - pt_mid) + dx * dx_mid + dy * dy_mid;

        let narrowed = Vec3::new(
            pt_direct.x.narrowed(mv_rel.x),
            pt_direct.y.narrowed(mv_rel.y),
            pt_direct.z.narrowed(mv_rel.z),
        );
        ik_rel.push(narrowed);
        ik_dx.push(dx);
        ik_dy.push(dy);
    }

    // 5. Sector-normalized weight ratios q_r = w_r / w_sector using exact 4-corner
    //    linear-fractional ratios and single-denominator gradients nabla(a/b) = (n_a - r n_b)/b!
    let m = eval.power();
    let mf = Ivl::from(m as f64);
    let k0 = sector;
    let k1 = (sector + 1) % n;
    let km1 = (sector + n - 1) % n;
    let kp2 = (sector + 2) % n;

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
        let one_minus_mu = (Ivl::from(1.0) - mu_k).narrowed(Ivl::new(0.0, 1.0));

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

    // Centered cross-product enclosure:
    //   a . ((a0 + dx) x (b0 + dy)) = a.(a0 x b0) + (b0 x a).dx + (a x a0).dy + a.(dx x dy).
    let a = eval.axis().as_vec();
    let a0 = Vec3::new(px.x.mid(), px.y.mid(), px.z.mid());
    let b0 = Vec3::new(py.x.mid(), py.y.mid(), py.z.mid());
    let dx = px - vec3_ivl(a0);
    let dy = py - vec3_ivl(b0);
    let a_ivl = vec3_ivl(a);
    let c0 = a_ivl.dot(vec3_ivl(a0).cross(vec3_ivl(b0)));
    let c1 = vec3_ivl(b0.cross(a)).dot(dx);
    let c2 = vec3_ivl(a.cross(a0)).dot(dy);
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
