// Written for solidcorex. Apache-2.0.
//! Várady–Rockwood–Salvi (2011) / Charrot–Gregory `N`-sided corner interpolant evaluator.
//!
//! Over the regular `N`-gon `\Omega_N \subset \mathbb{R}^2` of inradius `1` (inward unit side
//! normals `\mathbf{n}_i`, linear distances `d_i(p) = 1 + \mathbf{n}_i \cdot p \ge 0`, side
//! parameters `s_i(p) = d_{i-1} / (d_{i-1} + d_{i+1}) \in [0, 1]`):
//!
//! - Each side `i` defines a cross-boundary ribbon `R_i(s, d)` matching the boundary curve
//!   `C_i(s)` at `d = 0`, its neighbour tangent plane (`G^1`) or curvature (`G^2`), and the
//!   adjacent boundary tangents at `s = 0` and `s = 1`.
//! - Each corner `k` (between side `k` and side `k + 1`) defines the Gregory corner
//!   interpolant
//!   `I_k(p) = R_k(1 - u, v) + R_{k+1}(v, u) - T_k(u, v)`
//!   with local coordinates `u = 1 - s_k(p) \in [0, 1]` and `v = s_{k+1}(p) \in [0, 1]` and
//!   rational twist compatibility `\mathbf{W}_k(u, v)`.
//! - The global surface blends the `N` corner interpolants with normalized rational weights
//!   `\mu_k(p) = w_k(p) / \sum_r w_r(p)`, `w_k(p) = \prod_{j \neq k, k+1} d_j(p)^m` (`m = 2`
//!   for `G^0/G^1`, `m = 3` for `G^2`):
//!   `P(p) = \sum_{k=0}^{N-1} \mu_k(p) I_k(p).`

use core::f64::consts::PI;

use scx_curve::Curve;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::{GeneralHoleError, GeneralHoleInput, HoleSide, SideOrder};

/// The regular `N`-gon parameter domain `\Omega_N` of inradius `1`, oriented CCW.
#[derive(Debug, Clone)]
pub struct PolygonDomain {
    /// Number of sides `N \ge 3`.
    pub n: usize,
    /// Inward unit normal `\mathbf{n}_i = (-\cos\theta_i, -\sin\theta_i)` of side `i`.
    pub inward_normals: Vec<[f64; 2]>,
    /// Midpoint `M_i = (\cos\theta_i, \sin\theta_i)` of side `i`.
    pub midpoints: Vec<[f64; 2]>,
    /// Corner vertex `V_i` where side `i` meets side `i + 1`.
    pub corners: Vec<[f64; 2]>,
    /// `\cos(2\pi / N)`.
    pub cos_alpha: f64,
    /// `2 \cos(2\pi / N)`, the spoke `G^1` factor at the centre `O`.
    pub spoke_factor: f64,
}

impl PolygonDomain {
    /// Builds the regular `N`-gon domain `\Omega_N` for `N \ge 3`.
    #[must_use]
    pub fn new(n: usize) -> Self {
        let nf = n as f64;
        let alpha = 2.0 * PI / nf;
        let half_alpha = PI / nf;
        let cos_half = fmath::cos(half_alpha);
        let inv_cos_half = 1.0 / cos_half;
        let cos_alpha = fmath::cos(alpha);

        let mut inward_normals = Vec::with_capacity(n);
        let mut midpoints = Vec::with_capacity(n);
        let mut corners = Vec::with_capacity(n);

        for i in 0..n {
            let theta = alpha * (i as f64);
            let (s, c) = fmath::sin_cos(theta);
            midpoints.push([c, s]);
            inward_normals.push([-c, -s]);

            let phi = theta + half_alpha;
            let (sp, cp) = fmath::sin_cos(phi);
            corners.push([cp * inv_cos_half, sp * inv_cos_half]);
        }

        Self {
            n,
            inward_normals,
            midpoints,
            corners,
            cos_alpha,
            spoke_factor: 2.0 * cos_alpha,
        }
    }

    /// Maps sector-local coordinates `(u, v) \in [0, 1]^2` on sector quad
    /// `Q_k = (O, M_k, V_k, M_{k+1})` into `\Omega_N`:
    /// - `(0, 0) \mapsto O = (0, 0)`,
    /// - `(1, 0) \mapsto M_k`,
    /// - `(0, 1) \mapsto M_{k+1}`,
    /// - `(1, 1) \mapsto V_k`.
    #[must_use]
    pub fn sector_point(&self, k: usize, u: f64, v: f64) -> [f64; 2] {
        let mk = self.midpoints.get(k % self.n).copied().unwrap_or([0.0; 2]);
        let mk1 = self
            .midpoints
            .get((k + 1) % self.n)
            .copied()
            .unwrap_or([0.0; 2]);
        let vk = self.corners.get(k % self.n).copied().unwrap_or([0.0; 2]);
        let w10 = u * (1.0 - v);
        let w01 = (1.0 - u) * v;
        let w11 = u * v;
        [
            w10 * mk[0] + w01 * mk1[0] + w11 * vk[0],
            w10 * mk[1] + w01 * mk1[1] + w11 * vk[1],
        ]
    }

    /// Partial derivatives `(\partial_u p_k, \partial_v p_k)` of [`Self::sector_point`].
    #[must_use]
    pub fn sector_jacobian(&self, k: usize, u: f64, v: f64) -> ([f64; 2], [f64; 2]) {
        let mk = self.midpoints.get(k % self.n).copied().unwrap_or([0.0; 2]);
        let mk1 = self
            .midpoints
            .get((k + 1) % self.n)
            .copied()
            .unwrap_or([0.0; 2]);
        let vk = self.corners.get(k % self.n).copied().unwrap_or([0.0; 2]);
        let dp_du = [
            (1.0 - v) * mk[0] + v * (vk[0] - mk1[0]),
            (1.0 - v) * mk[1] + v * (vk[1] - mk1[1]),
        ];
        let dp_dv = [
            (1.0 - u) * mk1[0] + u * (vk[0] - mk[0]),
            (1.0 - u) * mk1[1] + u * (vk[1] - mk[1]),
        ];
        (dp_du, dp_dv)
    }

    /// Linear edge distance `d_i(p) = 1 + \mathbf{n}_i \cdot p`.
    #[must_use]
    #[inline]
    pub fn distance(&self, i: usize, p: [f64; 2]) -> f64 {
        let ni = self
            .inward_normals
            .get(i % self.n)
            .copied()
            .unwrap_or([0.0; 2]);
        (1.0 + ni[0] * p[0] + ni[1] * p[1]).max(0.0)
    }
}

/// How a side's cross-boundary tangent ribbon `D_i(s)` is computed.
#[derive(Debug, Clone, Copy)]
pub(crate) enum RibbonMode {
    /// Exact linear interpolation `D_i(s) = (1 - s) d_0 + s d_1` (exact for `G0`, planes,
    /// and circular cylinder sections whose end tangents run along the cylinder axis).
    Linear,
    /// Linear field projected onto a cylinder's tangent plane at `C_i(s)`.
    ProjectedCylinder {
        origin: Point3,
        axis: Vec3,
        inv_r_sq: f64,
    },
    /// Linear field projected onto a sphere's tangent plane at `C_i(s)`.
    ProjectedSphere { origin: Point3, inv_r_sq: f64 },
}

/// Precomputed ribbon data for one boundary side `i`.
#[derive(Debug, Clone)]
pub struct SideRibbon {
    /// Boundary curve.
    pub(crate) curve: Curve,
    /// Start parameter `over.min()`.
    pub(crate) t0: f64,
    /// Parameter span `over.max() - over.min()`.
    pub(crate) dt: f64,
    /// Requested continuity order.
    pub(crate) order: SideOrder,
    /// Cross-boundary derivative at `s = 0`: `-C'_{i-1}(1)`.
    pub(crate) d0: Vec3,
    /// Cross-boundary derivative at `s = 1`: `+C'_{i+1}(0)`.
    pub(crate) d1: Vec3,
    /// Second cross-boundary derivative at `s = 0`: `C''_{i-1}(1)` (used when `order == G2`).
    pub(crate) e0: Vec3,
    /// Second cross-boundary derivative at `s = 1`: `C''_{i+1}(0)` (used when `order == G2`).
    pub(crate) e1: Vec3,
    /// Projection mode for `D_i(s)`.
    pub(crate) mode: RibbonMode,
}

impl SideRibbon {
    /// Evaluates the boundary curve `C_i(s)` and its first two derivatives wrt `s \in [0, 1]`.
    #[must_use]
    pub fn curve_jet2(&self, s: f64) -> (Point3, Vec3, Vec3) {
        let t = self.t0 + s * self.dt;
        let approach = if s >= 1.0 {
            Approach::Below
        } else {
            Approach::Above
        };
        let jet = self.curve.jet::<2>(t, approach);
        (
            jet.point,
            jet.d[0] * self.dt,
            jet.d[1] * (self.dt * self.dt),
        )
    }

    /// Evaluates the cross-boundary tangent `D_i(s)` and its `s`-derivative `D'_i(s)`.
    #[must_use]
    pub fn tangent_jet(&self, s: f64, c_pt: Point3, c_d1: Vec3) -> (Vec3, Vec3) {
        let l = self.d0 * (1.0 - s) + self.d1 * s;
        let l_p = self.d1 - self.d0;
        match self.mode {
            RibbonMode::Linear => (l, l_p),
            RibbonMode::ProjectedCylinder {
                origin,
                axis,
                inv_r_sq,
            } => {
                // Radial vector r(s) = (C(s) - O) - ((C(s) - O).a) a; |r|^2 = R^2.
                let rel = c_pt - origin;
                let r = rel - axis * rel.dot(axis);
                let r_p = c_d1 - axis * c_d1.dot(axis);
                // n = r / R, so (L.n)n = (L.r) r * inv_r_sq.
                let lr = l.dot(r) * inv_r_sq;
                let d = l - r * lr;
                let lr_p = (l_p.dot(r) + l.dot(r_p)) * inv_r_sq;
                let d_p = l_p - r * lr_p - r_p * lr;
                (d, d_p)
            }
            RibbonMode::ProjectedSphere { origin, inv_r_sq } => {
                let r = c_pt - origin;
                let r_p = c_d1;
                let lr = l.dot(r) * inv_r_sq;
                let d = l - r * lr;
                let lr_p = (l_p.dot(r) + l.dot(r_p)) * inv_r_sq;
                let d_p = l_p - r * lr_p - r_p * lr;
                (d, d_p)
            }
        }
    }

    /// Evaluates the ribbon `R_i(s, d)` and its partials `(\partial_s R_i, \partial_d R_i)` in `f64`.
    #[must_use]
    pub fn eval_ribbon(&self, s: f64, d: f64) -> (Point3, Vec3, Vec3) {
        let (c_pt, c_d1, _) = self.curve_jet2(s);
        let (tan, tan_p) = self.tangent_jet(s, c_pt, c_d1);
        if self.order == SideOrder::G2 {
            let e = self.e0 * (1.0 - s) + self.e1 * s;
            let e_p = self.e1 - self.e0;
            let half_d2 = 0.5 * d * d;
            let pt = c_pt + tan * d + e * half_d2;
            let ds = c_d1 + tan_p * d + e_p * half_d2;
            let dd = tan + e * d;
            (pt, ds, dd)
        } else {
            let pt = c_pt + tan * d;
            let ds = c_d1 + tan_p * d;
            (pt, ds, tan)
        }
    }

    /// Interval enclosure of the ribbon `(R_i(s, d), \partial_s R_i(s, d), \partial_d R_i(s, d))`
    /// over `s: Ivl`, `d: Ivl`, shifted relative to `origin` to reduce cancellation.
    #[must_use]
    pub(crate) fn enclose_ribbon(
        &self,
        s: Ivl,
        d: Ivl,
        origin: Point3,
    ) -> (Vec3<Ivl>, Vec3<Ivl>, Vec3<Ivl>) {
        let t_ivl = Ivl::from(self.t0) + s * Ivl::from(self.dt);
        let jet = self.curve.enclose_derivs_centred::<1>(t_ivl);
        let dt_ivl = Ivl::from(self.dt);
        let c_rel = Vec3::new(
            jet.point.x - Ivl::from(origin.x),
            jet.point.y - Ivl::from(origin.y),
            jet.point.z - Ivl::from(origin.z),
        );
        let c_d1 = Vec3::new(
            jet.d[0].x * dt_ivl,
            jet.d[0].y * dt_ivl,
            jet.d[0].z * dt_ivl,
        );

        let one_minus_s = Ivl::from(1.0) - s;
        let l = Vec3::new(
            one_minus_s * Ivl::from(self.d0.x) + s * Ivl::from(self.d1.x),
            one_minus_s * Ivl::from(self.d0.y) + s * Ivl::from(self.d1.y),
            one_minus_s * Ivl::from(self.d0.z) + s * Ivl::from(self.d1.z),
        );
        let l_p = vec3_ivl(self.d1 - self.d0);

        let (tan, tan_p) = match self.mode {
            RibbonMode::Linear => (l, l_p),
            RibbonMode::ProjectedCylinder {
                origin: cyl_o,
                axis,
                inv_r_sq,
            } => {
                let rel = Vec3::new(
                    jet.point.x - Ivl::from(cyl_o.x),
                    jet.point.y - Ivl::from(cyl_o.y),
                    jet.point.z - Ivl::from(cyl_o.z),
                );
                let a = vec3_ivl(axis);
                let r = rel - a * rel.dot(a);
                let r_p = c_d1 - a * c_d1.dot(a);
                let inv = Ivl::from(inv_r_sq);
                let lr = l.dot(r) * inv;
                let tan = l - r * lr;
                let lr_p = (l_p.dot(r) + l.dot(r_p)) * inv;
                let tan_p = l_p - r * lr_p - r_p * lr;
                (tan, tan_p)
            }
            RibbonMode::ProjectedSphere {
                origin: sph_o,
                inv_r_sq,
            } => {
                let r = Vec3::new(
                    jet.point.x - Ivl::from(sph_o.x),
                    jet.point.y - Ivl::from(sph_o.y),
                    jet.point.z - Ivl::from(sph_o.z),
                );
                let r_p = c_d1;
                let inv = Ivl::from(inv_r_sq);
                let lr = l.dot(r) * inv;
                let tan = l - r * lr;
                let lr_p = (l_p.dot(r) + l.dot(r_p)) * inv;
                let tan_p = l_p - r * lr_p - r_p * lr;
                (tan, tan_p)
            }
        };

        if self.order == SideOrder::G2 {
            let e = Vec3::new(
                one_minus_s * Ivl::from(self.e0.x) + s * Ivl::from(self.e1.x),
                one_minus_s * Ivl::from(self.e0.y) + s * Ivl::from(self.e1.y),
                one_minus_s * Ivl::from(self.e0.z) + s * Ivl::from(self.e1.z),
            );
            let e_p = vec3_ivl(self.e1 - self.e0);
            let half_d2 = d.square() * Ivl::from(0.5);
            let pt = c_rel + tan * d + e * half_d2;
            let ds = c_d1 + tan_p * d + e_p * half_d2;
            let dd = tan + e * d;
            (pt, ds, dd)
        } else {
            let pt = c_rel + tan * d;
            let ds = c_d1 + tan_p * d;
            (pt, ds, tan)
        }
    }
}

/// Precomputed corner Taylor + Gregory twist data at corner `V_k` (between side `k` and side `k + 1`).
#[derive(Debug, Clone, Copy)]
pub struct CornerData {
    /// Corner position `P_k = C_k(1) = C_{k+1}(0)`.
    pub point: Point3,
    /// First derivative wrt `u = 1 - s_k`: `-C'_k(1)`.
    pub tu: Vec3,
    /// First derivative wrt `v = s_{k+1}`: `C'_{k+1}(0)`.
    pub tv: Vec3,
    /// Twist from side `k`: `-D'_k(1)`.
    pub twist_k: Vec3,
    /// Twist from side `k + 1`: `D'_{k+1}(0)`.
    pub twist_k1: Vec3,
    /// Whether `twist_k` and `twist_k1` differ significantly (triggers Gregory rational blend
    /// and Duffy corner desingularization in certification).
    pub twists_differ: bool,
    /// Second derivative wrt `u`: `C''_k(1)` (used in `G2` mode).
    pub cuu: Vec3,
    /// Second derivative wrt `v`: `C''_{k+1}(0)` (used in `G2` mode).
    pub cvv: Vec3,
    /// Third-order mixed partial `\partial_{u^2 v}` from side `k + 1`: `E'_{k+1}(0)` (`G2`).
    pub w21_k1: Vec3,
    /// Third-order mixed partial `\partial_{u v^2}` from side `k`: `-E'_k(1)` (`G2`).
    pub w12_k: Vec3,
}

/// Point evaluation of `P(p)` with its exact analytic partial derivatives `(P_x, P_y)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EvalSample {
    /// Surface point `P(x, y)`.
    pub point: Point3,
    /// Partial derivative `\partial P / \partial x`.
    pub px: Vec3,
    /// Partial derivative `\partial P / \partial y`.
    pub py: Vec3,
}

/// Point evaluation on a sector quad `Q_k` in `(u, v) \in [0, 1]^2`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SectorSample {
    /// Surface point `P(p_k(u, v))`.
    pub point: Point3,
    /// Partial derivative `\partial_u (P \circ p_k)`.
    pub pu: Vec3,
    /// Partial derivative `\partial_v (P \circ p_k)`.
    pub pv: Vec3,
}

/// Compiled evaluator for a [`GeneralHoleInput`].
#[derive(Debug, Clone)]
pub struct HoleEvaluator {
    domain: PolygonDomain,
    sides: Vec<SideRibbon>,
    corners: Vec<CornerData>,
    has_g2: bool,
    power: usize,
    axis: UnitVec3,
}

impl HoleEvaluator {
    /// Validates `input` and precomputes all domain, ribbon, and corner data.
    pub fn new(input: &GeneralHoleInput) -> Result<Self, GeneralHoleError> {
        let n = input.sides.len();
        if n < 3 {
            return Err(GeneralHoleError::TooFewSides { count: n });
        }
        let has_g2 = input.sides.iter().any(|s| s.order == SideOrder::G2);
        if has_g2 && n < 4 {
            return Err(GeneralHoleError::G2NeedsFourSides { count: n });
        }
        let power = if has_g2 { 3 } else { 2 };

        // Evaluate endpoint jets of all N curves.
        let mut start_jets = Vec::with_capacity(n);
        let mut end_jets = Vec::with_capacity(n);

        for (i, side) in input.sides.iter().enumerate() {
            let t0 = side.over.min();
            let dt = side.over.max() - t0;
            if !(dt.is_finite() && dt > 0.0) {
                return Err(GeneralHoleError::DegenerateBoundary { side: i });
            }
            let j0 = side.curve.jet::<2>(t0, Approach::Above);
            let j1 = side.curve.jet::<2>(side.over.max(), Approach::Below);
            let c0 = (j0.point, j0.d[0] * dt, j0.d[1] * (dt * dt));
            let c1 = (j1.point, j1.d[0] * dt, j1.d[1] * (dt * dt));
            if c0.1.length() <= 1e-12 || c1.1.length() <= 1e-12 {
                return Err(GeneralHoleError::DegenerateBoundary { side: i });
            }
            start_jets.push(c0);
            end_jets.push(c1);
        }

        // Check corner continuity C_k(1) == C_{k+1}(0) against the hole's own tolerance.
        let corner_tol = input.tolerance.mm();
        for k in 0..n {
            let p_end = end_jets
                .get(k)
                .ok_or(GeneralHoleError::TooFewSides { count: n })?
                .0;
            let p_next = start_jets
                .get((k + 1) % n)
                .ok_or(GeneralHoleError::TooFewSides { count: n })?
                .0;
            let gap = (p_end - p_next).length();
            if !gap.is_finite() || !corner_tol.is_finite() || gap > corner_tol {
                return Err(GeneralHoleError::DiscontinuousCorner {
                    side: k,
                    gap,
                    tolerance: corner_tol,
                    at: p_end.midpoint(p_next),
                });
            }
        }

        // Build ribbons for each side.
        let mut sides = Vec::with_capacity(n);
        for (i, side) in input.sides.iter().enumerate() {
            let prev_end = end_jets
                .get((i + n - 1) % n)
                .ok_or(GeneralHoleError::TooFewSides { count: n })?;
            let next_start = start_jets
                .get((i + 1) % n)
                .ok_or(GeneralHoleError::TooFewSides { count: n })?;
            let d0 = -prev_end.1;
            let d1 = next_start.1;
            let e0 = prev_end.2;
            let e1 = next_start.2;

            let mode = choose_ribbon_mode(side, d0, d1);
            let t0 = side.over.min();
            let dt = side.over.max() - t0;

            sides.push(SideRibbon {
                curve: side.curve.clone(),
                t0,
                dt,
                order: side.order,
                d0,
                d1,
                e0,
                e1,
                mode,
            });
        }

        // Build corner Taylor + Gregory twist data.
        let mut corners = Vec::with_capacity(n);
        for k in 0..n {
            let rk = sides
                .get(k)
                .ok_or(GeneralHoleError::TooFewSides { count: n })?;
            let rk1 = sides
                .get((k + 1) % n)
                .ok_or(GeneralHoleError::TooFewSides { count: n })?;
            let ek = end_jets
                .get(k)
                .ok_or(GeneralHoleError::TooFewSides { count: n })?;
            let sk1 = start_jets
                .get((k + 1) % n)
                .ok_or(GeneralHoleError::TooFewSides { count: n })?;

            let point = ek.0.midpoint(sk1.0);
            let tu = -ek.1;
            let tv = sk1.1;
            let (_, d_k_prime_1) = rk.tangent_jet(1.0, ek.0, ek.1);
            let (_, d_k1_prime_0) = rk1.tangent_jet(0.0, sk1.0, sk1.1);
            let twist_k = -d_k_prime_1;
            let twist_k1 = d_k1_prime_0;
            let scale = (tu.length() + tv.length()).max(1.0);
            let twists_differ = (twist_k - twist_k1).length() > 1e-12 * scale;

            corners.push(CornerData {
                point,
                tu,
                tv,
                twist_k,
                twist_k1,
                twists_differ,
                cuu: ek.2,
                cvv: sk1.2,
                w21_k1: rk1.e1 - rk1.e0,
                w12_k: -(rk.e1 - rk.e0),
            });
        }

        Ok(Self {
            domain: PolygonDomain::new(n),
            sides,
            corners,
            has_g2,
            power,
            axis: input.axis,
        })
    }

    /// The regular `N`-gon domain.
    #[must_use]
    pub const fn domain(&self) -> &PolygonDomain {
        &self.domain
    }

    /// The precomputed side ribbons.
    #[must_use]
    pub fn sides(&self) -> &[SideRibbon] {
        &self.sides
    }

    /// The precomputed corner data.
    #[must_use]
    pub fn corners(&self) -> &[CornerData] {
        &self.corners
    }

    /// Whether any side requests `G2` continuity.
    #[must_use]
    pub const fn has_g2(&self) -> bool {
        self.has_g2
    }

    /// Weight exponent `m` (`2` for `G^0/G^1`, `3` for `G^2`).
    #[must_use]
    pub const fn power(&self) -> usize {
        self.power
    }

    /// Viewing axis for the no-fold check.
    #[must_use]
    pub const fn axis(&self) -> UnitVec3 {
        self.axis
    }

    /// Evaluates `P(p)` and its exact analytic partial derivatives `(P_x(p), P_y(p))` at
    /// `p = [x, y] \in \Omega_N`.
    #[must_use]
    pub fn eval(&self, p: [f64; 2]) -> EvalSample {
        let n = self.domain.n;
        let mut d = Vec::with_capacity(n);
        for i in 0..n {
            d.push(self.domain.distance(i, p));
        }

        // Side parameters s_i and gradients nabla s_i.
        let mut s = Vec::with_capacity(n);
        let mut s_grad = Vec::with_capacity(n);
        for i in 0..n {
            let dm = d.get((i + n - 1) % n).copied().unwrap_or(0.0);
            let dp = d.get((i + 1) % n).copied().unwrap_or(0.0);
            let sum = dm + dp;
            if sum > 0.0 {
                let inv_sum = 1.0 / sum;
                let inv_sq = inv_sum * inv_sum;
                let nm = self
                    .domain
                    .inward_normals
                    .get((i + n - 1) % n)
                    .copied()
                    .unwrap_or([0.0; 2]);
                let np = self
                    .domain
                    .inward_normals
                    .get((i + 1) % n)
                    .copied()
                    .unwrap_or([0.0; 2]);
                s.push(dm * inv_sum);
                s_grad.push([
                    (dp * nm[0] - dm * np[0]) * inv_sq,
                    (dp * nm[1] - dm * np[1]) * inv_sq,
                ]);
            } else {
                // At a triangle vertex V_k (N = 3), the opposite side's neighbours both vanish;
                // the weights mu_{k+1}, mu_{k+2} and their gradients vanish identically there.
                s.push(0.5);
                s_grad.push([0.0, 0.0]);
            }
        }

        // Corner interpolants I_k and gradients (I_{k,x}, I_{k,y}).
        let mut ik_pts = Vec::with_capacity(n);
        let mut ik_dx = Vec::with_capacity(n);
        let mut ik_dy = Vec::with_capacity(n);

        for k in 0..n {
            let sk = s.get(k).copied().unwrap_or(0.0);
            let sk1 = s.get((k + 1) % n).copied().unwrap_or(0.0);
            let gk = s_grad.get(k).copied().unwrap_or([0.0; 2]);
            let gk1 = s_grad.get((k + 1) % n).copied().unwrap_or([0.0; 2]);

            let u = 1.0 - sk;
            let v = sk1;
            let u_grad = [-gk[0], -gk[1]];
            let v_grad = gk1;

            let (pt, du, dv) = self.eval_corner(k, u, v);
            ik_pts.push(pt);
            ik_dx.push(du * u_grad[0] + dv * v_grad[0]);
            ik_dy.push(du * u_grad[1] + dv * v_grad[1]);
        }

        // Unnormalized weights w_k and gradients nabla w_k.
        let m = self.power;
        let mf = m as f64;
        let mut w = Vec::with_capacity(n);
        let mut w_grad = Vec::with_capacity(n);
        for k in 0..n {
            let k1 = (k + 1) % n;
            let mut prod = 1.0;
            for (j, &dj) in d.iter().enumerate() {
                if j != k && j != k1 {
                    prod *= pow_m(dj, m);
                }
            }
            w.push(prod);

            let mut gx = 0.0;
            let mut gy = 0.0;
            for (i, &di) in d.iter().enumerate() {
                if i == k || i == k1 {
                    continue;
                }
                let mut rest = pow_m(di, m - 1);
                for (j, &dj) in d.iter().enumerate() {
                    if j != k && j != k1 && j != i {
                        rest *= pow_m(dj, m);
                    }
                }
                let ni = self
                    .domain
                    .inward_normals
                    .get(i)
                    .copied()
                    .unwrap_or([0.0; 2]);
                let coeff = mf * rest;
                gx += coeff * ni[0];
                gy += coeff * ni[1];
            }
            w_grad.push([gx, gy]);
        }

        // Normalized weights mu_k and gradients nabla mu_k with self-term cancellation.
        let denom: f64 = w.iter().copied().sum();
        let inv_denom = 1.0 / denom;
        let inv_denom_sq = inv_denom * inv_denom;

        let mut p_vec = Vec3::ZERO;
        for (wk, ik) in w.iter().zip(&ik_pts) {
            p_vec += ik.to_vec() * (*wk * inv_denom);
        }
        let point = Point3::ORIGIN + p_vec;

        let mut px = Vec3::ZERO;
        let mut py = Vec3::ZERO;
        for k in 0..n {
            let wk = w.get(k).copied().unwrap_or(0.0);
            let mu_k = wk * inv_denom;
            let gwk = w_grad.get(k).copied().unwrap_or([0.0; 2]);

            let mut s_neq = 0.0;
            let mut gs_neq_x = 0.0;
            let mut gs_neq_y = 0.0;
            for r in 0..n {
                if r != k {
                    s_neq += w.get(r).copied().unwrap_or(0.0);
                    let gwr = w_grad.get(r).copied().unwrap_or([0.0; 2]);
                    gs_neq_x += gwr[0];
                    gs_neq_y += gwr[1];
                }
            }
            let mu_x = (gwk[0] * s_neq - wk * gs_neq_x) * inv_denom_sq;
            let mu_y = (gwk[1] * s_neq - wk * gs_neq_y) * inv_denom_sq;

            let ik = ik_pts.get(k).copied().unwrap_or(Point3::ORIGIN);
            let diff = ik - point;
            let dxk = ik_dx.get(k).copied().unwrap_or(Vec3::ZERO);
            let dyk = ik_dy.get(k).copied().unwrap_or(Vec3::ZERO);

            px += dxk * mu_k + diff * mu_x;
            py += dyk * mu_k + diff * mu_y;
        }

        EvalSample { point, px, py }
    }

    /// Evaluates the surface on sector `Q_k` at `(u, v) \in [0, 1]^2`, returning the point and
    /// sector-parameter partial derivatives `(\partial_u, \partial_v)`.
    #[must_use]
    pub fn eval_sector(&self, k: usize, u: f64, v: f64) -> SectorSample {
        let p = self.domain.sector_point(k, u, v);
        let sample = self.eval(p);
        let (dp_du, dp_dv) = self.domain.sector_jacobian(k, u, v);
        let pu = sample.px * dp_du[0] + sample.py * dp_du[1];
        let pv = sample.px * dp_dv[0] + sample.py * dp_dv[1];
        SectorSample {
            point: sample.point,
            pu,
            pv,
        }
    }

    /// Evaluates corner interpolant `I_k(u, v) = R_k(1 - u, v) + R_{k+1}(v, u) - T_k(u, v)`
    /// and its partials `(\partial_u I_k, \partial_v I_k)`.
    #[must_use]
    pub(crate) fn eval_corner(&self, k: usize, u: f64, v: f64) -> (Point3, Vec3, Vec3) {
        let n = self.domain.n;
        let Some(rk) = self.sides.get(k) else {
            return (Point3::ORIGIN, Vec3::ZERO, Vec3::ZERO);
        };
        let Some(rk1) = self.sides.get((k + 1) % n) else {
            return (Point3::ORIGIN, Vec3::ZERO, Vec3::ZERO);
        };
        let Some(ck) = self.corners.get(k) else {
            return (Point3::ORIGIN, Vec3::ZERO, Vec3::ZERO);
        };

        let (pk, pk_s, pk_d) = rk.eval_ribbon(1.0 - u, v);
        let (pk1, pk1_s, pk1_d) = rk1.eval_ribbon(v, u);
        let (tk, tk_u, tk_v) = eval_taylor(ck, u, v, self.has_g2);

        let pt = Point3::ORIGIN + (pk.to_vec() + pk1.to_vec() - tk.to_vec());
        let du = -pk_s + pk1_d - tk_u;
        let dv = pk_d + pk1_s - tk_v;
        (pt, du, dv)
    }

    /// Evaluates corner interpolant `I_k(u, v)` and its partials over intervals `(u, v)`,
    /// shifted relative to `origin`.
    #[must_use]
    pub(crate) fn enclose_corner(
        &self,
        k: usize,
        u: Ivl,
        v: Ivl,
        origin: Point3,
        beta_hint: Option<Ivl>,
    ) -> (Vec3<Ivl>, Vec3<Ivl>, Vec3<Ivl>) {
        let n = self.domain.n;
        let Some(rk) = self.sides.get(k) else {
            return (Vec3::default(), Vec3::default(), Vec3::default());
        };
        let Some(rk1) = self.sides.get((k + 1) % n) else {
            return (Vec3::default(), Vec3::default(), Vec3::default());
        };
        let Some(ck) = self.corners.get(k) else {
            return (Vec3::default(), Vec3::default(), Vec3::default());
        };

        let one_minus_u = (Ivl::from(1.0) - u).narrowed(Ivl::new(0.0, 1.0));

        // Exact algebraic cancellation for linear G0/G1 ribbons:
        //   dI_k/du = -C'_k(1 - u) + v * ((1 - beta^2) B + beta^2 A)
        //   dI_k/dv =  C'_{k+1}(v) + u * ((1 - alpha^2) A + alpha^2 B)
        // eliminates all dependency error from subtracting C'_k(1), C'_{k+1}(0), v*A, and u*B!
        if !self.has_g2
            && matches!(rk.mode, RibbonMode::Linear)
            && matches!(rk1.mode, RibbonMode::Linear)
        {
            let tk_ivl = Ivl::from(rk.t0) + one_minus_u * Ivl::from(rk.dt);
            let jk = rk.curve.enclose_derivs_centred::<1>(tk_ivl);
            let c_k_d1 = Vec3::new(
                jk.d[0].x * Ivl::from(rk.dt),
                jk.d[0].y * Ivl::from(rk.dt),
                jk.d[0].z * Ivl::from(rk.dt),
            );

            let tk1_ivl = Ivl::from(rk1.t0) + v * Ivl::from(rk1.dt);
            let jk1 = rk1.curve.enclose_derivs_centred::<1>(tk1_ivl);
            let c_k1_d1 = Vec3::new(
                jk1.d[0].x * Ivl::from(rk1.dt),
                jk1.d[0].y * Ivl::from(rk1.dt),
                jk1.d[0].z * Ivl::from(rk1.dt),
            );

            let a = vec3_ivl(ck.twist_k1);
            let b = vec3_ivl(ck.twist_k);
            let (du, dv) = if ck.twists_differ {
                let beta = enclose_ratio_v_over_uv(u, v, beta_hint);
                let alpha = (Ivl::from(1.0) - beta).narrowed(Ivl::new(0.0, 1.0));
                let b2 = beta.square();
                let a2 = alpha.square();
                let one = Ivl::from(1.0);
                // (1 - beta^2) B + beta^2 A = B + beta^2 (A - B)
                let du_twist = b * (one - b2) + a * b2;
                // (1 - alpha^2) A + alpha^2 B = A + alpha^2 (B - A)
                let dv_twist = a * (one - a2) + b * a2;
                (-c_k_d1 + du_twist * v, c_k1_d1 + dv_twist * u)
            } else {
                (-c_k_d1 + a * v, c_k1_d1 + a * u)
            };

            // Direct position enclosure (narrowed further by mean-value form in certify.rs).
            let c_k_rel = Vec3::new(
                jk.point.x - Ivl::from(origin.x),
                jk.point.y - Ivl::from(origin.y),
                jk.point.z - Ivl::from(origin.z),
            );
            let c_k1_rel = Vec3::new(
                jk1.point.x - Ivl::from(origin.x),
                jk1.point.y - Ivl::from(origin.y),
                jk1.point.z - Ivl::from(origin.z),
            );
            let pk_rel = vec3_ivl(ck.point - origin);
            let uv_term = if ck.twists_differ {
                let beta = enclose_ratio_v_over_uv(u, v, beta_hint);
                let alpha = (Ivl::from(1.0) - beta).narrowed(Ivl::new(0.0, 1.0));
                (a * beta + b * alpha) * (u * v)
            } else {
                a * (u * v)
            };
            // I_k = C_k(1-u) + C_{k+1}(v) - P_k + u v (beta A + alpha B)
            let pt = c_k_rel + c_k1_rel - pk_rel + uv_term;
            return (pt, du, dv);
        }

        let (pk, pk_s, pk_d) = rk.enclose_ribbon(one_minus_u, v, origin);
        let (pk1, pk1_s, pk1_d) = rk1.enclose_ribbon(v, u, origin);
        let (tk, tk_u, tk_v) = enclose_taylor(ck, u, v, origin, self.has_g2, beta_hint);

        let pt = pk + pk1 - tk;
        let du = -pk_s + pk1_d - tk_u;
        let dv = pk_d + pk1_s - tk_v;
        (pt, du, dv)
    }
}

/// Evaluates the corner Taylor + Gregory twist polynomial `T_k(u, v)` and `(dT_k/du, dT_k/dv)`.
fn eval_taylor(c: &CornerData, u: f64, v: f64, has_g2: bool) -> (Point3, Vec3, Vec3) {
    let mut pt = c.point.to_vec() + c.tu * u + c.tv * v;
    let mut du = c.tu;
    let mut dv = c.tv;

    if !has_g2 {
        // G1 Gregory rational twist: G(u, v) = u v (u A + v B) / (u + v)
        // where A = twist_k1, B = twist_k.
        let a = c.twist_k1;
        let b = c.twist_k;
        if c.twists_differ {
            let uv_sum = u + v;
            if uv_sum > 0.0 {
                let alpha = u / uv_sum;
                let beta = v / uv_sum;
                let diff = b - a;
                let w = a + diff * beta;
                pt += w * (u * v);
                // G_u = v (A + beta^2 (B - A))
                du += (a + diff * (beta * beta)) * v;
                // G_v = u (B + alpha^2 (A - B))
                dv += (b - diff * (alpha * alpha)) * u;
            }
        } else {
            pt += a * (u * v);
            du += a * v;
            dv += a * u;
        }
        return (Point3::ORIGIN + pt, du, dv);
    }

    // G2 Taylor terms up to quadratic + squared-weight Gregory mixed terms.
    pt += c.cuu * (0.5 * u * u) + c.cvv * (0.5 * v * v);
    du += c.cuu * u;
    dv += c.cvv * v;

    let (g11, g11_u, g11_v) = eval_g2_gregory(1, 1, u, v, c.twist_k1, c.twist_k);
    let (g21, g21_u, g21_v) = eval_g2_gregory(2, 1, u, v, c.w21_k1, Vec3::ZERO);
    let (g12, g12_u, g12_v) = eval_g2_gregory(1, 2, u, v, Vec3::ZERO, c.w12_k);

    pt += g11 + g21 * 0.5 + g12 * 0.5;
    du += g11_u + g21_u * 0.5 + g12_u * 0.5;
    dv += g11_v + g21_v * 0.5 + g12_v * 0.5;

    (Point3::ORIGIN + pt, du, dv)
}

/// Evaluates `F(u, v) = u^p v^q (u^2 A + v^2 B) / (u^2 + v^2)` and its partials `(F_u, F_v)`.
fn eval_g2_gregory(p: usize, q: usize, u: f64, v: f64, a: Vec3, b: Vec3) -> (Vec3, Vec3, Vec3) {
    let u2 = u * u;
    let v2 = v * v;
    let s = u2 + v2;
    if s <= 0.0 {
        return (Vec3::ZERO, Vec3::ZERO, Vec3::ZERO);
    }
    let inv_s = 1.0 / s;
    let inv_s2 = inv_s * inv_s;
    let gamma = v2 * inv_s;
    let diff = b - a;
    let phi = a + diff * gamma;
    let up = pow_m(u, p);
    let vq = pow_m(v, q);
    let f = phi * (up * vq);
    let phi_u = diff * (-2.0 * u * v2 * inv_s2);
    let phi_v = diff * (2.0 * u2 * v * inv_s2);
    let fu = phi * ((p as f64) * pow_m(u, p - 1) * vq) + phi_u * (up * vq);
    let fv = phi * ((q as f64) * up * pow_m(v, q - 1)) + phi_v * (up * vq);
    (f, fu, fv)
}

/// Interval enclosure of `T_k(u, v)` (relative to `origin`) and `(dT_k/du, dT_k/dv)`.
fn enclose_taylor(
    c: &CornerData,
    u: Ivl,
    v: Ivl,
    origin: Point3,
    has_g2: bool,
    beta_hint: Option<Ivl>,
) -> (Vec3<Ivl>, Vec3<Ivl>, Vec3<Ivl>) {
    let p_rel = vec3_ivl(c.point - origin);
    let tu = vec3_ivl(c.tu);
    let tv = vec3_ivl(c.tv);

    let mut pt = p_rel + tu * u + tv * v;
    let mut du = tu;
    let mut dv = tv;

    if !has_g2 {
        let a = vec3_ivl(c.twist_k1);
        let b = vec3_ivl(c.twist_k);
        if c.twists_differ {
            // Monotone enclosure of beta = v / (u + v) in [0, 1], narrowed by any Duffy hint.
            let beta = enclose_ratio_v_over_uv(u, v, beta_hint);
            let alpha = (Ivl::from(1.0) - beta).narrowed(Ivl::new(0.0, 1.0));
            let diff = b - a;
            let w = a + diff * beta;
            pt = pt + w * (u * v);
            du = du + (a + diff * beta.square()) * v;
            dv = dv + (b - diff * alpha.square()) * u;
        } else {
            pt = pt + a * (u * v);
            du = du + a * v;
            dv = dv + a * u;
        }
        return (pt, du, dv);
    }

    // G2 interval enclosure.
    let cuu = vec3_ivl(c.cuu);
    let cvv = vec3_ivl(c.cvv);
    let half = Ivl::from(0.5);
    pt = pt + cuu * (u.square() * half) + cvv * (v.square() * half);
    du = du + cuu * u;
    dv = dv + cvv * v;

    let (g11, g11_u, g11_v) = enclose_g2_gregory(1, 1, u, v, c.twist_k1, c.twist_k, beta_hint);
    let (g21, g21_u, g21_v) = enclose_g2_gregory(2, 1, u, v, c.w21_k1, Vec3::ZERO, beta_hint);
    let (g12, g12_u, g12_v) = enclose_g2_gregory(1, 2, u, v, Vec3::ZERO, c.w12_k, beta_hint);

    pt = pt + g11 + g21 * half + g12 * half;
    du = du + g11_u + g21_u * half + g12_u * half;
    dv = dv + g11_v + g21_v * half + g12_v * half;
    (pt, du, dv)
}

/// Sound monotone enclosure of `\beta = v / (u + v) \in [0, 1]` for `u, v \ge 0`.
#[must_use]
pub(crate) fn enclose_ratio_v_over_uv(u: Ivl, v: Ivl, beta_hint: Option<Ivl>) -> Ivl {
    let unit = Ivl::new(0.0, 1.0);
    let raw = if u.lo + v.lo > 0.0 {
        let lo = if v.lo <= 0.0 {
            0.0
        } else {
            (Ivl::from(v.lo) / (Ivl::from(v.lo) + Ivl::from(u.hi))).lo
        };
        let hi = if u.lo <= 0.0 {
            1.0
        } else {
            (Ivl::from(v.hi) / (Ivl::from(v.hi) + Ivl::from(u.lo))).hi
        };
        Ivl::new(lo.max(0.0), hi.min(1.0))
    } else {
        unit
    };
    match beta_hint {
        Some(hint) => raw.narrowed(hint).narrowed(unit),
        None => raw.narrowed(unit),
    }
}

/// Sound interval enclosure of `F(u, v) = u^p v^q \frac{u^2 A + v^2 B}{u^2 + v^2}` and its partials.
fn enclose_g2_gregory(
    p: usize,
    q: usize,
    u: Ivl,
    v: Ivl,
    a_f: Vec3,
    b_f: Vec3,
    beta_hint: Option<Ivl>,
) -> (Vec3<Ivl>, Vec3<Ivl>, Vec3<Ivl>) {
    let a = vec3_ivl(a_f);
    let b = vec3_ivl(b_f);
    let diff = b - a;
    let beta = enclose_ratio_v_over_uv(u, v, beta_hint);
    let alpha = (Ivl::from(1.0) - beta).narrowed(Ivl::new(0.0, 1.0));
    let a2 = alpha.square();
    let b2 = beta.square();
    let sum2 = (a2 + b2).narrowed(Ivl::new(0.5, 1.0));
    let gamma = (b2 / sum2).narrowed(Ivl::new(0.0, 1.0));
    let phi = a + diff * gamma;

    let up = pow_ivl(u, p);
    let vq = pow_ivl(v, q);
    let f = phi * (up * vq);

    // Note: u^p v^q * (-2 u v^2 / (u^2 + v^2)^2) = u^{p-1} v^q * (-2 alpha^2 beta^2 / (alpha^2 + beta^2)^2)
    let factor_uv = (Ivl::from(2.0) * a2 * b2 / sum2.square()).narrowed(Ivl::new(0.0, 0.5));
    let fu = phi * (Ivl::from(p as f64) * pow_ivl(u, p - 1) * vq)
        - diff * (factor_uv * pow_ivl(u, p - 1) * vq);
    let fv = phi * (Ivl::from(q as f64) * up * pow_ivl(v, q - 1))
        + diff * (factor_uv * up * pow_ivl(v, q - 1));
    (f, fu, fv)
}

/// Chooses the exact ribbon projection mode for `side`.
fn choose_ribbon_mode(side: &HoleSide, d0: Vec3, d1: Vec3) -> RibbonMode {
    if side.order == SideOrder::G0 {
        return RibbonMode::Linear;
    }
    match &side.neighbour {
        Surface::Cylinder(cyl) => {
            let axis = cyl.frame().z().as_vec();
            let r = cyl.radius().mm();
            // If both endpoint inward tangents are parallel to the cylinder axis, linear
            // interpolation stays parallel to the axis (hence exactly tangent to the cylinder).
            let perp0 = (d0 - axis * d0.dot(axis)).length();
            let perp1 = (d1 - axis * d1.dot(axis)).length();
            let scale = (d0.length() + d1.length()).max(1.0);
            if perp0 <= 1e-10 * scale && perp1 <= 1e-10 * scale {
                RibbonMode::Linear
            } else {
                RibbonMode::ProjectedCylinder {
                    origin: cyl.frame().origin(),
                    axis,
                    inv_r_sq: 1.0 / (r * r),
                }
            }
        }
        Surface::Sphere(sph) => {
            let r = sph.radius().mm();
            RibbonMode::ProjectedSphere {
                origin: sph.frame().origin(),
                inv_r_sq: 1.0 / (r * r),
            }
        }
        // `Plane`, `Cone`, `Torus`, `Nurbs`, and any other `Surface` variant fall back to a
        // linear cross-boundary ribbon `D_i(s) = (1 - s) d_0 + s d_1` in the `HoleEvaluator`
        // seed. For curved non-cylinder/non-sphere neighbours that seed is not tangent along the
        // interior by itself; this is sound only because `sheet::build_sheet` constrains the
        // first interior row directly against `side.neighbour`'s true normal field
        // (`OuterConstraint::NormalField`) and `certify::certify_outer_seams` certifies `G1`
        // tangency continuously along the built rational NURBS boundary, refusing any
        // non-tangent side by name.
        _ => RibbonMode::Linear,
    }
}

/// Computes `x^m` for small integer `m \in \{0, 1, 2, 3\}`.
#[inline]
pub(crate) fn pow_m(x: f64, m: usize) -> f64 {
    match m {
        0 => 1.0,
        1 => x,
        2 => x * x,
        3 => x * x * x,
        _ => {
            let mut acc = 1.0;
            for _ in 0..m {
                acc *= x;
            }
            acc
        }
    }
}

/// Computes `x^m` in interval arithmetic for `x \ge 0`, using `Ivl::square` for tightness.
#[inline]
pub(crate) fn pow_ivl(x: Ivl, m: usize) -> Ivl {
    match m {
        0 => Ivl::from(1.0),
        1 => x,
        2 => x.square(),
        3 => x.square() * x,
        _ => {
            let mut acc = Ivl::from(1.0);
            for _ in 0..m {
                acc = acc * x;
            }
            acc
        }
    }
}

/// Lifts a `Vec3<f64>` to a point `Vec3<Ivl>`.
#[inline]
pub(crate) fn vec3_ivl(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}
