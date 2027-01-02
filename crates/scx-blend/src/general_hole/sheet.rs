// Written for solidcorex. Apache-2.0.
//! Milestone `H2` — `N`-sector rational NURBS sheet builder.
//!
//! Partitions the `N`-sided hole into `N` quad sectors `Q_k = (O, M_k, V_k, M_{k+1})`
//! (`k = 0, \dots, N - 1`) and represents each sector as a single rational Bézier
//! [`NurbsSurface<3>`] (degree `(5, 5)` for mixed-sign/chamfer corners; elevated identically
//! to degree `(7, 7)` for Stage 2 convexity optimization on same-sign corners):
//!
//! - Outer boundaries (`u = 1`: `M_k \to V_k` and `v = 1`: `M_{k+1} \to V_k`) are exact
//!   degree-elevated rational halves of the boundary curves (`Circle` arcs in normal
//!   rational quadratic form with `w_0 = w_1 = w_4 = w_5 = 1`, `Parabola` springs, or `Line`
//!   chords), giving **exact `C^0` watertightness** to all outer seams.
//! - First interior rows (`u`-row `deg - 1` and `v`-row `deg - 1`) lie in the exact neighbour
//!   tangent planes (planes in-plane; circular cylinders along the cylinder ruling with matching
//!   weights), giving **exact `G^1` outer tangency**.
//! - Internal spokes (`O \to M_k`) and the centre `O` lie in the exact linear `G^1` subspace
//!   `S^{(k-1)}_u(0, t) + S^{(k)}_v(t, 0) = c_N (1 - t) S'_k(t)`.
//! - **Stage 1 (3D thin-plate energy solve):** minimizes the exact degree-`(5, 5)` thin-plate
//!   bending + light membrane energy over all free `G^1` control-net degrees of freedom (in
//!   shifted, normalized coordinates for exact translation/rotation/scale invariance), subject
//!   to positive cylinder inward steps and supporting face half-spaces on same-sign corners.
//! - **Stage 2 (same-sign convexity height QP + SIP exchange):** on same-sign corners
//!   (`bulge_away_from`), elevates the Stage 1 nets identically to degree `(7, 7)`, freezes
//!   Stage 1's smooth transverse parameterization and outer rows `6..=7`, and solves a strictly
//!   convex interior height QP (`scx_num::qp::dual_qp_until` over exact affine second-fundamental-form
//!   rows with deterministic Bernstein SIP cutting-plane refinement) so every sector bends
//!   strictly one way with zero hollow and zero overhang.

use core::f64::consts::PI;
use core::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

use scx_algo::bernstein::{Bernstein2, Bounded, Nonneg, binomial};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord,
    RegionId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_make::{Defect, MakeError, PatchError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::matrix::Matrix;
use scx_num::qp::{DenseRows, QpError, QpOutcome, QpRows, dual_qp_until};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3, sqrt};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Surface, SurfaceError};

use crate::planar_fill::HomNet;
use crate::planar_fill::certify::fundamentals;

use super::certify::{
    BULGE_BERNSTEIN_DEPTH, CURVATURE_REL_SLACK, bounded_nonneg_metered, cols_coplanar,
    prove_second_form_psd_metered, rows_coplanar, zero_last_col, zero_last_row,
};
use super::eval::{HoleEvaluator, RibbonMode};
use super::{GeneralHoleError, GeneralHoleInput, HoleSide, SideOrder};

/// Homogeneous 4D Bézier control point `[w*x, w*y, w*z, w]`.
type Hom4 = [f64; 4];

/// Symmetric interior quadrature stations `(t, weight)` on `[0, 1]` for general `Surface`
/// normal-field `G^1` tangency integration along each half-side (exact mirror symmetry
/// under `t <-> 1 - t`).
const NORMAL_FIELD_STATIONS: [(f64, f64); 10] = [
    (0.02, 0.05),
    (0.08, 0.08),
    (0.18, 0.11),
    (0.30, 0.13),
    (0.43, 0.13),
    (0.57, 0.13),
    (0.70, 0.13),
    (0.82, 0.11),
    (0.92, 0.08),
    (0.98, 0.05),
];

/// Dimensionless `G^1` normal-field tangency weight in Stage 1's normalized SPD energy.
const G1_NORMAL_WEIGHT: f64 = 1.0e7;

/// The assembled `N`-sector sheet B-rep ready to stitch into a solid via `add_fill`.
#[derive(Debug, Clone)]
pub struct GeneralHoleSheet {
    /// The sheet B-rep containing the `N` degree-`(5, 5)` rational NURBS quad faces.
    pub body: Brep,
    /// The `N` quad faces, one per corner sector `Q_k`.
    pub faces: Vec<FaceId>,
    /// For each side `k \in 0..N` of the hole, its two outer edges `[half_a, half_b]`
    /// traversing `V_{k-1} \to M_k \to V_k`.
    pub rims: Vec<Vec<EdgeId>>,
    /// The `N` internal spoke edges `O \to M_k`.
    pub spokes: Vec<EdgeId>,
    /// The `N` sector surfaces (for direct geometric inspection and testing).
    pub surfaces: Vec<NurbsSurface<3>>,
    /// For each side `k \in 0..N`, `true` if the built outer boundary iso-curves are an exact
    /// rational representation of `input.sides[k].curve`, `false` if approximated via quintic
    /// Hermite interpolation (requiring post-build continuous `C^0` gap verification).
    pub side_c0_exact: Vec<bool>,
    /// The pre-world-shift corner-local normalized homogeneous nets (centred at `local_origin`
    /// and scaled to `O(1)`), kept so the bulge proof runs with full `f64` precision regardless
    /// of how far the corner sits from the world origin.
    pub(crate) local_nets: Vec<HomNet>,
    /// The shared corner-local origin subtracted before Stage 1/2 solving.
    pub(crate) local_origin: Point3,
    /// Outward-rounded interval upper bound (in mm) on the maximum surface displacement
    /// `sup_{(u,v)} ||S_world(u,v) - (local_origin + local_scale * S_local(u,v))||` introduced
    /// when shifting `local_nets` back into world coordinates.
    pub(crate) world_shift_err: f64,
}

/// Outer tangency constraint kind for a side of the hole.
#[derive(Debug, Clone)]
enum OuterConstraint {
    /// No outer tangency constraint (`G0`).
    Free,
    /// Neighbour with a certified constant unit normal `normal` through `point` along the side
    /// (analytic [`Surface::Plane`] or a [`Surface::Nurbs`] already proved constant-normal along
    /// the side via [`crate::setback::flat_on`], without converting the NURBS to a plane).
    Plane { point: Point3, normal: Vec3 },
    /// Ruling-aligned circular cylinder section whose inward rulings run along unit `axis`
    /// (pointing into the hole).
    Cylinder { axis: Vec3 },
    /// General `G^1` neighbour surface (any [`Surface`]: curved cylinder, cone, sphere, torus,
    /// flat or curved NURBS, procedural) represented directly by its outward unit normal field
    /// queried along both halves of the boundary curve.
    NormalField {
        /// Outward unit normal at the side midpoint `M_k`.
        mid_normal: Vec3,
        /// `(u_in_prev_sector, weight, outward_unit_normal)` along the left half `M_k -> V_{k-1}`
        /// (`col 5` of sector `k - 1`, `u in (0, 1)`).
        left_stations: Vec<(f64, f64, Vec3)>,
        /// `(v_in_sector_k, weight, outward_unit_normal)` along the right half `M_k -> V_k`
        /// (`row 5` of sector `k`, `v in (0, 1)`).
        right_stations: Vec<(f64, f64, Vec3)>,
    },
}

/// Builds the `N`-sector degree-`(5, 5)` rational NURBS sheet for `input` and `eval`,
/// charging `budget` and polling `stop` across every per-side and per-sector step.
pub fn build_sheet(
    input: &GeneralHoleInput,
    eval: &HoleEvaluator,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<GeneralHoleSheet, GeneralHoleError> {
    let n = input.sides.len();
    if n < 3 {
        return Err(GeneralHoleError::TooFewSides { count: n });
    }

    // 1. Build exact degree-5 rational Bézier halves for every outer side k = 0..N-1 and
    //    classify its outer tangency constraint directly from the neighbour `Surface`.
    //    left[k]: V_{k-1} -> M_k (first half of side k)
    //    right[k]: M_k -> V_k (second half of side k)
    let mut left_halves = Vec::with_capacity(n);
    let mut right_halves = Vec::with_capacity(n);
    let mut outer_kind = Vec::with_capacity(n);
    let mut side_c0_exact = Vec::with_capacity(n);

    for (k, side) in input.sides.iter().enumerate() {
        stop.check()?;
        budget.charge(1)?;
        if side.order == SideOrder::G2 {
            return Err(GeneralHoleError::G2Unsupported {
                side: k,
                face: side.face,
                at: side.curve.point(side.over.mid()),
            });
        }
        let (lh, rh, exact_c0) = side_degree5_halves(side, k)?;
        let kind = classify_outer_constraint(side, eval, k, &lh, &rh, budget, stop)?;
        left_halves.push(lh);
        right_halves.push(rh);
        outer_kind.push(kind);
        side_c0_exact.push(exact_c0);
    }

    // 2. Initialize the N 6x6 point nets and weight nets.
    let mut pts: Vec<[[Point3; 6]; 6]> = vec![[[Point3::ORIGIN; 6]; 6]; n];
    let mut wts: Vec<[[f64; 6]; 6]> = vec![[[1.0; 6]; 6]; n];

    // Fill outer boundaries (u = 1 => row i = 5; v = 1 => col j = 5) and first-row weights.
    for k in 0..n {
        let rh = right_halves
            .get(k)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let lh_next = left_halves
            .get((k + 1) % n)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let ok_k = outer_kind.get(k);
        let ok_next = outer_kind.get((k + 1) % n);

        let pnet = pts
            .get_mut(k)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let wnet = wts
            .get_mut(k)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;

        // Row i = 5 (u = 1, v: 0 -> 1): M_k -> V_k = right_halves[k]
        for ((p_slot, w_slot), &h) in pnet[5].iter_mut().zip(&mut wnet[5]).zip(rh) {
            let (pt, w) = hom_to_pw(h);
            *p_slot = pt;
            *w_slot = w;
        }
        // Col j = 5 (v = 1, u: 0 -> 1): M_{k+1} -> V_k = reversed left_halves[k + 1]
        for ((p_row, w_row), &h) in pnet
            .iter_mut()
            .zip(wnet.iter_mut())
            .zip(lh_next.iter().rev())
        {
            let (pt, w) = hom_to_pw(h);
            p_row[5] = pt;
            w_row[5] = w;
        }
        wnet[5][5] = 1.0;

        // Match interior weights of row 4 / col 4 to outer weights on Cylinder and NormalField
        // sides without ever overwriting the adjacent outer boundary weights `wnet[4][5]` or
        // `wnet[5][4]`.
        let match_k = matches!(
            ok_k,
            Some(OuterConstraint::Cylinder { .. } | OuterConstraint::NormalField { .. })
        );
        let match_next = matches!(
            ok_next,
            Some(OuterConstraint::Cylinder { .. } | OuterConstraint::NormalField { .. })
        );
        if match_k {
            let row5 = wnet[5];
            for (dst, &src) in wnet[4].iter_mut().take(5).zip(&row5) {
                *dst = src;
            }
        }
        if match_next {
            for w_row in wnet.iter_mut().take(5) {
                w_row[4] = w_row[5];
            }
        }
        if match_k && match_next {
            wnet[4][4] = 0.5 * (wnet[5][4] + wnet[4][5]);
        }
    }

    // 3. Solve all interior and first-interior-row control points via the 2-stage exact-G1
    //    thin-plate + same-sign convexity-QP solver (in shifted, normalized coordinates).
    let solved = solve_control_nets(input, &outer_kind, &wts, &pts, budget, stop)?;

    // 4. Construct the N rational single-span Bézier NurbsSurface<3> patches.
    let mut surfaces = Vec::with_capacity(n);
    for (k, hnet) in solved.world_nets.iter().enumerate() {
        stop.check()?;
        budget.charge(1)?;
        let mut knots_u = Vec::with_capacity(2 * (hnet.p + 1));
        knots_u.resize(hnet.p + 1, 0.0);
        knots_u.resize(2 * (hnet.p + 1), 1.0);
        let mut knots_v = Vec::with_capacity(2 * (hnet.q + 1));
        knots_v.resize(hnet.q + 1, 0.0);
        knots_v.resize(2 * (hnet.q + 1), 1.0);
        let ku = KnotVector::new(hnet.p, knots_u)
            .map_err(|_| GeneralHoleError::DegenerateBoundary { side: k })?;
        let kv = KnotVector::new(hnet.q, knots_v)
            .map_err(|_| GeneralHoleError::DegenerateBoundary { side: k })?;
        let rows = hnet.p + 1;
        let cols = hnet.q + 1;
        let mut weighted_vec = Vec::with_capacity(rows * cols);
        let mut weight_vec = Vec::with_capacity(rows * cols);
        for &[wx, wy, wz, w] in &hnet.pts {
            weighted_vec.push([wx, wy, wz]);
            weight_vec.push(w);
        }
        let weighted_net = Net::new(rows, cols, weighted_vec)?;
        let weight_net = Net::new(rows, cols, weight_vec)?;
        surfaces.push(NurbsSurface::from_homogeneous(
            ku,
            kv,
            weighted_net,
            weight_net,
        )?);
    }

    // 5. Assemble the topological B-rep sheet.
    assemble_sheet(
        surfaces,
        side_c0_exact,
        solved.local_nets,
        solved.local_origin,
        solved.world_shift_err,
        doc,
        budget,
        stop,
    )
}

/// Converts a single [`HoleSide`] into its left (`V_{k-1} \to M_k`) and right (`M_k \to V_k`)
/// degree-5 rational Bézier halves, together with `exact_c0 == true` iff the conversion is an
/// exact algebraic representation of `side.curve` (`false` when fitted via quintic Hermite).
fn side_degree5_halves(
    side: &HoleSide,
    idx: usize,
) -> Result<([Hom4; 6], [Hom4; 6], bool), GeneralHoleError> {
    let t0 = side.over.min();
    let t1 = side.over.max();
    let tm = side.over.mid();
    let p = side.curve.point(t0);
    let m = side.curve.point(tm);
    let q = side.curve.point(t1);

    let (q_left, q_right): ([Hom4; 3], [Hom4; 3]) = match &side.curve {
        Curve::Circle(circ) => {
            let centre = circ.frame().origin();
            let left = arc_half_bezier(centre, p, m)
                .ok_or(GeneralHoleError::DegenerateBoundary { side: idx })?;
            let right = arc_half_bezier(centre, m, q)
                .ok_or(GeneralHoleError::DegenerateBoundary { side: idx })?;
            // Multiply both homogeneous halves by g(t) = (1-t)^2 + 2(2 - w)t(1-t) + t^2 >= 1
            // (exact same 3D circular arc!) so the resulting degree-5 weights satisfy
            // w_0 = w_1 = w_4 = w_5 = 1.0 identically, giving exact degree-5 G1 across every spoke!
            return Ok((
                elevate_arc_2_to_5_unit_ends(left),
                elevate_arc_2_to_5_unit_ends(right),
                true,
            ));
        }
        Curve::Parabola(_) => {
            let dt = t1 - t0;
            let j0 = side.curve.jet::<1>(t0, Approach::Above);
            let x = p + j0.d[0] * (0.5 * dt);
            let left = [
                [p.x, p.y, p.z, 1.0],
                [0.5 * (p.x + x.x), 0.5 * (p.y + x.y), 0.5 * (p.z + x.z), 1.0],
                [m.x, m.y, m.z, 1.0],
            ];
            let right = [
                [m.x, m.y, m.z, 1.0],
                [0.5 * (x.x + q.x), 0.5 * (x.y + q.y), 0.5 * (x.z + q.z), 1.0],
                [q.x, q.y, q.z, 1.0],
            ];
            (left, right)
        }
        Curve::Line(_) => {
            let left = [
                [p.x, p.y, p.z, 1.0],
                [0.5 * (p.x + m.x), 0.5 * (p.y + m.y), 0.5 * (p.z + m.z), 1.0],
                [m.x, m.y, m.z, 1.0],
            ];
            let right = [
                [m.x, m.y, m.z, 1.0],
                [0.5 * (m.x + q.x), 0.5 * (m.y + q.y), 0.5 * (m.z + q.z), 1.0],
                [q.x, q.y, q.z, 1.0],
            ];
            (left, right)
        }
        Curve::Nurbs(nc) => {
            if let Some((lh, rh)) = exact_nurbs_degree5_halves(nc, t0, t1) {
                return Ok((lh, rh, true));
            }
            let (lh, rh) = quintic_hermite_halves(&side.curve, t0, tm, t1);
            return Ok((lh, rh, false));
        }
        _ => {
            let (lh, rh) = quintic_hermite_halves(&side.curve, t0, tm, t1);
            return Ok((lh, rh, false));
        }
    };

    Ok((elevate_2_to_5(q_left), elevate_2_to_5(q_right), true))
}

/// Exact `C^2` quintic Hermite halves over `[t0, tm]` and `[tm, t1]` for general curves
/// (degree > 5 or multi-span NURBS, ellipses, procedural curves): exact on polynomials of
/// degree <= 5, `O(h^6)` on curved springs, reversal-symmetric, with unit weights everywhere.
fn quintic_hermite_halves(curve: &Curve, t0: f64, tm: f64, t1: f64) -> ([Hom4; 6], [Hom4; 6]) {
    let p = curve.point(t0);
    let m = curve.point(tm);
    let q = curve.point(t1);
    let h = 0.5 * (t1 - t0);
    let h2 = h * h;
    let j0 = curve.jet::<2>(t0, Approach::Above);
    let jml = curve.jet::<2>(tm, Approach::Below);
    let jmr = curve.jet::<2>(tm, Approach::Above);
    let j1 = curve.jet::<2>(t1, Approach::Below);
    let to_h = |pt: Point3| [pt.x, pt.y, pt.z, 1.0];
    let left = [
        to_h(p),
        to_h(p + j0.d[0] * (h / 5.0)),
        to_h(p + j0.d[0] * (2.0 * h / 5.0) + j0.d[1] * (h2 / 20.0)),
        to_h(m - jml.d[0] * (2.0 * h / 5.0) + jml.d[1] * (h2 / 20.0)),
        to_h(m - jml.d[0] * (h / 5.0)),
        to_h(m),
    ];
    let right = [
        to_h(m),
        to_h(m + jmr.d[0] * (h / 5.0)),
        to_h(m + jmr.d[0] * (2.0 * h / 5.0) + jmr.d[1] * (h2 / 20.0)),
        to_h(q - j1.d[0] * (2.0 * h / 5.0) + j1.d[1] * (h2 / 20.0)),
        to_h(q - j1.d[0] * (h / 5.0)),
        to_h(q),
    ];
    (left, right)
}

/// Exact de Casteljau subdivision of a homogeneous Bézier curve `ctrl` at `s in [0, 1]`.
fn split_hom_bezier_at(ctrl: &[Hom4], s: f64) -> (Vec<Hom4>, Vec<Hom4>) {
    let m = ctrl.len();
    let one_m = 1.0 - s;
    let mut work = ctrl.to_vec();
    let mut left = Vec::with_capacity(m);
    let mut right = vec![[0.0; 4]; m];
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
                *slot = [
                    one_m * a[0] + s * b[0],
                    one_m * a[1] + s * b[1],
                    one_m * a[2] + s * b[2],
                    one_m * a[3] + s * b[3],
                ];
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

/// Exact single-span rational Bézier (`degree <= 5`) split into degree-5 halves with unit
/// endpoint weights (`w_0 = w_5 = 1.0`), exact `C^1` match at `M_k`, exact reversal symmetry,
/// and zero geometric error against the source [`scx_nurbs::NurbsCurve`].
fn exact_nurbs_degree5_halves(
    nc: &scx_nurbs::NurbsCurve<3>,
    t0: f64,
    t1: f64,
) -> Option<([Hom4; 6], [Hom4; 6])> {
    let d = nc.degree();
    if d == 0 || d > 5 {
        return None;
    }
    let knots = nc.knots();
    if knots.len() != 2 * (d + 1) {
        return None;
    }
    let k0 = *knots.first()?;
    let k1 = *knots.last()?;
    let span = k1 - k0;
    if !(span.is_finite() && span > 0.0) {
        return None;
    }
    if !knots
        .iter()
        .take(d + 1)
        .all(|&k| (k - k0).abs() <= 1.0e-15 * span)
        || !knots
            .iter()
            .skip(d + 1)
            .all(|&k| (k - k1).abs() <= 1.0e-15 * span)
    {
        return None;
    }
    let u0 = ((t0 - k0) / span).clamp(0.0, 1.0);
    let u1 = ((t1 - k0) / span).clamp(0.0, 1.0);
    if u1 <= u0 || !u0.is_finite() || !u1.is_finite() {
        return None;
    }

    let mut ctrl: Vec<Hom4> = Vec::with_capacity(d + 1);
    if let (Some(wp), Some(ws)) = (nc.weighted_points(), nc.weights()) {
        for (&[wx, wy, wz], &w) in wp.iter().zip(ws) {
            if !(w.is_finite() && w > 0.0) {
                return None;
            }
            ctrl.push([wx, wy, wz, w]);
        }
    } else {
        for &[px, py, pz] in nc.points() {
            ctrl.push([px, py, pz, 1.0]);
        }
    }
    if ctrl.len() != d + 1 {
        return None;
    }

    // Trim to `[u0, u1]` if the side uses a sub-interval of the Bézier span.
    if u0 > 0.0 {
        let (_, r) = split_hom_bezier_at(&ctrl, u0);
        ctrl = r;
    }
    if u1 < 1.0 {
        let s_end = ((u1 - u0) / (1.0 - u0)).clamp(0.0, 1.0);
        let (l, _) = split_hom_bezier_at(&ctrl, s_end);
        ctrl = l;
    }

    // Normalize endpoints to `w_start = w_end = 1.0` via exact Möbius reparameterization
    // (preserving the exact 3D curve locus and reversal symmetry).
    let w_start = ctrl.first()?[3];
    let w_end = ctrl.last()?[3];
    if !(w_start.is_finite() && w_start > 0.0 && w_end.is_finite() && w_end > 0.0) {
        return None;
    }
    let inv_ws = 1.0 / w_start;
    for pt in &mut ctrl {
        pt[0] *= inv_ws;
        pt[1] *= inv_ws;
        pt[2] *= inv_ws;
        pt[3] *= inv_ws;
    }
    let wd = ctrl.last()?[3];
    let a = fmath::powf(wd, -1.0 / (d as f64));
    let mut ai = 1.0;
    for pt in &mut ctrl {
        pt[0] *= ai;
        pt[1] *= ai;
        pt[2] *= ai;
        pt[3] *= ai;
        ai *= a;
    }

    // Split at midpoint `0.5` and apply identical symmetric Möbius factor `b = wm^(1/d)` to both
    // halves so `w(V_{k-1}) = w(M_k) = w(V_k) = 1.0` with equal tangent speed on both sides of `M_k`.
    let (mut left, mut right) = split_hom_bezier_at(&ctrl, 0.5);
    let wm = right.first()?[3];
    if !(wm.is_finite() && wm > 0.0) {
        return None;
    }
    let inv_wm = 1.0 / wm;
    let b = fmath::powf(wm, 1.0 / (d as f64));
    let mut bi = inv_wm;
    for pt in &mut right {
        pt[0] *= bi;
        pt[1] *= bi;
        pt[2] *= bi;
        pt[3] *= bi;
        bi *= b;
    }
    let mut bi_l = inv_wm;
    for pt in left.iter_mut().rev() {
        pt[0] *= bi_l;
        pt[1] *= bi_l;
        pt[2] *= bi_l;
        pt[3] *= bi_l;
        bi_l *= b;
    }

    // Elevate both halves exactly from degree `d` to degree 5.
    let elevate_to_5 = |mut v: Vec<Hom4>| -> Option<[Hom4; 6]> {
        while v.len() < 6 {
            let new_deg = v.len();
            let deg_f = new_deg as f64;
            let mut next = Vec::with_capacity(new_deg + 1);
            for i in 0..=new_deg {
                let alpha = (i as f64) / deg_f;
                let beta = 1.0 - alpha;
                let prev = if i > 0 { *v.get(i - 1)? } else { [0.0; 4] };
                let curr = if i < new_deg { *v.get(i)? } else { [0.0; 4] };
                next.push([
                    alpha * prev[0] + beta * curr[0],
                    alpha * prev[1] + beta * curr[1],
                    alpha * prev[2] + beta * curr[2],
                    alpha * prev[3] + beta * curr[3],
                ]);
            }
            v = next;
        }
        let mut out = [[0.0; 4]; 6];
        for (dst, src) in out.iter_mut().zip(v) {
            *dst = src;
        }
        out[0][3] = 1.0;
        out[5][3] = 1.0;
        Some(out)
    };

    Some((elevate_to_5(left)?, elevate_to_5(right)?))
}

/// Normal-form rational quadratic Bézier `[1, cos(phi/2), 1]` for a circular arc `< pi`
/// about `centre` from `a` to `b`.
fn arc_half_bezier(centre: Point3, a: Point3, b: Point3) -> Option<[Hom4; 3]> {
    let va = a - centre;
    let vb = b - centre;
    let cos = va.normalized()?.as_vec().dot(vb.normalized()?.as_vec());
    if !cos.is_finite() || cos <= -1.0 {
        return None;
    }
    let w = sqrt(0.5 * (1.0 + cos));
    let mid_ctrl = centre + (va + vb) * (1.0 / (1.0 + cos));
    Some([
        [a.x, a.y, a.z, 1.0],
        [w * mid_ctrl.x, w * mid_ctrl.y, w * mid_ctrl.z, w],
        [b.x, b.y, b.z, 1.0],
    ])
}

/// Exact degree elevation from quadratic (3 points) to quintic (6 points) in homogeneous `\mathbb{R}^4`.
fn elevate_2_to_5(q: [Hom4; 3]) -> [Hom4; 6] {
    let c3 = elevate_once::<3, 4>(q);
    elevate_3_to_5(c3)
}

/// Elevates a normal-form rational quadratic circular arc `[1, w, 1]` to degree 5 by first
/// multiplying homogeneous coordinates by the strictly positive scalar polynomial
/// `g(t) = (1 - t)^2 + 2(2 - w) t(1 - t) + t^2 \ge 1` (degree 4) and then elevating `4 \to 5`.
/// Preserves the exact 3D circular arc while making `w_0 = w_1 = w_4 = w_5 = 1` identically.
fn elevate_arc_2_to_5_unit_ends(h: [Hom4; 3]) -> [Hom4; 6] {
    let w = h[1][3];
    let g1 = 2.0 - w;
    let mut c4 = [[0.0; 4]; 5];
    c4[0] = h[0];
    c4[4] = h[2];
    for c in 0..4 {
        let h0 = h[0].get(c).copied().unwrap_or(0.0);
        let h1 = h[1].get(c).copied().unwrap_or(0.0);
        let h2 = h[2].get(c).copied().unwrap_or(0.0);
        if let Some(slot) = c4[1].get_mut(c) {
            *slot = 0.5 * (h1 + g1 * h0);
        }
        if let Some(slot) = c4[2].get_mut(c) {
            *slot = (h0 + 4.0 * g1 * h1 + h2) / 6.0;
        }
        if let Some(slot) = c4[3].get_mut(c) {
            *slot = 0.5 * (g1 * h2 + h1);
        }
    }
    elevate_once::<5, 6>(c4)
}

/// Exact degree elevation from cubic (4 points) to quintic (6 points) in homogeneous `\mathbb{R}^4`.
fn elevate_3_to_5(c3: [Hom4; 4]) -> [Hom4; 6] {
    let c4 = elevate_once::<4, 5>(c3);
    elevate_once::<5, 6>(c4)
}

/// Evaluates a degree-5 homogeneous Bézier curve `h[0..6]` at `t in [0, 1]` to its 3D point.
fn eval_hom_bezier5(h: &[Hom4; 6], t: f64) -> Point3 {
    let b = bernstein_vals(5, t);
    let mut hx = 0.0;
    let mut hy = 0.0;
    let mut hz = 0.0;
    let mut hw = 0.0;
    for (pt, &bi) in h.iter().zip(&b) {
        hx += bi * pt[0];
        hy += bi * pt[1];
        hz += bi * pt[2];
        hw += bi * pt[3];
    }
    Point3::new(hx / hw, hy / hw, hz / hw)
}

/// Elevates a Bézier curve by one degree (`M` points to `N = M + 1` points).
fn elevate_once<const M: usize, const N: usize>(src: [Hom4; M]) -> [Hom4; N] {
    let mut dst = [[0.0; 4]; N];
    let deg_new = (N - 1) as f64;
    for (i, out) in dst.iter_mut().enumerate() {
        let alpha = (i as f64) / deg_new;
        let beta = 1.0 - alpha;
        let prev = if i > 0 {
            src.get(i - 1).copied().unwrap_or([0.0; 4])
        } else {
            [0.0; 4]
        };
        let curr = src.get(i).copied().unwrap_or([0.0; 4]);
        *out = [
            alpha * prev[0] + beta * curr[0],
            alpha * prev[1] + beta * curr[1],
            alpha * prev[2] + beta * curr[2],
            alpha * prev[3] + beta * curr[3],
        ];
    }
    dst
}

/// Converts a homogeneous point `[wx, wy, wz, w]` to `(Point3, w)`.
#[inline]
fn hom_to_pw(h: Hom4) -> (Point3, f64) {
    let w = h[3];
    (Point3::new(h[0] / w, h[1] / w, h[2] / w), w)
}

/// Queries the outward unit normal of `side.neighbour` at 3D point `p`, charging `budget` and
/// polling `stop`, and returning `(uv_foot, outward_unit_normal)`.
fn query_outward_normal(
    side: &HoleSide,
    p: Point3,
    near_uv: Option<Point2>,
    k: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Point2, Vec3), GeneralHoleError> {
    stop.check()?;
    budget.charge(1)?;
    let inv = side
        .neighbour
        .invert(p, near_uv, None, budget, stop)
        .map_err(|e| match e {
            SurfaceError::Exhausted(x) => GeneralHoleError::Exhausted(x),
            SurfaceError::Stopped => GeneralHoleError::Stopped,
            _ => GeneralHoleError::UnsupportedSideSurface {
                side: k,
                face: side.face,
                at: p,
            },
        })?;
    let uv = inv.foot().at;
    let n_nat = side
        .neighbour
        .normal(uv, [Approach::Above; 2])
        .ok_or(GeneralHoleError::UnsupportedSideSurface {
            side: k,
            face: side.face,
            at: p,
        })?
        .as_vec();
    Ok((uv, if side.outward_flip { -n_nat } else { n_nat }))
}

/// Single normal-field quadrature station `(param, weight, outward_unit_normal)`.
type NormalStation = (f64, f64, Vec3);

/// Sampled midpoint normal and left/right boundary-half normal stations along a `NormalField` side.
type NormalFieldSamples = (Vec3, Vec<NormalStation>, Vec<NormalStation>);

/// Queries the outward normal field of `side.neighbour` at symmetric stations along `left_half`
/// (`V_{k-1} -> M_k`, mapped to `col 5` of sector `k - 1` via `u = 1 - s`) and `right_half`
/// (`M_k -> V_k`, mapped to `row 5` of sector `k` via `v`).
fn sample_normal_field(
    side: &HoleSide,
    k: usize,
    left_half: &[Hom4; 6],
    right_half: &[Hom4; 6],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NormalFieldSamples, GeneralHoleError> {
    let mid_pt = hom_to_pw(right_half[0]).0;
    let (mid_uv, mid_normal) = query_outward_normal(side, mid_pt, None, k, budget, stop)?;

    let mut right_stations = Vec::with_capacity(NORMAL_FIELD_STATIONS.len());
    let mut near = Some(mid_uv);
    for &(v, w_q) in &NORMAL_FIELD_STATIONS {
        let p = eval_hom_bezier5(right_half, v);
        let (uv, n_out) = query_outward_normal(side, p, near, k, budget, stop)?;
        near = Some(uv);
        right_stations.push((v, w_q, n_out));
    }

    let mut left_stations = Vec::with_capacity(NORMAL_FIELD_STATIONS.len());
    let mut near_l = Some(mid_uv);
    for &(u, w_q) in &NORMAL_FIELD_STATIONS {
        // Sector `prev` col 5 runs M_k (u = 0) -> V_{k-1} (u = 1), which is `left_half` at `1 - u`.
        let p = eval_hom_bezier5(left_half, 1.0 - u);
        let (uv, n_out) = query_outward_normal(side, p, near_l, k, budget, stop)?;
        near_l = Some(uv);
        left_stations.push((u, w_q, n_out));
    }

    Ok((mid_normal, left_stations, right_stations))
}

/// Classifies the outer tangency constraint for side `k` across ALL [`Surface`] variants without
/// ever converting a NURBS surface back into an analytic plane:
///
/// - `G0` sides use [`OuterConstraint::Free`].
/// - Analytic [`Surface::Plane`] and [`Surface::Nurbs`] sides whose constant normal along the side
///   was already Bernstein-certified by [`crate::setback::flat_on`] (`side.proved_normal`) use
///   [`OuterConstraint::Plane`].
/// - Ruling-aligned circular fillet cylinders (`RibbonMode::Linear`) use
///   [`OuterConstraint::Cylinder`].
/// - Every other [`Surface`] (curved cylinder, cone, sphere, torus, flat or curved NURBS,
///   procedural) is handled natively via [`OuterConstraint::NormalField`], querying the surface's
///   own outward normal field directly along both boundary halves.
fn classify_outer_constraint(
    side: &HoleSide,
    eval: &HoleEvaluator,
    k: usize,
    left_half: &[Hom4; 6],
    right_half: &[Hom4; 6],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<OuterConstraint, GeneralHoleError> {
    if side.order == SideOrder::G0 {
        return Ok(OuterConstraint::Free);
    }
    match &side.neighbour {
        Surface::Plane(pl) => {
            let n = pl.frame().z().as_vec();
            Ok(OuterConstraint::Plane {
                point: pl.frame().origin(),
                normal: if side.outward_flip { -n } else { n },
            })
        }
        Surface::Nurbs(_) if side.proved_normal.is_some() => {
            let n_nat = side
                .proved_normal
                .and_then(Vec3::normalized)
                .ok_or(GeneralHoleError::DegenerateBoundary { side: k })?
                .as_vec();
            Ok(OuterConstraint::Plane {
                point: hom_to_pw(right_half[0]).0,
                normal: if side.outward_flip { -n_nat } else { n_nat },
            })
        }
        Surface::Cylinder(cyl)
            if eval
                .sides()
                .get(k)
                .is_some_and(|s| matches!(s.mode, RibbonMode::Linear)) =>
        {
            let raw_axis = cyl.frame().z().as_vec();
            let s1 = eval.eval_sector(k, 1.0, 0.0);
            let axis = if (-s1.pu).dot(raw_axis) >= 0.0 {
                raw_axis
            } else {
                -raw_axis
            };
            Ok(OuterConstraint::Cylinder { axis })
        }
        Surface::Nurbs(ns) => {
            let mid_pt = hom_to_pw(right_half[0]).0;
            let (_, mid_normal) = query_outward_normal(side, mid_pt, None, k, budget, stop)?;
            if nurbs_net_constant_normal(ns, mid_pt, mid_normal) {
                Ok(OuterConstraint::Plane {
                    point: mid_pt,
                    normal: mid_normal,
                })
            } else {
                let (_, left_stations, right_stations) =
                    sample_normal_field(side, k, left_half, right_half, budget, stop)?;
                Ok(OuterConstraint::NormalField {
                    mid_normal,
                    left_stations,
                    right_stations,
                })
            }
        }
        _ => {
            let (mid_normal, left_stations, right_stations) =
                sample_normal_field(side, k, left_half, right_half, budget, stop)?;
            Ok(OuterConstraint::NormalField {
                mid_normal,
                left_stations,
                right_stations,
            })
        }
    }
}

/// Convex-hull proof that a rational [`NurbsSurface<3>`]'s normal stays identically parallel to
/// `ref_normal` across its entire domain (not point samples, and without constructing an analytic
/// plane): because every point on a rational NURBS surface with positive weights is a convex
/// combination of its control points, every control point lying within `1e-12 * max(scale, 1)` of
/// `(ref_pt, ref_normal)` proves `(S(u, v) - ref_pt) . ref_normal == 0` and
/// `S_u . ref_normal == S_v . ref_normal == 0` everywhere on the surface.
fn nurbs_net_constant_normal(net: &NurbsSurface<3>, ref_pt: Point3, ref_normal: Vec3) -> bool {
    let pts = net.points();
    let (nu, nv) = (pts.nrows(), pts.ncols());
    if nu == 0 || nv == 0 {
        return false;
    }
    let mut scale = 1.0_f64;
    let mut max_dev = 0.0_f64;
    if let (Some(wp), Some(ws)) = (net.weighted_points(), net.weights()) {
        for i in 0..nu {
            for j in 0..nv {
                let (Some(&[wx, wy, wz]), Some(&w)) = (wp.get(i, j), ws.get(i, j)) else {
                    return false;
                };
                if !(w.is_finite() && w > 0.0) {
                    return false;
                }
                let p = Point3::new(wx / w, wy / w, wz / w);
                let d = p - ref_pt;
                scale = scale.max(d.length());
                max_dev = max_dev.max(d.dot(ref_normal).abs());
            }
        }
    } else {
        for i in 0..nu {
            for j in 0..nv {
                let Some(&[px, py, pz]) = pts.get(i, j) else {
                    return false;
                };
                let d = Point3::new(px, py, pz) - ref_pt;
                scale = scale.max(d.length());
                max_dev = max_dev.max(d.dot(ref_normal).abs());
            }
        }
    }
    max_dev.is_finite() && max_dev <= 1.0e-12 * scale
}

/// Sparse affine 3D control point `base + sum_i coeff_i * x_{var_i}`.
#[derive(Clone, Default)]
struct AffinePt {
    base: Vec3,
    terms: Vec<(usize, Vec3)>,
}

impl AffinePt {
    fn constant(base: Vec3) -> Self {
        Self {
            base,
            terms: Vec::new(),
        }
    }

    fn add_term(&mut self, var: usize, coeff: Vec3) {
        if coeff.dot(coeff) == 0.0 {
            return;
        }
        if let Some((_, existing)) = self.terms.iter_mut().find(|(v, _)| *v == var) {
            *existing += coeff;
        } else {
            self.terms.push((var, coeff));
        }
    }

    fn add_scaled(&mut self, other: &Self, s: f64) {
        if s == 0.0 {
            return;
        }
        self.base += other.base * s;
        for &(var, c) in &other.terms {
            self.add_term(var, c * s);
        }
    }

    fn eval(&self, x: &[f64]) -> Vec3 {
        let mut p = self.base;
        for &(var, c) in &self.terms {
            if let Some(&xv) = x.get(var) {
                p += c * xv;
            }
        }
        p
    }
}

/// Sparse linear combination of scalar height unknowns `sum_i coeff_i * dz_{var_i}`.
#[derive(Clone, Default)]
struct LinScalar {
    terms: Vec<(usize, f64)>,
}

impl LinScalar {
    fn single(var: usize, coeff: f64) -> Self {
        Self {
            terms: vec![(var, coeff)],
        }
    }

    fn add_term(&mut self, var: usize, coeff: f64) {
        if coeff == 0.0 {
            return;
        }
        if let Some((_, existing)) = self.terms.iter_mut().find(|(v, _)| *v == var) {
            *existing += coeff;
        } else {
            self.terms.push((var, coeff));
        }
    }

    fn add_scaled(&mut self, other: &Self, s: f64) {
        if s == 0.0 {
            return;
        }
        for &(var, c) in &other.terms {
            self.add_term(var, c * s);
        }
    }
}

/// Allocates one free scalar variable index.
fn alloc_scalar(n_vars: &mut usize) -> usize {
    let idx = *n_vars;
    *n_vars += 1;
    idx
}

/// Allocates a free 3D point offset around `base` (3 consecutive scalar variables).
fn alloc_pt3(n_vars: &mut usize, base: Vec3) -> AffinePt {
    let vx = alloc_scalar(n_vars);
    let vy = alloc_scalar(n_vars);
    let vz = alloc_scalar(n_vars);
    AffinePt {
        base,
        terms: vec![(vx, Vec3::X), (vy, Vec3::Y), (vz, Vec3::Z)],
    }
}

/// Allocates a free 2D in-plane offset around `base` along orthonormal `(e1, e2)`.
fn alloc_pt2(n_vars: &mut usize, base: Vec3, e1: Vec3, e2: Vec3) -> AffinePt {
    let v1 = alloc_scalar(n_vars);
    let v2 = alloc_scalar(n_vars);
    AffinePt {
        base,
        terms: vec![(v1, e1), (v2, e2)],
    }
}

/// Builds an orthonormal in-plane basis `(e1, e2)` perpendicular to unit `normal`.
fn plane_basis(normal: Vec3) -> (Vec3, Vec3) {
    let hint = if normal.x.abs() <= normal.y.abs() && normal.x.abs() <= normal.z.abs() {
        Vec3::X
    } else if normal.y.abs() <= normal.z.abs() {
        Vec3::Y
    } else {
        Vec3::Z
    };
    let e1 = (hint - normal * hint.dot(normal))
        .normalized()
        .map_or(Vec3::X, UnitVec3::as_vec);
    let e2 = normal.cross(e1);
    (e1, e2)
}

/// Degree used for Stage 2 same-sign convex height optimization (elevated exactly from Stage 1's
/// degree-`(5, 5)` rational solution so four interior rings decouple high radius ratios).
const STAGE2_DEG: usize = 7;

/// Exact univariate Bernstein inner-product matrix `B_{ij} = \int_0^1 B^p_i(t) B^p_j(t) dt`
/// (`m = p + 1` rows and columns, stored row-major).
fn bernstein_gram_dyn(m: usize) -> Vec<f64> {
    let p = m.saturating_sub(1);
    let denom_scale = (2 * p + 1) as f64;
    let mut g = vec![0.0_f64; m * m];
    for i in 0..m {
        let ci = binomial(p, i);
        for j in 0..m {
            let cj = binomial(p, j);
            if let Some(slot) = g.get_mut(i * m + j) {
                *slot = (ci * cj) / (denom_scale * binomial(2 * p, i + j));
            }
        }
    }
    g
}

/// Exact `(deg + 1)^2 x (deg + 1)^2` isotropic thin-plate + membrane energy matrix (row-major)
/// on a degree-`(deg, deg)` Bézier sector net (`deg >= 2`).
fn bezier_energy_matrix(deg: usize, bend_weight: f64, mem_weight: f64) -> Vec<f64> {
    let m = deg + 1;
    let m1 = deg;
    let m2 = deg.saturating_sub(1);
    let g0 = bernstein_gram_dyn(m);
    let b1 = bernstein_gram_dyn(m1);
    let b2 = bernstein_gram_dyn(m2);

    // First derivative operator D1 (m x m1): (B^d_i)' = d (B^{d-1}_{i-1} - B^{d-1}_i).
    let d_f = deg as f64;
    let mut d1 = vec![0.0_f64; m * m1];
    for i in 0..m {
        if i > 0
            && let Some(slot) = d1.get_mut(i * m1 + (i - 1))
        {
            *slot += d_f;
        }
        if i < m1
            && let Some(slot) = d1.get_mut(i * m1 + i)
        {
            *slot -= d_f;
        }
    }
    let mut g1 = vec![0.0_f64; m * m];
    for i in 0..m {
        for j in 0..m {
            let mut sum = 0.0;
            for a in 0..m1 {
                let dia = d1.get(i * m1 + a).copied().unwrap_or(0.0);
                if dia == 0.0 {
                    continue;
                }
                for b in 0..m1 {
                    let djb = d1.get(j * m1 + b).copied().unwrap_or(0.0);
                    let bab = b1.get(a * m1 + b).copied().unwrap_or(0.0);
                    sum += dia * bab * djb;
                }
            }
            if let Some(slot) = g1.get_mut(i * m + j) {
                *slot = sum;
            }
        }
    }

    // Second derivative operator D2 (m x m2):
    // (B^d_i)'' = d (d - 1) (B^{d-2}_{i-2} - 2 B^{d-2}_{i-1} + B^{d-2}_i).
    let d2_f = (deg * deg.saturating_sub(1)) as f64;
    let mut d2 = vec![0.0_f64; m * m2];
    for i in 0..m {
        if i >= 2
            && i - 2 < m2
            && let Some(slot) = d2.get_mut(i * m2 + (i - 2))
        {
            *slot += d2_f;
        }
        if i >= 1
            && i - 1 < m2
            && let Some(slot) = d2.get_mut(i * m2 + (i - 1))
        {
            *slot -= 2.0 * d2_f;
        }
        if i < m2
            && let Some(slot) = d2.get_mut(i * m2 + i)
        {
            *slot += d2_f;
        }
    }
    let mut g2 = vec![0.0_f64; m * m];
    for i in 0..m {
        for j in 0..m {
            let mut sum = 0.0;
            for a in 0..m2 {
                let dia = d2.get(i * m2 + a).copied().unwrap_or(0.0);
                if dia == 0.0 {
                    continue;
                }
                for b in 0..m2 {
                    let djb = d2.get(j * m2 + b).copied().unwrap_or(0.0);
                    let bab = b2.get(a * m2 + b).copied().unwrap_or(0.0);
                    sum += dia * bab * djb;
                }
            }
            if let Some(slot) = g2.get_mut(i * m + j) {
                *slot = sum;
            }
        }
    }

    let n_cp = m * m;
    let mut e = vec![0.0_f64; n_cp * n_cp];
    for i in 0..m {
        for j in 0..m {
            let a = i * m + j;
            for ii in 0..m {
                let g0_i = g0.get(i * m + ii).copied().unwrap_or(0.0);
                let g1_i = g1.get(i * m + ii).copied().unwrap_or(0.0);
                let g2_i = g2.get(i * m + ii).copied().unwrap_or(0.0);
                for jj in 0..m {
                    let b = ii * m + jj;
                    let g0_j = g0.get(j * m + jj).copied().unwrap_or(0.0);
                    let g1_j = g1.get(j * m + jj).copied().unwrap_or(0.0);
                    let g2_j = g2.get(j * m + jj).copied().unwrap_or(0.0);
                    let val = bend_weight * (g2_i * g0_j + 2.0 * g1_i * g1_j + g0_i * g2_j)
                        + mem_weight * (g1_i * g0_j + g0_i * g1_j);
                    if let Some(slot) = e.get_mut(a * n_cp + b) {
                        *slot = val;
                    }
                }
            }
        }
    }
    e
}

/// Raises a univariate homogeneous Bézier curve of degree `d` to degree `d + 1` identically.
fn elevate_hom_curve_once(pts: &[Hom4]) -> Vec<Hom4> {
    let d = pts.len().saturating_sub(1);
    if d == 0 {
        return pts.to_vec();
    }
    let inv = 1.0 / ((d + 1) as f64);
    let mut out = Vec::with_capacity(d + 2);
    if let Some(&first) = pts.first() {
        out.push(first);
    }
    for i in 1..=d {
        let a = (i as f64) * inv;
        let b = 1.0 - a;
        let prev = pts.get(i - 1).copied().unwrap_or([0.0; 4]);
        let curr = pts.get(i).copied().unwrap_or([0.0; 4]);
        out.push([
            a * prev[0] + b * curr[0],
            a * prev[1] + b * curr[1],
            a * prev[2] + b * curr[2],
            a * prev[3] + b * curr[3],
        ]);
    }
    if let Some(&last) = pts.last() {
        out.push(last);
    }
    out
}

/// Raises a rational homogeneous Bézier [`HomNet`] from degree `(p, q)` to `(p + 1, q + 1)`
/// identically (exact same rational surface, exact outer boundaries, exact `w = 1` spoke bands).
fn elevate_hom_net_once(net: &HomNet) -> HomNet {
    let rows = net.p + 1;
    let cols = net.q + 1;
    let new_rows = rows + 1;
    let new_cols = cols + 1;

    // 1. Elevate along `u` (each column independently).
    let mut u_elev = vec![[0.0_f64; 4]; new_rows * cols];
    let mut col_buf = Vec::with_capacity(rows);
    for j in 0..cols {
        col_buf.clear();
        for i in 0..rows {
            col_buf.push(net.pts.get(i * cols + j).copied().unwrap_or([0.0; 4]));
        }
        let raised = elevate_hom_curve_once(&col_buf);
        for (i, &h) in raised.iter().enumerate() {
            if let Some(slot) = u_elev.get_mut(i * cols + j) {
                *slot = h;
            }
        }
    }

    // 2. Elevate along `v` (each row independently).
    let mut out = Vec::with_capacity(new_rows * new_cols);
    for i in 0..new_rows {
        let start = i * cols;
        if let Some(row) = u_elev.get(start..start + cols) {
            out.extend_from_slice(&elevate_hom_curve_once(row));
        }
    }

    HomNet {
        p: net.p + 1,
        q: net.q + 1,
        pts: out,
    }
}

/// Output of [`solve_control_nets`]: both the world-space nets stitched into the B-rep and the
/// pre-shift corner-local normalized nets together with a certified interval bound on the
/// displacement introduced by shifting back to world coordinates.
struct SolvedNets {
    world_nets: Vec<HomNet>,
    local_nets: Vec<HomNet>,
    local_origin: Point3,
    world_shift_err: f64,
}

/// Solves all interior and first-interior-row control points of the `N` rational sector nets in
/// shifted, normalized coordinates and returns both the final world-space homogeneous [`HomNet`]s
/// and the full-precision pre-shift corner-local nets:
/// - **Stage 1 (degree `(5, 5)`):** global exact-`G^1` 3D thin-plate + light membrane energy QP
///   (`dual_qp_until`), subject to positive cylinder steps and supporting face/cylinder half-spaces on
///   same-sign corners.
/// - **Stage 2 (same-sign corners only, elevated to degree `(7, 7)`):** raises the exact Stage 1
///   rational nets identically to degree `(7, 7)`, freezes Stage 1's transverse `(X, Y)`
///   parameterization and outer rows `6..=7`, and solves a strictly convex height QP
///   ([`PointConvexRows`] + [`dual_qp_until`] with deterministic Bernstein SIP refinement) so every
///   sector bends strictly one way.
#[allow(clippy::too_many_lines)]
fn solve_control_nets(
    input: &GeneralHoleInput,
    outer_kind: &[OuterConstraint],
    wts: &[[[f64; 6]; 6]],
    pts: &[[[Point3; 6]; 6]],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SolvedNets, GeneralHoleError> {
    let n = pts.len();
    stop.check()?;
    budget.charge(n as u64)?;

    // 1. Shift by the mean of boundary midpoints and scale by max boundary radius for exact
    //    translation and scale invariance.
    let mut mid_sum = Vec3::ZERO;
    for pnet in pts {
        mid_sum += pnet[5][0].to_vec();
    }
    let origin = Point3::ORIGIN + mid_sum * (1.0 / (n.max(1) as f64));

    let mut outer_pts_norm = Vec::with_capacity(n * 11);
    let mut scale = 0.0_f64;
    for pnet in pts {
        for &p in &pnet[5] {
            scale = scale.max((p - origin).length());
        }
        for row in pnet.iter().take(5) {
            scale = scale.max((row[5] - origin).length());
        }
    }
    if !(scale.is_finite() && scale > 1.0e-12) {
        scale = 1.0;
    }
    let inv_scale = 1.0 / scale;

    // Save exact unshifted homogeneous outer boundaries so outer C0 stays machine-exact after
    // unscaling (and under exact degree elevation in Stage 2).
    let mut orig_row5_hom: Vec<[Hom4; 6]> = Vec::with_capacity(n);
    let mut orig_col5_hom: Vec<[Hom4; 6]> = Vec::with_capacity(n);
    let mut norm_row5: Vec<[Vec3; 6]> = Vec::with_capacity(n);
    let mut norm_col5: Vec<[Vec3; 6]> = Vec::with_capacity(n);
    for (pnet, wnet) in pts.iter().zip(wts) {
        let mut r5_h = [[0.0; 4]; 6];
        for ((dst, &p), &w) in r5_h.iter_mut().zip(&pnet[5]).zip(&wnet[5]) {
            *dst = [p.x * w, p.y * w, p.z * w, w];
        }
        let mut c5_h = [[0.0; 4]; 6];
        for ((dst, prow), wrow) in c5_h.iter_mut().zip(pnet).zip(wnet) {
            let p = prow[5];
            let w = wrow[5];
            *dst = [p.x * w, p.y * w, p.z * w, w];
        }
        orig_row5_hom.push(r5_h);
        orig_col5_hom.push(c5_h);

        let c5 = [
            pnet[0][5], pnet[1][5], pnet[2][5], pnet[3][5], pnet[4][5], pnet[5][5],
        ];
        let nr5 = pnet[5].map(|p| (p - origin) * inv_scale);
        let nc5 = c5.map(|p| (p - origin) * inv_scale);
        for v in nr5 {
            outer_pts_norm.push(v);
        }
        for v in nc5.iter().take(5) {
            outer_pts_norm.push(*v);
        }
        norm_row5.push(nr5);
        norm_col5.push(nc5);
    }

    // Snap normalized outer boundary points on Plane sides onto their exact plane in
    // corner-local coordinates so world-origin rounding (e.g. ~5e-12 mm at 27 m) never
    // introduces spurious out-of-plane curvature noise into `local_nets`. Step 6 restores
    // exact unshifted `orig_row5_hom`/`orig_col5_hom` on `world_nets` and bounds the
    // resulting displacement rigorously in `world_shift_err`.
    let plane_of = |side_k: usize| -> Option<(Vec3, Vec3)> {
        if let Some(OuterConstraint::Plane { point, normal }) = outer_kind.get(side_k) {
            let n_u = normal.normalized()?.as_vec();
            let qn = (*point - origin) * inv_scale;
            Some((qn, n_u))
        } else {
            None
        }
    };
    let snap_to_plane = |p: &mut Vec3, qn: Vec3, n_u: Vec3| {
        let off = (*p - qn).dot(n_u);
        if off.is_finite() && off.abs() <= 1.0e-9 {
            *p -= n_u * off;
        }
    };
    for k in 0..n {
        let prev = (k + n - 1) % n;
        if let Some((qn, n_u)) = plane_of(k) {
            if let Some(r5) = norm_row5.get_mut(k) {
                for p in r5.iter_mut().take(5) {
                    snap_to_plane(p, qn, n_u);
                }
            }
            if let Some(c5) = norm_col5.get_mut(prev) {
                for p in c5.iter_mut().take(5) {
                    snap_to_plane(p, qn, n_u);
                }
            }
        }
    }
    for k in 0..n {
        let next = (k + 1) % n;
        let Some(mut v) = norm_row5.get(k).map(|r| r[5]) else {
            continue;
        };
        match (plane_of(k), plane_of(next)) {
            (Some((q1, n1)), Some((q2, n2))) => {
                let d1 = (q1 - v).dot(n1);
                let d2 = (q2 - v).dot(n2);
                let dot12 = n1.dot(n2);
                let det = 1.0 - dot12 * dot12;
                if det > 1.0e-12 {
                    let a1 = (d1 - dot12 * d2) / det;
                    let a2 = (d2 - dot12 * d1) / det;
                    let delta = n1 * a1 + n2 * a2;
                    if delta.length() <= 1.0e-9 {
                        v += delta;
                    }
                } else {
                    snap_to_plane(&mut v, q1, n1);
                }
            }
            (Some((q1, n1)), None) => snap_to_plane(&mut v, q1, n1),
            (None, Some((q2, n2))) => snap_to_plane(&mut v, q2, n2),
            (None, None) => {}
        }
        if let Some(r5) = norm_row5.get_mut(k) {
            r5[5] = v;
        }
        if let Some(c5) = norm_col5.get_mut(k) {
            c5[5] = v;
        }
    }
    outer_pts_norm.clear();
    for (r5, c5) in norm_row5.iter().zip(&norm_col5) {
        for &v in r5 {
            outer_pts_norm.push(v);
        }
        for &v in c5.iter().take(5) {
            outer_pts_norm.push(v);
        }
    }

    // 2. Build exact linear G1 control-net parameterization for Stage 1.
    let mut n_vars = 0usize;
    let mut cyl_lbs: Vec<(usize, f64)> = Vec::new();
    let c_n = 2.0 * fmath::cos(2.0 * PI / (n as f64));

    let mut nets: Vec<[[AffinePt; 6]; 6]> =
        vec![core::array::from_fn(|_| core::array::from_fn(|_| AffinePt::default())); n];

    // Fixed outer boundaries (row 5 and col 5).
    for k in 0..n {
        let (Some(nr5), Some(nc5), Some(net)) =
            (norm_row5.get(k), norm_col5.get(k), nets.get_mut(k))
        else {
            return Err(GeneralHoleError::TooFewSides { count: n });
        };
        for (dst, &v) in net[5].iter_mut().zip(nr5) {
            *dst = AffinePt::constant(v);
        }
        for (row, &v) in net.iter_mut().zip(nc5) {
            row[5] = AffinePt::constant(v);
        }
    }

    // Centre P_0 and tangent frame (u_0, v_0) => S^{(k)}_1 = P_0 + cos(theta_k) u_0 + sin(theta_k) v_0.
    let p0 = alloc_pt3(&mut n_vars, Vec3::ZERO);
    let u0 = alloc_pt3(&mut n_vars, Vec3::ZERO);
    let v0 = alloc_pt3(&mut n_vars, Vec3::ZERO);

    let mut s1 = Vec::with_capacity(n);
    for k in 0..n {
        let theta = 2.0 * PI * (k as f64) / (n as f64);
        let (st, ct) = fmath::sin_cos(theta);
        let mut pt = p0.clone();
        pt.add_scaled(&u0, ct);
        pt.add_scaled(&v0, st);
        s1.push(pt);
    }

    // Spokes S^{(k)}_2 (satisfying even-N alternating sum compatibility identically) and S^{(k)}_3.
    let mut s2 = Vec::with_capacity(n);
    if n.is_multiple_of(2) {
        for _ in 0..(n - 1) {
            s2.push(alloc_pt3(&mut n_vars, Vec3::ZERO));
        }
        let mut last = AffinePt::default();
        for (k, sk) in s2.iter().enumerate() {
            let sign = if k.is_multiple_of(2) { 1.0 } else { -1.0 };
            last.add_scaled(sk, sign);
        }
        s2.push(last);
    } else {
        for _ in 0..n {
            s2.push(alloc_pt3(&mut n_vars, Vec3::ZERO));
        }
    }
    let mut s3 = Vec::with_capacity(n);
    for _ in 0..n {
        s3.push(alloc_pt3(&mut n_vars, Vec3::ZERO));
    }

    // Outer G1 first interior rows (S^{(k)}_4 and side-interior points of row 4 / col 4).
    let mut s4 = Vec::with_capacity(n);
    let mut side_chords = Vec::with_capacity(n);
    for k in 0..n {
        let prev = (k + n - 1) % n;
        let mk = norm_row5.get(k).map_or(Vec3::ZERO, |r| r[0]);
        let vk = norm_row5.get(k).map_or(Vec3::ZERO, |r| r[5]);
        let vk_prev = norm_col5.get(prev).map_or(Vec3::ZERO, |c| c[5]);
        let chord = ((vk - mk).length() + (mk - vk_prev).length()).max(0.05);
        side_chords.push(chord);
        let lam_min = 0.015 * chord;

        let kind = outer_kind.get(k);
        let nu5 = wts.get(k).map_or(1.0, |w| w[5][1]);

        match kind {
            Some(OuterConstraint::Cylinder { axis }) => {
                let axis = *axis;
                let lam0 = alloc_scalar(&mut n_vars);
                cyl_lbs.push((lam0, lam_min));
                let mut sp4 = AffinePt::constant(mk);
                sp4.add_term(lam0, axis);
                s4.push(sp4);

                let lam1_coeff = 1.0 - c_n / (10.0 * nu5);
                if let Some(net_k) = nets.get_mut(k) {
                    let mut p41 = AffinePt::constant(net_k[5][1].base);
                    p41.add_term(lam0, axis * lam1_coeff);
                    net_k[4][1] = p41;
                    let lv2 = alloc_scalar(&mut n_vars);
                    cyl_lbs.push((lv2, lam_min));
                    let mut p42 = AffinePt::constant(net_k[5][2].base);
                    p42.add_term(lv2, axis);
                    net_k[4][2] = p42;
                    let lv3 = alloc_scalar(&mut n_vars);
                    cyl_lbs.push((lv3, lam_min));
                    let mut p43 = AffinePt::constant(net_k[5][3].base);
                    p43.add_term(lv3, axis);
                    net_k[4][3] = p43;
                }
                if let Some(net_prev) = nets.get_mut(prev) {
                    let mut p14 = AffinePt::constant(net_prev[1][5].base);
                    p14.add_term(lam0, axis * lam1_coeff);
                    net_prev[1][4] = p14;
                    for row in net_prev.iter_mut().skip(2).take(2) {
                        let lv = alloc_scalar(&mut n_vars);
                        cyl_lbs.push((lv, lam_min));
                        let mut pi4 = AffinePt::constant(row[5].base);
                        pi4.add_term(lv, axis);
                        row[4] = pi4;
                    }
                }
            }
            Some(OuterConstraint::Plane { normal, .. }) => {
                let (e1, e2) = plane_basis(*normal);
                let sp4 = alloc_pt2(&mut n_vars, mk, e1, e2);
                let p41_base = nets.get(k).map_or(mk, |nk| nk[5][1].base);
                let p41 = alloc_pt2(&mut n_vars, p41_base, e1, e2);

                // Exact spoke G1 at i = 4: P^{(prev)}_{1,4} = (2 - c_N/5) S_4 + (c_N/5) S_5 - P^{(k)}_{4,1}.
                let mut p14 = AffinePt::constant(mk * (0.2 * c_n));
                p14.add_scaled(&sp4, 2.0 - 0.2 * c_n);
                p14.add_scaled(&p41, -1.0);

                s4.push(sp4);
                if let Some(net_k) = nets.get_mut(k) {
                    net_k[4][1] = p41;
                    let b2 = net_k[5][2].base;
                    net_k[4][2] = alloc_pt2(&mut n_vars, b2, e1, e2);
                    let b3 = net_k[5][3].base;
                    net_k[4][3] = alloc_pt2(&mut n_vars, b3, e1, e2);
                }
                if let Some(net_prev) = nets.get_mut(prev) {
                    net_prev[1][4] = p14;
                    for row in net_prev.iter_mut().skip(2).take(2) {
                        let base = row[5].base;
                        row[4] = alloc_pt2(&mut n_vars, base, e1, e2);
                    }
                }
            }
            Some(OuterConstraint::NormalField { mid_normal, .. }) => {
                // Exact G^1 at M_k in the neighbour's tangent plane; interior row-4 / col-4
                // control points remain free in 3D so the degree-5 cross-boundary derivative
                // bends to track the neighbour's rotating normal field along the whole side,
                // while preserving exact internal spoke G^1 across spoke k.
                let (e1, e2) = plane_basis(*mid_normal);
                let sp4 = alloc_pt2(&mut n_vars, mk, e1, e2);
                let p41_base = nets.get(k).map_or(mk, |nk| nk[5][1].base);
                let p41 = alloc_pt3(&mut n_vars, p41_base);

                let w_r = wts.get(k).map_or(1.0, |w| w[5][1]);
                let w_l = wts.get(prev).map_or(1.0, |w| w[1][5]);
                let inv_wl = if w_l.abs() > 1.0e-12 { 1.0 / w_l } else { 1.0 };
                let mut p14 = AffinePt::constant(mk * (0.2 * c_n * inv_wl));
                p14.add_scaled(&sp4, (w_r + w_l - 0.2 * c_n) * inv_wl);
                p14.add_scaled(&p41, -w_r * inv_wl);

                s4.push(sp4);
                if let Some(net_k) = nets.get_mut(k) {
                    net_k[4][1] = p41;
                    let b2 = net_k[5][2].base;
                    net_k[4][2] = alloc_pt3(&mut n_vars, b2);
                    let b3 = net_k[5][3].base;
                    net_k[4][3] = alloc_pt3(&mut n_vars, b3);
                }
                if let Some(net_prev) = nets.get_mut(prev) {
                    net_prev[1][4] = p14;
                    for row in net_prev.iter_mut().skip(2).take(2) {
                        let base = row[5].base;
                        row[4] = alloc_pt3(&mut n_vars, base);
                    }
                }
            }
            Some(OuterConstraint::Free) | None => {
                let sp4 = alloc_pt3(&mut n_vars, mk);
                let p41_base = nets.get(k).map_or(mk, |nk| nk[5][1].base);
                let p41 = alloc_pt3(&mut n_vars, p41_base);

                let mut p14 = AffinePt::constant(mk * (0.2 * c_n));
                p14.add_scaled(&sp4, 2.0 - 0.2 * c_n);
                p14.add_scaled(&p41, -1.0);

                s4.push(sp4);
                if let Some(net_k) = nets.get_mut(k) {
                    net_k[4][1] = p41;
                    let b2 = net_k[5][2].base;
                    net_k[4][2] = alloc_pt3(&mut n_vars, b2);
                    let b3 = net_k[5][3].base;
                    net_k[4][3] = alloc_pt3(&mut n_vars, b3);
                }
                if let Some(net_prev) = nets.get_mut(prev) {
                    net_prev[1][4] = p14;
                    for row in net_prev.iter_mut().skip(2).take(2) {
                        let base = row[5].base;
                        row[4] = alloc_pt3(&mut n_vars, base);
                    }
                }
            }
        }
    }

    // Corner points P^{(k)}_{4, 4} respecting both adjacent outer G1 constraints simultaneously.
    for k in 0..n {
        let next = (k + 1) % n;
        let ok_k = outer_kind.get(k);
        let ok_n = outer_kind.get(next);
        let lam_min_k = 0.015 * side_chords.get(k).copied().unwrap_or(0.1);
        let lam_min_n = 0.015 * side_chords.get(next).copied().unwrap_or(0.1);

        let Some(net_k) = nets.get_mut(k) else {
            return Err(GeneralHoleError::TooFewSides { count: n });
        };
        let p54 = net_k[5][4].base;
        let p45 = net_k[4][5].base;
        let p55 = net_k[5][5].base;

        net_k[4][4] = match (ok_k, ok_n) {
            (
                Some(OuterConstraint::Cylinder { axis }),
                Some(OuterConstraint::Plane { point, normal }),
            ) => {
                let axis = *axis;
                let normal = *normal;
                let qn = (*point - origin) * inv_scale;
                let dn = axis.dot(normal);
                if dn.abs() <= 1.0e-8 {
                    let lv = alloc_scalar(&mut n_vars);
                    cyl_lbs.push((lv, lam_min_k));
                    let mut p = AffinePt::constant(p54);
                    p.add_term(lv, axis);
                    p
                } else {
                    let lam = ((qn - p54).dot(normal) / dn).max(lam_min_k);
                    AffinePt::constant(p54 + axis * lam)
                }
            }
            (
                Some(OuterConstraint::Plane { point, normal }),
                Some(OuterConstraint::Cylinder { axis }),
            ) => {
                let axis = *axis;
                let normal = *normal;
                let qn = (*point - origin) * inv_scale;
                let dn = axis.dot(normal);
                if dn.abs() <= 1.0e-8 {
                    let lv = alloc_scalar(&mut n_vars);
                    cyl_lbs.push((lv, lam_min_n));
                    let mut p = AffinePt::constant(p45);
                    p.add_term(lv, axis);
                    p
                } else {
                    let lam = ((qn - p45).dot(normal) / dn).max(lam_min_n);
                    AffinePt::constant(p45 + axis * lam)
                }
            }
            (
                Some(OuterConstraint::Cylinder { axis }),
                Some(OuterConstraint::Free | OuterConstraint::NormalField { .. }) | None,
            ) => {
                let lv = alloc_scalar(&mut n_vars);
                cyl_lbs.push((lv, lam_min_k));
                let mut p = AffinePt::constant(p54);
                p.add_term(lv, *axis);
                p
            }
            (
                Some(OuterConstraint::Free | OuterConstraint::NormalField { .. }) | None,
                Some(OuterConstraint::Cylinder { axis }),
            ) => {
                let lv = alloc_scalar(&mut n_vars);
                cyl_lbs.push((lv, lam_min_n));
                let mut p = AffinePt::constant(p45);
                p.add_term(lv, *axis);
                p
            }
            (
                Some(OuterConstraint::Cylinder { axis: a1 }),
                Some(OuterConstraint::Cylinder { axis: a2 }),
            ) => {
                let (a1, a2) = (*a1, *a2);
                let dot = a1.dot(a2);
                let denom = 1.0 - dot * dot;
                let d = p45 - p54;
                if denom.abs() > 1.0e-10 {
                    let t1 = ((d.dot(a1) - dot * d.dot(a2)) / denom).max(lam_min_k);
                    let t2 = ((dot * d.dot(a1) - d.dot(a2)) / denom).max(lam_min_n);
                    AffinePt::constant((p54 + a1 * t1 + p45 + a2 * t2) * 0.5)
                } else {
                    let lv = alloc_scalar(&mut n_vars);
                    cyl_lbs.push((lv, lam_min_k));
                    let mut p = AffinePt::constant(p54);
                    p.add_term(lv, a1);
                    p
                }
            }
            (
                Some(OuterConstraint::Plane { normal: n1, .. }),
                Some(OuterConstraint::Plane { normal: n2, .. }),
            ) => {
                let line_dir = n1.cross(*n2);
                if let Some(t) = line_dir.normalized() {
                    let lv = alloc_scalar(&mut n_vars);
                    let mut p = AffinePt::constant(p55);
                    p.add_term(lv, t.as_vec());
                    p
                } else {
                    let (e1, e2) = plane_basis(*n1);
                    alloc_pt2(&mut n_vars, p55, e1, e2)
                }
            }
            (Some(OuterConstraint::Plane { normal, .. }), Some(OuterConstraint::Free) | None)
            | (Some(OuterConstraint::Free) | None, Some(OuterConstraint::Plane { normal, .. })) => {
                let (e1, e2) = plane_basis(*normal);
                alloc_pt2(&mut n_vars, p55, e1, e2)
            }
            (
                Some(OuterConstraint::Plane { normal, .. }),
                Some(OuterConstraint::NormalField { .. }),
            )
            | (
                Some(OuterConstraint::NormalField { .. }),
                Some(OuterConstraint::Plane { normal, .. }),
            ) => {
                let (e1, e2) = plane_basis(*normal);
                alloc_pt2(&mut n_vars, p54 + p45 - p55, e1, e2)
            }
            (Some(OuterConstraint::NormalField { .. }), _)
            | (_, Some(OuterConstraint::NormalField { .. })) => {
                alloc_pt3(&mut n_vars, p54 + p45 - p55)
            }
            (Some(OuterConstraint::Free) | None, Some(OuterConstraint::Free) | None) => {
                alloc_pt3(&mut n_vars, p55)
            }
        };
    }

    // Centre twist points P^{(k)}_{1, 1} satisfying exact cyclic G1:
    //   P^{(k)}_{1, 1} + P^{(k-1)}_{1, 1} = 2 R^{(k)},
    //   R^{(k)} = (1 - 0.4 c_N) S^{(k)}_1 + 0.4 c_N S^{(k)}_2.
    let mut r_vec = Vec::with_capacity(n);
    for k in 0..n {
        let (Some(sk1), Some(sk2)) = (s1.get(k), s2.get(k)) else {
            return Err(GeneralHoleError::TooFewSides { count: n });
        };
        let mut rk = AffinePt::default();
        rk.add_scaled(sk1, 1.0 - 0.4 * c_n);
        rk.add_scaled(sk2, 0.4 * c_n);
        r_vec.push(rk);
    }
    if n.is_multiple_of(2) {
        let mut cur = alloc_pt3(&mut n_vars, Vec3::ZERO);
        if let Some(net0) = nets.get_mut(0) {
            net0[1][1] = cur.clone();
        }
        for k in 1..n {
            let Some(rk) = r_vec.get(k) else {
                return Err(GeneralHoleError::TooFewSides { count: n });
            };
            let mut next_pt = AffinePt::default();
            next_pt.add_scaled(rk, 2.0);
            next_pt.add_scaled(&cur, -1.0);
            if let Some(net_k) = nets.get_mut(k) {
                net_k[1][1] = next_pt.clone();
            }
            cur = next_pt;
        }
    } else {
        for k in 0..n {
            let mut pt11 = AffinePt::default();
            for j in 0..n {
                let sign = if j.is_multiple_of(2) { 1.0 } else { -1.0 };
                if let Some(rj) = r_vec.get((k + n - j) % n) {
                    pt11.add_scaled(rj, sign);
                }
            }
            if let Some(net_k) = nets.get_mut(k) {
                net_k[1][1] = pt11;
            }
        }
    }

    // Cross-spoke i = 2, 3 and strictly interior (2..=3, 2..=3).
    for k in 0..n {
        let prev = (k + n - 1) % n;
        let (Some(sk2), Some(sk3), Some(sk4)) = (s2.get(k), s3.get(k), s4.get(k)) else {
            return Err(GeneralHoleError::TooFewSides { count: n });
        };

        let p21 = alloc_pt3(&mut n_vars, Vec3::ZERO);
        let mut p12 = AffinePt::default();
        p12.add_scaled(sk2, 2.0 - 0.6 * c_n);
        p12.add_scaled(sk3, 0.6 * c_n);
        p12.add_scaled(&p21, -1.0);

        let p31 = alloc_pt3(&mut n_vars, Vec3::ZERO);
        let mut p13 = AffinePt::default();
        p13.add_scaled(sk3, 2.0 - 0.4 * c_n);
        p13.add_scaled(sk4, 0.4 * c_n);
        p13.add_scaled(&p31, -1.0);

        if let Some(net_k) = nets.get_mut(k) {
            net_k[2][1] = p21;
            net_k[3][1] = p31;
            net_k[2][2] = alloc_pt3(&mut n_vars, Vec3::ZERO);
            net_k[3][2] = alloc_pt3(&mut n_vars, Vec3::ZERO);
            net_k[2][3] = alloc_pt3(&mut n_vars, Vec3::ZERO);
            net_k[3][3] = alloc_pt3(&mut n_vars, Vec3::ZERO);
        }
        if let Some(net_prev) = nets.get_mut(prev) {
            net_prev[1][2] = p12;
            net_prev[1][3] = p13;
        }
    }

    // Copy shared spokes into col 0 of sector k and row 0 of sector prev.
    for k in 0..n {
        let prev = (k + n - 1) % n;
        let mk = norm_row5.get(k).map_or(Vec3::ZERO, |r| r[0]);
        let (Some(sk1), Some(sk2), Some(sk3), Some(sk4)) =
            (s1.get(k), s2.get(k), s3.get(k), s4.get(k))
        else {
            return Err(GeneralHoleError::TooFewSides { count: n });
        };
        let spoke = [
            p0.clone(),
            sk1.clone(),
            sk2.clone(),
            sk3.clone(),
            sk4.clone(),
            AffinePt::constant(mk),
        ];
        if let Some(net_k) = nets.get_mut(k) {
            for (row, sp) in net_k.iter_mut().zip(&spoke) {
                row[0] = sp.clone();
            }
        }
        if let Some(net_prev) = nets.get_mut(prev) {
            net_prev[0] = spoke;
        }
    }

    // 3. Assemble Stage 1 isotropic SPD thin-plate + light membrane energy.
    // Adding the small regularizer to the per-sector control-point energy (rather than the
    // eliminated variable diagonal) keeps the objective strictly SPD and invariant under
    // cyclic side permutations, reflections, and rigid 3D motions.
    let mut energy5 = bezier_energy_matrix(5, 1.0, 0.05);
    for a in 0..36 {
        if let Some(slot) = energy5.get_mut(a * 36 + a) {
            *slot += 1.0e-8;
        }
    }
    let mut g_data = vec![0.0_f64; n_vars * n_vars];
    let mut g_vec = vec![0.0_f64; n_vars];

    for net_k in &nets {
        stop.check()?;
        budget.charge(1)?;
        let flat: Vec<&AffinePt> = net_k.iter().flatten().collect();
        for (a, pa) in flat.iter().enumerate() {
            if pa.terms.is_empty() {
                continue;
            }
            let row_start = a * 36;
            for (b, pb) in flat.iter().enumerate() {
                let w_ab = energy5.get(row_start + b).copied().unwrap_or(0.0);
                if w_ab == 0.0 {
                    continue;
                }
                if pb.base.dot(pb.base) > 0.0 {
                    for &(vr, cr) in &pa.terms {
                        if let Some(slot) = g_vec.get_mut(vr) {
                            *slot += w_ab * cr.dot(pb.base);
                        }
                    }
                }
                for &(vr, cr) in &pa.terms {
                    let row_off = vr * n_vars;
                    for &(vs, cs) in &pb.terms {
                        if let Some(slot) = g_data.get_mut(row_off + vs) {
                            *slot += w_ab * cr.dot(cs);
                        }
                    }
                }
            }
        }
    }
    // 3b. Add exact linear G^1 normal-field tangency energy for all `NormalField` sides.
    //     Because `wnet[4] == wnet[5]` on these sides, `W_u(1, v) == 0` identically, so
    //     `S_u(1, v) . N_F(v)` is an exact affine function of the Stage 1 unknowns `x`.
    for (k, kind) in outer_kind.iter().enumerate() {
        let prev = (k + n - 1) % n;
        match kind {
            OuterConstraint::NormalField {
                left_stations,
                right_stations,
                ..
            } => {
                if let (Some(net_k), Some(wk)) = (nets.get(k), wts.get(k)) {
                    let r4 = [
                        &net_k[4][0],
                        &net_k[4][1],
                        &net_k[4][2],
                        &net_k[4][3],
                        &net_k[4][4],
                        &net_k[4][5],
                    ];
                    let r5 = [
                        &net_k[5][0],
                        &net_k[5][1],
                        &net_k[5][2],
                        &net_k[5][3],
                        &net_k[5][4],
                        &net_k[5][5],
                    ];
                    add_g1_station_energy(
                        r4,
                        r5,
                        wk[4],
                        wk[5],
                        right_stations,
                        &mut g_data,
                        &mut g_vec,
                        n_vars,
                    );
                }
                if let (Some(net_p), Some(wp)) = (nets.get(prev), wts.get(prev)) {
                    let c4 = [
                        &net_p[0][4],
                        &net_p[1][4],
                        &net_p[2][4],
                        &net_p[3][4],
                        &net_p[4][4],
                        &net_p[5][4],
                    ];
                    let c5 = [
                        &net_p[0][5],
                        &net_p[1][5],
                        &net_p[2][5],
                        &net_p[3][5],
                        &net_p[4][5],
                        &net_p[5][5],
                    ];
                    let c4w = [wp[0][4], wp[1][4], wp[2][4], wp[3][4], wp[4][4], wp[5][4]];
                    let c5w = [wp[0][5], wp[1][5], wp[2][5], wp[3][5], wp[4][5], wp[5][5]];
                    add_g1_station_energy(
                        c4,
                        c5,
                        c4w,
                        c5w,
                        left_stations,
                        &mut g_data,
                        &mut g_vec,
                        n_vars,
                    );
                }
            }
            OuterConstraint::Cylinder { .. }
            | OuterConstraint::Plane { .. }
            | OuterConstraint::Free => {}
        }
    }

    // Machine-scale diagonal safety floor for degenerate inputs.
    for v in 0..n_vars {
        if let Some(slot) = g_data.get_mut(v * n_vars + v) {
            *slot += 1.0e-13;
        }
    }

    // 4. Stage 1 linear inequalities: cylinder positive inward steps + supporting half-spaces on
    //    same-sign corners (verified against the boundary loop so feasibility is preserved).
    let mut c_rows: Vec<f64> = Vec::new();
    let mut b_vals: Vec<f64> = Vec::new();

    for &(var, lb) in &cyl_lbs {
        let mut row = vec![0.0_f64; n_vars];
        if let Some(slot) = row.get_mut(var) {
            *slot = 1.0;
        }
        c_rows.extend_from_slice(&row);
        b_vals.push(lb);
    }

    if let Some(e_away) = input.bulge_away_from {
        let outward_convex = -e_away.as_vec();
        let mut support_planes: Vec<(Vec3, Vec3)> = Vec::new();

        for (k, (kind, side)) in outer_kind.iter().zip(&input.sides).enumerate() {
            match kind {
                OuterConstraint::Plane { point, normal } => {
                    let normal = *normal;
                    let n_out = if normal.dot(outward_convex) >= 0.0 {
                        normal
                    } else {
                        -normal
                    };
                    let qn = (*point - origin) * inv_scale;
                    if outer_pts_norm
                        .iter()
                        .all(|&p| (qn - p).dot(n_out) >= -1.0e-5)
                    {
                        support_planes.push((qn, n_out));
                    }
                }
                OuterConstraint::Cylinder { .. } if !side.outward_flip => {
                    // On a convex corner, the cylinder's midpoint tangent plane is a valid
                    // supporting plane that prevents any overhang past the cylinder wall.
                    if let Surface::Cylinder(cyl) = &side.neighbour {
                        let mk_world = side.curve.point(side.over.mid());
                        let z = cyl.frame().z().as_vec();
                        let rel = mk_world - cyl.frame().origin();
                        let rad = rel - z * rel.dot(z);
                        if let Some(n_cyl) = rad.normalized() {
                            let n_out = n_cyl.as_vec();
                            let qn = norm_row5.get(k).map_or(Vec3::ZERO, |r| r[0]);
                            if outer_pts_norm
                                .iter()
                                .all(|&p| (qn - p).dot(n_out) >= -1.0e-5)
                            {
                                support_planes.push((qn, n_out));
                            }
                        }
                    }
                }
                OuterConstraint::Cylinder { .. }
                | OuterConstraint::NormalField { .. }
                | OuterConstraint::Free => {}
            }
        }

        // Deduplicate supporting planes that coincide up to tolerance.
        let mut unique_planes: Vec<(Vec3, Vec3)> = Vec::new();
        for (q, nu) in support_planes {
            let dup = unique_planes
                .iter()
                .any(|&(uq, un)| un.dot(nu) > 1.0 - 1.0e-8 && (q - uq).dot(nu).abs() <= 1.0e-6);
            if !dup {
                unique_planes.push((q, nu));
            }
        }

        // Enforce (q - P(x)) . n_out >= 0 on every non-fixed control point of every sector.
        let mut row_buf = vec![0.0_f64; n_vars];
        for net_k in &nets {
            for row in net_k.iter().take(5) {
                for pt in row.iter().take(5) {
                    if pt.terms.is_empty() {
                        continue;
                    }
                    for &(q_pl, n_out) in &unique_planes {
                        row_buf.fill(0.0);
                        let mut norm_sq = 0.0_f64;
                        for &(var, c) in &pt.terms {
                            let coeff = -c.dot(n_out);
                            if let Some(slot) = row_buf.get_mut(var) {
                                *slot += coeff;
                            }
                        }
                        for &v in &row_buf {
                            norm_sq += v * v;
                        }
                        if norm_sq <= 1.0e-20 {
                            continue;
                        }
                        let rhs = (pt.base - q_pl).dot(n_out);
                        c_rows.extend_from_slice(&row_buf);
                        b_vals.push(rhs);
                    }
                }
            }
        }
    }

    stop.check()?;
    budget.charge(n as u64)?;
    let g_mat = Matrix::from_row_major(n_vars, n_vars, g_data)
        .map_err(|_| GeneralHoleError::DegenerateBoundary { side: 0 })?;
    let c_mat = Matrix::from_row_major(b_vals.len(), n_vars, c_rows)
        .map_err(|_| GeneralHoleError::DegenerateBoundary { side: 0 })?;
    let Some(dense_rows) = DenseRows::new(&c_mat, &b_vals) else {
        return Err(GeneralHoleError::DegenerateBoundary { side: 0 });
    };
    let stage1 = match dual_qp_until(&g_mat, &g_vec, &dense_rows, 1.0e-12, stop) {
        Ok(s) => s,
        Err(QpError::Stopped) => return Err(GeneralHoleError::Stopped),
        Err(QpError::Dimensions | QpError::Defect) => {
            return Err(GeneralHoleError::DegenerateBoundary { side: 0 });
        }
    };
    budget.charge(stage1.work.steps as u64)?;
    let QpOutcome::Solved(x_sol) = stage1.outcome else {
        return Err(GeneralHoleError::DegenerateBoundary { side: 0 });
    };

    // Build normalized Stage 1 homogeneous degree-(5, 5) nets.
    let mut norm_hom: Vec<HomNet> = Vec::with_capacity(n);
    for (net_k, wnet) in nets.iter().zip(wts) {
        let mut hpts = Vec::with_capacity(36);
        for (row, wrow) in net_k.iter().zip(wnet) {
            for (ap, &w) in row.iter().zip(wrow) {
                let p = ap.eval(&x_sol);
                hpts.push([p.x * w, p.y * w, p.z * w, w]);
            }
        }
        norm_hom.push(HomNet {
            p: 5,
            q: 5,
            pts: hpts,
        });
    }

    // 5. Stage 2 (same-sign corners only): elevate Stage 1 nets identically from degree (5, 5)
    //    to degree (STAGE2_DEG, STAGE2_DEG), freeze Stage 1's transverse (X, Y) parameterization
    //    and exact outer rows/cols (deg - 1)..=deg, and solve a strictly convex interior height
    //    QP using `PointConvexRows` + `dual_qp_until` with deterministic Bernstein SIP refinement.
    let final_deg = if let Some(e_away) = input.bulge_away_from {
        for hnet in &mut norm_hom {
            for _ in 5..STAGE2_DEG {
                *hnet = elevate_hom_net_once(hnet);
            }
        }
        stop.check()?;
        budget.charge(n as u64)?;
        solve_stage2_convex_heights(
            STAGE2_DEG,
            e_away.as_vec(),
            c_n,
            &mut norm_hom,
            budget,
            stop,
        )?;
        STAGE2_DEG
    } else {
        5
    };

    // 6. Unscale to world space, restore exact unshifted (degree-elevated) outer boundaries,
    //    and compute a certified outward-rounded interval bound on the maximum surface
    //    displacement introduced by the world-coordinate shift.
    let m = final_deg + 1;
    let mut world_nets = Vec::with_capacity(n);
    let mut world_shift_err = 0.0_f64;
    let ox_ivl = Ivl::from(origin.x);
    let oy_ivl = Ivl::from(origin.y);
    let oz_ivl = Ivl::from(origin.z);
    let scale_ivl = Ivl::from(scale);

    for (k, hnet) in norm_hom.iter().enumerate() {
        let (Some(r5_h), Some(c5_h)) = (orig_row5_hom.get(k), orig_col5_hom.get(k)) else {
            return Err(GeneralHoleError::TooFewSides { count: n });
        };
        let mut r_world = r5_h.to_vec();
        let mut c_world = c5_h.to_vec();
        for _ in 5..final_deg {
            r_world = elevate_hom_curve_once(&r_world);
            c_world = elevate_hom_curve_once(&c_world);
        }

        let mut wpts = Vec::with_capacity(m * m);
        let mut w_min = f64::INFINITY;
        for &[wx, wy, wz, w] in &hnet.pts {
            w_min = w_min.min(w);
            let p = Point3::new(
                origin.x + (wx / w) * scale,
                origin.y + (wy / w) * scale,
                origin.z + (wz / w) * scale,
            );
            wpts.push([p.x * w, p.y * w, p.z * w, w]);
        }
        for (j, &rh) in r_world.iter().enumerate() {
            if let Some(slot) = wpts.get_mut(final_deg * m + j) {
                *slot = rh;
            }
        }
        for (i, &ch) in c_world.iter().enumerate() {
            if let Some(slot) = wpts.get_mut(i * m + final_deg) {
                *slot = ch;
            }
        }

        // Certify `max_{i,j} ||P_world - (origin + scale * P_local)||` (plus any weight
        // mismatch on restored outer rows) in outward-rounded interval arithmetic.
        let mut max_local_rad = 1.0_f64;
        for &[lx, ly, lz, lw] in &hnet.pts {
            let pl = Vec3::new(lx / lw, ly / lw, lz / lw);
            max_local_rad = max_local_rad.max(pl.length());
        }
        for (&[lx, ly, lz, lw], &[wx, wy, wz, ww]) in hnet.pts.iter().zip(&wpts) {
            let pw_x = Ivl::from(wx) / Ivl::from(ww);
            let pw_y = Ivl::from(wy) / Ivl::from(ww);
            let pw_z = Ivl::from(wz) / Ivl::from(ww);
            let pl_x = Ivl::from(lx) / Ivl::from(lw);
            let pl_y = Ivl::from(ly) / Ivl::from(lw);
            let pl_z = Ivl::from(lz) / Ivl::from(lw);
            let dx = (pw_x - ox_ivl) - scale_ivl * pl_x;
            let dy = (pw_y - oy_ivl) - scale_ivl * pl_y;
            let dz = (pw_z - oz_ivl) - scale_ivl * pl_z;
            let pos_err = (dx * dx + dy * dy + dz * dz).sqrt();
            let dw = Ivl::from(ww) - Ivl::from(lw);
            let dw_hi = dw.lo.abs().max(dw.hi.abs());
            let w_err = if dw_hi > 0.0 && w_min.is_finite() && w_min > 0.0 {
                // Rational Bézier perturbation from weight difference `|dw|` across unit-radius net.
                let diam = Ivl::from(2.0) * scale_ivl * Ivl::from(max_local_rad);
                (Ivl::from(dw_hi) * diam / Ivl::from(w_min)).hi
            } else if dw_hi > 0.0 {
                f64::INFINITY
            } else {
                0.0
            };
            let pt_err = (pos_err + Ivl::from(w_err)).hi;
            if pt_err.is_finite() {
                world_shift_err = world_shift_err.max(pt_err);
            } else {
                world_shift_err = f64::INFINITY;
            }
        }

        world_nets.push(HomNet {
            p: final_deg,
            q: final_deg,
            pts: wpts,
        });
    }

    Ok(SolvedNets {
        world_nets,
        local_nets: norm_hom,
        local_origin: origin,
        world_shift_err,
    })
}

/// Accumulates the dimensionless `G^1` normal-field tangency energy
/// `G1_NORMAL_WEIGHT * sum_m w_m * (S_cross(t_m) . N_F(t_m) / W(t_m))^2` into Stage 1's SPD
/// quadratic `(g_data, g_vec)` (minimizing `0.5 x^T G x + g^T x`).
///
/// Uses the exact rational boundary identity
/// `-(W(1, t) / 5) S_u(1, t) = sum_j B_j^5(t) w_{4, j} (P_{4, j} - S(1, t))`,
/// which holds identically for any positive boundary/interior weights `(w4, w5)`.
#[allow(clippy::too_many_arguments)]
fn add_g1_station_energy(
    row4: [&AffinePt; 6],
    row5: [&AffinePt; 6],
    w4: [f64; 6],
    w5: [f64; 6],
    stations: &[(f64, f64, Vec3)],
    g_data: &mut [f64],
    g_vec: &mut [f64],
    n_vars: usize,
) {
    let mut terms: Vec<(usize, f64)> = Vec::with_capacity(32);
    for &(t, w_q, n_out) in stations {
        let b = bernstein_vals(5, t);
        let mut w_denom = 0.0_f64;
        let mut a_bdy = Vec3::ZERO;
        for ((&bi, &wj5), p5) in b.iter().zip(&w5).zip(row5) {
            let bw = bi * wj5;
            w_denom += bw;
            a_bdy += p5.base * bw;
        }
        let inv_w = if w_denom.abs() > 1.0e-12 {
            1.0 / w_denom
        } else {
            1.0
        };
        let s_bdy = a_bdy * inv_w;
        let mut c0 = 0.0_f64;
        terms.clear();
        for ((&bj, &wj4), p4) in b.iter().zip(&w4).zip(row4) {
            let s = bj * wj4 * inv_w;
            if s == 0.0 {
                continue;
            }
            c0 += s * (p4.base - s_bdy).dot(n_out);
            for &(var, cv) in &p4.terms {
                let d = s * cv.dot(n_out);
                if d == 0.0 {
                    continue;
                }
                if let Some((_, existing)) = terms.iter_mut().find(|(v, _)| *v == var) {
                    *existing += d;
                } else {
                    terms.push((var, d));
                }
            }
        }
        let factor = 2.0 * G1_NORMAL_WEIGHT * w_q;
        for &(vr, cr) in &terms {
            if let Some(slot) = g_vec.get_mut(vr) {
                *slot += factor * c0 * cr;
            }
            let row_off = vr * n_vars;
            for &(vs, cs) in &terms {
                if let Some(slot) = g_data.get_mut(row_off + vs) {
                    *slot += factor * cr * cs;
                }
            }
        }
    }
}

/// Stage 2 (same-sign corners): solves a strictly convex interior height QP over the `G^1` height
/// degrees of freedom of the degree-`(deg, deg)` elevated rational nets (outer rows and cols
/// `(deg - 1)..=deg` fixed, exact spoke `G^1` preserved) using [`PointConvexRows`] +
/// [`dual_qp_until`] and deterministic Bernstein SIP cutting-plane refinement.
#[allow(clippy::too_many_lines)]
fn solve_stage2_convex_heights(
    deg: usize,
    e_vec: Vec3,
    c_n: f64,
    norm_hom: &mut [HomNet],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), GeneralHoleError> {
    const MAX_SIP_ROUNDS: usize = 6;
    let n = norm_hom.len();
    let m = deg + 1;
    let n_cp = m * m;
    if deg < 5 {
        return Ok(());
    }
    let inner_end = deg - 2; // free interior rings: 0..=inner_end (rows/cols deg-1, deg fixed)
    let mut n_z = 0usize;

    let mut z_nets: Vec<Vec<LinScalar>> = vec![vec![LinScalar::default(); n_cp]; n];

    // Spoke height-delta linear maps zs[i][k] for i = 0..=inner_end.
    let zp0 = LinScalar::single(alloc_scalar(&mut n_z), 1.0);
    let zu0 = LinScalar::single(alloc_scalar(&mut n_z), 1.0);
    let zv0 = LinScalar::single(alloc_scalar(&mut n_z), 1.0);

    let mut zs: Vec<Vec<LinScalar>> = Vec::with_capacity(inner_end + 1);
    zs.push(vec![zp0; n]);

    // Ring i = 1: centre tangent plane.
    let mut zs1 = Vec::with_capacity(n);
    for k in 0..n {
        let theta = 2.0 * PI * (k as f64) / (n as f64);
        let (st, ct) = fmath::sin_cos(theta);
        let mut s = zs
            .first()
            .and_then(|r| r.get(k))
            .cloned()
            .unwrap_or_default();
        s.add_scaled(&zu0, ct);
        s.add_scaled(&zv0, st);
        zs1.push(s);
    }
    zs.push(zs1);

    // Ring i = 2: even-N alternating-sum compatible so centre twists Z^{(k)}_{1,1} stay exact G1.
    let mut zs2 = Vec::with_capacity(n);
    if n.is_multiple_of(2) {
        for _ in 0..(n - 1) {
            zs2.push(LinScalar::single(alloc_scalar(&mut n_z), 1.0));
        }
        let mut last = LinScalar::default();
        for (k, sk) in zs2.iter().enumerate() {
            let sign = if k.is_multiple_of(2) { 1.0 } else { -1.0 };
            last.add_scaled(sk, sign);
        }
        zs2.push(last);
    } else {
        for _ in 0..n {
            zs2.push(LinScalar::single(alloc_scalar(&mut n_z), 1.0));
        }
    }
    zs.push(zs2);

    // Rings i = 3..=inner_end: independent spoke heights.
    for _ in 3..=inner_end {
        let mut ring = Vec::with_capacity(n);
        for _ in 0..n {
            ring.push(LinScalar::single(alloc_scalar(&mut n_z), 1.0));
        }
        zs.push(ring);
    }

    // Centre twists Z^{(k)}_{1, 1}:
    // Z^{(prev)}_{1,1} + Z^{(k)}_{1,1} = (2 - a_1) S^{(k)}_1 + a_1 S^{(k)}_2, a_1 = ((D-1)/D) c_N.
    let deg_f = deg as f64;
    let a1 = ((deg - 1) as f64) / deg_f * c_n;
    let mut zr = Vec::with_capacity(n);
    for k in 0..n {
        let (Some(s1k), Some(s2k)) = (
            zs.get(1).and_then(|r| r.get(k)),
            zs.get(2).and_then(|r| r.get(k)),
        ) else {
            return Ok(());
        };
        let mut rk = LinScalar::default();
        rk.add_scaled(s1k, 1.0 - 0.5 * a1);
        rk.add_scaled(s2k, 0.5 * a1);
        zr.push(rk);
    }
    if n.is_multiple_of(2) {
        let mut cur = LinScalar::single(alloc_scalar(&mut n_z), 1.0);
        if let Some(slot) = z_nets.first_mut().and_then(|zn| zn.get_mut(m + 1)) {
            *slot = cur.clone();
        }
        for k in 1..n {
            let Some(rk) = zr.get(k) else {
                return Ok(());
            };
            let mut next_z = LinScalar::default();
            next_z.add_scaled(rk, 2.0);
            next_z.add_scaled(&cur, -1.0);
            if let Some(slot) = z_nets.get_mut(k).and_then(|zn| zn.get_mut(m + 1)) {
                *slot = next_z.clone();
            }
            cur = next_z;
        }
    } else {
        for k in 0..n {
            let mut z11 = LinScalar::default();
            for j in 0..n {
                let sign = if j.is_multiple_of(2) { 1.0 } else { -1.0 };
                if let Some(rj) = zr.get((k + n - j) % n) {
                    z11.add_scaled(rj, sign);
                }
            }
            if let Some(slot) = z_nets.get_mut(k).and_then(|zn| zn.get_mut(m + 1)) {
                *slot = z11;
            }
        }
    }

    // Cross-spoke rings i = 2..=inner_end (with dz_{S_{deg-1}} == 0) and strictly interior
    // (2..=inner_end, 2..=inner_end).
    for k in 0..n {
        let prev = (k + n - 1) % n;
        for i in 2..=inner_end {
            let Some(sik) = zs.get(i).and_then(|r| r.get(k)) else {
                return Ok(());
            };
            let ai = ((deg - i) as f64) / deg_f * c_n;
            let zi1 = LinScalar::single(alloc_scalar(&mut n_z), 1.0);
            let mut z1i = LinScalar::default();
            z1i.add_scaled(sik, 2.0 - ai);
            if i < inner_end
                && let Some(si1k) = zs.get(i + 1).and_then(|r| r.get(k))
            {
                z1i.add_scaled(si1k, ai);
            }
            z1i.add_scaled(&zi1, -1.0);

            if let Some(slot) = z_nets.get_mut(k).and_then(|zn| zn.get_mut(i * m + 1)) {
                *slot = zi1;
            }
            if let Some(slot) = z_nets.get_mut(prev).and_then(|zn| zn.get_mut(m + i)) {
                *slot = z1i;
            }
        }
        if let Some(znk) = z_nets.get_mut(k) {
            for i in 2..=inner_end {
                for j in 2..=inner_end {
                    if let Some(slot) = znk.get_mut(i * m + j) {
                        *slot = LinScalar::single(alloc_scalar(&mut n_z), 1.0);
                    }
                }
            }
        }
    }

    // Copy shared spokes S_0..=S_{inner_end} into col 0 of sector k and row 0 of sector prev.
    for k in 0..n {
        let prev = (k + n - 1) % n;
        for (i, ring) in zs.iter().enumerate() {
            let Some(sz) = ring.get(k) else {
                return Ok(());
            };
            if let Some(slot) = z_nets.get_mut(k).and_then(|zn| zn.get_mut(i * m)) {
                *slot = sz.clone();
            }
            if let Some(slot) = z_nets.get_mut(prev).and_then(|zn| zn.get_mut(i)) {
                *slot = sz.clone();
            }
        }
    }

    // Allocate one extra soft-margin scalar variable `t in [0, 1]` (index `t_var = n_z`) so the
    // single deterministic QP automatically achieves the maximum feasible convexity margin up to
    // `m_0 = 2.6e-3 * scale * dist_u * dist_v` on both mild and extreme radius ratios.
    let t_var = n_z;
    let n_total = n_z + 1;

    // Build exact affine second-fundamental-form rows at a symmetric, boundary-clustered
    // 17x17 grid on every sector across clustered symmetric directions (implementing `QpRows`).
    let Some(mut rows) =
        build_point_convex_rows(deg, e_vec, norm_hom, &z_nets, t_var, budget, stop)?
    else {
        return Ok(());
    };

    // Assemble `n_total x n_total` SPD height bending energy around Stage 1 heights plus
    // soft-margin penalty `0.5 * W * (t - 1)^2`. Placing the `1e-7` regularizer on the
    // control-point energy matrix (rather than the eliminated variable diagonal) keeps Stage 2
    // invariant under cyclic side permutations and reflections.
    let mut energy_d = bezier_energy_matrix(deg, 1.0, 0.05);
    for a in 0..n_cp {
        if let Some(slot) = energy_d.get_mut(a * n_cp + a) {
            *slot += 1.0e-7;
        }
    }
    let mut gz_data = vec![0.0_f64; n_total * n_total];
    let mut gz_vec = vec![0.0_f64; n_total];
    for (hnet, zn) in norm_hom.iter().zip(&z_nets) {
        stop.check()?;
        budget.charge(1)?;
        let h0: Vec<f64> = hnet
            .pts
            .iter()
            .map(|&[wx, wy, wz, w]| Vec3::new(wx / w, wy / w, wz / w).dot(e_vec))
            .collect();
        for (a, za) in zn.iter().enumerate() {
            if za.terms.is_empty() {
                continue;
            }
            let row_start = a * n_cp;
            for (b, zb) in zn.iter().enumerate() {
                let w_ab = energy_d.get(row_start + b).copied().unwrap_or(0.0);
                if w_ab == 0.0 {
                    continue;
                }
                let hb = h0.get(b).copied().unwrap_or(0.0);
                for &(vr, cr) in &za.terms {
                    if let Some(slot) = gz_vec.get_mut(vr) {
                        *slot += w_ab * cr * hb;
                    }
                    let row_off = vr * n_total;
                    for &(vs, cs) in &zb.terms {
                        if let Some(slot) = gz_data.get_mut(row_off + vs) {
                            *slot += w_ab * cr * cs;
                        }
                    }
                }
            }
        }
    }
    for v in 0..n_z {
        if let Some(slot) = gz_data.get_mut(v * n_total + v) {
            *slot += 1.0e-13;
        }
    }
    let margin_weight = 1.0e3;
    if let Some(slot) = gz_data.get_mut(t_var * n_total + t_var) {
        *slot = margin_weight;
    }
    if let Some(slot) = gz_vec.get_mut(t_var) {
        *slot = -margin_weight;
    }

    let Ok(gz_mat) = Matrix::from_row_major(n_total, n_total, gz_data) else {
        return Ok(());
    };

    // Semi-Infinite Programming (SIP) cutting-plane exchange: solve the finite QP on the
    // current sample set, then check continuous Bernstein convexity (`l, n, l n - m^2 >= 0`).
    // Whenever any sector still has a sub-grid negative region, insert its worst continuous
    // Bernstein violating points `(u*, v*)` and their exact minimum-eigenvalue directions
    // `d_min` and re-solve (up to `MAX_SIP_ROUNDS` deterministic rounds).
    let mut best_hom: Option<Vec<HomNet>> = None;
    let mut accum: Vec<[f64; 3]> = vec![[0.0; 3]; t_var];
    let mut seen: Vec<bool> = vec![false; t_var];
    let mut touched: Vec<usize> = Vec::with_capacity(64);

    for round in 0..MAX_SIP_ROUNDS {
        stop.check()?;
        budget.charge(n as u64)?;
        let solve = match dual_qp_until(&gz_mat, &gz_vec, &rows, 1.0e-12, stop) {
            Ok(s) => s,
            Err(QpError::Stopped) => return Err(GeneralHoleError::Stopped),
            Err(QpError::Dimensions | QpError::Defect) => break,
        };
        budget.charge(solve.work.steps as u64)?;
        let QpOutcome::Solved(dz) = solve.outcome else {
            break;
        };

        let mut trial_hom: Vec<HomNet> = norm_hom.to_vec();
        for (hnet, zn) in trial_hom.iter_mut().zip(&z_nets) {
            for (hpt, z_lin) in hnet.pts.iter_mut().zip(zn) {
                if z_lin.terms.is_empty() {
                    continue;
                }
                let mut delta = 0.0_f64;
                for &(var, c) in &z_lin.terms {
                    delta += c * dz.get(var).copied().unwrap_or(0.0);
                }
                let sw = delta * hpt[3];
                hpt[0] += sw * e_vec.x;
                hpt[1] += sw * e_vec.y;
                hpt[2] += sw * e_vec.z;
            }
        }

        // Verify continuous Bernstein convexity on every sector of `trial_hom` and harvest
        // exact worst violating `(u*, v*)` points if any sector is not yet proved.
        let mut all_proved = true;
        let mut new_cuts: Vec<(usize, f64, f64)> = Vec::new();
        let mut sip_steps = 0_u64;
        for (k, hnet) in trial_hom.iter().enumerate() {
            stop.check()?;
            budget.charge(1)?;
            let Ok([mut l, mut m_ff, mut n_ff, o]) = fundamentals(hnet, e_vec) else {
                all_proved = false;
                continue;
            };
            if rows_coplanar(hnet, hnet.p.saturating_sub(1), hnet.p) {
                zero_last_row(&mut m_ff);
                zero_last_row(&mut n_ff);
            }
            if cols_coplanar(hnet, hnet.q.saturating_sub(1), hnet.q) {
                zero_last_col(&mut l);
                zero_last_col(&mut m_ff);
            }
            let o_eps = CURVATURE_REL_SLACK * o.f.max_abs_coefficient();
            let sign = if bounded_nonneg_metered(
                &o,
                o_eps,
                BULGE_BERNSTEIN_DEPTH,
                &mut sip_steps,
                budget,
                stop,
            )? == Nonneg::Proved
            {
                1.0
            } else if bounded_nonneg_metered(
                &o.scale(-1.0),
                o_eps,
                BULGE_BERNSTEIN_DEPTH,
                &mut sip_steps,
                budget,
                stop,
            )? == Nonneg::Proved
            {
                -1.0
            } else {
                all_proved = false;
                continue;
            };
            let Ok(disc) = l
                .mul(&n_ff)
                .and_then(|ln| ln.add_scaled(&m_ff.mul(&m_ff)?, -1.0))
            else {
                all_proved = false;
                continue;
            };
            let l_s = l.scale(sign);
            let n_s = n_ff.scale(sign);
            if prove_second_form_psd_metered(&l_s, &n_s, &disc, &mut sip_steps, budget, stop)? {
                continue;
            }
            for check in [l_s, n_s, disc] {
                let eps = CURVATURE_REL_SLACK * check.f.max_abs_coefficient();
                if bounded_nonneg_metered(
                    &check,
                    eps,
                    BULGE_BERNSTEIN_DEPTH,
                    &mut sip_steps,
                    budget,
                    stop,
                )? != Nonneg::Proved
                {
                    all_proved = false;
                    let pts = find_bernstein_violators(
                        &check,
                        eps,
                        BULGE_BERNSTEIN_DEPTH,
                        6,
                        budget,
                        stop,
                    )?;
                    for (u_v, v_v) in pts {
                        new_cuts.push((k, u_v, v_v));
                    }
                }
            }
        }

        best_hom = Some(trial_hom);
        if all_proved || round + 1 >= MAX_SIP_ROUNDS || new_cuts.is_empty() {
            break;
        }

        // Append exact violating `(u*, v*)` samples (with progressive margin boost so sub-leaf
        // Bernstein enclosure gaps lift cleanly into the positive cone) and their exact
        // minimum-eigenvalue directions at the current `dz`.
        let margin_boost = 2.0 * ((round + 1) as f64);
        let mut added = 0usize;
        for (k, u_raw, v_raw) in new_cuts {
            let (Some(hnet), Some(zn)) = (norm_hom.get(k), z_nets.get(k)) else {
                continue;
            };
            let Some(&sector_sign) = rows.sector_signs.get(k) else {
                continue;
            };
            let is_plane_u = rows_coplanar(hnet, hnet.p.saturating_sub(1), hnet.p);
            let is_plane_v = cols_coplanar(hnet, hnet.q.saturating_sub(1), hnet.q);
            let u_cut = if is_plane_u && u_raw > 1.0 - 1.0e-5 {
                1.0 - 2.0e-4
            } else {
                u_raw
            };
            let v_cut = if is_plane_v && v_raw > 1.0 - 1.0e-5 {
                1.0 - 2.0e-4
            } else {
                v_raw
            };
            let Some(mut sample) = build_convex_sample(
                deg,
                e_vec,
                is_plane_u,
                is_plane_v,
                hnet,
                zn,
                u_cut,
                v_cut,
                sector_sign,
                &mut accum,
                &mut seen,
                &mut touched,
            ) else {
                continue;
            };
            sample.margin *= margin_boost;
            // Compute exact minimum-eigenvalue direction at `(u_cut, v_cut)` under current `dz`
            // and add both it and its `u <-> v` mirror to `rows.dirs` so reflection invariance
            // holds across SIP rounds.
            let mut lmn = sample.base;
            for &(var, g) in &sample.grad {
                let yv = dz.get(var).copied().unwrap_or(0.0);
                lmn[0] += yv * g[0];
                lmn[1] += yv * g[1];
                lmn[2] += yv * g[2];
            }
            let sl = sample.side * lmn[0];
            let sm = sample.side * lmn[1];
            let sn = sample.side * lmn[2];
            // Minimum eigenvector of `[[sl, sm], [sm, sn]]`: angle `th = 0.5 * atan2(-2 sm, sn - sl)`.
            let th_raw = 0.5 * fmath::atan2(-2.0 * sm, sn - sl);
            let (s_th, c_th) = fmath::sin_cos(th_raw);
            let d_pair = [
                [c_th * c_th, 2.0 * c_th * s_th, s_th * s_th],
                [s_th * s_th, 2.0 * c_th * s_th, c_th * c_th],
            ];
            for d_vec in d_pair {
                let dup = rows.dirs.iter().any(|&ex| {
                    (ex[0] - d_vec[0]).abs() + (ex[1] - d_vec[1]).abs() + (ex[2] - d_vec[2]).abs()
                        < 1.0e-5
                });
                if !dup {
                    rows.dirs.push(d_vec);
                }
            }
            rows.samples.push(sample);
            added += 1;
        }
        if added == 0 {
            break;
        }
    }

    if let Some(updated) = best_hom {
        for (dst, src) in norm_hom.iter_mut().zip(updated) {
            *dst = src;
        }
    }
    Ok(())
}

/// Finds up to `limit` worst continuous violating parameter points `(u, v)` from a [`Bounded`]
/// Bernstein polynomial that failed `bounded_nonneg_metered`, charging `budget` and polling
/// `stop` on every subdivided node.
///
/// Uses worst-child-first search and returns the Greville abscissa of the minimum Bernstein
/// coefficient inside each worst failing leaf box so boundary-adjacent negative slopes
/// (e.g. `1 - 1/(256 * deg)` beside a planar rim) are pinpointed accurately.
fn find_bernstein_violators(
    b: &Bounded,
    eps: f64,
    depth: usize,
    limit: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, f64)>, GeneralHoleError> {
    let threshold = -(eps + b.err);
    let mut leaves: Vec<(f64, f64, f64)> = Vec::new();
    let mut stack: Vec<(usize, f64, f64, f64, f64, Bernstein2)> = Vec::with_capacity(64);
    stack.push((depth, 0.0, 1.0, 0.0, 1.0, b.f.clone()));

    let min_coeff_with_idx = |poly: &Bernstein2| -> (f64, usize) {
        let mut min_c = f64::INFINITY;
        let mut min_i = 0usize;
        for (idx, &c) in poly.coefficients().iter().enumerate() {
            if c < min_c {
                min_c = c;
                min_i = idx;
            }
        }
        (min_c, min_i)
    };

    let mut pops = 0usize;
    while let Some((d, u0, u1, v0, v1, poly)) = stack.pop() {
        stop.check()?;
        budget.charge(1)?;
        pops += 1;
        if pops > 4096 {
            break;
        }
        let (min_c, min_idx) = min_coeff_with_idx(&poly);
        if min_c >= threshold || min_c.is_nan() {
            continue;
        }
        if d == 0 {
            let (du, dv) = poly.degrees();
            let cols = dv + 1;
            let row = min_idx / cols;
            let col = min_idx % cols;
            let u_g = u0 + ((row as f64) / (du.max(1) as f64)) * (u1 - u0);
            let v_g = v0 + ((col as f64) / (dv.max(1) as f64)) * (v1 - v0);
            leaves.push((min_c, u_g, v_g));
            continue;
        }
        let um = 0.5 * (u0 + u1);
        let vm = 0.5 * (v0 + v1);
        let (lo_u, hi_u) = poly.split_u(0.5);
        let (p00, p01) = lo_u.split_v(0.5);
        let (p10, p11) = hi_u.split_v(0.5);
        let mut children = [
            (min_coeff_with_idx(&p00).0, u0, um, v0, vm, p00),
            (min_coeff_with_idx(&p01).0, u0, um, vm, v1, p01),
            (min_coeff_with_idx(&p10).0, um, u1, v0, vm, p10),
            (min_coeff_with_idx(&p11).0, um, u1, vm, v1, p11),
        ];
        // Sort descending by `min_c` so the most negative child is pushed last and popped first.
        children.sort_by(|a, b| b.0.total_cmp(&a.0));
        for (mc, cu0, cu1, cv0, cv1, cpoly) in children {
            if mc < threshold {
                stack.push((d - 1, cu0, cu1, cv0, cv1, cpoly));
            }
        }
    }

    leaves.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut out: Vec<(f64, f64)> = Vec::with_capacity(limit);
    for (_, u, v) in leaves {
        let too_close = out
            .iter()
            .any(|&(ou, ov)| (ou - u).abs() < 5.0e-4 && (ov - v).abs() < 5.0e-4);
        if !too_close {
            out.push((u, v));
            if out.len() >= limit {
                break;
            }
        }
    }
    Ok(out)
}

/// Symmetric, boundary-clustered 1D sample grid for Stage 2's point-sampled convexity QP.
const STAGE2_GRID: [f64; 17] = [
    0.0, 0.005, 0.02, 0.06, 0.12, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.88, 0.94, 0.98, 0.995, 1.0,
];

/// Builds a symmetric angle set over `[0, pi)` (invariant under `u <-> v`, i.e. `th -> pi/2 - th`)
/// combining 24 uniform angles with fine offsets down to `0.1 deg` around `0` and `pi/2` so
/// strongly anisotropic curvatures near Plane/Cylinder boundaries are captured tightly.
fn stage2_directions() -> Vec<[f64; 3]> {
    let mut angles: Vec<f64> = Vec::with_capacity(64);
    for r in 0..24 {
        angles.push(PI * f64::from(r) / 24.0);
    }
    let deg_to_rad = PI / 180.0;
    for &off_deg in &[0.1_f64, 0.25, 0.5, 1.0, 2.0, 4.0] {
        let off = off_deg * deg_to_rad;
        angles.push(off);
        angles.push(PI - off);
        angles.push(0.5 * PI - off);
        angles.push(0.5 * PI + off);
    }
    angles.sort_by(f64::total_cmp);
    angles.dedup_by(|a, b| (*a - *b).abs() < 1.0e-12);
    angles
        .into_iter()
        .map(|th| {
            let (s, c) = fmath::sin_cos(th);
            [c * c, 2.0 * c * s, s * s]
        })
        .collect()
}

/// Exact affine `[l, m, n]` curvature triple at one `(sector, u, v)` sample point.
struct ConvexSample {
    side: f64,
    base: [f64; 3],
    grad: Vec<(usize, [f64; 3])>,
    /// Symmetric 3x3 physical control-point sensitivity Gram matrix
    /// `[c00, c01, c02, c11, c12, c22] = sum_{(i,j) movable} d_lmn_{ij} d_lmn_{ij}^T`.
    /// Strictly independent of the `dz` basis ordering and invariant under cyclic permutation
    /// and mirror reflection of the corner.
    ctrl_gram: [f64; 6],
    margin: f64,
    scale: f64,
}

/// Lazy [`QpRows`] source enforcing `side * d^T Q(u, v; dz) d - t * margin >= 0` with
/// `0 <= t <= 1` over all Stage 2 sample points and directions.
struct PointConvexRows<'a> {
    /// Index of the soft-margin variable `t` (total unknowns = `t_var + 1`).
    t_var: usize,
    dirs: Vec<[f64; 3]>,
    samples: Vec<ConvexSample>,
    sector_signs: Vec<f64>,
    built: AtomicUsize,
    stop: &'a Stop,
}

impl QpRows for PointConvexRows<'_> {
    fn slot_count(&self) -> usize {
        self.samples.len() * self.dirs.len() + 2
    }

    fn rows_built(&self) -> usize {
        self.built.load(Ordering::Relaxed)
    }

    fn row(&self, slot: usize, scratch: &mut Vec<f64>) -> Option<f64> {
        let n_total = self.t_var + 1;
        let sample_slots = self.samples.len() * self.dirs.len();
        if slot == sample_slots {
            // `t >= 0`
            scratch.clear();
            scratch.resize(n_total, 0.0);
            if let Some(s) = scratch.get_mut(self.t_var) {
                *s = 1.0;
            }
            return Some(0.0);
        }
        if slot == sample_slots + 1 {
            // `-t >= -1` (i.e. `t <= 1`)
            scratch.clear();
            scratch.resize(n_total, 0.0);
            if let Some(s) = scratch.get_mut(self.t_var) {
                *s = -1.0;
            }
            return Some(-1.0);
        }

        let n_dirs = self.dirs.len();
        let s_idx = slot / n_dirs;
        let d_idx = slot % n_dirs;
        let sample = self.samples.get(s_idx)?;
        let &[w0, w1, w2] = self.dirs.get(d_idx)?;
        self.built.fetch_add(1, Ordering::Relaxed);

        let cst = sample.side * (w0 * sample.base[0] + w1 * sample.base[1] + w2 * sample.base[2]);
        scratch.clear();
        scratch.resize(n_total, 0.0);
        let mut dmax = 0.0_f64;
        for &(var, g) in &sample.grad {
            let coeff = sample.side * (w0 * g[0] + w1 * g[1] + w2 * g[2]);
            if let Some(slot_v) = scratch.get_mut(var) {
                *slot_v += coeff;
                dmax = dmax.max(slot_v.abs());
            }
        }
        if dmax <= 1.0e-11 * sample.scale || !dmax.is_finite() {
            return None;
        }
        // Cap the soft convexity margin by the basis-independent physical control-point
        // sensitivity `sqrt(w^T ctrl_gram w)` (invariant under every edge permutation and
        // reflection, and surface-agnostic): frozen/unmovable boundary directions (planes,
        // developable cylinder/cone rulings, corner points) never pin global `t` down to ~0,
        // while movable interior and cross-boundary curvatures keep the full positive margin.
        let [c00, c01, c02, c11, c12, c22] = sample.ctrl_gram;
        let phys_sq = (w0 * (c00 * w0 + 2.0 * c01 * w1 + 2.0 * c02 * w2)
            + w1 * (c11 * w1 + 2.0 * c12 * w2)
            + w2 * c22 * w2)
            .max(0.0);
        let row_margin = sample.margin.min(2.6e-3 * sqrt(phys_sq));
        if row_margin > 0.0
            && let Some(slot_t) = scratch.get_mut(self.t_var)
        {
            *slot_t = -row_margin;
            dmax = dmax.max(row_margin);
        }
        for v in scratch.iter_mut() {
            *v /= dmax;
        }
        Some(-cst / dmax)
    }

    fn violated(&self, y: &[f64], tol: f64, taken: &[bool]) -> Result<Vec<(f64, usize)>, QpError> {
        let n_total = self.t_var + 1;
        if y.len() != n_total || taken.len() != self.slot_count() {
            return Err(QpError::Dimensions);
        }
        let t_val = y.get(self.t_var).copied().ok_or(QpError::Defect)?;
        let n_dirs = self.dirs.len();
        let mut out = Vec::new();
        let mut scratch = Vec::new();

        for (s_idx, sample) in self.samples.iter().enumerate() {
            self.stop.check().map_err(|_| QpError::Stopped)?;
            let mut lmn = sample.base;
            let mut mag = [lmn[0].abs(), lmn[1].abs(), lmn[2].abs()];
            for &(var, g) in &sample.grad {
                let yv = y.get(var).copied().ok_or(QpError::Defect)?;
                let t0 = yv * g[0];
                let t1 = yv * g[1];
                let t2 = yv * g[2];
                lmn[0] += t0;
                lmn[1] += t1;
                lmn[2] += t2;
                mag[0] += t0.abs();
                mag[1] += t1.abs();
                mag[2] += t2.abs();
            }
            let eff_margin = t_val * sample.margin;
            // Fast exact 2x2 minimum-eigenvalue skip: since `row_margin <= sample.margin`, when
            // `t_val >= 0` we have `t_val * row_margin <= eff_margin`, so
            // `lambda_min(side * Q) > eff_margin + bound` guarantees every direction is satisfied.
            let sl = sample.side * lmn[0];
            let sm = sample.side * lmn[1];
            let sn = sample.side * lmn[2];
            let tr = sl + sn;
            let diff = sl - sn;
            let rad = sqrt(diff * diff + 4.0 * sm * sm);
            let lam_min = 0.5 * (tr - rad) - eff_margin;
            let mag_sum = mag[0] + 2.0 * mag[1] + mag[2] + eff_margin.abs();
            if t_val >= 0.0
                && lam_min.is_finite()
                && mag_sum.is_finite()
                && lam_min > 1.0e-8 * mag_sum
            {
                continue;
            }

            let base_slot = s_idx * n_dirs;
            for (d_idx, &[w0, w1, w2]) in self.dirs.iter().enumerate() {
                let slot = base_slot + d_idx;
                if taken.get(slot).copied().ok_or(QpError::Defect)? {
                    continue;
                }
                let val = sample.side * (w0 * lmn[0] + w1 * lmn[1] + w2 * lmn[2]) - eff_margin;
                let size =
                    w0.abs() * mag[0] + w1.abs() * mag[1] + w2.abs() * mag[2] + eff_margin.abs();
                if t_val >= 0.0 && val.is_finite() && size.is_finite() && val > 1.0e-9 * size {
                    continue;
                }
                let Some(b) = self.row(slot, &mut scratch) else {
                    continue;
                };
                let mut slack = -b;
                let mut r_size = b.abs();
                for (&c, &yv) in scratch.iter().zip(y) {
                    let t = c * yv;
                    slack += t;
                    r_size += t.abs();
                }
                let adj = slack + ((n_total + 1) as f64) * f64::EPSILON * r_size;
                if adj < -tol || !adj.is_finite() {
                    out.push((adj, slot));
                }
            }
        }

        // Check `t >= 0` and `t <= 1` bound slots.
        let sample_slots = self.samples.len() * n_dirs;
        for (offset, slack_raw) in [(0usize, t_val), (1usize, 1.0 - t_val)] {
            let slot = sample_slots + offset;
            if !taken.get(slot).copied().ok_or(QpError::Defect)?
                && (slack_raw < -tol || !slack_raw.is_finite())
            {
                out.push((slack_raw, slot));
            }
        }
        Ok(out)
    }
}

/// Evaluates all `deg + 1` univariate Bernstein polynomials `B^deg_i(t)` at `t \in [0, 1]`.
fn bernstein_vals(deg: usize, t: f64) -> Vec<f64> {
    let s = 1.0 - t;
    let mut b = vec![0.0_f64; deg + 1];
    if let Some(first) = b.first_mut() {
        *first = 1.0;
    }
    for r in 1..=deg {
        let mut prev = 0.0_f64;
        for slot in b.iter_mut().take(r + 1) {
            let cur = *slot;
            *slot = s * cur + t * prev;
            prev = cur;
        }
    }
    b
}

/// Evaluates `(B^deg_i(t), (B^deg_i)'(t), (B^deg_i)''(t))` for `i = 0..=deg` (`deg >= 2`).
fn bernstein_jet2(deg: usize, t: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let b0 = bernstein_vals(deg, t);
    let bm1 = bernstein_vals(deg - 1, t);
    let bm2 = bernstein_vals(deg - 2, t);
    let d1_f = deg as f64;
    let d2_f = (deg * (deg - 1)) as f64;
    let mut db = vec![0.0_f64; deg + 1];
    let mut d2b = vec![0.0_f64; deg + 1];
    for i in 0..=deg {
        let prev1 = if i > 0 {
            bm1.get(i - 1).copied().unwrap_or(0.0)
        } else {
            0.0
        };
        let curr1 = bm1.get(i).copied().unwrap_or(0.0);
        if let Some(slot) = db.get_mut(i) {
            *slot = d1_f * (prev1 - curr1);
        }
        let prev2 = if i >= 2 {
            bm2.get(i - 2).copied().unwrap_or(0.0)
        } else {
            0.0
        };
        let mid2 = if i >= 1 {
            bm2.get(i - 1).copied().unwrap_or(0.0)
        } else {
            0.0
        };
        let curr2 = bm2.get(i).copied().unwrap_or(0.0);
        if let Some(slot) = d2b.get_mut(i) {
            *slot = d2_f * (prev2 - 2.0 * mid2 + curr2);
        }
    }
    (b0, db, d2b)
}

/// Exact `4 x 4` determinant of row vectors `[a, b, c, d]`.
fn det4(a: Hom4, b: Hom4, c: Hom4, d: Hom4) -> f64 {
    let ab01 = a[0] * b[1] - a[1] * b[0];
    let ab02 = a[0] * b[2] - a[2] * b[0];
    let ab03 = a[0] * b[3] - a[3] * b[0];
    let ab12 = a[1] * b[2] - a[2] * b[1];
    let ab13 = a[1] * b[3] - a[3] * b[1];
    let ab23 = a[2] * b[3] - a[3] * b[2];
    let cd01 = c[0] * d[1] - c[1] * d[0];
    let cd02 = c[0] * d[2] - c[2] * d[0];
    let cd03 = c[0] * d[3] - c[3] * d[0];
    let cd12 = c[1] * d[2] - c[2] * d[1];
    let cd13 = c[1] * d[3] - c[3] * d[1];
    let cd23 = c[2] * d[3] - c[3] * d[2];
    ab01 * cd23 - ab02 * cd13 + ab03 * cd12 + ab12 * cd03 - ab13 * cd02 + ab23 * cd01
}

/// Builds a single [`ConvexSample`] at arbitrary `(u, v) in [0, 1]^2` for sector net `hnet`.
#[allow(clippy::too_many_arguments)]
fn build_convex_sample_from_jets(
    deg: usize,
    e_vec: Vec3,
    is_plane_u: bool,
    is_plane_v: bool,
    hnet: &HomNet,
    zn: &[LinScalar],
    u: f64,
    v: f64,
    bu: &[f64],
    dbu: &[f64],
    d2bu: &[f64],
    bv: &[f64],
    dbv: &[f64],
    d2bv: &[f64],
    expected_sign: Option<f64>,
    accum: &mut [[f64; 3]],
    seen: &mut [bool],
    touched: &mut Vec<usize>,
) -> Option<(ConvexSample, f64)> {
    let m = deg + 1;
    let e_hom: Hom4 = [e_vec.x, e_vec.y, e_vec.z, 0.0];
    let mut h0 = [0.0_f64; 4];
    let mut h0u = [0.0_f64; 4];
    let mut h0v = [0.0_f64; 4];
    let mut h0uu = [0.0_f64; 4];
    let mut h0uv = [0.0_f64; 4];
    let mut h0vv = [0.0_f64; 4];

    for i in 0..m {
        let bi = bu.get(i).copied().unwrap_or(0.0);
        let dbi = dbu.get(i).copied().unwrap_or(0.0);
        let d2bi = d2bu.get(i).copied().unwrap_or(0.0);
        for j in 0..m {
            let bj = bv.get(j).copied().unwrap_or(0.0);
            let dbj = dbv.get(j).copied().unwrap_or(0.0);
            let d2bj = d2bv.get(j).copied().unwrap_or(0.0);
            let pt = hnet.pts.get(i * m + j).copied().unwrap_or([0.0; 4]);
            let w00 = bi * bj;
            let w10 = dbi * bj;
            let w01 = bi * dbj;
            let w20 = d2bi * bj;
            let w11 = dbi * dbj;
            let w02 = bi * d2bj;
            let [p0, p1, p2, p3] = pt;
            h0[0] += w00 * p0;
            h0[1] += w00 * p1;
            h0[2] += w00 * p2;
            h0[3] += w00 * p3;
            h0u[0] += w10 * p0;
            h0u[1] += w10 * p1;
            h0u[2] += w10 * p2;
            h0u[3] += w10 * p3;
            h0v[0] += w01 * p0;
            h0v[1] += w01 * p1;
            h0v[2] += w01 * p2;
            h0v[3] += w01 * p3;
            h0uu[0] += w20 * p0;
            h0uu[1] += w20 * p1;
            h0uu[2] += w20 * p2;
            h0uu[3] += w20 * p3;
            h0uv[0] += w11 * p0;
            h0uv[1] += w11 * p1;
            h0uv[2] += w11 * p2;
            h0uv[3] += w11 * p3;
            h0vv[0] += w02 * p0;
            h0vv[1] += w02 * p1;
            h0vv[2] += w02 * p2;
            h0vv[3] += w02 * p3;
        }
    }

    let o_val = det4(h0, h0u, h0v, e_hom);
    if !(o_val.is_finite() && o_val.abs() > 1.0e-14) {
        return None;
    }
    let sign = if o_val > 0.0 { 1.0 } else { -1.0 };
    if let Some(exp) = expected_sign
        && exp != sign
    {
        return None;
    }

    let base = [
        det4(h0, h0u, h0v, h0uu),
        det4(h0, h0u, h0v, h0uv),
        det4(h0, h0u, h0v, h0vv),
    ];
    let c0 = [
        det4(e_hom, h0u, h0v, h0uu),
        det4(e_hom, h0u, h0v, h0uv),
        det4(e_hom, h0u, h0v, h0vv),
    ];
    let c1 = [
        det4(h0, e_hom, h0v, h0uu),
        det4(h0, e_hom, h0v, h0uv),
        det4(h0, e_hom, h0v, h0vv),
    ];
    let c2 = [
        det4(h0, h0u, e_hom, h0uu),
        det4(h0, h0u, e_hom, h0uv),
        det4(h0, h0u, e_hom, h0vv),
    ];

    let mut scale = base[0].abs().max(base[1].abs()).max(base[2].abs());
    let mut ctrl_gram = [0.0_f64; 6];
    touched.clear();
    for i in 0..m {
        let bi = bu.get(i).copied().unwrap_or(0.0);
        let dbi = dbu.get(i).copied().unwrap_or(0.0);
        let d2bi = d2bu.get(i).copied().unwrap_or(0.0);
        for j in 0..m {
            let idx = i * m + j;
            let Some(z_lin) = zn.get(idx) else {
                continue;
            };
            if z_lin.terms.is_empty() {
                continue;
            }
            let w = hnet.pts.get(idx).map_or(1.0, |p| p[3]);
            let bj = bv.get(j).copied().unwrap_or(0.0);
            let dbj = dbv.get(j).copied().unwrap_or(0.0);
            let d2bj = d2bv.get(j).copied().unwrap_or(0.0);
            let zv = w * bi * bj;
            let zu = w * dbi * bj;
            let zvv_1 = w * bi * dbj;
            let z_sec = [w * d2bi * bj, w * dbi * dbj, w * bi * d2bj];
            let d_lmn = [
                c0[0] * zv + c1[0] * zu + c2[0] * zvv_1 + o_val * z_sec[0],
                c0[1] * zv + c1[1] * zu + c2[1] * zvv_1 + o_val * z_sec[1],
                c0[2] * zv + c1[2] * zu + c2[2] * zvv_1 + o_val * z_sec[2],
            ];
            scale = scale
                .max(d_lmn[0].abs())
                .max(d_lmn[1].abs())
                .max(d_lmn[2].abs());
            ctrl_gram[0] += d_lmn[0] * d_lmn[0];
            ctrl_gram[1] += d_lmn[0] * d_lmn[1];
            ctrl_gram[2] += d_lmn[0] * d_lmn[2];
            ctrl_gram[3] += d_lmn[1] * d_lmn[1];
            ctrl_gram[4] += d_lmn[1] * d_lmn[2];
            ctrl_gram[5] += d_lmn[2] * d_lmn[2];
            for &(var, coeff) in &z_lin.terms {
                if let Some(slot) = accum.get_mut(var) {
                    if let Some(flag) = seen.get_mut(var)
                        && !*flag
                    {
                        *flag = true;
                        touched.push(var);
                    }
                    slot[0] += coeff * d_lmn[0];
                    slot[1] += coeff * d_lmn[1];
                    slot[2] += coeff * d_lmn[2];
                }
            }
        }
    }

    let mut grad = Vec::with_capacity(touched.len());
    for &var in touched.iter() {
        if let Some(flag) = seen.get_mut(var) {
            *flag = false;
        }
        if let Some(slot) = accum.get_mut(var) {
            let g = *slot;
            *slot = [0.0; 3];
            grad.push((var, g));
        }
    }
    // Uniform base convexity margin; `PointConvexRows::row` caps each directional constraint's
    // margin by `2.6e-3 * sqrt(w^T ctrl_gram w)` so frozen/unmovable boundary directions never
    // pin `t` while movable interior and cross-boundary curvatures retain full positive margin.
    let _ = (is_plane_u, is_plane_v, u, v);
    let margin = 2.6e-3 * scale;
    Some((
        ConvexSample {
            side: sign,
            base,
            grad,
            ctrl_gram,
            margin,
            scale: scale.max(1.0e-12),
        },
        sign,
    ))
}

/// Evaluates jets at `(u, v)` and builds a single [`ConvexSample`] for SIP cutting-plane insertion.
#[allow(clippy::too_many_arguments)]
fn build_convex_sample(
    deg: usize,
    e_vec: Vec3,
    is_plane_u: bool,
    is_plane_v: bool,
    hnet: &HomNet,
    zn: &[LinScalar],
    u: f64,
    v: f64,
    sector_sign: f64,
    accum: &mut [[f64; 3]],
    seen: &mut [bool],
    touched: &mut Vec<usize>,
) -> Option<ConvexSample> {
    let (bu, dbu, d2bu) = bernstein_jet2(deg, u);
    let (bv, dbv, d2bv) = bernstein_jet2(deg, v);
    build_convex_sample_from_jets(
        deg,
        e_vec,
        is_plane_u,
        is_plane_v,
        hnet,
        zn,
        u,
        v,
        &bu,
        &dbu,
        &d2bu,
        &bv,
        &dbv,
        &d2bv,
        Some(sector_sign),
        accum,
        seen,
        touched,
    )
    .map(|(s, _)| s)
}

/// Builds the exact affine [`PointConvexRows`] for all `N` sectors on `STAGE2_GRID`.
/// Returns `Ok(None)` if any sector's orientation `o` changes sign across the sample grid.
fn build_point_convex_rows<'a>(
    deg: usize,
    e_vec: Vec3,
    norm_hom: &[HomNet],
    z_nets: &[Vec<LinScalar>],
    t_var: usize,
    budget: &mut Budget,
    stop: &'a Stop,
) -> Result<Option<PointConvexRows<'a>>, GeneralHoleError> {
    let n = norm_hom.len();
    let jets: Vec<(Vec<f64>, Vec<f64>, Vec<f64>)> = STAGE2_GRID
        .iter()
        .map(|&t| bernstein_jet2(deg, t))
        .collect();
    let dirs = stage2_directions();

    let mut samples = Vec::with_capacity(n * STAGE2_GRID.len() * STAGE2_GRID.len());
    let mut sector_signs = Vec::with_capacity(n);
    let mut accum: Vec<[f64; 3]> = vec![[0.0; 3]; t_var];
    let mut seen: Vec<bool> = vec![false; t_var];
    let mut touched: Vec<usize> = Vec::with_capacity(64);

    for (hnet, zn) in norm_hom.iter().zip(z_nets) {
        stop.check()?;
        budget.charge(1)?;
        let is_plane_u = rows_coplanar(hnet, hnet.p.saturating_sub(1), hnet.p);
        let is_plane_v = cols_coplanar(hnet, hnet.q.saturating_sub(1), hnet.q);
        let mut sector_sign: Option<f64> = None;

        for (&u, (bu, dbu, d2bu)) in STAGE2_GRID.iter().zip(&jets) {
            for (&v, (bv, dbv, d2bv)) in STAGE2_GRID.iter().zip(&jets) {
                let Some((sample, sign)) = build_convex_sample_from_jets(
                    deg,
                    e_vec,
                    is_plane_u,
                    is_plane_v,
                    hnet,
                    zn,
                    u,
                    v,
                    bu,
                    dbu,
                    d2bu,
                    bv,
                    dbv,
                    d2bv,
                    sector_sign,
                    &mut accum,
                    &mut seen,
                    &mut touched,
                ) else {
                    return Ok(None);
                };
                sector_sign = Some(sign);
                samples.push(sample);
            }
        }
        sector_signs.push(sector_sign.unwrap_or(1.0));
    }

    Ok(Some(PointConvexRows {
        t_var,
        dirs,
        samples,
        sector_signs,
        built: AtomicUsize::new(0),
        stop,
    }))
}

/// Assembles the `N` sector surfaces into a single manifold B-rep sheet.
#[allow(clippy::too_many_arguments)]
fn assemble_sheet(
    surfaces: Vec<NurbsSurface<3>>,
    side_c0_exact: Vec<bool>,
    local_nets: Vec<HomNet>,
    local_origin: Point3,
    world_shift_err: f64,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<GeneralHoleSheet, GeneralHoleError> {
    let n = surfaces.len();
    let mut draft = Draft::new();
    let shell = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(make_err)?;

    let mut add_vertex = |pt: Point3| -> Result<VertexId, GeneralHoleError> {
        draft.add_vertex(VertexRecord::new(pt)).map_err(make_err)
    };

    let first = surfaces
        .first()
        .ok_or(GeneralHoleError::TooFewSides { count: n })?;
    let centre_pt = Point3::from_array(first.point([0.0, 0.0], [Approach::Above; 2])?);
    let vc = add_vertex(centre_pt)?;

    let mut corners = Vec::with_capacity(n);
    let mut middles = Vec::with_capacity(n);
    for s in &surfaces {
        stop.check()?;
        budget.charge(1)?;
        middles.push(add_vertex(Point3::from_array(
            s.point([1.0, 0.0], [Approach::Below, Approach::Above])?,
        ))?);
        corners.push(add_vertex(Point3::from_array(
            s.point([1.0, 1.0], [Approach::Below; 2])?,
        ))?);
    }

    let mut spokes = Vec::with_capacity(n);
    let mut half_a = Vec::with_capacity(n);
    let mut half_b = Vec::with_capacity(n);

    for k in 0..n {
        stop.check()?;
        budget.charge(1)?;
        let s_k = surfaces
            .get(k)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let s_prev = surfaces
            .get((k + n - 1) % n)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let mk = middles
            .get(k)
            .copied()
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let vk = corners
            .get(k)
            .copied()
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let vk_prev = corners
            .get((k + n - 1) % n)
            .copied()
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;

        spokes.push(iso_edge(&mut draft, s_k, ParamAxis::V, 0.0, [vc, mk])?);
        half_b.push(iso_edge(&mut draft, s_k, ParamAxis::U, 1.0, [mk, vk])?);
        half_a.push(iso_edge(
            &mut draft,
            s_prev,
            ParamAxis::V,
            1.0,
            [mk, vk_prev],
        )?);
    }

    let mut faces = Vec::with_capacity(n);
    for (k, s) in surfaces.iter().enumerate() {
        stop.check()?;
        budget.charge(1)?;
        let next = (k + 1) % n;
        let e_spoke_k = spokes
            .get(k)
            .copied()
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let e_spoke_next = spokes
            .get(next)
            .copied()
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let e_half_b_k = half_b
            .get(k)
            .copied()
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let e_half_a_next = half_a
            .get(next)
            .copied()
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;

        let uses = vec![
            line_use(e_spoke_k, Sense::Forward, [0.0, 0.0], [1.0, 0.0])?,
            line_use(e_half_b_k, Sense::Forward, [1.0, 0.0], [0.0, 1.0])?,
            line_use(e_half_a_next, Sense::Reversed, [0.0, 1.0], [1.0, 0.0])?,
            line_use(e_spoke_next, Sense::Reversed, [0.0, 0.0], [0.0, 1.0])?,
        ];
        let surface = Surface::Nurbs(Arc::new(s.clone()));
        let rec = FaceRecord::new(surface, [shell, shell], vec![LoopRecord::new(uses)]);
        faces.push(draft.add_face(rec).map_err(make_err)?);
    }

    let mut rims = Vec::with_capacity(n);
    for (&a, &b) in half_a.iter().zip(&half_b) {
        rims.push(vec![a, b]);
    }

    let (body, _) = draft
        .finish(&doc)
        .map_err(|un| make_err(MakeError::Defect(Defect::Finish(un.cause))))?;

    Ok(GeneralHoleSheet {
        body,
        faces,
        rims,
        spokes,
        surfaces,
        side_c0_exact,
        local_nets,
        local_origin,
        world_shift_err,
    })
}

/// Adds an edge along an iso-curve of `s` over `[0.0, 1.0]`.
fn iso_edge(
    draft: &mut Draft,
    s: &NurbsSurface<3>,
    axis: ParamAxis,
    param: f64,
    ends: [VertexId; 2],
) -> Result<EdgeId, GeneralHoleError> {
    let curve = Curve::Nurbs(Arc::new(s.iso(axis, param)?));
    let interval =
        Extent1d::new(0.0, 1.0).ok_or_else(|| make_err(MakeError::Defect(Defect::Interval)))?;
    let shape = EdgeShape::Curve { curve, interval };
    draft.add_edge(EdgeGeom::new(shape, ends)).map_err(make_err)
}

/// Builds an [`EdgeUse`] with linear pcurve `origin + t * dir` over `[0.0, 1.0]`.
fn line_use(
    edge: EdgeId,
    sense: Sense,
    origin: [f64; 2],
    dir: [f64; 2],
) -> Result<EdgeUse, GeneralHoleError> {
    let line = Line2::new(Point2::from_array(origin), Vec2::from_array(dir))
        .map_err(|_| make_err(MakeError::Defect(Defect::Interval)))?;
    let interval =
        Extent1d::new(0.0, 1.0).ok_or_else(|| make_err(MakeError::Defect(Defect::Interval)))?;
    let geom = UseGeom::Pcurve {
        curve: Curve2::Line(line),
        interval,
    };
    Ok(EdgeUse::new(edge, sense, geom))
}

fn make_err(e: impl Into<MakeError>) -> GeneralHoleError {
    GeneralHoleError::Sheet(Box::new(PatchError::Make(e.into())))
}

#[cfg(test)]
mod qp_stop_tests {
    use super::*;

    #[test]
    fn point_convex_rows_violated_honours_stop() {
        let stop = Stop::new();
        stop.set();
        let rows = PointConvexRows {
            t_var: 1,
            dirs: vec![[1.0, 0.0, 0.0]],
            samples: vec![ConvexSample {
                side: 1.0,
                base: [-1.0, 0.0, -1.0],
                grad: vec![(0, [1.0, 0.0, 1.0])],
                ctrl_gram: [1.0, 0.0, 0.0, 0.0, 0.0, 1.0],
                margin: 1.0e-3,
                scale: 1.0,
            }],
            sector_signs: vec![1.0],
            built: AtomicUsize::new(0),
            stop: &stop,
        };
        let taken = vec![false; rows.slot_count()];
        let res = rows.violated(&[0.0, 0.0], 1.0e-12, &taken);
        assert_eq!(res, Err(QpError::Stopped));
    }
}
