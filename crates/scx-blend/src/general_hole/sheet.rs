// Written for solidcorex. Apache-2.0.
//! Milestone `H2` — `N`-sector degree-`(5, 5)` rational NURBS sheet builder.
//!
//! Partitions the regular `N`-gon `\Omega_N` into `N` quad sectors
//! `Q_k = (O, M_k, V_k, M_{k+1})` (`k = 0, \dots, N - 1`) and represents each sector as a
//! single degree-`(5, 5)` rational Bézier [`NurbsSurface<3>`]:
//!
//! - Outer boundaries (`u = 1`: `M_k \to V_k` and `v = 1`: `M_{k+1} \to V_k`) are exact
//!   degree-5 elevated rational halves of the boundary curves (`Circle` arcs in normal
//!   rational quadratic form `[1, \cos(\theta/4), 1]`, `Parabola` springs, or `Line` chords),
//!   giving **exact `C^0` watertightness** to all outer seams.
//! - First interior rows (`u`-row `4` and `v`-row `4`) are constrained to the exact neighbour
//!   tangent planes (for planes, projected onto the face plane; for circular cylinder
//!   sections, `w_{4,j} = w_{5,j}` with displacements strictly along the cylinder axis),
//!   giving **exact `G^1` outer tangency**.
//! - Internal spokes (`O \to M_k`, shared as `v = 0` on sector `k` and `u = 0` on sector
//!   `k - 1`) carry shared centre 2nd-order Taylor jets and coupled Hermite cross-spoke
//!   constraints `S^{(k-1)}_u(0, t) + S^{(k)}_v(t, 0) = \alpha_k(t) S'_k(t)`, giving smooth
//!   `G^1` internal joins and centre continuity.
//! - The four strictly interior control points `(2..=3, 2..=3)` per sector are fitted by
//!   least squares to the certified transfinite surface `P(p_k(u, v))`.

use std::sync::Arc;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord,
    RegionId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_make::{Defect, MakeError, PatchError};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::eval::HoleEvaluator;
use super::{GeneralHoleError, GeneralHoleInput, HoleSide, SideOrder};

/// Homogeneous 4D Bézier control point `[w*x, w*y, w*z, w]`.
type Hom4 = [f64; 4];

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
}

/// Outer tangency constraint kind for a side of the hole.
#[derive(Debug, Clone, Copy)]
enum OuterConstraint {
    /// No outer tangency constraint (`G0`).
    Free,
    /// Plane neighbour through `point` with unit normal `normal`.
    Plane { point: Point3, normal: Vec3 },
    /// Cylinder section whose inward rulings run along unit `axis` (pointing into the hole).
    Cylinder { axis: Vec3 },
}

/// Builds the `N`-sector degree-`(5, 5)` rational NURBS sheet for `input` and `eval`.
pub fn build_sheet(
    input: &GeneralHoleInput,
    eval: &HoleEvaluator,
    doc: Document,
) -> Result<GeneralHoleSheet, GeneralHoleError> {
    let n = input.sides.len();
    if n < 3 {
        return Err(GeneralHoleError::TooFewSides { count: n });
    }

    // 1. Exact degree-5 rational Bézier halves for every outer side k = 0..N-1.
    //    left[k]: V_{k-1} -> M_k (first half of side k)
    //    right[k]: M_k -> V_k (second half of side k)
    let mut left_halves = Vec::with_capacity(n);
    let mut right_halves = Vec::with_capacity(n);
    let mut outer_kind = Vec::with_capacity(n);

    for (k, side) in input.sides.iter().enumerate() {
        let (lh, rh) = side_degree5_halves(side, k)?;
        left_halves.push(lh);
        right_halves.push(rh);
        outer_kind.push(classify_outer_constraint(side, eval, k));
    }

    // 2. Initialize the N 6x6 point nets and weight nets.
    let mut pts: Vec<[[Point3; 6]; 6]> = vec![[[Point3::ORIGIN; 6]; 6]; n];
    let mut wts: Vec<[[f64; 6]; 6]> = vec![[[1.0; 6]; 6]; n];

    // Fill outer boundaries (u = 1 => row i = 5; v = 1 => col j = 5) and outer cylinder weights.
    for k in 0..n {
        let rh = right_halves
            .get(k)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let lh_next = left_halves
            .get((k + 1) % n)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let ok_k = outer_kind.get(k).copied().unwrap_or(OuterConstraint::Free);
        let ok_next = outer_kind
            .get((k + 1) % n)
            .copied()
            .unwrap_or(OuterConstraint::Free);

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

        // Match first interior weights to outer weights on cylinder sides for exact tangency.
        if matches!(ok_k, OuterConstraint::Cylinder { .. }) {
            wnet[4] = wnet[5];
        }
        if matches!(ok_next, OuterConstraint::Cylinder { .. }) {
            for w_row in wnet.iter_mut() {
                w_row[4] = w_row[5];
            }
        }
    }

    // 3. Build shared spoke curves S^{(k)}_0..=5 (O -> M_k) for k = 0..N-1.
    let centre_ev = eval.eval([0.0, 0.0]);
    let p_centre = centre_ev.point;
    let mut spokes_pts: Vec<[Point3; 6]> = Vec::with_capacity(n);

    for k in 0..n {
        let mk_hom = right_halves
            .get(k)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?[0];
        let mk = hom_to_pw(mk_hom).0;
        let s0 = eval.eval_sector(k, 0.0, 0.0);
        let s1 = eval.eval_sector(k, 1.0, 0.0);

        let p0 = p_centre;
        let p1 = p_centre + s0.pu * 0.2;
        let p5 = mk;

        let raw_inward = -s1.pu * 0.2;
        let p4 = match outer_kind.get(k).copied().unwrap_or(OuterConstraint::Free) {
            OuterConstraint::Cylinder { axis } => {
                let lam = raw_inward.dot(axis).max(1e-6);
                mk + axis * lam
            }
            OuterConstraint::Plane { point, normal } => {
                project_to_plane(mk + raw_inward, point, normal)
            }
            OuterConstraint::Free => mk + raw_inward,
        };

        let (p2, p3) = fit_spoke_interior(eval, k, p0, p1, p4, p5);
        spokes_pts.push([p0, p1, p2, p3, p4, p5]);
    }

    let dom = eval.domain();
    let c_n = dom.spoke_factor;

    // Enforce even-N alternating sum compatibility on S^{(k)}_2 so the centre twist system
    // (P^{(k)}_{1,1} + P^{(k-1)}_{1,1}) / 2 = S^{(k)}_1 + (4 c_N / 10)(S^{(k)}_2 - S^{(k)}_1)
    // is exact (zero residual at i = 1 along every spoke!).
    if n.is_multiple_of(2) {
        let mut alt_sum = Vec3::ZERO;
        for (k, sp) in spokes_pts.iter().enumerate() {
            let sign = if k.is_multiple_of(2) { 1.0 } else { -1.0 };
            alt_sum += sp[2].to_vec() * sign;
        }
        let corr = alt_sum * (1.0 / (n as f64));
        for (k, sp) in spokes_pts.iter_mut().enumerate() {
            let sign = if k.is_multiple_of(2) { 1.0 } else { -1.0 };
            sp[2] -= corr * sign;
        }
    }

    // Copy shared spokes into sectors k (col j = 0) and k - 1 (row i = 0).
    for k in 0..n {
        let sp = spokes_pts
            .get(k)
            .copied()
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        if let Some(pnet) = pts.get_mut(k) {
            for (row, &pt) in pnet.iter_mut().zip(&sp) {
                row[0] = pt;
            }
        }
        let prev = (k + n - 1) % n;
        if let Some(pnet) = pts.get_mut(prev) {
            pnet[0] = sp;
        }
    }

    // 4. Outer G1 first interior rows: cylinder sides first (fixes (4, 4) cleanly), then planes.
    for k in 0..n {
        let OuterConstraint::Cylinder { axis } =
            outer_kind.get(k).copied().unwrap_or(OuterConstraint::Free)
        else {
            continue;
        };
        let prev = (k + n - 1) % n;

        let (Some(p_k), Some(w_k)) = (pts.get(k), wts.get(k)) else {
            return Err(GeneralHoleError::TooFewSides { count: n });
        };
        let (Some(p_prev), Some(w_prev)) = (pts.get(prev), wts.get(prev)) else {
            return Err(GeneralHoleError::TooFewSides { count: n });
        };

        let lam_right = fit_cylinder_row_u1(eval, k, p_k, w_k, axis);
        let lam_left = fit_cylinder_col_v1(eval, prev, p_prev, w_prev, axis);

        // Exact spoke G1 twist compatibility at t = 1 for alpha_k(t) = c_N (1 - t):
        //   F'(1) = 50 nu_5 (lam_0 - lam_1) axis == -c_N S'_k(1) = 5 c_N lam_0 axis
        //   => lam_1 = lam_0 * (1 - c_N / (10 nu_5)).
        let lam0 = lam_right[0];
        let nu5 = w_k[5][1];
        let lam1_exact = lam0 * (1.0 - c_n / (10.0 * nu5));

        if let Some(pnet) = pts.get_mut(k) {
            let lams = [lam1_exact, lam_right[2], lam_right[3], lam_right[4]];
            let outer = [pnet[5][1], pnet[5][2], pnet[5][3], pnet[5][4]];
            pnet[4][1] = outer[0] + axis * lams[0];
            pnet[4][2] = outer[1] + axis * lams[1];
            pnet[4][3] = outer[2] + axis * lams[2];
            pnet[4][4] = outer[3] + axis * lams[3];
        }
        if let Some(pnet) = pts.get_mut(prev) {
            let lams = [lam1_exact, lam_left[2], lam_left[3], lam_left[4]];
            pnet[1][4] = pnet[1][5] + axis * lams[0];
            pnet[2][4] = pnet[2][5] + axis * lams[1];
            pnet[3][4] = pnet[3][5] + axis * lams[2];
            pnet[4][4] = pnet[4][5] + axis * lams[3];
        }
    }

    // Plane (and Free) outer G1 rows.
    for k in 0..n {
        let kind = outer_kind.get(k).copied().unwrap_or(OuterConstraint::Free);
        if matches!(kind, OuterConstraint::Cylinder { .. }) {
            continue;
        }
        let prev = (k + n - 1) % n;
        let next_is_cyl = matches!(
            outer_kind.get((k + 1) % n).copied(),
            Some(OuterConstraint::Cylinder { .. })
        );
        let prev_is_cyl = matches!(
            outer_kind.get((k + n - 1) % n).copied(),
            Some(OuterConstraint::Cylinder { .. })
        );

        let (Some(p_k), Some(w_k)) = (pts.get(k), wts.get(k)) else {
            return Err(GeneralHoleError::TooFewSides { count: n });
        };
        let fitted_r = fit_plane_row_u1(eval, k, p_k, w_k, !next_is_cyl, kind);
        if let Some(pnet) = pts.get_mut(k) {
            pnet[4][1] = fitted_r[1];
            pnet[4][2] = fitted_r[2];
            pnet[4][3] = fitted_r[3];
            if !next_is_cyl {
                pnet[4][4] = fitted_r[4];
            }
        }

        let (Some(p_prev), Some(w_prev)) = (pts.get(prev), wts.get(prev)) else {
            return Err(GeneralHoleError::TooFewSides { count: n });
        };
        let fitted_l = fit_plane_col_v1(eval, prev, p_prev, w_prev, !prev_is_cyl, kind);
        if let Some(pnet) = pts.get_mut(prev) {
            pnet[1][4] = fitted_l[1];
            pnet[2][4] = fitted_l[2];
            pnet[3][4] = fitted_l[3];
            if !prev_is_cyl {
                pnet[4][4] = fitted_l[4];
            }
        }

        // Exact spoke k G1 twist compatibility at i = 4 for alpha_k(t) = c_N (1 - t):
        //   (P^{(k)}_{4,1} + P^{(prev)}_{1,4}) / 2 = S^{(k)}_4 + (c_N / 10)(S^{(k)}_5 - S^{(k)}_4),
        // which lies strictly in the face plane because both S^{(k)}_4 and S^{(k)}_5 do!
        let sp = spokes_pts
            .get(k)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let target_mid = sp[4] + (sp[5] - sp[4]) * (0.1 * c_n);
        let pr = pts
            .get(k)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?[4][1];
        let pl = pts
            .get(prev)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?[1][4];
        let shift = target_mid - pr.midpoint(pl);
        if let Some(pnet) = pts.get_mut(k) {
            pnet[4][1] += shift;
            if let OuterConstraint::Plane { point, normal } = kind {
                pnet[4][1] = project_to_plane(pnet[4][1], point, normal);
            }
        }
        if let Some(pnet) = pts.get_mut(prev) {
            pnet[1][4] += shift;
            if let OuterConstraint::Plane { point, normal } = kind {
                pnet[1][4] = project_to_plane(pnet[1][4], point, normal);
            }
        }
    }

    // 5. Centre twist points P^{(k)}_{1, 1}: project the exact Hessian targets onto the
    //    exact cyclic G1 system (P^{(k)}_{1,1} + P^{(k-1)}_{1,1}) / 2 = r_k.
    let (pxx, pxy, pyy) = centre_hessian(eval);
    let mut hess_11 = Vec::with_capacity(n);
    let mut r_targets = Vec::with_capacity(n);
    for k in 0..n {
        let mk = dom.midpoints.get(k).copied().unwrap_or([0.0; 2]);
        let mk1 = dom.midpoints.get((k + 1) % n).copied().unwrap_or([0.0; 2]);
        let vk = dom.corners.get(k).copied().unwrap_or([0.0; 2]);
        let bil = [vk[0] - mk[0] - mk1[0], vk[1] - mk[1] - mk1[1]];
        let p_uv = centre_ev.px * bil[0]
            + centre_ev.py * bil[1]
            + pxx * (mk[0] * mk1[0])
            + pxy * (mk[0] * mk1[1] + mk[1] * mk1[0])
            + pyy * (mk[1] * mk1[1]);
        let pnet = pts
            .get(k)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let p10 = pnet[1][0];
        let p01 = pnet[0][1];
        hess_11.push(p_centre + (p10 - p_centre) + (p01 - p_centre) + p_uv * 0.04);

        let sp = spokes_pts
            .get(k)
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        r_targets.push(sp[1] + (sp[2] - sp[1]) * (0.4 * c_n));
    }

    let exact_11 = solve_cyclic_midpoints(&r_targets, &hess_11);
    for (k, &pt11) in exact_11.iter().enumerate() {
        if let Some(pnet) = pts.get_mut(k) {
            pnet[1][1] = pt11;
        }
    }

    // 6. Coupled G1 cross-spoke control points (P^{(k)}_{i, 1}, P^{(prev)}_{1, i}) for i = 2, 3.
    for k in 0..n {
        let prev = (k + n - 1) % n;
        let sp = spokes_pts
            .get(k)
            .copied()
            .ok_or(GeneralHoleError::TooFewSides { count: n })?;
        let (Some(p_k), Some(w_k), Some(p_prev)) = (pts.get(k), wts.get(k), pts.get(prev)) else {
            return Err(GeneralHoleError::TooFewSides { count: n });
        };
        let nu = [
            w_k[0][1], w_k[1][1], w_k[2][1], w_k[3][1], w_k[4][1], w_k[5][1],
        ];
        let p_pos = [
            p_k[0][1],
            p_k[1][1],
            Point3::ORIGIN,
            Point3::ORIGIN,
            p_k[4][1],
            p_k[5][1],
        ];
        let p_neg = [
            p_prev[1][0],
            p_prev[1][1],
            Point3::ORIGIN,
            Point3::ORIGIN,
            p_prev[1][4],
            p_prev[1][5],
        ];
        let (pos_23, neg_23) = solve_spoke_g1_rows(eval, k, prev, &sp, &nu, &p_pos, &p_neg, c_n);
        if let Some(pnet) = pts.get_mut(k) {
            pnet[2][1] = pos_23[0];
            pnet[3][1] = pos_23[1];
        }
        if let Some(pnet) = pts.get_mut(prev) {
            pnet[1][2] = neg_23[0];
            pnet[1][3] = neg_23[1];
        }
    }

    // 7. Least-squares interior fit for the 4 free interior points (2..=3, 2..=3) per sector.
    for k in 0..n {
        let (Some(p_k), Some(w_k)) = (pts.get(k), wts.get(k)) else {
            return Err(GeneralHoleError::TooFewSides { count: n });
        };
        let interior = fit_sector_interior(eval, k, p_k, w_k);
        if let Some(pnet) = pts.get_mut(k) {
            pnet[2][2] = interior[0];
            pnet[3][2] = interior[1];
            pnet[2][3] = interior[2];
            pnet[3][3] = interior[3];
        }
    }

    // 8. Construct the N rational degree-(5, 5) NurbsSurface<3> patches.
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0];
    let mut surfaces = Vec::with_capacity(n);
    for (k, (pnet, wnet)) in pts.iter().zip(&wts).enumerate() {
        let ku = KnotVector::new(5, knots.clone())
            .map_err(|_| GeneralHoleError::DegenerateBoundary { side: k })?;
        let kv = KnotVector::new(5, knots.clone())
            .map_err(|_| GeneralHoleError::DegenerateBoundary { side: k })?;
        let mut weighted_vec = Vec::with_capacity(36);
        let mut weight_vec = Vec::with_capacity(36);
        for (p_row, w_row) in pnet.iter().zip(wnet) {
            for (&pt, &w) in p_row.iter().zip(w_row) {
                weighted_vec.push([pt.x * w, pt.y * w, pt.z * w]);
                weight_vec.push(w);
            }
        }
        let weighted_net = Net::new(6, 6, weighted_vec)?;
        let weight_net = Net::new(6, 6, weight_vec)?;
        surfaces.push(NurbsSurface::from_homogeneous(
            ku,
            kv,
            weighted_net,
            weight_net,
        )?);
    }

    // 9. Assemble the topological B-rep sheet.
    assemble_sheet(surfaces, doc)
}

/// Converts a single [`HoleSide`] into its exact left (`V_{k-1} \to M_k`) and right
/// (`M_k \to V_k`) degree-5 rational Bézier halves.
fn side_degree5_halves(
    side: &HoleSide,
    idx: usize,
) -> Result<([Hom4; 6], [Hom4; 6]), GeneralHoleError> {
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
        _ => {
            let half_dt = 0.5 * (t1 - t0);
            let j0 = side.curve.jet::<1>(t0, Approach::Above);
            let jm = side.curve.jet::<1>(tm, Approach::Above);
            let j1 = side.curve.jet::<1>(t1, Approach::Below);
            let p1 = p + j0.d[0] * (half_dt / 3.0);
            let p2 = m - jm.d[0] * (half_dt / 3.0);
            let q1 = m + jm.d[0] * (half_dt / 3.0);
            let q2 = q - j1.d[0] * (half_dt / 3.0);
            let l3 = [
                [p.x, p.y, p.z, 1.0],
                [p1.x, p1.y, p1.z, 1.0],
                [p2.x, p2.y, p2.z, 1.0],
                [m.x, m.y, m.z, 1.0],
            ];
            let r3 = [
                [m.x, m.y, m.z, 1.0],
                [q1.x, q1.y, q1.z, 1.0],
                [q2.x, q2.y, q2.z, 1.0],
                [q.x, q.y, q.z, 1.0],
            ];
            return Ok((elevate_3_to_5(l3), elevate_3_to_5(r3)));
        }
    };

    Ok((elevate_2_to_5(q_left), elevate_2_to_5(q_right)))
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

/// Classifies the outer tangency constraint for side `k`.
fn classify_outer_constraint(side: &HoleSide, eval: &HoleEvaluator, k: usize) -> OuterConstraint {
    if side.order == SideOrder::G0 {
        return OuterConstraint::Free;
    }
    match &side.neighbour {
        Surface::Plane(pl) => {
            let n = pl.frame().z().as_vec();
            OuterConstraint::Plane {
                point: pl.frame().origin(),
                normal: if side.outward_flip { -n } else { n },
            }
        }
        Surface::Cylinder(cyl) => {
            let raw_axis = cyl.frame().z().as_vec();
            let s1 = eval.eval_sector(k, 1.0, 0.0);
            let axis = if (-s1.pu).dot(raw_axis) >= 0.0 {
                raw_axis
            } else {
                -raw_axis
            };
            OuterConstraint::Cylinder { axis }
        }
        _ => OuterConstraint::Free,
    }
}

/// Projects `pt` orthogonally onto the plane through `plane_pt` with unit normal `normal`.
#[inline]
fn project_to_plane(pt: Point3, plane_pt: Point3, normal: Vec3) -> Point3 {
    let off = (pt - plane_pt).dot(normal);
    pt - normal * off
}

/// Evaluates the degree-5 Bernstein basis `B_0^5(t), \dots, B_5^5(t)`.
#[inline]
fn bernstein5(t: f64) -> [f64; 6] {
    let u = 1.0 - t;
    let u2 = u * u;
    let u3 = u2 * u;
    let u4 = u3 * u;
    let u5 = u4 * u;
    let t2 = t * t;
    let t3 = t2 * t;
    let t4 = t3 * t;
    let t5 = t4 * t;
    [
        u5,
        5.0 * u4 * t,
        10.0 * u3 * t2,
        10.0 * u2 * t3,
        5.0 * u * t4,
        t5,
    ]
}

/// Evaluates the degree-4 Bernstein basis `B_0^4(t), \dots, B_4^4(t)`.
#[inline]
fn bernstein4(t: f64) -> [f64; 5] {
    let u = 1.0 - t;
    let u2 = u * u;
    let u3 = u2 * u;
    let u4 = u3 * u;
    let t2 = t * t;
    let t3 = t2 * t;
    let t4 = t3 * t;
    [u4, 4.0 * u3 * t, 6.0 * u2 * t2, 4.0 * u * t3, t4]
}

/// Accumulates `a += row^T * row` and `b += row^T * rhs` for a `K`-variable normal equation.
#[inline]
fn accum_normal<const K: usize>(a: &mut [[f64; K]; K], b: &mut [f64; K], row: &[f64; K], rhs: f64) {
    for ((a_row, b_val), &r_val) in a.iter_mut().zip(b.iter_mut()).zip(row) {
        for (a_cell, &c_val) in a_row.iter_mut().zip(row) {
            *a_cell += r_val * c_val;
        }
        *b_val += r_val * rhs;
    }
}

/// Accumulates 3D RHS vectors into normal equations for a `K`-variable least-squares fit.
#[inline]
fn accum_normal_3d<const K: usize>(
    a: &mut [[f64; K]; K],
    bx: &mut [f64; K],
    by: &mut [f64; K],
    bz: &mut [f64; K],
    row: &[f64; K],
    rhs: Vec3,
) {
    for ((((a_row, vx), vy), vz), &r_val) in a
        .iter_mut()
        .zip(bx.iter_mut())
        .zip(by.iter_mut())
        .zip(bz.iter_mut())
        .zip(row)
    {
        for (a_cell, &c_val) in a_row.iter_mut().zip(row) {
            *a_cell += r_val * c_val;
        }
        *vx += r_val * rhs.x;
        *vy += r_val * rhs.y;
        *vz += r_val * rhs.z;
    }
}

/// Fits the two interior spoke control points `(p2, p3)` to `P(p_k(t, 0))`.
fn fit_spoke_interior(
    eval: &HoleEvaluator,
    k: usize,
    p0: Point3,
    p1: Point3,
    p4: Point3,
    p5: Point3,
) -> (Point3, Point3) {
    const SAMPLES: [f64; 5] = [0.2, 0.35, 0.5, 0.65, 0.8];
    let mut a = [[0.0; 2]; 2];
    let mut bx = [0.0; 2];
    let mut by = [0.0; 2];
    let mut bz = [0.0; 2];

    for &t in &SAMPLES {
        let b = bernstein5(t);
        let target = eval.eval_sector(k, t, 0.0).point;
        let known =
            p0.to_vec() * b[0] + p1.to_vec() * b[1] + p4.to_vec() * b[4] + p5.to_vec() * b[5];
        let rhs = target.to_vec() - known;
        accum_normal_3d(&mut a, &mut bx, &mut by, &mut bz, &[b[2], b[3]], rhs);
    }

    let x = solve_2x2(a, bx);
    let y = solve_2x2(a, by);
    let z = solve_2x2(a, bz);
    (Point3::new(x[0], y[0], z[0]), Point3::new(x[1], y[1], z[1]))
}

/// Fits scalar cylinder-axis displacements `\lambda_1..=\lambda_4` along row `i = 4` (`u = 1`)
/// of sector `k`.
fn fit_cylinder_row_u1(
    eval: &HoleEvaluator,
    k: usize,
    pnet: &[[Point3; 6]; 6],
    wnet: &[[f64; 6]; 6],
    axis: Vec3,
) -> [f64; 6] {
    const SAMPLES: [f64; 7] = [0.1, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9];
    let lam0 = (pnet[4][0] - pnet[5][0]).dot(axis);
    let lam5 = (pnet[4][5] - pnet[5][5]).dot(axis);

    let mut a = [[0.0; 4]; 4];
    let mut rhs = [0.0; 4];

    for &v in &SAMPLES {
        let bv = bernstein5(v);
        let w_edge: f64 = bv.iter().zip(&wnet[5]).map(|(&b, &w)| b * w).sum();
        let target_pu = eval.eval_sector(k, 1.0, v).pu;
        let target_val = (w_edge * 0.2) * (-target_pu.dot(axis));
        let known = bv[0] * wnet[5][0] * lam0 + bv[5] * wnet[5][5] * lam5;
        let coeffs = [
            bv[1] * wnet[5][1],
            bv[2] * wnet[5][2],
            bv[3] * wnet[5][3],
            bv[4] * wnet[5][4],
        ];
        accum_normal(&mut a, &mut rhs, &coeffs, target_val - known);
    }

    let sol = solve_4x4(a, rhs);
    [lam0, sol[0], sol[1], sol[2], sol[3], lam5]
}

/// Fits scalar cylinder-axis displacements `lam_1..=lam_4` along col `j = 4` (`v = 1`)
/// of sector `prev`.
fn fit_cylinder_col_v1(
    eval: &HoleEvaluator,
    prev: usize,
    pnet: &[[Point3; 6]; 6],
    wnet: &[[f64; 6]; 6],
    axis: Vec3,
) -> [f64; 6] {
    const SAMPLES: [f64; 7] = [0.1, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9];
    let lam0 = (pnet[0][4] - pnet[0][5]).dot(axis);
    let lam5 = (pnet[5][4] - pnet[5][5]).dot(axis);

    let mut a = [[0.0; 4]; 4];
    let mut rhs = [0.0; 4];

    for &u in &SAMPLES {
        let bu = bernstein5(u);
        let w_edge: f64 = bu.iter().zip(wnet.iter()).map(|(&b, wr)| b * wr[5]).sum();
        let target_pv = eval.eval_sector(prev, u, 1.0).pv;
        let target_val = (w_edge * 0.2) * (-target_pv.dot(axis));
        let known = bu[0] * wnet[0][5] * lam0 + bu[5] * wnet[5][5] * lam5;
        let coeffs = [
            bu[1] * wnet[1][5],
            bu[2] * wnet[2][5],
            bu[3] * wnet[3][5],
            bu[4] * wnet[4][5],
        ];
        accum_normal(&mut a, &mut rhs, &coeffs, target_val - known);
    }

    let sol = solve_4x4(a, rhs);
    [lam0, sol[0], sol[1], sol[2], sol[3], lam5]
}

/// Fits plane/free row `i = 4` (`u = 1`) of sector `k` to `d_u (P o p_k)(1, v)`.
fn fit_plane_row_u1(
    eval: &HoleEvaluator,
    k: usize,
    pnet: &[[Point3; 6]; 6],
    wnet: &[[f64; 6]; 6],
    fit_j4: bool,
    kind: OuterConstraint,
) -> [Point3; 6] {
    const SAMPLES: [f64; 7] = [0.1, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9];
    let mut a4 = [[0.0; 4]; 4];
    let mut bx4 = [0.0; 4];
    let mut by4 = [0.0; 4];
    let mut bz4 = [0.0; 4];
    let mut a3 = [[0.0; 3]; 3];
    let mut bx3 = [0.0; 3];
    let mut by3 = [0.0; 3];
    let mut bz3 = [0.0; 3];

    for &v in &SAMPLES {
        let bv = bernstein5(v);
        let mut w_edge = 0.0;
        let mut s_edge = Vec3::ZERO;
        for ((&b, &pt), &w) in bv.iter().zip(&pnet[5]).zip(&wnet[5]) {
            w_edge += b * w;
            s_edge += pt.to_vec() * (b * w);
        }
        s_edge *= 1.0 / w_edge;

        let w4_sum: f64 = bv.iter().zip(&wnet[4]).map(|(&b, &w)| b * w).sum();
        let target_pu = eval.eval_sector(k, 1.0, v).pu;
        let mut rhs = s_edge * w4_sum - target_pu * (w_edge * 0.2);

        rhs -= pnet[4][0].to_vec() * (bv[0] * wnet[4][0]);
        rhs -= pnet[4][5].to_vec() * (bv[5] * wnet[4][5]);
        if !fit_j4 {
            rhs -= pnet[4][4].to_vec() * (bv[4] * wnet[4][4]);
        }

        if fit_j4 {
            let coeffs = [
                bv[1] * wnet[4][1],
                bv[2] * wnet[4][2],
                bv[3] * wnet[4][3],
                bv[4] * wnet[4][4],
            ];
            accum_normal_3d(&mut a4, &mut bx4, &mut by4, &mut bz4, &coeffs, rhs);
        } else {
            let coeffs = [bv[1] * wnet[4][1], bv[2] * wnet[4][2], bv[3] * wnet[4][3]];
            accum_normal_3d(&mut a3, &mut bx3, &mut by3, &mut bz3, &coeffs, rhs);
        }
    }

    let proj = |pt: Point3| match kind {
        OuterConstraint::Plane { point, normal } => project_to_plane(pt, point, normal),
        _ => pt,
    };

    let mut out = [Point3::ORIGIN; 6];
    out[0] = pnet[4][0];
    out[4] = pnet[4][4];
    out[5] = pnet[4][5];
    if fit_j4 {
        let sx = solve_4x4(a4, bx4);
        let sy = solve_4x4(a4, by4);
        let sz = solve_4x4(a4, bz4);
        out[1] = proj(Point3::new(sx[0], sy[0], sz[0]));
        out[2] = proj(Point3::new(sx[1], sy[1], sz[1]));
        out[3] = proj(Point3::new(sx[2], sy[2], sz[2]));
        out[4] = proj(Point3::new(sx[3], sy[3], sz[3]));
    } else {
        let sx = solve_3x3(a3, bx3);
        let sy = solve_3x3(a3, by3);
        let sz = solve_3x3(a3, bz3);
        out[1] = proj(Point3::new(sx[0], sy[0], sz[0]));
        out[2] = proj(Point3::new(sx[1], sy[1], sz[1]));
        out[3] = proj(Point3::new(sx[2], sy[2], sz[2]));
    }
    out
}

/// Fits plane/free col `j = 4` (`v = 1`) of sector `prev` to `\partial_v (P \circ p_{\text{prev}})(u, 1)`.
fn fit_plane_col_v1(
    eval: &HoleEvaluator,
    prev: usize,
    pnet: &[[Point3; 6]; 6],
    wnet: &[[f64; 6]; 6],
    fit_i4: bool,
    kind: OuterConstraint,
) -> [Point3; 6] {
    const SAMPLES: [f64; 7] = [0.1, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9];
    let mut a4 = [[0.0; 4]; 4];
    let mut bx4 = [0.0; 4];
    let mut by4 = [0.0; 4];
    let mut bz4 = [0.0; 4];
    let mut a3 = [[0.0; 3]; 3];
    let mut bx3 = [0.0; 3];
    let mut by3 = [0.0; 3];
    let mut bz3 = [0.0; 3];

    for &u in &SAMPLES {
        let bu = bernstein5(u);
        let mut w_edge = 0.0;
        let mut s_edge = Vec3::ZERO;
        for ((&b, p_row), w_row) in bu.iter().zip(pnet.iter()).zip(wnet.iter()) {
            w_edge += b * w_row[5];
            s_edge += p_row[5].to_vec() * (b * w_row[5]);
        }
        s_edge *= 1.0 / w_edge;

        let w4_sum: f64 = bu.iter().zip(wnet.iter()).map(|(&b, wr)| b * wr[4]).sum();
        let target_pv = eval.eval_sector(prev, u, 1.0).pv;
        let mut rhs = s_edge * w4_sum - target_pv * (w_edge * 0.2);

        rhs -= pnet[0][4].to_vec() * (bu[0] * wnet[0][4]);
        rhs -= pnet[5][4].to_vec() * (bu[5] * wnet[5][4]);
        if !fit_i4 {
            rhs -= pnet[4][4].to_vec() * (bu[4] * wnet[4][4]);
        }

        if fit_i4 {
            let coeffs = [
                bu[1] * wnet[1][4],
                bu[2] * wnet[2][4],
                bu[3] * wnet[3][4],
                bu[4] * wnet[4][4],
            ];
            accum_normal_3d(&mut a4, &mut bx4, &mut by4, &mut bz4, &coeffs, rhs);
        } else {
            let coeffs = [bu[1] * wnet[1][4], bu[2] * wnet[2][4], bu[3] * wnet[3][4]];
            accum_normal_3d(&mut a3, &mut bx3, &mut by3, &mut bz3, &coeffs, rhs);
        }
    }

    let proj = |pt: Point3| match kind {
        OuterConstraint::Plane { point, normal } => project_to_plane(pt, point, normal),
        _ => pt,
    };

    let mut out = [Point3::ORIGIN; 6];
    out[0] = pnet[0][4];
    out[4] = pnet[4][4];
    out[5] = pnet[5][4];
    if fit_i4 {
        let sx = solve_4x4(a4, bx4);
        let sy = solve_4x4(a4, by4);
        let sz = solve_4x4(a4, bz4);
        out[1] = proj(Point3::new(sx[0], sy[0], sz[0]));
        out[2] = proj(Point3::new(sx[1], sy[1], sz[1]));
        out[3] = proj(Point3::new(sx[2], sy[2], sz[2]));
        out[4] = proj(Point3::new(sx[3], sy[3], sz[3]));
    } else {
        let sx = solve_3x3(a3, bx3);
        let sy = solve_3x3(a3, by3);
        let sz = solve_3x3(a3, bz3);
        out[1] = proj(Point3::new(sx[0], sy[0], sz[0]));
        out[2] = proj(Point3::new(sx[1], sy[1], sz[1]));
        out[3] = proj(Point3::new(sx[2], sy[2], sz[2]));
    }
    out
}

/// Computes the 2nd partial derivatives `(P_xx, P_xy, P_yy)` at the centre `O = (0, 0)`
/// via central differences of the exact analytic gradient `(P_x, P_y)`.
fn centre_hessian(eval: &HoleEvaluator) -> (Vec3, Vec3, Vec3) {
    const H: f64 = 1.0e-6;
    let inv_2h = 0.5 / H;
    let ex_p = eval.eval([H, 0.0]);
    let ex_m = eval.eval([-H, 0.0]);
    let ey_p = eval.eval([0.0, H]);
    let ey_m = eval.eval([0.0, -H]);

    let pxx = (ex_p.px - ex_m.px) * inv_2h;
    let pxy = ((ex_p.py - ex_m.py) + (ey_p.px - ey_m.px)) * (0.5 * inv_2h);
    let pyy = (ey_p.py - ey_m.py) * inv_2h;
    (pxx, pxy, pyy)
}

/// Solves the cyclic midpoint system `(x_k + x_{k-1}) / 2 = r_k` for `k = 0..N`
/// (taking the minimum-norm projection from `targets` when `N` is even).
fn solve_cyclic_midpoints(r: &[Point3], targets: &[Point3]) -> Vec<Point3> {
    let n = r.len();
    if n == 0 {
        return Vec::new();
    }
    let mut x = Vec::with_capacity(n);
    let x0 = if n.is_multiple_of(2) {
        targets.first().copied().unwrap_or(Point3::ORIGIN)
    } else {
        let mut acc = r.first().copied().unwrap_or(Point3::ORIGIN).to_vec();
        for (j, &rj) in r.iter().enumerate().skip(1) {
            let sign = if j.is_multiple_of(2) { -1.0 } else { 1.0 };
            acc += rj.to_vec() * sign;
        }
        Point3::ORIGIN + acc
    };
    x.push(x0);
    for k in 1..n {
        let rk = r.get(k).copied().unwrap_or(Point3::ORIGIN).to_vec();
        let prev = x.get(k - 1).copied().unwrap_or(Point3::ORIGIN).to_vec();
        x.push(Point3::ORIGIN + (rk * 2.0 - prev));
    }
    if n.is_multiple_of(2) {
        let mut delta = Vec3::ZERO;
        for (k, (&xk, &tk)) in x.iter().zip(targets).enumerate() {
            let sign = if k.is_multiple_of(2) { 1.0 } else { -1.0 };
            delta += (tk - xk) * sign;
        }
        let shift = delta * (1.0 / (n as f64));
        for (k, xk) in x.iter_mut().enumerate() {
            let sign = if k.is_multiple_of(2) { 1.0 } else { -1.0 };
            *xk += shift * sign;
        }
    }
    x
}

/// Solves for the coupled cross-spoke control points `(P^{(k)}_{2..=3, 1}, P^{(prev)}_{1, 2..=3})`
/// along spoke `k` so that `S^{(prev)}_u(0, t) + S^{(k)}_v(t, 0) = c_N (1 - t) S'_k(t)` holds
/// across `[0, 1]` while the antisymmetric difference matches the transfinite surface.
fn solve_spoke_g1_rows(
    eval: &HoleEvaluator,
    k: usize,
    prev: usize,
    sp: &[Point3; 6],
    nu: &[f64; 6],
    p_pos: &[Point3; 6],
    p_neg: &[Point3; 6],
    c_n: f64,
) -> ([Point3; 2], [Point3; 2]) {
    const SAMPLES: [f64; 9] = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9];
    let mut a_q = [[0.0; 2]; 2];
    let mut qx = [0.0; 2];
    let mut qy = [0.0; 2];
    let mut qz = [0.0; 2];

    let mut a_s = [[0.0; 2]; 2];
    let mut sx = [0.0; 2];
    let mut sy = [0.0; 2];
    let mut sz = [0.0; 2];

    let q0 = (p_pos[0] - p_neg[0]) * 0.5;
    let q1 = (p_pos[1] - p_neg[1]) * 0.5;
    let q4 = (p_pos[4] - p_neg[4]) * 0.5;
    let q5 = (p_pos[5] - p_neg[5]) * 0.5;

    let s0 = (p_pos[0].to_vec() + p_neg[0].to_vec()) * 0.5;
    let s1 = (p_pos[1].to_vec() + p_neg[1].to_vec()) * 0.5;
    let s4 = (p_pos[4].to_vec() + p_neg[4].to_vec()) * 0.5;
    let s5 = (p_pos[5].to_vec() + p_neg[5].to_vec()) * 0.5;

    let d_sp = [
        sp[1] - sp[0],
        sp[2] - sp[1],
        sp[3] - sp[2],
        sp[4] - sp[3],
        sp[5] - sp[4],
    ];

    for &t in &SAMPLES {
        let b5 = bernstein5(t);
        let b4 = bernstein4(t);

        let sk_t = sp
            .iter()
            .zip(&b5)
            .fold(Vec3::ZERO, |acc, (&p, &b)| acc + p.to_vec() * b);
        let sk_prime_t = d_sp
            .iter()
            .zip(&b4)
            .fold(Vec3::ZERO, |acc, (&d, &b)| acc + d * (5.0 * b));

        let c_q = [b5[2] * nu[2], b5[3] * nu[3]];

        // Antisymmetric fit.
        let ev_k = eval.eval_sector(k, t, 0.0);
        let ev_prev = eval.eval_sector(prev, 0.0, t);
        let target_diff = (ev_k.pv - ev_prev.pu) * 0.1;
        let known_q = q0 * (b5[0] * nu[0])
            + q1 * (b5[1] * nu[1])
            + q4 * (b5[4] * nu[4])
            + q5 * (b5[5] * nu[5]);
        accum_normal_3d(
            &mut a_q,
            &mut qx,
            &mut qy,
            &mut qz,
            &c_q,
            target_diff - known_q,
        );

        // Symmetric G1 constraint with exact linear alpha_k(t) = c_N (1 - t).
        let alpha_t = c_n * (1.0 - t);
        let nu_sum: f64 = b5.iter().zip(nu).map(|(&b, &w)| b * w).sum();
        let target_s = sk_t * nu_sum + sk_prime_t * (0.1 * alpha_t);
        let known_s = s0 * (b5[0] * nu[0])
            + s1 * (b5[1] * nu[1])
            + s4 * (b5[4] * nu[4])
            + s5 * (b5[5] * nu[5]);
        accum_normal_3d(
            &mut a_s,
            &mut sx,
            &mut sy,
            &mut sz,
            &c_q,
            target_s - known_s,
        );
    }

    let sol_qx = solve_2x2(a_q, qx);
    let sol_qy = solve_2x2(a_q, qy);
    let sol_qz = solve_2x2(a_q, qz);

    let sol_sx = solve_2x2(a_s, sx);
    let sol_sy = solve_2x2(a_s, sy);
    let sol_sz = solve_2x2(a_s, sz);

    let q2 = Vec3::new(sol_qx[0], sol_qy[0], sol_qz[0]);
    let q3 = Vec3::new(sol_qx[1], sol_qy[1], sol_qz[1]);
    let s2 = Point3::new(sol_sx[0], sol_sy[0], sol_sz[0]);
    let s3 = Point3::new(sol_sx[1], sol_sy[1], sol_sz[1]);

    ([s2 + q2, s3 + q3], [s2 - q2, s3 - q3])
}

/// Fits the 4 strictly interior points `[(2,2), (3,2), (2,3), (3,3)]` of sector `k` by
/// least squares to `P(p_k(u, v))`.
fn fit_sector_interior(
    eval: &HoleEvaluator,
    k: usize,
    pnet: &[[Point3; 6]; 6],
    wnet: &[[f64; 6]; 6],
) -> [Point3; 4] {
    const GRID: [f64; 5] = [0.2, 0.35, 0.5, 0.65, 0.8];

    let mut a = [[0.0; 4]; 4];
    let mut bx = [0.0; 4];
    let mut by = [0.0; 4];
    let mut bz = [0.0; 4];

    for &u in &GRID {
        let bu = bernstein5(u);
        for &v in &GRID {
            let bv = bernstein5(v);
            let target = eval.eval_sector(k, u, v).point;

            let mut w_tot = 0.0;
            let mut known = Vec3::ZERO;
            for (i, ((&bui, p_row), w_row)) in bu.iter().zip(pnet).zip(wnet).enumerate() {
                for (j, ((&bvj, &pt), &w)) in bv.iter().zip(p_row).zip(w_row).enumerate() {
                    let b = bui * bvj * w;
                    w_tot += b;
                    let is_free = (i == 2 || i == 3) && (j == 2 || j == 3);
                    if !is_free {
                        known += pt.to_vec() * b;
                    }
                }
            }
            let rhs = target.to_vec() * w_tot - known;
            let row = [
                bu[2] * bv[2] * wnet[2][2],
                bu[3] * bv[2] * wnet[3][2],
                bu[2] * bv[3] * wnet[2][3],
                bu[3] * bv[3] * wnet[3][3],
            ];
            accum_normal_3d(&mut a, &mut bx, &mut by, &mut bz, &row, rhs);
        }
    }

    let sx = solve_4x4(a, bx);
    let sy = solve_4x4(a, by);
    let sz = solve_4x4(a, bz);
    [
        Point3::new(sx[0], sy[0], sz[0]),
        Point3::new(sx[1], sy[1], sz[1]),
        Point3::new(sx[2], sy[2], sz[2]),
        Point3::new(sx[3], sy[3], sz[3]),
    ]
}

/// Assembles the `N` sector surfaces into a single manifold B-rep sheet.
fn assemble_sheet(
    surfaces: Vec<NurbsSurface<3>>,
    doc: Document,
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

/// Solves a `2 \times 2` SPD linear system by Cramer's rule.
fn solve_2x2(a: [[f64; 2]; 2], b: [f64; 2]) -> [f64; 2] {
    let det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    if det.abs() <= 1e-30 {
        return [0.0; 2];
    }
    let inv = 1.0 / det;
    [
        (b[0] * a[1][1] - a[0][1] * b[1]) * inv,
        (a[0][0] * b[1] - b[0] * a[1][0]) * inv,
    ]
}

/// Solves a `3 \times 3` linear system via Gaussian elimination with partial pivoting.
fn solve_3x3(a: [[f64; 3]; 3], b: [f64; 3]) -> [f64; 3] {
    solve_small::<3>(a, b)
}

/// Solves a `4 \times 4` linear system via Gaussian elimination with partial pivoting.
fn solve_4x4(a: [[f64; 4]; 4], b: [f64; 4]) -> [f64; 4] {
    solve_small::<4>(a, b)
}

/// Gaussian elimination with partial pivoting for small `K \times K` dense systems (`K \le 4`),
/// using `.get()` / `.get_mut()` to satisfy `clippy::indexing_slicing`.
fn solve_small<const K: usize>(mut a: [[f64; K]; K], mut b: [f64; K]) -> [f64; K] {
    for col in 0..K {
        let mut pivot_row = col;
        let mut pivot_val = a
            .get(col)
            .and_then(|r| r.get(col))
            .copied()
            .unwrap_or(0.0)
            .abs();
        for row in (col + 1)..K {
            let v = a
                .get(row)
                .and_then(|r| r.get(col))
                .copied()
                .unwrap_or(0.0)
                .abs();
            if v > pivot_val {
                pivot_val = v;
                pivot_row = row;
            }
        }
        if pivot_val <= 1e-30 {
            continue;
        }
        if pivot_row != col {
            a.swap(col, pivot_row);
            b.swap(col, pivot_row);
        }
        let Some(pivot_r) = a.get(col).copied() else {
            continue;
        };
        let diag = pivot_r.get(col).copied().unwrap_or(0.0);
        let b_col = b.get(col).copied().unwrap_or(0.0);
        for row in (col + 1)..K {
            let Some(cur_row) = a.get_mut(row) else {
                continue;
            };
            let factor = cur_row.get(col).copied().unwrap_or(0.0) / diag;
            if let Some(cell) = cur_row.get_mut(col) {
                *cell = 0.0;
            }
            for c in (col + 1)..K {
                if let (Some(dst), Some(&src)) = (cur_row.get_mut(c), pivot_r.get(c)) {
                    *dst -= factor * src;
                }
            }
            if let Some(b_row) = b.get_mut(row) {
                *b_row -= factor * b_col;
            }
        }
    }
    let mut x = [0.0; K];
    for row in (0..K).rev() {
        let mut sum = b.get(row).copied().unwrap_or(0.0);
        if let Some(a_row) = a.get(row) {
            for c in (row + 1)..K {
                let a_rc = a_row.get(c).copied().unwrap_or(0.0);
                let x_c = x.get(c).copied().unwrap_or(0.0);
                sum -= a_rc * x_c;
            }
            let diag = a_row.get(row).copied().unwrap_or(0.0);
            if let Some(slot) = x.get_mut(row) {
                *slot = if diag.abs() > 1e-30 { sum / diag } else { 0.0 };
            }
        }
    }
    x
}
