// Written for solidcorex. Apache-2.0.
// Ported from solidcore: the tests of
// `solidcore/crates/solidcore-kernel/src/surface/bspline_coincide.rs` and
// `solidcore/crates/solidcore-kernel/src/surface/bspline_coincide/exact_verify.rs` (pin
// 22ba5d37ce) that reach the moved part, each named after the pin's. Changes: surfaces are `NurbsSurface<3>`; the pin's partial verdicts (`GraphPeelApart`),
// boundary segments and tolerance proximity are not moved, so those tests keep only
// the assertions on what is (marked in each); `clip_domain` cases are dropped (never clipped
// here). Written here: `a_letter_wall_and_its_taller_twin_are_one_where_both_are`,
// `a_letter_wall_and_its_reversed_taller_twin_are_one_where_both_are`,
// `apart_surfaces_are_not_certified`,
// `the_grid_disproof_skips_a_map_only_where_no_cell_can_be_identical`,
// `the_exact_work_budget_answers_not_certified_once_spent`,
// `the_probes_and_the_cell_witness_disprove_only_surfaces_apart`,
// `a_knot_goes_into_a_degree_one_curve_between_its_points`,
// `a_knot_goes_in_beside_its_equal_on_a_rational_curve`.
//! Tests of the certified coincidence.

use scx_num::fmath::{cos, sin};
use scx_num::rational::Rational;
use scx_nurbs::KnotVector;

use super::*;
use crate::{Net, NurbsSurface, ParamAxis};

pub(super) type Surf = NurbsSurface<3>;

fn rat(x: f64) -> Rational {
    exact(x).unwrap_or_else(Rational::zero)
}

/// A polynomial surface on `u_knots`, `v_knots` from rows `pts[i][j]` (the pin's `make_nurb`).
pub(super) fn make_nurb(
    p: usize,
    q: usize,
    u_knots: Vec<f64>,
    v_knots: Vec<f64>,
    pts: &[Vec<[f64; 3]>],
) -> Option<Surf> {
    let rows = pts.len();
    let cols = pts.first()?.len();
    let net = Net::new(rows, cols, pts.concat()).ok()?;
    let u = KnotVector::new(p, u_knots).ok()?;
    let v = KnotVector::new(q, v_knots).ok()?;
    Surf::new(u, v, net, None).ok()
}

/// A rational surface from Cartesian poles and weights (the pin's `make_rat_nurb`).
pub(super) fn make_rat_nurb(
    p: usize,
    q: usize,
    u_knots: Vec<f64>,
    v_knots: Vec<f64>,
    pts: &[Vec<[f64; 3]>],
    weights: &[Vec<f64>],
) -> Option<Surf> {
    let rows = pts.len();
    let cols = pts.first()?.len();
    let net = Net::new(rows, cols, pts.concat()).ok()?;
    let w = Net::new(rows, cols, weights.concat()).ok()?;
    let u = KnotVector::new(p, u_knots).ok()?;
    let v = KnotVector::new(q, v_knots).ok()?;
    Surf::new(u, v, net, Some(w)).ok()
}

pub(super) fn wavy_cubic_nurb() -> Option<Surf> {
    let u_knots = vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.75, 1.0, 1.0, 1.0, 1.0];
    let v_knots = vec![1.0, 1.0, 1.0, 1.0, 1.5, 2.0, 2.0, 2.0, 2.0];
    let mut pts = Vec::new();
    for i in 0..6 {
        let mut row = Vec::new();
        let x = -10.0 + 4.0 * f64::from(i);
        for j in 0..5 {
            let y = -8.0 + 4.0 * f64::from(j);
            let z =
                3.0 + 1.5 * sin(0.25 * x + 0.1 * y) + 0.7 * cos(0.3 * y - 0.15 * x) + 0.02 * x * y;
            row.push([x, y, z]);
        }
        pts.push(row);
    }
    make_nurb(3, 3, u_knots, v_knots, &pts)
}

/// `s` re-parameterised: axes swapped and flipped as asked (the knots negated and reversed,
/// the net's lines reversed), then each knot vector scaled and shifted (the pin's
/// `transform_nurb_dihedral`). The homogeneous poles are kept bit for bit.
#[expect(clippy::too_many_arguments, reason = "the pin's helper")]
pub(super) fn transform_nurb_dihedral(
    s: &Surf,
    swap_uv: bool,
    flip_u: bool,
    flip_v: bool,
    u_scale: f64,
    u_shift: f64,
    v_scale: f64,
    v_shift: f64,
) -> Option<Surf> {
    let mut t = s.clone();
    if flip_u {
        t = t.reversed(ParamAxis::U);
    }
    if flip_v {
        t = t.reversed(ParamAxis::V);
    }
    if swap_uv {
        t = t.swapped();
    }
    let (p, q) = (t.degree(ParamAxis::U), t.degree(ParamAxis::V));
    let uk: Vec<f64> = t
        .knots(ParamAxis::U)
        .iter()
        .map(|k| k * u_scale + u_shift)
        .collect();
    let vk: Vec<f64> = t
        .knots(ParamAxis::V)
        .iter()
        .map(|k| k * v_scale + v_shift)
        .collect();
    let (u, v) = (KnotVector::new(p, uk).ok()?, KnotVector::new(q, vk).ok()?);
    match (t.weighted_points(), t.weights()) {
        (Some(wp), Some(w)) => Surf::from_homogeneous(u, v, wp.clone(), w.clone()).ok(),
        _ => Surf::new(u, v, t.points().clone(), None).ok(),
    }
}

/// The pin's `certify_bspline_coincidence` as the boolean asks it (the identity map, no
/// prefilters, no budget, the certificate before it is asked to qualify).
fn cert(a: &Surf, b: &Surf) -> Option<Coincidence> {
    let (ra, rb) = (RawNet::of(a)?, RawNet::of(b)?);
    let a = ExactNet::from_raw(&ra)?;
    let b = ExactNet::from_raw(&rb)?;
    let map = ExactAffineMap::identity(false);
    exact_certify_with_map((&ra, &rb), &a, &b, &map, None, &mut Work::unlimited())
}

#[test]
fn p8_deferred_prefix_preserves_first_success_boolean() {
    // Exhaust all 4-map sequences of None, Partial, Full and their legal defer masks. An
    // ordinary partial must veto any later full; an earlier deferred partial must veto it
    // upon the exact prefix replay.
    for code in 0usize..81 {
        let outcomes = [code % 3, code / 3 % 3, code / 9 % 3, code / 27 % 3];
        let original = outcomes.into_iter().find(|&v| v != 0) == Some(2);
        for mask in 0usize..16 {
            if outcomes
                .iter()
                .enumerate()
                .any(|(i, &v)| v == 2 && (mask & (1 << i)) != 0)
            {
                continue;
            }
            let mut deferred = Vec::new();
            let mut result = None;
            for (i, &v) in outcomes.iter().enumerate() {
                if (mask & (1 << i)) != 0 {
                    deferred.push(v);
                } else if v != 0 {
                    result = Some(p8_restore_prefix(v, v == 2, &deferred, |&v| {
                        (v != 0).then_some(v)
                    }));
                    break;
                }
            }
            assert_eq!(result == Some(2), original, "code={code}, mask={mask}");
        }
    }
}

#[test]
fn all_eight_dihedral_orientations_and_affine_domains_certify_exact_identity() {
    let a = wavy_cubic_nurb().expect("surface");
    for swap_uv in [false, true] {
        for flip_u in [false, true] {
            for flip_v in [false, true] {
                let b = transform_nurb_dihedral(&a, swap_uv, flip_u, flip_v, 2.5, 3.0, 0.5, -7.0)
                    .expect("surface");
                let at = format!("swap_uv={swap_uv} flip_u={flip_u} flip_v={flip_v}");
                assert!(full(&a, &b, true).is_some(), "whole: {at}");
                assert!(full(&a, &b, false).is_some(), "overlap: {at}");
            }
        }
    }
}

/// The proved map's orientation (the pin's `AffineMap::keeps_orientation`, which its wall
/// relation reads as the two surfaces' normal sense): each reversal of a direction and the swap
/// of the two turns the normal, so the map keeps it exactly where an even number of them were
/// made. Truth: `A_u x A_v` changes sign under each.
#[test]
fn a_maps_orientation_is_kept_exactly_where_the_normal_runs_the_same_way() {
    let a = wavy_cubic_nurb().expect("surface");
    for swap_uv in [false, true] {
        for flip_u in [false, true] {
            for flip_v in [false, true] {
                let b = transform_nurb_dihedral(&a, swap_uv, flip_u, flip_v, 2.5, 3.0, 0.5, -7.0)
                    .expect("surface");
                let at = format!("swap_uv={swap_uv} flip_u={flip_u} flip_v={flip_v}");
                let Some(proved) = full(&a, &b, true) else {
                    panic!("not proved: {at}");
                };
                assert_eq!(
                    proved.map.keeps_orientation(),
                    !(swap_uv ^ flip_u ^ flip_v),
                    "{at}"
                );
            }
        }
    }
}

/// Ours (review 1218zzCJ, its third hold): the map's orientation from its slopes' signs, not
/// their product. One bilinear unit square written over `[0, 2^300]^2` and over
/// `[0, 2^-300]^2`: the map one way has both slopes `2^-600`, whose product rounds to zero;
/// it keeps the orientation both ways. Truth: the map is `(u, v) -> (u, v) 2^-600`, a positive
/// scaling.
#[test]
fn a_maps_orientation_is_read_from_its_slopes_signs_at_any_scale() {
    let square = |side: f64| {
        let pts = vec![
            vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        ];
        let k = vec![0.0, 0.0, side, side];
        make_nurb(1, 1, k.clone(), k, &pts).expect("surface")
    };
    // 2^300 and 2^-300, exactly: their biased exponents
    let two_to = |e: u64| f64::from_bits(e << 52);
    let (big, small) = (square(two_to(1023 + 300)), square(two_to(1023 - 300)));
    for (a, b) in [(&big, &small), (&small, &big)] {
        let proved = full(a, b, false).expect("one surface");
        assert!(proved.map.keeps_orientation(), "{:?}", proved.map);
    }
}

/// Ours (review 1218zzCJ, its first hold): the overlap an identity is proved on, in each
/// surface's parameters, rounded inward. `B` runs flat from `x` = 0 to 1 as `A` does, then on
/// to (1.15, 0.015) over `u` in [1, 2]: proved one surface over `u` in [0, 1] only, so a box
/// of `B` past 1 is not covered, `A`'s unit box and `B`'s are.
#[test]
fn an_identity_covers_only_the_overlap_it_is_proved_on() {
    let extruded = |knots: Vec<f64>, xz: &[[f64; 2]]| {
        let rows: Vec<Vec<[f64; 3]>> = xz
            .iter()
            .map(|&[x, z]| vec![[x, 0.0, z], [x, 1.0, z]])
            .collect();
        make_nurb(1, 1, knots, vec![0.0, 0.0, 1.0, 1.0], &rows).expect("surface")
    };
    let a = extruded(vec![0.0, 0.0, 1.0, 1.0], &[[0.0, 0.0], [1.0, 0.0]]);
    let b = extruded(
        vec![0.0, 0.0, 1.0, 2.0, 2.0],
        &[[0.0, 0.0], [1.0, 0.0], [1.15, 0.015]],
    );
    let proved = full(&b, &a, false).expect("one surface where both are");
    assert!(!proved.covers_all_a);
    assert_eq!(proved.inside, Some([[0.0, 1.0, 0.0, 1.0]; 2]));
    assert!(proved.covers_in_a([0.0, 1.0, 0.0, 1.0]));
    assert!(proved.covers_in_b([0.0, 1.0, 0.0, 1.0]));
    assert!(!proved.covers_in_a([1.1, 1.9, 0.0, 1.0]));
    assert!(!proved.covers_in_a([0.5, 1.0 + f64::EPSILON, 0.0, 1.0]));
}

/// Ours: an exact end rounded inward, never outward. `1/10` lies between two doubles; the
/// double nearest it, 0.1, lies above it, so it is the least at or above and its neighbour
/// below the most at or below. An end that is a double is itself both ways.
#[test]
fn an_exact_end_is_rounded_to_the_double_on_its_side() {
    let tenth = Rational::one()
        .checked_div(&Rational::from_u128(10))
        .expect("1/10");
    assert_eq!(rounded(&tenth, true), Some(0.1));
    assert_eq!(rounded(&tenth, false), Some(0.1_f64.next_down()));
    let half = exact(0.5).expect("1/2");
    assert_eq!(rounded(&half, true), Some(0.5));
    assert_eq!(rounded(&half, false), Some(0.5));
}

#[test]
fn rational_scaled_weights_degree_elevated_and_swapped_certifies_exact_identity() {
    // Exact dyadic rational bicubic (degree 3 -> 4 elevation uses exact 1/4, 2/4, 3/4).
    let u_knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let v_knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let mut pts = Vec::new();
    let mut ws = Vec::new();
    for i in 0..5 {
        let mut prow = Vec::new();
        let mut wrow = Vec::new();
        for j in 0..4 {
            let x = f64::from(i) * 2.0;
            let y = f64::from(j) * 3.0;
            let z = 1.0 + 0.25 * (x - 2.0) * (x - 2.0) - 0.5 * y + 0.125 * x * y;
            prow.push([x, y, z]);
            wrow.push(0.75 + 0.25 * f64::from(i) + 0.125 * f64::from(j));
        }
        pts.push(prow);
        ws.push(wrow);
    }
    let a = make_rat_nurb(3, 3, u_knots.clone(), v_knots.clone(), &pts, &ws).expect("a");
    // Scale all weights by exact dyadic 3.5, elevate u-degree 3->4, swap u<->v, flip u, remap.
    let ws_scaled: Vec<Vec<f64>> = ws
        .iter()
        .map(|r| r.iter().map(|&w| 3.5 * w).collect())
        .collect();
    let b_scaled = make_rat_nurb(3, 3, u_knots, v_knots, &pts, &ws_scaled).expect("b");
    let b_elev = b_scaled.elevate(ParamAxis::U, 1).expect("elevated");
    let b_swapped =
        transform_nurb_dihedral(&b_elev, true, true, false, 3.0, -2.0, 0.5, 4.0).expect("b");
    assert!(full(&a, &b_swapped, true).is_some());
}

#[test]
fn reparameterized_subpatch_certifies_via_stage2_and_not_whole_surface() {
    // 1. A dyadic sub-patch [0, 0.5] x [1, 1.5] of a net on [0, 0.5, 1] x [1, 1.5, 2] (only
    //    0.5 and 1.5 inserted, so no rounding), then swapped, flipped and remapped: Stage 2
    //    certifies it in overlap mode (Stage 1 alone does not), and a proper sub-patch never
    //    certifies as `whole_surface == true`. The pin's second half (a non-dyadic sub-patch
    //    within 1e-12 by the tolerance proximity) is not moved.
    let u_knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let v_knots = vec![1.0, 1.0, 1.0, 1.0, 1.5, 2.0, 2.0, 2.0, 2.0];
    let mut pts = Vec::new();
    for i in 0..5 {
        let mut row = Vec::new();
        let x = -8.0 + 4.0 * f64::from(i);
        for j in 0..5 {
            let y = -8.0 + 4.0 * f64::from(j);
            let z = 3.0 + 0.0625 * x * x - 0.03125 * y * y + 0.03125 * x * y;
            row.push([x, y, z]);
        }
        pts.push(row);
    }
    let a = make_nurb(3, 3, u_knots, v_knots, &pts).expect("a");
    let box_ = scx_num::extent2d::Extent2d::from_bounds(0.0, 1.0, 0.5, 1.5).expect("box");
    let sub = a.restrict(&box_).expect("sub-patch");
    let sub_reparam =
        transform_nurb_dihedral(&sub, true, true, false, 1.0, 5.0, 2.0, -3.0).expect("b");
    let c = full(&a, &sub_reparam, false).expect("Stage 2 certifies the sub-patch");
    assert!(c.map.swap_uv);
    assert!(c.covers_all_b && !c.covers_all_a);
    assert!(full(&a, &sub_reparam, true).is_none());
}

#[test]
fn cached_proposal_boxes_preserve_affine_candidate_order() {
    // The pin's fixture: a wavy cubic and its restriction to [0.125, 0.75] x [1.125, 1.75]
    // propose a sub-patch map. Not moved: the pin's comparison of cached and uncached piece
    // boxes (the boxes are always kept here).
    let a = wavy_cubic_nurb().expect("a");
    let box_ = scx_num::extent2d::Extent2d::from_bounds(0.125, 1.125, 0.75, 1.75).expect("box");
    let b = a.restrict(&box_).expect("b");
    let pa = propose::Pieces::of(&a, RawNet::of(&a).expect("a net").domain).expect("a pieces");
    let pb = propose::Pieces::of(&b, RawNet::of(&b).expect("b net").domain).expect("b pieces");
    let mag = pa.bounds().1.max(pb.bounds().1).max(1.0);
    let pad = 1024.0 * f64::EPSILON * mag;
    let maps = propose::propose_subpatch_maps(&pa, &pb, mag, pad);
    assert!(!maps.is_empty(), "the fixture must propose a subpatch map");
}

#[test]
fn partial_coincidence_c2_peel_fixture_preserves_peel_line_and_rejects_full_coincidence() {
    // S1(u, v) = (u, v, 0.2 u^3 - 0.1 u v + 0.15 v^3) on [0, 1]^2;
    // S2(u, v) = S1(u, v) + (0, 0, (u - 0.5)_+^3) (a C^2 peel at u = 0.5): adding 0.125 to z
    // of control row 4 gives exactly (u - 0.5)_+^3. Moved: neither mode qualifies as full.
    // Not moved: the partial certificate, the pin's peel verdicts and boundary segments (the
    // boolean's question, the only one scx asks, has none).
    let uk = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let vk = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let gu = [0.0, 1.0 / 6.0, 0.5, 5.0 / 6.0, 1.0];
    let gv = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
    let mut pts1 = Vec::new();
    for &u in &gu {
        let mut row = Vec::new();
        for &v in &gv {
            let z = 0.2 * u * u * u - 0.1 * u * v + 0.15 * v * v * v;
            row.push([u, v, z]);
        }
        pts1.push(row);
    }
    let mut pts2 = pts1.clone();
    if let Some(row) = pts2.get_mut(4) {
        for p in row {
            p[2] += 0.125;
        }
    }
    let s1 = make_nurb(3, 3, uk.clone(), vk.clone(), &pts1).expect("s1");
    let s2 = make_nurb(3, 3, uk, vk, &pts2).expect("s2");
    assert!(full(&s1, &s2, false).is_none());
    assert!(full(&s1, &s2, true).is_none());
    // The boolean's question (pin #32774) stops at the first cell that is not identical:
    // no partial certificate.
    assert!(cert(&s1, &s2).is_none());
}

#[test]
fn interior_exact_overlap_survives_different_face_corners() {
    // A and B disagree at all four corners but agree exactly on the middle span [1/4, 3/4]:
    // rejecting each nonmatching span must not reject the map. Moved: not full. Not moved:
    // the partial certificate and the pin's peel verdicts of the outer spans (the boolean's
    // question has none).
    let u = [0.0, 0.25, 0.75, 1.0];
    let uk = vec![0.0, 0.0, 0.25, 0.75, 1.0, 1.0];
    let vk = vec![0.0, 0.0, 1.0, 1.0];
    let make = |z: [f64; 4]| {
        let rows: Vec<Vec<[f64; 3]>> = u
            .into_iter()
            .zip(z)
            .map(|(x, h)| vec![[x, 0.0, h], [x, 1.0, h]])
            .collect();
        make_nurb(1, 1, uk.clone(), vk.clone(), &rows)
    };
    let a = make([0.0; 4]).expect("a");
    let b = make([1.0, 0.0, 0.0, 1.0]).expect("b");
    // The boolean's question (pin #32774) stops at the first cell that is not identical:
    // no partial certificate.
    assert!(cert(&a, &b).is_none());
    assert!(full(&a, &b, false).is_none());
}

#[test]
fn adversarial_interior_unsampled_bump_and_proximity_are_not_exact_identity() {
    // 1. An interior bump: 7x7 bicubic net, identical on all 4 boundaries, center pole
    //    bumped by 1e-3; every span lies in its support, so no span coincides.
    let uk = vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0];
    let vk = uk.clone();
    let mut pts_a = Vec::new();
    for i in 0..7 {
        let mut row = Vec::new();
        let u = f64::from(i) / 6.0;
        for j in 0..7 {
            let v = f64::from(j) / 6.0;
            row.push([u, v, 0.1 * sin(3.0 * u) * cos(3.0 * v)]);
        }
        pts_a.push(row);
    }
    let mut pts_b = pts_a.clone();
    if let Some(p) = pts_b.get_mut(3).and_then(|r| r.get_mut(3)) {
        p[2] += 1e-3;
    }
    let sa = make_nurb(3, 3, uk.clone(), vk.clone(), &pts_a).expect("a");
    let sb = make_nurb(3, 3, uk, vk, &pts_b).expect("b");
    assert!(cert(&sa, &sb).is_none());
    // 2. Delta(u, v) = eps (1 - u^2)(1 - v^2) on [-1, 1]^2, eps = 5e-6: not exact identity
    //    (the pin's proximity half is not moved).
    let qk = vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0];
    let eps = 0.5e-5;
    let bern = [0.0, 2.0, 0.0];
    let mut q_a = Vec::new();
    let mut q_b = Vec::new();
    for (i, &bui) in bern.iter().enumerate() {
        let mut ra = Vec::new();
        let mut rb = Vec::new();
        let x = -1.0 + i as f64;
        for (j, &bvj) in bern.iter().enumerate() {
            let y = -1.0 + j as f64;
            let z = 0.1 * x * y;
            ra.push([x, y, z]);
            rb.push([x, y, z + eps * bui * bvj]);
        }
        q_a.push(ra);
        q_b.push(rb);
    }
    let qa = make_nurb(2, 2, qk.clone(), qk.clone(), &q_a).expect("a");
    let qb = make_nurb(2, 2, qk.clone(), qk, &q_b).expect("b");
    assert!(cert(&qa, &qb).is_none());
    assert!(full(&qa, &qb, false).is_none());
}

/// Ours: the SolidCraft letter walls of PF4463: a cubic-by-linear wall from `z = 39` to
/// `40`, and the same profile from `z = 38` to `40` on `v` in `[-2, 0]`. The identity map
/// makes them one over the first's whole domain; the second overhangs it, the overhang
/// apart (one projection along the wall's normal is univalent over both).
#[test]
fn a_letter_wall_and_its_taller_twin_are_one_where_both_are() {
    let xy = [[0.0, 0.0], [1.0, 0.5], [2.0, -0.25], [3.0, 0.0]];
    let wall = |v0: f64, z0: f64| {
        let rows: Vec<Vec<[f64; 3]>> = xy
            .iter()
            .map(|&[x, y]| vec![[x, y, z0], [x, y, 40.0]])
            .collect();
        make_nurb(
            3,
            1,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![v0, v0, 0.0, 0.0],
            &rows,
        )
    };
    let a = wall(-1.0, 39.0).expect("a");
    let b = wall(-2.0, 38.0).expect("b");
    let c = full(&a, &b, false).expect("certified");
    assert_eq!(
        c.map,
        AffineMap {
            swap_uv: false,
            au: 1.0,
            bu: 0.0,
            av: 1.0,
            bv: 0.0
        }
    );
    assert_eq!(c.overlap, [0.0, 1.0, -1.0, 0.0]);
    assert!(c.covers_all_a && !c.covers_all_b);
    assert!(full(&b, &a, false).is_some());
    // Not one surface over both whole domains.
    assert!(full(&a, &b, true).is_none());
}

/// Ours: the SolidCraft letter walls of PF4493 (calls `0c0972048f41`, `7471a3f615e4`): the
/// profile's reverse over a taller extent, `u -> 1 - u`, `v` unchanged. No Stage 1 map
/// carries one domain onto the other; Stage 2 proposes the flip and the exact check proves it.
/// (Reversing `u` negates the knots, so `B`'s `u` runs over `[-1, 0]`: the map is `s = -u`.)
#[test]
fn a_letter_wall_and_its_reversed_taller_twin_are_one_where_both_are() {
    let xy = [[0.0, 0.0], [1.0, 0.5], [2.0, -0.25], [3.0, 0.0]];
    let wall = |v0: f64, z0: f64| {
        let rows: Vec<Vec<[f64; 3]>> = xy
            .iter()
            .map(|&[x, y]| vec![[x, y, z0], [x, y, 40.0]])
            .collect();
        make_nurb(
            3,
            1,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![v0, v0, 0.0, 0.0],
            &rows,
        )
    };
    let a = wall(-1.0, 39.0).expect("a");
    let b = wall(-3.5, 36.5).expect("b").reversed(ParamAxis::U);
    let c = full(&a, &b, false).expect("certified");
    assert_eq!(
        c.map,
        AffineMap {
            swap_uv: false,
            au: -1.0,
            bu: 0.0,
            av: 1.0,
            bv: 0.0
        }
    );
    assert_eq!(c.overlap, [0.0, 1.0, -1.0, 0.0]);
    assert!(c.covers_all_a && !c.covers_all_b);
    assert!(full(&b, &a, false).is_some());
    assert!(full(&a, &b, true).is_none());
}

/// Ours: two parallel walls a unit apart share no point; the box disproof or the maps'
/// disproofs leave nothing to certify.
#[test]
fn apart_surfaces_are_not_certified() {
    let wall = |y: f64| {
        let rows: Vec<Vec<[f64; 3]>> = (0..4)
            .map(|i| {
                let x = f64::from(i);
                vec![[x, y, 0.0], [x, y, 1.0]]
            })
            .collect();
        make_nurb(
            3,
            1,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            &rows,
        )
    };
    let a = wall(0.0).expect("a");
    assert!(full(&a, &wall(1.0).expect("b"), false).is_none());
    assert!(full(&a, &wall(1e-9).expect("b"), false).is_none());
    assert!(full(&a, &a, false).is_some());
}

/// Ours (PF4645): the grid disproof (the pin's `fp_map_definitely_not_identical`, its
/// witnesses enclosed) shows a map wrong where every cell's enclosures are apart, and never
/// where the walls are one; walls `1e-3` apart are then refused before any exact piece.
#[test]
fn the_grid_disproof_skips_a_map_only_where_no_cell_can_be_identical() {
    let wall = |y: f64| {
        let rows: Vec<Vec<[f64; 3]>> = (0..5)
            .map(|i| {
                let x = f64::from(i);
                vec![[x, y, 0.0], [x, y + 0.5 * x * x, 1.0]]
            })
            .collect();
        make_nurb(
            3,
            1,
            vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            &rows,
        )
    };
    let (a, near) = (wall(0.0).expect("a"), wall(1e-3).expect("b"));
    let (ra, rnear) = (
        RawNet::of(&a).expect("a net"),
        RawNet::of(&near).expect("b net"),
    );
    let id = ExactAffineMap::identity(false);
    let tol = 1e-6 * 4.5;
    assert!(raw_map_grid_disproved(&ra, &rnear, &id, tol));
    assert!(!raw_map_grid_disproved(&ra, &ra.clone(), &id, tol));
    // Under the swapped identity the overlap is the unit square too, and no cell agrees.
    assert!(raw_map_grid_disproved(
        &ra,
        &rnear,
        &ExactAffineMap::identity(true),
        tol
    ));
    // Apart by less than the pin's tolerance: not skipped (the exact check decides).
    let close = RawNet::of(&wall(1e-7).expect("close")).expect("close net");
    assert!(!raw_map_grid_disproved(&ra, &close, &id, tol));
    assert!(full(&a, &near, false).is_none());
    assert!(full(&a, &wall(0.0).expect("a twin"), false).is_some());
}

/// The pin's `narrow_2_pow_neg_48_knot_not_erased_by_fp_prefilter`, its prefilter part: a
/// break `2^-48` from the domain's end is merged by the grid, which then disproves nothing,
/// so the exact check still reads the strip. (The pin's exact verdicts of the strip,
/// `GraphPeelApart`, are not moved.)
#[test]
fn narrow_2_pow_neg_48_knot_not_erased_by_fp_prefilter() {
    let w = 16.0 * f64::EPSILON; // 2^-48
    let a = make_nurb(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        &[
            vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        ],
    )
    .expect("a");
    let b = make_nurb(
        1,
        1,
        vec![0.0, 0.0, w, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        &[
            vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![[w, 0.0, 0.0], [w, 1.0, 0.0]],
            vec![[1.0, 0.0, 1.0], [1.0, 1.0, 1.0]],
        ],
    )
    .expect("b");
    let (ra, rb) = (
        RawNet::of(&a).expect("a net"),
        RawNet::of(&b).expect("b net"),
    );
    assert!(!raw_map_grid_disproved(
        &ra,
        &rb,
        &ExactAffineMap::identity(false),
        1e-6
    ));
}

// ---- The raw witnesses (the pin's `exact_verify` tests).

fn raw_probe_graph(du: usize, knots: &[f64], rows: &[(f64, f64)], w: f64) -> RawNet {
    let u_count = rows.len();
    RawNet {
        u_degree: du,
        v_degree: 1,
        u_count,
        v_count: 2,
        u_knots: knots.to_vec(),
        v_knots: vec![0.0, 0.0, 1.0, 1.0],
        poles: rows
            .iter()
            .flat_map(|&(x, z)| {
                [0.0, 1.0]
                    .into_iter()
                    .map(move |y| [x * w, y * w, z * w, w])
            })
            .collect(),
        domain: [
            knots.get(du).copied().unwrap_or(0.0),
            knots.get(u_count).copied().unwrap_or(0.0),
            0.0,
            1.0,
        ],
    }
}

fn raw_probe_domain(r: &RawNet) -> [Rational; 4] {
    r.domain.map(rat)
}

fn raw_probe(a: &RawNet, b: &RawNet, map: &ExactAffineMap) -> Option<bool> {
    raw_map_has_point_mismatch(a, b, map, &raw_probe_domain(a), &raw_probe_domain(b))
}

#[test]
fn raw_p8_point_disagrees_at_one_ulp_and_can_mark_a_partial_map() {
    let k = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    let xs = [0.0, 0.25, 0.5, 0.75, 1.0];
    let a = raw_probe_graph(2, &k, &xs.map(|x| (x, 1.0)), 1.0);
    let b = raw_probe_graph(2, &k, &xs.map(|x| (x, 1.0 + f64::EPSILON)), 2.0);
    let id = ExactAffineMap::identity(false);
    assert_eq!(raw_probe(&a, &b, &id), Some(true));
    assert_eq!(raw_probe(&a, &a, &id), Some(false));
    let a = raw_probe_graph(1, &[0.0, 0.0, 1.0, 1.0], &[(0.0, 1.0), (1.0, 1.0)], 1.0);
    let b = raw_probe_graph(
        1,
        &[0.0, 0.0, 0.5, 1.0, 1.0],
        &[(0.0, 1.0), (0.5, 1.0), (1.0, 2.0)],
        1.0,
    );
    // The map cannot qualify as full; the genuine identical left half is kept by a deferred
    // exact replay.
    assert_eq!(raw_probe(&a, &b, &id), Some(true));
}

#[test]
fn raw_p8_witness_uses_one_off_knot_probe_when_regular_probes_are_unavailable() {
    let k = [0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0];
    let xs = [0.0, 0.25, 0.5, 0.75, 1.0];
    let a = raw_probe_graph(1, &k, &xs.map(|x| (x, 1.0)), 1.0);
    let b = raw_probe_graph(
        1,
        &k,
        &xs.map(|x| (x, if x == 0.0 { 2.0 } else { 1.0 })),
        2.0,
    );
    let map = ExactAffineMap::identity(false);
    let knots = f64_slice_to_exact(&k).expect("knots");
    for u in [0.25, 0.5, 0.75] {
        assert!(raw_basis_at(&knots, 1, xs.len(), &rat(u)).is_none());
    }
    // Only the first span differs: at u = 1/8 the heights are 1 and 3/2. Equality at the
    // fallback is still not a positive identity proof.
    assert_eq!(raw_probe(&a, &b, &map), Some(true));
    assert_eq!(raw_probe(&a, &a, &map), Some(false));
}

#[test]
fn exact_clamped_corner_limits_only_disprove_corresponding_maps() {
    let k = [0.0, 0.0, 1.0, 1.0];
    let domain = [0.0, 1.0, 0.0, 1.0];
    let a = raw_probe_graph(1, &k, &[(0.0, 1.0), (1.0, 2.0)], 1.0);
    let ac = clamped_corner_intervals(&a, domain).expect("corners");
    // 2^-600: an extreme but exactly proportional weight gauge.
    let gauge = f64::from_bits(((-600_i64 + 1023) as u64) << 52);
    for swap in [false, true] {
        for flip_u in [false, true] {
            for flip_v in [false, true] {
                let mut b = a.clone();
                // Move the input corners to their independently computed target locations.
                for u in 0..2_usize {
                    for v in 0..2_usize {
                        let x = if flip_u { 1 - u } else { u };
                        let y = if flip_v { 1 - v } else { v };
                        let row = if swap { y } else { x };
                        let col = if swap { x } else { y };
                        if let (Some(t), Some(s)) =
                            (b.poles.get_mut(row * 2 + col), a.poles.get(u * 2 + v))
                        {
                            *t = s.map(|p| p * gauge);
                        }
                    }
                }
                let shifted = [2.0, 5.0, -3.0, 0.0];
                b.u_knots = k.map(|x| 2.0 + 3.0 * x).to_vec();
                b.v_knots = k.map(|x| -3.0 + 3.0 * x).to_vec();
                let bc = clamped_corner_intervals(&b, shifted).expect("corners");
                assert!(!dihedral_corner_mismatch(&ac, &bc, swap, flip_u, flip_v));
                assert!(dihedral_corner_mismatch(&ac, &bc, swap, !flip_u, flip_v));
            }
        }
    }
    assert!(clamped_corner_intervals(&a, [0.125, 1.0, 0.0, 1.0]).is_none());
    let zero_end_span = raw_probe_graph(
        1,
        &[0.0, 0.0, 0.0, 1.0, 1.0],
        &[(0.0, 0.0), (0.0, 1.0), (1.0, 2.0)],
        1.0,
    );
    assert!(clamped_corner_intervals(&zero_end_span, domain).is_none());
}

#[test]
fn raw_p8_dihedral_interval_refuses_a_gap_without_changing_exact_matches() {
    let k = [0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0];
    let xs = [0.0, 0.25, 0.5, 0.75, 1.0];
    let a = raw_probe_graph(1, &k, &xs.map(|x| (x, 1.0)), 1.0);
    let b = raw_probe_graph(
        1,
        &k,
        &xs.map(|x| (x, if x == 0.0 { 2.0 } else { 1.0 })),
        2.0,
    );
    assert!(raw_dihedral_fp_mismatch(&a, &b, false, false, false));
    let same = raw_probe_graph(1, &k, &xs.map(|x| (x, 1.0)), 1.0e-200);
    assert!(!raw_dihedral_fp_mismatch(&a, &same, false, false, false));
    let mut reverse = raw_probe_graph(1, &k, &xs.map(|x| (1.0 - x, 1.0)), 4.0);
    reverse.u_knots = k.map(|u| u * 3.0 + 2.0).to_vec();
    assert!(!raw_dihedral_fp_mismatch(&a, &reverse, false, true, false));
    assert!(raw_dihedral_fp_mismatch(&a, &reverse, false, false, false));
}

#[test]
fn raw_p8_witness_nonuniform_rational_point_has_independent_exact_value() {
    let mut a = raw_probe_graph(1, &[0.0, 0.0, 1.0, 1.0], &[(0.0, 1.0), (1.0, 2.0)], 1.0);
    // Euclidean u = 0 row has w = 1; u = 1 row has w = 2.
    a.poles = vec![
        [0.0, 0.0, 1.0, 1.0],
        [0.0, 1.0, 1.0, 1.0],
        [2.0, 0.0, 4.0, 2.0],
        [2.0, 2.0, 4.0, 2.0],
    ];
    let mut b = a.clone();
    b.u_knots = vec![2.0, 2.0, 5.0, 5.0];
    b.v_knots = vec![3.0, 3.0, 7.0, 7.0];
    b.domain = [2.0, 5.0, 3.0, 7.0];
    let map = ExactAffineMap::dihedral_domain(
        &raw_probe_domain(&a),
        &raw_probe_domain(&b),
        false,
        false,
        false,
    )
    .expect("map");
    assert_eq!(raw_probe(&a, &b, &map), Some(false));
    let half = rat(0.5);
    let (s, t) = map.apply_pair(&half, &half).expect("image");
    assert_eq!((s.clone(), t.clone()), (rat(3.5), rat(5.0)));
    // At the tensor midpoint H is the average of the four homogeneous poles.
    let expected = [1.0, 0.75, 2.5, 1.5].map(rat);
    for (net, u, v) in [(&a, &half, &half), (&b, &s, &t)] {
        let ku = f64_slice_to_exact(&net.u_knots).expect("knots");
        let kv = f64_slice_to_exact(&net.v_knots).expect("knots");
        assert_eq!(
            eval_raw_homogeneous(net, &ku, &kv, u, v),
            Some(expected.clone())
        );
    }
}

/// The pin's `ExactWork` (#32774): the check stops once its exact work is spent, one unit
/// per Bézier piece decomposed and per grid cell restricted. A bilinear saddle of one piece
/// and the same saddle with a knot inserted at `u = 1/2` (two pieces, so Stage 0's structural
/// shortcut does not answer): three units go to decomposing the nets, then one per cell of
/// the certifying map's grid. A budget one unit short answers not certified, as does one short
/// of the pieces.
#[test]
fn the_exact_work_budget_answers_not_certified_once_spent() {
    let a = make_nurb(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        &[
            vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![[1.0, 0.0, 0.0], [1.0, 1.0, 1.0]],
        ],
    )
    .expect("a");
    let b = make_nurb(
        1,
        1,
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        &[
            vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![[0.5, 0.0, 0.0], [0.5, 1.0, 0.5]],
            vec![[1.0, 0.0, 0.0], [1.0, 1.0, 1.0]],
        ],
    )
    .expect("b");
    let pieces = |s: &Surf| RawNet::of(s).expect("net").pieces();
    assert_eq!((pieces(&a), pieces(&b)), (1, 2));
    let within = |units: usize| {
        let mut work = Work::within(units);
        asked(&a, &b, false, &mut work)
    };
    assert!(full(&a, &b, false).is_some(), "no budget without one asked");
    let least = (0..64)
        .find(|&n| within(n).is_some())
        .expect("certified within 64 units");
    // The three pieces and the identity's two grid cells.
    assert_eq!(least, 5, "certified on {least} units");
    assert!(within(least - 1).is_none(), "one unit short");
    assert!(within(2).is_none(), "the pieces are past the budget");
    assert_eq!(
        within_budget(&a, &b, false).map(|c| c.is_some()),
        Some(true),
        "within the pin's budget"
    );
}

/// PF6371: two pieces of one wall `z = x y`, each keeping the wall's own knots, so the identity
/// is the map between them. Pieces that meet along an edge pair no area under it, and are
/// answered without the exact work of decomposing their nets. Pieces that share a sliver,
/// down to one rounding of the edge, go on to that work; ones that share half are proved to
/// be one surface there.
#[test]
fn two_pieces_of_a_wall_ask_for_exact_work_only_where_they_overlap() {
    // over `x` in 0 to 1 and `y` in `from` to `to`
    let piece = |from: f64, to: f64| {
        make_nurb(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![from, from, to, to],
            &[
                vec![[0.0, from, 0.0], [0.0, to, 0.0]],
                vec![[1.0, from, from], [1.0, to, to]],
            ],
        )
        .expect("piece")
    };
    let a = piece(0.0, 1.0);
    let asks = |a: &Surf, b: &Surf| {
        let mut work = Work::within(0);
        assert!(asked(a, b, false, &mut work).is_none());
        work.spent
    };
    let edge = piece(1.0, 2.0);
    assert!(!asks(&a, &edge) && !asks(&edge, &a), "an edge");
    assert!(full(&a, &edge, false).is_none(), "an edge");
    for by in [f64::EPSILON / 2.0, 1e-12, 0.5] {
        let b = piece(1.0 - by, 2.0);
        assert!(asks(&a, &b) && asks(&b, &a), "an overlap of {by}");
    }
    let half = full(&a, &piece(0.5, 2.0), false).expect("one surface where both are");
    assert!(half.covers_in_a([0.0, 1.0, 0.5, 1.0]));
    assert!(!half.covers_in_a([0.0, 1.0, 0.25, 1.0]));
}

/// The pin's `fp_map_has_point_mismatch` and `fp_cell_clearly_apart`, their witnesses
/// enclosed: a wall and its copy `1e-3` off are apart at the probes and at a cell's midpoint;
/// the twin is not. A copy within the pin's tolerance is apart at the probes, whose enclosures
/// have a gap, and not at the cell, which keeps that tolerance; one within rounding is apart at
/// neither (the exact check decides).
#[test]
fn the_probes_and_the_cell_witness_disprove_only_surfaces_apart() {
    let wall = |y: f64| {
        let rows: Vec<Vec<[f64; 3]>> = (0..5)
            .map(|i| {
                let x = f64::from(i);
                vec![[x, y, 0.0], [x, y + 0.5 * x * x, 1.0]]
            })
            .collect();
        let net = make_nurb(
            3,
            1,
            vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            &rows,
        );
        RawNet::of(&net.expect("wall")).expect("net")
    };
    let (a, near, close) = (wall(0.0), wall(1e-3), wall(1e-7));
    let id = ExactAffineMap::identity(false);
    let tol = 1e-6 * 4.5;
    assert!(raw_map_probes_apart(&a, &near, &id));
    assert!(!raw_map_probes_apart(&a, &a.clone(), &id));
    assert!(raw_map_probes_apart(&a, &close, &id));
    assert!(!raw_map_probes_apart(&a, &wall(f64::MIN_POSITIVE), &id));
    let m = (enclose_map(&id).expect("map"), false);
    let (zero, half, one) = (rat(0.0), rat(0.5), rat(1.0));
    let cell = [&zero, &half, &zero, &one];
    assert!(cell_apart((&a, &near), m, cell, tol));
    assert!(!cell_apart((&a, &a), m, cell, tol));
    assert!(!cell_apart((&a, &close), m, cell, tol));
}

fn homogeneous(rows: &[[f64; 4]]) -> Vec<[Rational; 4]> {
    rows.iter().map(|r| r.map(rat)).collect()
}

/// A degree-one insertion replaces no point: the one new point is the segment's at the knot,
/// here `3/4 a + 1/4 b` of the homogeneous ends.
#[test]
fn a_knot_goes_into_a_degree_one_curve_between_its_points() {
    let mut knots: Vec<Rational> = [0.0, 0.0, 1.0, 1.0].map(rat).to_vec();
    let mut points = homogeneous(&[[0.0, 4.0, 8.0, 1.0], [8.0, 0.0, 8.0, 2.0]]);
    let done = insert_knot_exact(&mut knots, 1, &mut points, &rat(0.25));
    assert_eq!(done, Some(()));
    assert_eq!(knots, [0.0, 0.0, 0.25, 1.0, 1.0].map(rat));
    assert_eq!(
        points,
        homogeneous(&[
            [0.0, 4.0, 8.0, 1.0],
            [2.0, 3.0, 8.0, 1.25],
            [8.0, 0.0, 8.0, 2.0],
        ])
    );
}

/// A second `1/2` in a rational quadratic: Boehm's ratios there are `1/2` and `0`, so the points
/// are `a, b, (b + c) / 2, c, d` of the homogeneous ones, with the knot beside its equal.
#[test]
fn a_knot_goes_in_beside_its_equal_on_a_rational_curve() {
    let mut knots: Vec<Rational> = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0].map(rat).to_vec();
    let (a, b, c, d) = (
        [1.0, 0.0, 0.0, 1.0],
        [2.0, 4.0, 0.0, 2.0],
        [6.0, 8.0, 2.0, 0.5],
        [9.0, 1.0, 3.0, 1.0],
    );
    let mut points = homogeneous(&[a, b, c, d]);
    let done = insert_knot_exact(&mut knots, 2, &mut points, &rat(0.5));
    assert_eq!(done, Some(()));
    assert_eq!(knots, [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0].map(rat));
    assert_eq!(points, homogeneous(&[a, b, [4.0, 6.0, 1.0, 1.25], c, d]));
}

/// Fractions come out in order and once each, whatever order and however often they go in.
#[test]
fn exact_breaks_are_put_in_order_and_kept_once() {
    // thirds of the least normal double, below and above zero: no double holds most of them
    let unit = rat(f64::MIN_POSITIVE).checked_div(&rat(3.0)).unwrap();
    let all: Vec<Rational> = (-20..=40)
        .map(|k| unit.checked_mul(&rat(f64::from(k))).unwrap())
        .collect();
    let n = all.len();
    let ends_of_cells = || (1..n).flat_map(|i| [i - 1, i]);
    let lists: [Vec<usize>; 9] = [
        vec![],
        vec![7],
        vec![7; 5],
        (0..n).collect(),
        (0..n).rev().collect(),
        // the ends of a net's cells along its rows and across them, and of the same net turned over
        (0..4).flat_map(|_| ends_of_cells()).collect(),
        (1..n).flat_map(|i| [i - 1, i].repeat(4)).collect(),
        [0, n - 1]
            .into_iter()
            .chain(ends_of_cells().rev())
            .collect(),
        // in and out from both ends, then a full walk in strides
        (0..n)
            .flat_map(|i| [i, n - 1 - i])
            .chain((0..3 * n).map(|i| i * 23 % n))
            .collect(),
    ];
    for (i, list) in lists.iter().enumerate() {
        let mut vals: Vec<Rational> = list.iter().map(|&k| all[k].clone()).collect();
        let want: Vec<Rational> = (0..n)
            .filter(|k| list.contains(k))
            .map(|k| all[k].clone())
            .collect();
        assert_eq!(sort_and_dedup_exact(&mut vals), Some(()), "list {i}");
        assert_eq!(vals, want, "list {i}");
    }
}

/// Two fractions whose comparison passes the size bound have no order: the list is refused.
#[test]
fn exact_breaks_past_the_size_bound_are_refused() {
    // `(7/3)^4096`: 11499 and 6493 bits, so across two such fractions the products do not fit
    let mut long = rat(7.0).checked_div(&rat(3.0)).unwrap();
    for _ in 0..12 {
        long = long.checked_mul(&long).unwrap();
    }
    let other = long.checked_mul(&rat(5.0)).unwrap();
    assert_eq!(long.checked_cmp(&other), None);
    for list in [
        vec![long.clone(), other.clone()],
        vec![other.clone(), long.clone()],
        vec![rat(1.0), long.clone(), rat(0.0), other, rat(1.0)],
    ] {
        assert_eq!(sort_and_dedup_exact(&mut list.clone()), None);
    }
    // one of them alone still has its place among short ones
    let mut vals = vec![long.clone(), rat(1.0), rat(-1.0), rat(1.0)];
    assert_eq!(sort_and_dedup_exact(&mut vals), Some(()));
    assert_eq!(vals, [rat(-1.0), rat(1.0), long]);
}
