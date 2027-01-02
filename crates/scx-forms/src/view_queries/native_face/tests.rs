// Written for solidcorex. Apache-2.0.
//! The pin's `native_face` preparation tests (#26471: `native_face/tests.rs` and the ops
//! `forms_view_queries/native_face.rs` tests), in scx's types. Their region and visibility
//! assertions (`takes`, `inside`, `trim_clear`) come with those queries (PF2163, PF2177).

use super::enclosure::{self, ChartSpan};
use super::prepare::TensorNet;
use super::*;
use crate::view_queries::Projection;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs::NurbsCurve;

fn budget(n: u64) -> Budget {
    Budget::new(n)
}

fn plane(du: [f64; 3], dv: [f64; 3]) -> NativeSurface {
    NativeSurface::Plane {
        origin: Point3::new(0., 0., 0.),
        du: Vec3::new(du[0], du[1], du[2]),
        dv: Vec3::new(dv[0], dv[1], dv[2]),
    }
}

fn unit_plane() -> NativeSurface {
    plane([1., 0., 0.], [0., 1., 0.])
}

/// A net from homogeneous controls in the pin's raw record order (`rows[u][v]`).
fn net(degree: [usize; 2], knots: [Vec<f64>; 2], rows: &[Vec<Homogeneous>]) -> TensorNet {
    let count = [rows.len(), rows[0].len()];
    let mut ctrl = Vec::new();
    for v in 0..count[1] {
        for row in rows {
            ctrl.push(row[v]);
        }
    }
    TensorNet {
        degree,
        count,
        knots,
        ctrl,
    }
}

fn bilinear(rows: &[Vec<Homogeneous>]) -> TensorNet {
    net([1, 1], [vec![0., 0., 1., 1.], vec![0., 0., 1., 1.]], rows)
}

fn tiles_of(surface: &NativeSurface, domain: [[f64; 2]; 2], work: u64) -> Result<Vec<Tile>> {
    Ok(
        FaceBuilder::new(surface.clone(), domain, 0, &mut budget(work))?
            .face
            .tiles,
    )
}

fn pcurve(knots: &[f64], degree: usize, controls: &[Homogeneous]) -> NurbsCurve<2> {
    let kv = KnotVector::new(degree, knots.to_vec()).unwrap();
    if controls.iter().all(|h| h[3] == 1.0) {
        NurbsCurve::new(kv, controls.iter().map(|h| [h[0], h[1]]).collect(), None).unwrap()
    } else {
        NurbsCurve::from_homogeneous(
            kv,
            controls.iter().map(|h| [h[0], h[1]]).collect(),
            controls.iter().map(|h| h[3]).collect(),
        )
        .unwrap()
    }
}

/// The exact sign of `a b - c d`.
fn diff_sign(a: f64, b: f64, c: f64, d: f64) -> i32 {
    Expansion::of(a)
        .mul(&Expansion::of(b))
        .sub(&Expansion::of(c).mul(&Expansion::of(d)))
        .sign()
}

use scx_num::expansion::Expansion;

#[test]
fn collapsed_surface_side_is_a_certified_pole() {
    let s = NativeSurface::Nurbs(bilinear(&[
        vec![[0., 0., 0., 1.], [0., 1., 0., 1.]],
        vec![[0., 0., 0., 1.], [1., 1., 0., 1.]],
    ]));
    let pole = Some([[0., 1.]; 2]);
    let at = |a, b, work| prepare::closes_at_pole(a, b, &s, pole.as_ref(), &mut budget(work));
    assert!(at([0., 0.], [1., 0.], 100_000).unwrap());
    assert!(!at([0., 1.], [1., 1.], 100_000).unwrap());
    assert!(matches!(
        at([0., 0.], [1., 0.], 0),
        Err(FormsError::Exhausted(_))
    ));
}

#[test]
fn two_coordinates_rounding_to_the_same_value_do_not_make_a_pole() {
    let x = 1.0_f64.next_down();
    assert_eq!(1.0 / 3.0, x / 3.0);
    let s = NativeSurface::Nurbs(bilinear(&[
        vec![[1., 0., 0., 3.], [0., 3., 0., 3.]],
        vec![[x, 0., 0., 3.], [3., 3., 0., 3.]],
    ]));
    assert!(
        !prepare::closes_at_pole(
            [0., 0.],
            [1., 0.],
            &s,
            Some(&[[0., 1.]; 2]),
            &mut budget(100)
        )
        .unwrap()
    );
}

#[test]
fn joining_the_last_two_available_trim_coefficients_is_atomic() {
    let mut builder = FaceBuilder::new(unit_plane(), [[0., 1.]; 2], 0, &mut budget(1000)).unwrap();
    let piece = vec![[0., 0., 0., 1.], [1., 0., 0., 1.]];
    builder
        .append(vec![TrimPiece::stored(piece); MAX_CONTROLS / 2 - 1])
        .unwrap();
    let join = |builder: &mut FaceBuilder| {
        builder.join(
            [0., 0.],
            [1e-10, 0.],
            Point3::new(0., 0., 0.),
            1e-9,
            [0.; 2],
            &mut budget(1000),
        )
    };
    join(&mut builder).unwrap();
    assert_eq!(builder.trim_controls, MAX_CONTROLS);
    assert_eq!(
        join(&mut builder),
        Err(bad(
            "Form face trim extraction exceeds its coefficient budget"
        ))
    );
    assert_eq!(builder.face.joins.len(), 1);
}

/// S(u, v) = (u (1e-10 (1 - v) + v), v, 0.2 u v): the side v = 0 rounds to a pole but is
/// not one.
#[test]
fn rounded_nonplanar_native_joins_keep_full_preimage_and_recorded_world_uncertainty() {
    let s = NativeSurface::Nurbs(bilinear(&[
        vec![[0.0, 0.0, 0.0, 1.0], [0.0, 1.0, 0.0, 1.0]],
        vec![[1e-10, 0.0, 0.0, 1.0], [1.0, 1.0, 0.2, 1.0]],
    ]));
    let NativeSurface::Nurbs(n) = &s else {
        unreachable!()
    };
    let tiles = tiles_of(&s, [[0.0, 1.0]; 2], 1_000_000).unwrap();
    let natural = Some([[0.0, 1.0]; 2]);
    let chart = ChartSpan::new(n, tiles[0].uv).unwrap();
    let bounds = chart
        .bounds([[0.0, 1.0], [0.0, 0.0]], &mut budget(1_000_000))
        .unwrap();
    assert_eq!([bounds[0].lo, bounds[0].hi], [0.0, 1e-10]);
    assert!(bounds[1..].iter().all(|v| v.lo == 0.0 && v.hi == 0.0));
    assert!(
        !prepare::closes_at_pole(
            [0.0, 0.0],
            [1.0, 0.0],
            &s,
            natural.as_ref(),
            &mut budget(1_000_000)
        )
        .unwrap(),
        "a rounded pole is not bit-exact"
    );
    let mut builder =
        FaceBuilder::new(s.clone(), [[0.0, 1.0]; 2], 0, &mut budget(1_000_000)).unwrap();
    builder
        .join(
            [0.0, 0.0],
            [1.0, 0.0],
            Point3::new(0., 0., 0.),
            1e-7,
            [0.0; 2],
            &mut budget(4_000_000),
        )
        .unwrap();
    let joins = builder.face.joins.clone();
    assert_eq!(joins.len(), 1);
    assert!(
        joins[0].uv[0][0] <= 0.0 && joins[0].uv[0][1] >= 1.0,
        "the whole collapsed side's preimage, not one inverse point"
    );
    assert!(joins[0].uv[1][1] > 0.0 && joins[0].uv[1][1] < 0.01);
    assert!(joins[0].world[0][0] <= -1e-7 && joins[0].world[0][1] >= 1e-7);
    // The far side is 1 away from the vertex: refused, and nothing is kept.
    let trims = builder.face.trims.clone();
    assert!(
        builder
            .join(
                [0.0, 1.0],
                [1.0, 1.0],
                Point3::new(0., 0., 0.),
                1e-7,
                [0.0; 2],
                &mut budget(4_000_000),
            )
            .is_err()
    );
    assert_eq!(builder.face.trims, trims);
    assert_eq!(builder.face.joins, joins);
}

#[test]
fn rounded_planar_native_joins_use_recorded_tolerance_and_keep_boundary_uncertainty() {
    let mut builder = FaceBuilder::new(unit_plane(), [[0., 20.]; 2], 0, &mut budget(1000)).unwrap();
    let origin = Point3::new(0., 0., 0.);
    builder
        .join(
            [0.0, 0.0],
            [1e-10, 0.0],
            origin,
            1e-9,
            [0.0; 2],
            &mut budget(1_000_000),
        )
        .unwrap();
    assert_eq!(builder.face.trims.len(), 1);
    assert_eq!(builder.face.joins.len(), 1);
    let band = builder.face.joins[0];
    assert!(band.uv[0][0] <= -1e-9 && band.uv[0][1] >= 1e-9);
    assert!(band.uv[1][0] <= -1e-9 && band.uv[1][1] >= 1e-9);
    assert!(
        builder
            .join(
                [0.0, 0.0],
                [1e-4, 0.0],
                origin,
                1e-9,
                [0.0; 2],
                &mut budget(1_000_000)
            )
            .is_err()
    );
    assert_eq!(builder.face.joins.len(), 1);
}

#[test]
fn skew_native_join_bounds_enclose_the_dual_ellipse_and_near_singular_axes_refuse() {
    let origin = Point3::new(0., 0., 0.);
    let mut builder = FaceBuilder::new(
        plane([2., 0., 0.], [1., 3., 0.]),
        [[0., 1.]; 2],
        0,
        &mut budget(1000),
    )
    .unwrap();
    builder
        .join(
            [0.0, 0.0],
            [1e-10, 0.0],
            origin,
            1e-9,
            [1e-10; 2],
            &mut budget(1_000_000),
        )
        .unwrap();
    let joins = &builder.face.joins;
    let radius = 1e-9 + 2.0 * 1e-10;
    let u = radius * 10.0_f64.sqrt() / 6.0;
    let v = radius / 3.0;
    assert!(joins[0].uv[0][0] <= -u && joins[0].uv[0][1] >= u);
    assert!(joins[0].uv[1][0] <= -v && joins[0].uv[1][1] >= v);
    assert!(joins[0].world[0][0] <= -radius && joins[0].world[0][1] >= radius);
    let mut near = FaceBuilder::new(
        plane([1., 0., 0.], [1., 1e-12, 0.]),
        [[0., 1.]; 2],
        0,
        &mut budget(1000),
    )
    .unwrap();
    assert!(
        near.join(
            [0.0, 0.0],
            [1e-10, 0.0],
            origin,
            1e-9,
            [0.0; 2],
            &mut budget(1_000_000)
        )
        .is_err()
    );
    assert!(near.face.trims.is_empty());
    assert!(near.face.joins.is_empty());
}

#[test]
fn multitile_surface_restrictions_retain_their_native_parameters_and_axes() {
    // The piecewise bilinear graph z = u + 2v, an interior knot on each axis, the face
    // clipping the outer spans at their middles: every degree-one insertion is a
    // binary-exact affine blend, so each tile's corners are the graph at its uv.
    let us = [0., 0.25, 1.];
    let vs = [0., 0.75, 1.];
    let rows: Vec<Vec<Homogeneous>> = us
        .iter()
        .map(|&u| vs.iter().map(|&v| [u, v, u + 2. * v, 1.]).collect())
        .collect();
    let s = NativeSurface::Nurbs(net(
        [1, 1],
        [vec![0., 0., 0.25, 1., 1.], vec![0., 0., 0.75, 1., 1.]],
        &rows,
    ));
    let domain = [[0.125, 0.625], [0.375, 0.875]];
    let tiles = tiles_of(&s, domain, 1_000_000).unwrap();
    assert_eq!(tiles.len(), 4);
    for u in [[0.125, 0.25], [0.25, 0.625]] {
        for v in [[0.375, 0.75], [0.75, 0.875]] {
            assert!(tiles.iter().any(|tile| tile.uv == [u, v]));
        }
    }
    for tile in &tiles {
        let expected = tile.uv[1]
            .into_iter()
            .flat_map(|v| tile.uv[0].map(|u| [u, v, u + 2. * v, 1.]));
        for (p, q) in tile.controls.iter().zip(expected) {
            assert_eq!(*p, q);
        }
    }
    assert!(tiles_of(&s, domain, 1).is_err());
}

#[test]
fn dense_cubic_native_face_shares_extraction_and_encloses_its_bernstein_graph() {
    // 13 x 13 cubic net, ten spans per axis; a degree-three B-spline whose coefficients are
    // the sums of its three interior knots is 3 t (Greville linear reproduction).
    let mut knots = vec![0.; 4];
    knots.extend((1..=9).map(|i| f64::from(i) / 16.));
    knots.extend([1.; 4]);
    let stations: Vec<f64> = knots
        .windows(3)
        .skip(1)
        .take(13)
        .map(|k| k.iter().sum())
        .collect();
    let c = 1_048_576.;
    let rows: Vec<Vec<Homogeneous>> = stations
        .iter()
        .map(|&u| {
            stations
                .iter()
                .map(|&v| [c + u, v, u - 2. * v, 1.])
                .collect()
        })
        .collect();
    let s = NativeSurface::Nurbs(net([3, 3], [knots.clone(), knots], &rows));
    // The pin's work: the 10 + 10 stencils and both tensor passes take 67,490 units; the
    // rest covers the input and the tiles.
    let tiles = tiles_of(&s, [[0., 1.]; 2], 75_000).unwrap();
    assert_eq!(tiles.len(), 100);
    for tile in &tiles {
        let [[a, b], [d, e]] = tile.uv;
        // On this dyadic grid the Bernstein ordinates of 3 t are 3 a + i (b - a).
        for k in 0..16 {
            let h = tile.bounded_control(k).unwrap();
            #[expect(clippy::cast_precision_loss, reason = "a control index under 4")]
            let (i, j) = ((k % 4) as f64, (k / 4) as f64);
            let u = 3. * a + i * (b - a);
            let v = 3. * d + j * (e - d);
            for (bound, expected) in h.into_iter().zip([c + u, v, u - 2. * v, 1.]) {
                assert!(
                    bound.lo <= expected && expected <= bound.hi,
                    "{k}: {expected} outside {bound:?}"
                );
            }
        }
    }
}

#[test]
fn rational_multispan_extraction_preserves_dyadic_witnesses_and_closed_control_bounds() {
    let us = [0., 0.25, 1.];
    let vs = [0., 0.75, 1.];
    // Bilinear in homogeneous space, weights not constant: the restricted controls are the
    // values at the tile's corners.
    let h = |u: f64, v: f64| [u + v, u - v, u * v, 1. + u + v];
    let rows: Vec<Vec<Homogeneous>> = us
        .iter()
        .map(|&u| vs.iter().map(|&v| h(u, v)).collect())
        .collect();
    let s = NativeSurface::Nurbs(net(
        [1, 1],
        [vec![0., 0., 0.25, 1., 1.], vec![0., 0., 0.75, 1., 1.]],
        &rows,
    ));
    let tiles = tiles_of(&s, [[0.125, 0.625], [0.375, 0.875]], 10_000).unwrap();
    assert_eq!(tiles.len(), 4);
    for tile in &tiles {
        let expected = tile.uv[1]
            .into_iter()
            .flat_map(|v| tile.uv[0].map(|u| h(u, v)));
        for (k, q) in expected.enumerate() {
            assert_eq!(tile.controls[k], q);
            let bounds = tile.bounded_control(k).unwrap();
            assert!(
                bounds
                    .into_iter()
                    .zip(q)
                    .all(|(r, x)| r.lo <= x && x <= r.hi)
            );
        }
    }
}

#[test]
fn native_join_encloses_the_subnormal_blend_before_weight_division() {
    // At u = 1/2 the Cartesian x is exactly 2^-53; the numerator at that middle in binary64
    // would round to zero.
    let s = f64::from_bits(1);
    let w = f64::MIN_POSITIVE;
    let n = bilinear(&[
        vec![[0., 0., 0., w], [0., 0., 0., w]],
        vec![[s, 0., 0., w], [s, 0., 0., w]],
    ]);
    let chart = ChartSpan::new(&n, [[0., 1.]; 2]).unwrap();
    let exact = 0.5 * (s / w);
    let sample = chart
        .bounds([[0.5, 0.5], [0., 1.]], &mut budget(1_000_000))
        .unwrap();
    assert!(sample[0].lo <= exact && sample[0].hi >= exact);
    for part in enclosure::children([[0., 1.]; 2], 0).unwrap() {
        let bounds = chart.bounds(part, &mut budget(1_000_000)).unwrap();
        assert!(bounds[0].lo <= exact && bounds[0].hi >= exact);
    }
}

#[test]
fn source_trim_enclosures_keep_the_refined_wall_at_its_native_x() {
    // Every x ordinate is s and the y ordinates are the Greville abscissae, so this
    // degree-two curve is exactly (s, t), its inner knot included.
    let s = f64::from_bits(1);
    let mut work = budget(1_000_000);
    let mut builder = FaceBuilder::new(unit_plane(), [[0., 1.]; 2], 0, &mut work).unwrap();
    let controls = [0., 0.25, 0.75, 1.].map(|y| [s, y, 0., 1.]);
    let knots = [0., 0., 0., 0.5, 1., 1., 1.];
    let curve = pcurve(&knots, 2, &controls);
    let wall = restrict_trim(&curve, [0., 1.], &mut work).unwrap();
    assert_eq!(wall.len(), 2);
    assert_eq!(wall[0].nominal.last().unwrap()[0], s);
    assert_eq!(wall[1].nominal.first().unwrap()[0], s);
    builder.append(wall).unwrap();
    for [a, b] in [
        [[s, 1.], [1., 1.]],
        [[1., 1.], [1., 0.]],
        [[1., 0.], [s, 0.]],
    ] {
        builder
            .append(vec![TrimPiece::stored(vec![
                [a[0], a[1], 0., 1.],
                [b[0], b[1], 0., 1.],
            ])])
            .unwrap();
    }
    let face = builder.finish().unwrap();
    assert_eq!(face.trims().len(), 5);
    // A partial span stays valid even when it needs two cuts away from the knots.
    let partial = restrict_trim(&curve, [0.2, 0.8], &mut work).unwrap();
    let a = partial.first().unwrap().end(true).unwrap();
    let b = partial.last().unwrap().end(false).unwrap();
    for (end, y) in [(a, 0.2), (b, 0.8)] {
        assert_eq!([end.uv[0].lo, end.uv[0].hi], [s, s]);
        assert!(end.uv[1].lo <= y && y <= end.uv[1].hi);
    }
}

#[test]
fn rounded_equal_trim_endpoints_require_a_certified_native_join() {
    // Distinct exact rational x coordinates that both round to binary64's 1/3.
    let mut builder =
        FaceBuilder::new(unit_plane(), [[0., 1.]; 2], 0, &mut budget(10_000)).unwrap();
    let mut work = budget(100_000);
    let mut append = |h: Homogeneous| {
        let curve = pcurve(&[0., 0., 1., 1.], 1, &[h; 2]);
        builder
            .append(restrict_trim(&curve, [0., 1.], &mut work).unwrap())
            .unwrap()[0]
    };
    let a = append([1., 0., 0., 3.]);
    let b = append([1.0_f64.next_down(), 0., 0., 3.]);
    let same = append([2., 0., 0., 6.]);
    assert_eq!(a.nominal, b.nominal);
    assert!(!a.same(b));
    assert!(
        builder
            .join(
                a,
                b,
                Point3::new(2., 0., 0.),
                1e-14,
                [0.; 2],
                &mut budget(10_000)
            )
            .is_err()
    );
    assert_eq!(builder.face.trims.len(), 3);
    builder
        .join(
            a,
            b,
            Point3::new(1. / 3., 0., 0.),
            1e-14,
            [0.; 2],
            &mut budget(10_000),
        )
        .unwrap();
    assert_eq!(builder.face.joins.len(), 1);
    assert!(builder.face.trim_bounds.contains_key(&3));
    // Projectively equal stored ends still need no connector.
    assert!(a.same(same));
    builder
        .join(
            a,
            same,
            Point3::new(0., 0., 0.),
            0.,
            [0.; 2],
            &mut budget(0),
        )
        .unwrap();
    assert_eq!(builder.face.trims.len(), 4);
}

#[test]
fn partial_native_trim_bounds_enclose_the_exact_blossom_in_both_orientations() {
    // Inserting u = 1 gives K = (2 P1 + P2) / 3. Half of the first span [P0, P1, K] and
    // half of the second [K, P2, P3] have these exact rational Bernstein coordinates,
    // compared as products, never rounded quotients.
    let knots = [0., 0., 0., 1., 3., 3., 3.];
    let input = [[0., 0.], [3., 3.], [4., -2.], [9., 3.]].map(|[u, v]| [u, v, 0., 1.]);
    let curve = pcurve(&knots, 2, &input);
    let mut spans = restrict_trim(&curve, [0.5, 2.], &mut budget(100_000)).unwrap();
    let expected = [
        [
            [(7., 3.), (11., 6.)],
            [(19., 6.), (13., 6.)],
            [(10., 3.), (4., 3.)],
        ],
        [
            [(10., 3.), (4., 3.)],
            [(11., 3.), (-1., 3.)],
            [(61., 12.), (1., 12.)],
        ],
    ];
    for reverse in [false, true] {
        if reverse {
            spans.reverse();
            for span in &mut spans {
                span.reverse();
            }
        }
        for (i, piece) in spans.iter().enumerate() {
            let bounds = piece.bounds().unwrap();
            for (j, h) in bounds.iter().enumerate() {
                let [x, y] =
                    expected[if reverse { 1 - i } else { i }][if reverse { 2 - j } else { j }];
                for (value, (numerator, denominator)) in h[..2].iter().zip([x, y]) {
                    let compare = |v| diff_sign(v, denominator, numerator, 1.);
                    assert!(compare(value.lo) <= 0 && compare(value.hi) >= 0);
                }
            }
        }
    }
}

#[test]
fn unrepresentable_internal_trim_value_keeps_both_neighboring_numbers() {
    let s = f64::from_bits(1);
    let controls = [[0., 0.], [s, 0.25], [0., 0.75], [0., 1.]].map(|[u, v]| [u, v, 0., 1.]);
    let curve = pcurve(&[0., 0., 0., 0.5, 1., 1., 1.], 2, &controls);
    let spans = restrict_trim(&curve, [0., 1.], &mut budget(100_000)).unwrap();
    // At t = 1/2, x = s/2 is positive but below every positive double.
    for (piece, first) in [(&spans[0], false), (&spans[1], true)] {
        let end = piece.end(first).unwrap();
        assert!(end.uv[0].lo <= 0. && end.uv[0].hi >= s);
        assert!(!end.same([0., 0.5].into()));
    }
}

#[test]
fn translated_collapsed_side_has_a_bounded_native_preimage_cover() {
    // S(u, v) = (c + u v, c + v, 0): every u at v = 0 is in the ball, and v > r is ruled out
    // by y alone; the translated patch keeps these bounds without listing cells along the
    // whole pole.
    let c = 1_048_576.;
    let r = 1. / 262_144.;
    let n = bilinear(&[
        vec![[c, c, 0., 1.], [c, c + 1., 0., 1.]],
        vec![[c, c, 0., 1.], [c + 1., c + 1., 0., 1.]],
    ]);
    let uv = [[0., 1.]; 2];
    let span = ChartSpan::new(&n, uv).unwrap();
    let bounds = prepare::preimage_cover(
        &span,
        uv,
        [c, c, 0.].map(ivl::at),
        ivl::at(r).square_ulp(),
        // A 4 x 4 grid has four u restrictions to evaluate.
        &mut budget(16_000),
    )
    .unwrap()
    .unwrap();
    assert_eq!(bounds[0], uv[0]);
    assert_eq!(bounds[1][0], 0.);
    assert!(bounds[1][1] >= r && bounds[1][1] < 2. * r, "{bounds:?}");
}

/// The ops tests (`raw_source_size_and_work_are_checked_before_homogeneous_conversion`):
/// the size check comes before any work, and the conversion's charge before the span's.
#[test]
fn raw_source_size_and_work_are_checked_before_homogeneous_conversion() {
    let line = pcurve(&[0., 0., 1., 1.], 1, &[[0., 0., 0., 1.], [1., 0., 0., 1.]]);
    assert!(matches!(
        restrict_trim(&line, [0., 1.], &mut budget(0)),
        Err(FormsError::Exhausted(_))
    ));
    // The 12-unit conversion passes; the span then exhausts the same budget.
    assert!(matches!(
        restrict_trim(&line, [0., 1.], &mut budget(12)),
        Err(FormsError::Exhausted(_))
    ));
    let count = MAX_CONTROLS - 1;
    let mut knots = vec![0.0, 0.0];
    #[expect(clippy::cast_precision_loss, reason = "small counts")]
    knots.extend((1..count - 1).map(|k| k as f64));
    #[expect(clippy::cast_precision_loss, reason = "small counts")]
    knots.extend([count as f64 - 1.0; 2]);
    #[expect(clippy::cast_precision_loss, reason = "small counts")]
    let points: Vec<Homogeneous> = (0..count).map(|k| [k as f64, 0.0, 0.0, 1.0]).collect();
    let oversized = pcurve(&knots, 1, &points);
    let mut b = Budget::unlimited();
    assert_eq!(
        restrict_trim(&oversized, [0.0, 1.0], &mut b).unwrap_err(),
        bad("raw Form pcurve exceeds its borrowed-size budget")
    );
    assert_eq!(b.used(), 0);
}

#[test]
fn rational_pcurve_preserves_normal_weights_and_refuses_subnormals_before_use() {
    let w = f64::MIN_POSITIVE;
    let line = |w| pcurve(&[0., 0., 1., 1.], 1, &[[0., 0., 0., w], [w, 0., 0., w]]);
    let pieces = restrict_trim(&line(w), [0., 1.], &mut budget(128)).unwrap();
    assert_eq!(pieces.len(), 1);
    assert_eq!(
        pieces[0].nominal_controls(),
        &[[0., 0., 0., w], [w, 0., 0., w]]
    );
    assert!(restrict_trim(&line(w.next_down()), [0., 1.], &mut budget(128)).is_err());
    assert!(restrict_trim(&line(w), [2., 3.], &mut budget(128)).is_err());
    assert!(restrict_trim(&line(w), [1., 0.], &mut budget(128)).is_err());
}

#[test]
fn native_pcurve_knot_insertion_preserves_a_constant_subnormal_coordinate() {
    let s = f64::from_bits(1);
    let controls = [0., 0.25, 0.75, 1.].map(|y| [s, y, 0., 1.]);
    let curve = pcurve(&[0., 0., 0., 0.5, 1., 1., 1.], 2, &controls);
    let pieces = restrict_trim(&curve, [0., 1.], &mut budget(100_000)).unwrap();
    let [left, right] = pieces.as_slice() else {
        panic!("expected two native spans")
    };
    assert_eq!(left.nominal_controls().last().unwrap()[0], s);
    assert_eq!(right.nominal_controls()[0][0], s);
}

/// A plane face's corners are exact, so its one tile needs no enclosure; a skew chart whose
/// corners round keeps one, and the nominal corners lie inside it.
#[test]
fn a_plane_tile_is_its_corners() {
    let tiles = tiles_of(&unit_plane(), [[0., 2.], [1., 3.]], 1000).unwrap();
    assert_eq!(tiles.len(), 1);
    assert!(tiles[0].enclosed.is_none());
    assert_eq!(
        tiles[0].controls,
        vec![
            [0., 1., 0., 1.],
            [2., 1., 0., 1.],
            [0., 3., 0., 1.],
            [2., 3., 0., 1.]
        ]
    );
    let skew = plane([0.1, 0.2, 0.3], [0.7, 0.1, 0.3]);
    let tiles = tiles_of(&skew, [[0.3, 1.7], [0.1, 0.9]], 1000).unwrap();
    let tile = &tiles[0];
    for k in 0..4 {
        let h = tile.bounded_control(k).unwrap();
        assert!(
            h.iter()
                .zip(tile.controls[k])
                .all(|(r, x)| r.lo <= x && x <= r.hi)
        );
    }
}

/// A 200 by 100 view with its corner at (10, 20), whose near plane is the world plane `z = 0`: a point's clip
/// weight is its height.
fn view() -> Projection {
    Projection {
        matrix: [
            [1., 0., 0., 0.],
            [0., 1., 0., 0.],
            [0., 0., 0., 1.],
            [0., 0., 0., 0.],
        ],
        origin: [10., 20.],
        size: [200., 100.],
    }
}

fn hull(proj: &Projection, controls: &[[f64; 4]]) -> Result<Option<Vec<[f64; 3]>>> {
    project_hull(proj, controls.iter().copied())
}

fn refusal(proj: &Projection, controls: &[[f64; 4]]) -> &'static str {
    match hull(proj, controls) {
        Err(FormsError::Invalid { why, .. }) => why,
        other => panic!("{controls:?}: {other:?}"),
    }
}

#[test]
fn a_projected_hull_is_in_screen_points_with_its_clip_weights() {
    // the middle, right and up of it, left and down of it, and twice as far with a weight of three
    let controls = [
        [0., 0., 1., 1.],
        [0.5, 0.5, 1., 1.],
        [-1., -1., 1., 1.],
        [3., 3., 6., 3.],
    ];
    let got = hull(&view(), &controls).unwrap().unwrap();
    let want = [
        [110., 70., 1.],
        [160., 45., 1.],
        [10., 120., 1.],
        [160. * 6., 45. * 6., 6.],
    ];
    assert_eq!(got, want);
    // a view from elsewhere: its shift counts as often as the control's weight says
    let moved = Projection {
        matrix: [
            view().matrix[0],
            view().matrix[1],
            view().matrix[2],
            [2., 0., 0., 5.],
        ],
        ..view()
    };
    let got = hull(&moved, &[[1., 1., 2., 1.], [3., 3., 6., 3.]]);
    let want = vec![[1070., 440., 7.], [3210., 1320., 21.]];
    assert_eq!(got, Ok(Some(want)));
}

#[test]
fn a_hull_behind_the_near_plane_is_none_and_one_across_it_is_refused() {
    const ACROSS: &str = "the Form selection crosses the camera near plane; rotate or zoom out";
    let at = |z: f64, w: f64| [0., 0., z * w, w];
    let v = view();
    assert_eq!(hull(&v, &[at(-1., 1.), at(-2., 1.)]), Ok(None));
    assert_eq!(hull(&v, &[at(0., 1.), at(-2., 1.)]), Ok(None));
    assert_eq!(refusal(&v, &[at(1., 1.), at(-1., 1.)]), ACROSS);
    assert_eq!(refusal(&v, &[at(-1., 1.), at(1., 1.), at(1., 1.)]), ACROSS);
    // the plane lies 1e-9 in front of the eye, whatever a control's own weight, and is behind itself
    assert_eq!(hull(&v, &[at(1e-9, 1.); 2]), Ok(None));
    for w in [1e-3, 1., 1e3] {
        assert_eq!(hull(&v, &[at(0.5e-9, w); 2]), Ok(None), "{w}");
        assert!(matches!(hull(&v, &[at(2e-9, w); 2]), Ok(Some(_))), "{w}");
    }
}

#[test]
fn a_hull_that_cannot_be_projected_is_refused() {
    const INPUT: &str = "invalid Form curve projection input";
    const OVERFLOW: &str = "Form curve projection overflowed";
    let (v, on) = (view(), [0., 0., 1., 1.]);
    assert!(matches!(hull(&v, &[on; 33]), Ok(Some(_))));
    let least = f64::MIN_POSITIVE;
    assert!(matches!(
        hull(&v, &[on, [0., 0., least, least]]),
        Ok(Some(_))
    ));
    for count in [0, 1, 34] {
        assert_eq!(refusal(&v, &vec![on; count]), INPUT, "{count} controls");
    }
    for bad in [
        [f64::NAN, 0., 1., 1.],
        [0., f64::INFINITY, 1., 1.],
        [0., 0., 1., 0.],
        [0., 0., 1., -1.],
        [0., 0., 1., f64::MIN_POSITIVE / 2.],
        [0., 0., 1., f64::NAN],
    ] {
        assert_eq!(refusal(&v, &[on, bad]), INPUT, "{bad:?}");
    }
    let odd = |origin, size| Projection { origin, size, ..v };
    for proj in [
        odd([f32::NAN, 0.], v.size),
        odd([0., f32::INFINITY], v.size),
        odd(v.origin, [0., 100.]),
        odd(v.origin, [200., -100.]),
        odd(v.origin, [f32::INFINITY, 100.]),
    ] {
        assert_eq!(refusal(&proj, &[on; 2]), INPUT, "{proj:?}");
    }
    // past what a number holds in the clip coordinates, and only on the screen
    let steep = Projection {
        matrix: [[1e200, 0., 0., 0.], v.matrix[1], v.matrix[2], v.matrix[3]],
        ..v
    };
    assert_eq!(refusal(&steep, &[on, [1e200, 0., 1., 1.]]), OVERFLOW);
    assert_eq!(refusal(&v, &[on, [1e307, 0., 1., 1.]]), OVERFLOW);
    // nor is a hull behind the eye whose clip weight is past it one that is not seen
    let deep = Projection {
        matrix: [v.matrix[0], v.matrix[1], [0., 0., 0., 1e200], v.matrix[3]],
        ..v
    };
    assert_eq!(refusal(&deep, &[[0., 0., -1e200, 1.]; 2]), OVERFLOW);
}
