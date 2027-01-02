// Written for solidcorex. Apache-2.0.
//! The pin's region and visibility query tests (#26471: `native_face/tests.rs`), in scx's
//! types. The pin's `&mut usize` work is a [`Budget`], its `QueryError::Callback` a
//! caller-chosen [`FormsError::Invalid`] and its `QueryError::Budget`
//! [`FormsError::Exhausted`].

use std::collections::BTreeMap;

use super::super::screen::{Region, contains, segment_touches_box};
use super::super::trim::TrimPiece;
use super::super::{FaceBuilder, NativeSurface};
use super::*;

const PROBE: &str = "test";

fn callback(why: &'static str) -> FormsError {
    FormsError::Invalid { op: PROBE, why }
}

fn work(n: u64) -> Budget {
    Budget::new(n)
}

fn exhausted<T: core::fmt::Debug>(result: &Result<T>) -> bool {
    matches!(result, Err(FormsError::Exhausted(_)))
}

fn h(x: f64, y: f64, z: f64) -> Homogeneous {
    [x, y, z, 1.0]
}

fn projection() -> Projection {
    Projection {
        matrix: [
            [0.02, 0., 0., 0.],
            [0., -0.02, 0., 0.],
            [0., 0., 1., 0.],
            [-1., 1., 0., 1.],
        ],
        origin: [0.; 2],
        size: [100.; 2],
    }
}

fn region(crossing: bool, a: [f64; 2], b: [f64; 2]) -> Region {
    Region {
        bounds: [a[0], a[1], b[0], b[1]],
        crossing,
        lasso: Vec::new(),
    }
}

fn lasso(points: &[[f64; 2]]) -> Region {
    let bounds = points.iter().fold(
        [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ],
        |b, &[x, y]| [b[0].min(x), b[1].min(y), b[2].max(x), b[3].max(y)],
    );
    Region {
        bounds,
        lasso: points.to_vec(),
        crossing: false,
    }
}

/// A closed polyline of exact degree-one trims.
fn wire(points: &[[f64; 2]]) -> Vec<Vec<Homogeneous>> {
    points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(a, b)| vec![h(a[0], a[1], 0.), h(b[0], b[1], 0.)])
        .collect()
}

fn face(tiles: Vec<Tile>, trims: Vec<Vec<Homogeneous>>, native_face: usize) -> PreparedFace {
    PreparedFace {
        native_face,
        tiles,
        trims,
        trim_bounds: BTreeMap::new(),
        joins: Vec::new(),
    }
}

/// A 20 by 20 square in z = 0 (uv is world xy) with a 4 by 4 hole at its centre.
fn square_with_hole() -> PreparedFace {
    let mut trims = wire(&[[0., 0.], [20., 0.], [20., 20.], [0., 20.]]);
    trims.extend(wire(&[[8., 8.], [8., 12.], [12., 12.], [12., 8.]]));
    let tile = Tile {
        enclosed: None,
        degree: [1, 1],
        uv: [[0., 20.]; 2],
        controls: vec![
            h(0., 0., 0.),
            h(20., 0., 0.),
            h(0., 20., 0.),
            h(20., 20., 0.),
        ],
    };
    face(vec![tile], trims, 7)
}

/// A biquadratic sheet on x = 0 whose interior folds out to x = 10.
fn folded() -> PreparedFace {
    let controls = (0..3)
        .flat_map(|j| {
            (0..3).map(move |i| {
                h(
                    if i == 1 && j == 1 { 40. } else { 0. },
                    f64::from(j) * 10.,
                    f64::from(i),
                )
            })
        })
        .collect();
    let tile = Tile {
        enclosed: None,
        degree: [2, 2],
        uv: [[0., 1.]; 2],
        controls,
    };
    face(
        vec![tile],
        wire(&[[0., 0.], [1., 0.], [1., 1.], [0., 1.]]),
        0,
    )
}

/// The uv box of an occlusion hull, using all of each control enclosure as the display does.
fn hull_uv_bounds(controls: &[[[f64; 2]; 4]]) -> [f64; 4] {
    controls.iter().fold(
        [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ],
        |mut bounds, control| {
            let [x, y, _, w] = control.map(|[lo, hi]| Ivl::new(lo, hi));
            for (i, v) in [x, y].into_iter().enumerate() {
                let r = v.div_ulp(w);
                bounds[i] = bounds[i].min(r.lo);
                bounds[i + 2] = bounds[i + 2].max(r.hi);
            }
            bounds
        },
    )
}

#[expect(
    clippy::unnecessary_wraps,
    reason = "the occlusion callback's signature"
)]
fn never_hull(_: &[[[f64; 2]; 4]], _: &mut Budget) -> Result<bool> {
    Ok(false)
}

#[test]
fn screen_bounds_and_witnesses_preserve_a_sub_ulp_viewport_offset() {
    // At this viewport's centre the exact screen x is world x; adding 1 before cancelling
    // the origin would round 2^-54 away.
    let mut proj = Projection {
        matrix: [
            [1., 0., 0., 0.],
            [0., 1., 0., 0.],
            [0., 0., 1., 0.],
            [0., 0., 0., 1.],
        ],
        origin: [-1., -1.],
        size: [2., 2.],
    };
    let x = f64::EPSILON * 0.25;
    let world = h(x, 0., 0.);
    let bounds = project_bounds(&proj, core::iter::once(enclosed_control(&world)))
        .unwrap()
        .unwrap();
    let includes = region(true, [x * 0.5, -1.], [1., 1.]);
    let misses = region(true, [-1., -1.], [x * 0.5, 1.]);
    assert!(bounds[0] <= x && x <= bounds[2]);
    assert!(!visibility_outside(&includes, bounds));
    let control = enclosed_control(&world);
    assert!(
        witness_visible(
            &proj,
            &includes,
            world,
            control,
            &mut work(100),
            &mut |_, _| Ok(true)
        )
        .unwrap()
    );
    assert!(
        !witness_visible(
            &proj,
            &misses,
            world,
            control,
            &mut work(100),
            &mut |_, _| { panic!("out-of-region witness") }
        )
        .unwrap()
    );
    // A translated view puts the point at 1 + 2^-54, between floats; even the nearest
    // rounded coordinate (1) is inside this box, but the enclosure is not.
    proj.matrix[3][0] = 1.;
    let rounded_only = region(true, [0., -1.], [1., 1.]);
    assert!(
        !witness_visible(
            &proj,
            &rounded_only,
            world,
            control,
            &mut work(100),
            &mut |_, _| { panic!("ambiguous witness") }
        )
        .unwrap()
    );
}

#[test]
fn material_witness_keeps_tensor_evaluation_roundoff_before_projection() {
    // At u = 1/2 the exact linear blend is 1/2 + 2^-56, which rounds to 1/2.
    let mut face = square_with_hole();
    let tile = &mut face.tiles[0];
    for (point, x) in tile
        .controls
        .iter_mut()
        .zip([1., f64::EPSILON / 8., 1., f64::EPSILON / 8.])
    {
        point[0] = x;
    }
    let at = [0.5, 0.5];
    assert_eq!(eval_tile(tile, at).unwrap()[0], 0.5);
    let [x, _, _, _] = enclosed_tile_value(tile, at).unwrap();
    assert!(x.lo <= 0.5 && x.hi > 0.5);
}

#[test]
fn child_hull_and_occlusion_enclose_the_exact_half_blend() {
    let mut tile = square_with_hole().tiles.remove(0);
    for (point, x) in tile
        .controls
        .iter_mut()
        .zip([1., f64::EPSILON / 8., 1., f64::EPSILON / 8.])
    {
        point[0] = x;
    }
    // In the right half the largest x is exactly 1/2 + 2^-56.
    let [_, child] = split_tile(&tile, 0, &mut work(1_000_000)).unwrap();
    let control = child.bounded_controls().next().unwrap();
    assert!(control[0].lo <= 0.5 && control[0].hi > 0.5);
    let hull = child.occlusion_controls(&mut work(1_000_000)).unwrap();
    assert!(hull.iter().any(|point| point[0][1] > 0.5));
}

#[test]
fn lasso_parity_and_contact_survive_overflow_and_underflow() {
    for scale in [1e200, 1e-200] {
        let triangle = lasso(&[[0., 0.], [scale, scale], [0., scale]]);
        assert!(!contains(&triangle, [0.75 * scale, 0.25 * scale]));
        assert!(contains(&triangle, [0.25 * scale, 0.75 * scale]));
    }
    let huge = lasso(&[[0., 0.], [1e200, 1e200], [0., 1e200]]);
    assert!(!contains(&huge, [2e150, 1e150]));
    let (a, b) = ([1e308, 1.], [-1e308, -1.]);
    let rect = [-1., -0.1, 1., 0.1];
    let diagonal = lasso(&[a, b, [-1e308, 1.]]);
    assert!(segment_touches_box(a, b, rect));
    assert!(!visibility_outside(&diagonal, rect));
    assert!(!segment_touches_box(a, b, [-1., 0.2, 1., 0.3]));
}

#[test]
fn face_visibility_searches_interior_beyond_the_initial_hidden_witnesses() {
    let face = square_with_hole();
    for area in [
        region(false, [-1., -1.], [21., 21.]),
        region(true, [-1., -1.], [21., 21.]),
        lasso(&[[-1., -1.], [21., -1.], [21., 21.], [-1., 21.]]),
    ] {
        let mut visible = |p: Point3, budget: &mut Budget| {
            spend(budget, 1)?;
            Ok(p.x > 4.9 && p.x < 5.1 && p.y > 9.9 && p.y < 10.1)
        };
        let mut uncertified = |_: &[[[f64; 2]; 4]], budget: &mut Budget| {
            spend(budget, 1)?;
            Ok(false)
        };
        assert_eq!(
            face.has_visible(
                &projection(),
                &area,
                &mut work(1_000_000),
                &mut visible,
                &mut uncertified
            ),
            Ok(true)
        );
    }
}

#[test]
fn root_corner_visibility_uses_exact_trimmed_material_before_depth_passes() {
    let mut face = square_with_hole();
    let area = region(false, [-1., -1.], [21., 21.]);
    let near_corner =
        |p: Point3| (0.00015..0.00016).contains(&p.x) && (0.00015..0.00016).contains(&p.y);
    let mut visible = |p: Point3, _: &mut Budget| Ok(near_corner(p));
    let mut hull_calls = 0;
    let mut uncertified = |_: &[[[f64; 2]; 4]], _: &mut Budget| {
        hull_calls += 1;
        Ok(false)
    };
    assert_eq!(
        face.has_visible(
            &projection(),
            &area,
            &mut work(64_000),
            &mut visible,
            &mut uncertified
        ),
        Ok(true)
    );
    assert_eq!(hull_calls, 1, "the root witness avoids subdivision");

    let mut cancelled = |p: Point3, _: &mut Budget| {
        if near_corner(p) {
            Err(FormsError::Cancelled)
        } else {
            Ok(false)
        }
    };
    assert_eq!(
        face.has_visible(
            &projection(),
            &area,
            &mut work(64_000),
            &mut cancelled,
            &mut never_hull
        ),
        Err(FormsError::Cancelled)
    );

    face.trims.extend(wire(&[
        [0.00014, 0.00014],
        [0.00017, 0.00014],
        [0.00017, 0.00017],
        [0.00014, 0.00017],
    ]));
    let tile = face.tiles[0].clone();
    assert_eq!(
        face.root_corner_visible(&projection(), &area, &tile, &mut work(64_000), &mut visible),
        Ok(false)
    );
}

/// A point near a trim corner, seen only by the probes there: the limit decides whether the query
/// ends, never what it answers, and the work it tells is enough for it.
#[test]
fn root_corner_visibility_answers_the_same_on_every_limit_that_holds_its_work() {
    let face = square_with_hole();
    let area = region(false, [-1., -1.], [21., 21.]);
    for exponent in [3, 11, 17, 19] {
        for far in [false, true] {
            // where the probe of this scale looks, and nothing else of the face is seen
            let at = 20. * scx_num::fmath::powi(0.5, exponent);
            let at = if far { 20. - at } else { at };
            let wide = 0.01 * at.min(20. - at);
            let (lo, hi) = (at - wide, at + wide);
            let ask = |limit: u64| {
                let mut budget = work(limit);
                let seen = face.has_visible(
                    &projection(),
                    &area,
                    &mut budget,
                    &mut |p: Point3, budget: &mut Budget| {
                        spend(budget, 40)?;
                        Ok((lo..hi).contains(&p.x) && (lo..hi).contains(&p.y))
                    },
                    &mut |hull: &[[[f64; 2]; 4]], budget: &mut Budget| {
                        spend(budget, 1)?;
                        let beside = |axis: usize| {
                            hull.iter().all(|c| c[axis][1] < lo)
                                || hull.iter().all(|c| c[axis][0] > hi)
                        };
                        Ok(beside(0) || beside(1))
                    },
                );
                (seen, budget.used())
            };
            let (seen, whole) = ask(u64::MAX);
            assert_eq!(seen, Ok(true), "{exponent} {far}");
            for limit in [0, 1, whole / 16, whole / 2, whole - 1] {
                let (seen, _) = ask(limit);
                assert!(
                    matches!(&seen, Err(FormsError::Exhausted(e)) if e.limit == limit),
                    "{exponent} {far} {limit} of {whole}: {seen:?}"
                );
            }
            // 56,200 to 65,600 once ended as unresolved for the smallest two
            for limit in [whole, whole + 1, 16 * whole, 58_000, 64_000, 262_144] {
                let got = ask(limit);
                assert_eq!(
                    got,
                    (Ok(true), whole),
                    "{exponent} {far} {limit} of {whole}"
                );
            }
        }
    }
}

#[test]
fn face_visibility_holes_and_certificates_are_distinct_from_hidden_samples() {
    let face = square_with_hole();
    let mut visible = |_: Point3, _: &mut Budget| Ok(true);
    assert_eq!(
        face.has_visible(
            &projection(),
            &region(true, [9., 9.], [11., 11.]),
            &mut work(1_000_000),
            &mut visible,
            &mut never_hull
        ),
        Ok(false)
    );
    let mut hidden = |_: Point3, _: &mut Budget| Ok(false);
    let area = region(false, [-1., -1.], [21., 21.]);
    assert!(
        face.has_visible(
            &projection(),
            &area,
            &mut work(1_000_000),
            &mut hidden,
            &mut never_hull
        )
        .is_err()
    );
    let mut certified = |_: &[[[f64; 2]; 4]], _: &mut Budget| Ok(true);
    assert_eq!(
        face.has_visible(
            &projection(),
            &area,
            &mut work(1_000_000),
            &mut hidden,
            &mut certified
        ),
        Ok(false)
    );
}

#[test]
fn face_visibility_lasso_exclusion_does_not_query_outside_material() {
    let mut face = square_with_hole();
    for tile in &mut face.tiles {
        for point in &mut tile.controls {
            point[0] = 9. * point[3] + point[0] * 0.1;
            point[1] = 15. * point[3] + point[1] * 0.1;
        }
    }
    let notch = lasso(&[
        [0., 0.],
        [20., 0.],
        [20., 20.],
        [12., 20.],
        [12., 8.],
        [8., 8.],
        [8., 20.],
        [0., 20.],
    ]);
    let mut never = |_: Point3, _: &mut Budget| -> Result<bool> {
        panic!("a lasso-excluded face must not query visibility")
    };
    assert_eq!(
        face.has_visible(
            &projection(),
            &notch,
            &mut work(1_000_000),
            &mut never,
            &mut never_hull
        ),
        Ok(false)
    );
}

#[test]
fn face_visibility_finds_folded_interior_without_a_visible_trim_in_the_region() {
    let mut visible = |p: Point3, _: &mut Budget| Ok(p.x > 9.);
    assert_eq!(
        folded().has_visible(
            &projection(),
            &region(false, [9., 9.], [11., 11.]),
            &mut work(1_000_000),
            &mut visible,
            &mut never_hull
        ),
        Ok(true)
    );
}

#[test]
fn face_visibility_propagates_callback_and_shared_budget_errors() {
    let mut face = square_with_hole();
    // The full tile's centre is an interior material witness in this square.
    face.trims = wire(&[[0., 0.], [20., 0.], [20., 20.], [0., 20.]]);
    let area = region(true, [9., 9.], [11., 11.]);
    let mut visible = |_: Point3, _: &mut Budget| Ok(true);
    assert!(exhausted(&face.has_visible(
        &projection(),
        &area,
        &mut work(1),
        &mut visible,
        &mut never_hull
    )));

    let mut visibility_calls = 0;
    let mut failed = |_: Point3, _: &mut Budget| {
        visibility_calls += 1;
        Err(callback("visibility probe"))
    };
    assert_eq!(
        face.has_visible(
            &projection(),
            &area,
            &mut work(1_000_000),
            &mut failed,
            &mut never_hull
        ),
        Err(callback("visibility probe"))
    );
    assert!(visibility_calls > 0);

    let mut occlusion_calls = 0;
    let mut hidden = |_: Point3, _: &mut Budget| Ok(false);
    let mut failed_hull = |_: &[[[f64; 2]; 4]], _: &mut Budget| {
        occlusion_calls += 1;
        Err(callback("occlusion probe"))
    };
    assert_eq!(
        face.has_visible(
            &projection(),
            &area,
            &mut work(1_000_000),
            &mut hidden,
            &mut failed_hull
        ),
        Err(callback("occlusion probe"))
    );
    assert!(occlusion_calls > 0);
}

#[test]
fn screen_line_crossings_certify_the_world_enclosure_and_respect_trim_holes() {
    let face = square_with_hole();
    for (a, b) in [([1., 3.], [19., 3.]), ([3., 1.], [3., 19.])] {
        let area = region(true, a, b);
        assert!(
            face.visible_line_crossing(
                &projection(),
                &area,
                &mut work(100_000),
                &mut |world, _| {
                    assert!(world[2][0] <= 0. && 0. <= world[2][1]);
                    assert!(world[..2].iter().all(|&[lo, hi]| lo > 0. && hi < 20.));
                    Ok(true)
                }
            )
            .unwrap()
        );
        assert!(
            !face
                .visible_line_crossing(&projection(), &area, &mut work(100_000), &mut |_, _| Ok(
                    false
                ))
                .unwrap()
        );
    }
    // The projected line crosses only the hole at this station.
    assert!(
        !face
            .visible_line_crossing(
                &projection(),
                &region(true, [9., 10.], [11., 10.]),
                &mut work(100_000),
                &mut |_, _| panic!("the trim hole has no material witness")
            )
            .unwrap()
    );
    assert!(
        !face
            .visible_line_crossing(
                &projection(),
                &region(true, [30., 10.], [40., 10.]),
                &mut work(100_000),
                &mut |_, _| panic!("the crossing is outside the drag segment")
            )
            .unwrap()
    );
}

#[test]
fn face_regions_find_material_without_touching_an_outline_and_exclude_holes() {
    let face = square_with_hole();
    assert_eq!(face.native_face, 7);
    assert_eq!(
        face.inside([4., 4.], &mut work(1_000_000)).unwrap(),
        Some(true)
    );
    assert_eq!(
        face.inside([10., 10.], &mut work(1_000_000)).unwrap(),
        Some(false)
    );
    assert_eq!(face.inside([8., 10.], &mut work(1_000_000)).unwrap(), None);
    let takes = |area: Region| {
        face.takes(&projection(), &area, &mut work(1_000_000))
            .unwrap()
    };
    assert!(takes(region(true, [3., 3.], [5., 5.])));
    assert!(!takes(region(true, [9., 9.], [11., 11.])));
    assert!(takes(region(false, [-1., -1.], [21., 21.])));
    assert!(!takes(region(false, [-1., -1.], [19., 21.])));
}

#[test]
fn face_regions_account_for_silhouettes_inside_the_surface_parameter_domain() {
    let face = folded();
    // Every projected trim is on x = 0; the material's interior reaches x = 10.
    assert!(
        face.takes(
            &projection(),
            &region(true, [9., 9.], [11., 11.]),
            &mut work(1_000_000)
        )
        .unwrap()
    );
    assert!(
        !face
            .takes(
                &projection(),
                &region(false, [-1., -1.], [1., 21.]),
                &mut work(1_000_000)
            )
            .unwrap()
    );
}

#[test]
fn face_window_lasso_contains_the_material_and_rejects_a_concave_cutout() {
    let face = square_with_hole();
    let enclosing = lasso(&[[-1., -1.], [21., -1.], [21., 21.], [-1., 21.]]);
    assert!(
        face.takes(&projection(), &enclosing, &mut work(1_000_000))
            .unwrap()
    );
    let notched = lasso(&[
        [-1., -1.],
        [21., -1.],
        [21., 21.],
        [12., 21.],
        [12., 8.],
        [8., 8.],
        [8., 21.],
        [-1., 21.],
    ]);
    assert!(
        !face
            .takes(&projection(), &notched, &mut work(1_000_000))
            .unwrap()
    );
}

#[test]
fn straight_native_trim_stays_exact_on_and_beside_the_boundary() {
    let vertical = [[0.5, 0.], [0.5, 1.]].map(|[x, y]| h(x, y, 0.));
    let horizontal = [[0., 0.5], [1., 0.5]].map(|[x, y]| h(x, y, 0.));
    let left = 0.5f64.next_down();
    let right = 0.5f64.next_up();
    for controls in [vertical, [vertical[1], vertical[0]]] {
        let ray = |q| ray_crosses(&controls, q, &mut work(3), 0).unwrap();
        assert_eq!(ray([0.5, 0.5]), None);
        assert_eq!(ray([left, 0.5]), Some(true));
        assert_eq!(ray([right, 0.5]), Some(false));
        assert_eq!(ray([left, 0.]), Some(true));
        assert_eq!(ray([left, 1.]), Some(false));
        assert!(!curve_clear(&controls, [left, 0.25, right, 0.75], &mut work(3), 0).unwrap());
        assert!(curve_clear(&controls, [right, 0.25, 0.9, 0.75], &mut work(3), 0).unwrap());
    }
    assert_eq!(
        ray_crosses(&horizontal, [0.5, 0.5], &mut work(3), 0).unwrap(),
        None
    );
    assert_eq!(
        ray_crosses(&horizontal, [0.5, right], &mut work(3), 0).unwrap(),
        Some(false)
    );
    assert!(!curve_clear(&horizontal, [0.25, left, 0.75, right], &mut work(3), 0).unwrap());
}

#[test]
fn disjoint_trim_bounds_answer_before_refining_and_keep_tight_budget() {
    let curve = [[0., 0., 0., 1.], [1., 1., 0., 1.], [2., 0., 0., 1.]];
    let mut budget = work(6);
    assert_eq!(
        ray_crosses(&curve, [3., 0.5], &mut budget, 0),
        Ok(Some(false))
    );
    assert_eq!(budget.remaining(), 0);
}

#[test]
fn finishing_a_hidden_hull_does_not_require_memo_work() {
    let area = region(true, [-1., -1.], [21., 21.]);
    let mut budget = work(1_000_000);
    assert_eq!(
        square_with_hole().has_visible(
            &projection(),
            &area,
            &mut budget,
            &mut |_, _| Ok(false),
            &mut |_, budget: &mut Budget| {
                let rest = budget.remaining();
                budget.charge(rest).map_err(FormsError::Exhausted)?;
                Ok(true)
            }
        ),
        Ok(false)
    );
    assert_eq!(budget.remaining(), 0);
}

#[test]
fn grouped_face_visibility_finds_right_subtrees_later_tiles_and_later_native_pieces() {
    let mut face = square_with_hole();
    face.trims.truncate(4);
    let area = region(false, [-1., -1.], [51., 21.]);
    let mut visible = |p: Point3, _: &mut Budget| Ok(p.x == 15.);
    assert_eq!(
        face.has_visible(
            &projection(),
            &area,
            &mut work(20_000),
            &mut visible,
            &mut never_hull
        ),
        Ok(true)
    );
    let [left, right] = split_tile(&face.tiles[0], 0, &mut work(1_000_000)).unwrap();
    face.tiles = vec![left, right];
    assert_eq!(
        face.has_visible(
            &projection(),
            &area,
            &mut work(20_000),
            &mut visible,
            &mut never_hull
        ),
        Ok(true)
    );
    let mut later = square_with_hole();
    later.trims.truncate(4);
    later.native_face = 8;
    for point in &mut later.tiles[0].controls {
        point[0] += 30. * point[3];
    }
    let mut later_visible = |p: Point3, _: &mut Budget| Ok(p.x == 40.);
    assert_eq!(
        PreparedFace::group_has_visible(
            &[face, later],
            &projection(),
            &area,
            &mut work(20_000),
            &mut later_visible,
            &mut never_hull
        ),
        Ok(true)
    );
    let face = square_with_hole();
    let mut hidden = |_: Point3, _: &mut Budget| Ok(false);
    let mut certified = |_: &[[[f64; 2]; 4]], _: &mut Budget| Ok(true);
    let one = core::slice::from_ref(&face);
    assert_eq!(
        PreparedFace::group_has_visible(
            one,
            &projection(),
            &area,
            &mut work(20_000),
            &mut hidden,
            &mut certified
        ),
        Ok(false)
    );
    assert!(
        PreparedFace::group_has_visible(
            one,
            &projection(),
            &area,
            &mut work(20_000),
            &mut hidden,
            &mut never_hull
        )
        .is_err()
    );
    assert!(
        PreparedFace::group_has_visible(
            &[],
            &projection(),
            &area,
            &mut work(20_000),
            &mut hidden,
            &mut certified
        )
        .is_err()
    );
}

#[test]
fn face_visibility_keeps_failed_branches_uncertain_while_searching_later_depths() {
    let mut face = square_with_hole();
    face.trims.truncate(4);
    let area = region(false, [-1., -1.], [21., 21.]);
    let mut later = |p: Point3, _: &mut Budget| {
        if p.x == 5. {
            Err(callback("left native witness is unresolved"))
        } else {
            Ok(p.x == 15. && p.y == 15.)
        }
    };
    assert_eq!(
        face.has_visible(
            &projection(),
            &area,
            &mut work(100_000),
            &mut later,
            &mut never_hull
        ),
        Ok(true)
    );
    let mut failed = |_: Point3, _: &mut Budget| Err(callback("native witness is unresolved"));
    let mut certified = |_: &[[[f64; 2]; 4]], _: &mut Budget| Ok(true);
    assert!(
        face.has_visible(
            &projection(),
            &area,
            &mut work(100_000),
            &mut failed,
            &mut certified
        )
        .is_err()
    );
}

#[test]
fn face_visibility_reuses_exact_hidden_subtrees_and_split_proofs_across_depth_passes() {
    let mut face = square_with_hole();
    face.trims.truncate(4);
    let area = region(false, [-1., -1.], [21., 21.]);
    let mut visible = |p: Point3, _: &mut Budget| Ok(p.x == 12.5 && p.y == 17.5);
    let (mut root_calls, mut left_calls) = (0, 0);
    let mut certificate = |controls: &[[[f64; 2]; 4]], budget: &mut Budget| {
        // An expensive occlusion query is not repeated because another branch needs one
        // more level.
        spend(budget, 1_000)?;
        let bbox = hull_uv_bounds(controls);
        root_calls += usize::from(bbox == [0., 0., 20., 20.]);
        left_calls += usize::from(bbox == [0., 0., 10., 20.]);
        Ok(bbox[2] <= 10. || bbox[3] <= 10.)
    };
    assert_eq!(
        face.has_visible(
            &projection(),
            &area,
            &mut work(50_000),
            &mut visible,
            &mut certificate
        ),
        Ok(true)
    );
    assert_eq!(
        root_calls, 1,
        "a structural split is reused, not reclassified"
    );
    assert_eq!(
        left_calls, 1,
        "a certified hidden subtree is pruned on later passes"
    );
}

#[test]
fn face_visibility_memo_collisions_and_eviction_never_alias_root_path_or_depth() {
    let mut budget = work(100_000);
    let mut search = Search {
        budget: &mut budget,
        pages: Vec::new(),
    };
    let first = Visit {
        root: 3,
        path: 1,
        depth: 0,
        limit: 0,
    };
    search.remember(first, Proof::Hidden).unwrap();
    assert_eq!(search.get(first).unwrap(), Some(Proof::Hidden));
    let other = (4..100_000)
        .map(|root| Visit { root, ..first })
        .find(|&visit| Search::slot(visit) == Search::slot(first))
        .unwrap();
    assert_eq!(
        search.get(other).unwrap(),
        None,
        "a slot hit is not an identity match"
    );
    search.remember(other, Proof::Split).unwrap();
    assert_eq!(
        search.get(first).unwrap(),
        None,
        "eviction permits only recomputation"
    );
    assert_eq!(search.get(other).unwrap(), Some(Proof::Split));
    assert_eq!(search.get(Visit { path: 2, ..other }).unwrap(), None);
    assert_eq!(search.get(Visit { depth: 1, ..other }).unwrap(), None);
    // The paged memo stays below a 4096-point tensor frontier even fully allocated.
    let memo_bytes = Search::SLOTS * size_of::<Memo>()
        + (Search::SLOTS / Search::PAGE) * size_of::<Option<Vec<Memo>>>();
    assert!(memo_bytes <= 4096 * size_of::<Homogeneous>());
    let mut tiny_budget = work(1);
    let mut tiny = Search {
        budget: &mut tiny_budget,
        pages: Vec::new(),
    };
    tiny.remember(first, Proof::Hidden).unwrap();
    assert!(
        tiny.pages.is_empty(),
        "a memo is optional for small exact queries"
    );
    assert_eq!(tiny.get(first).unwrap(), None);
    assert!(
        tiny.get(first).is_err(),
        "memo lookups share the query's budget"
    );
}

#[test]
fn face_visibility_deepens_without_dropping_wide_tensor_frontiers() {
    let mut face = square_with_hole();
    face.trims.truncate(4);
    let degree = MAX_DEGREE;
    let n = degree as f64;
    face.tiles[0] = Tile {
        enclosed: None,
        degree: [degree; 2],
        uv: [[0., 20.]; 2],
        controls: (0..=degree)
            .flat_map(|j| (0..=degree).map(move |i| h(20. * i as f64 / n, 20. * j as f64 / n, 0.)))
            .collect(),
    };
    // Root, corner and centre witnesses and both depth-one centres are hidden; the
    // depth-two upper-right centre is exactly visible.
    let area = region(false, [-1., -1.], [21., 21.]);
    let mut witness = |p: Point3, _: &mut Budget| Ok(p.x == 15. && p.y == 15.);
    assert_eq!(
        face.has_visible(
            &projection(),
            &area,
            &mut work(8_000_000),
            &mut witness,
            &mut never_hull
        ),
        Ok(true)
    );
    let mut hidden = |_: Point3, _: &mut Budget| Ok(false);
    let mut small_hull = |controls: &[[[f64; 2]; 4]], _: &mut Budget| {
        let bbox = hull_uv_bounds(controls);
        Ok(bbox[2] - bbox[0] <= 10. && bbox[3] - bbox[1] <= 10.)
    };
    assert_eq!(
        face.has_visible(
            &projection(),
            &area,
            &mut work(8_000_000),
            &mut hidden,
            &mut small_hull
        ),
        Ok(false)
    );
    assert!(
        face.has_visible(
            &projection(),
            &area,
            &mut work(1_000_000),
            &mut hidden,
            &mut never_hull
        )
        .is_err()
    );
}

#[test]
fn containing_window_reuses_the_certified_surface_hulls() {
    let mut face = square_with_hole();
    // Two adjacent bilinear roots: four controls and one rectangle test each.
    face.tiles = Vec::from(split_tile(&face.tiles[0], 0, &mut work(1_000)).unwrap());
    let window = region(false, [-1., -1.], [21., 21.]);
    let mut budget = work(10);
    assert_eq!(face.takes(&projection(), &window, &mut budget), Ok(true));
    assert_eq!(budget.remaining(), 0);
    assert!(exhausted(&face.takes(&projection(), &window, &mut work(9))));
}

#[test]
fn hostile_input_and_near_plane_cases_refuse_without_substituting_samples() {
    let face = square_with_hole();
    assert!(
        face.takes(
            &projection(),
            &region(true, [3., 3.], [5., 5.]),
            &mut work(1)
        )
        .is_err()
    );
    let mut behind = projection();
    behind.matrix[3][3] = -1.;
    assert!(
        !face
            .takes(
                &behind,
                &region(false, [-1., -1.], [21., 21.]),
                &mut work(1_000_000)
            )
            .unwrap()
    );
    let mut crossing = projection();
    crossing.matrix[0][3] = 1.;
    crossing.matrix[3][3] = -10.;
    assert!(
        face.takes(
            &crossing,
            &region(true, [3., 3.], [5., 5.]),
            &mut work(1_000_000)
        )
        .is_err()
    );
    let mut bad_lasso = region(false, [-1., -1.], [21., 21.]);
    bad_lasso.lasso = vec![[f64::NAN, 0.]];
    assert!(
        face.takes(&projection(), &bad_lasso, &mut work(1_000_000))
            .is_err()
    );
}

#[test]
fn elevated_diagonal_pcurve_has_half_open_parity_within_its_shared_budget() {
    // Bernstein coefficients i / n reproduce f(t) = t at every degree; the rightward ray at
    // y = 0.6 crosses the diagonal once, at x = 0.6.
    let n = MAX_DEGREE as f64;
    let controls: Vec<Homogeneous> = (0..=MAX_DEGREE)
        .map(|i| {
            let t = i as f64 / n;
            [t, t, 0., 1.]
        })
        .collect();
    assert_eq!(
        ray_crosses(&controls, [0.2, 0.6], &mut work(1_000_000), 0),
        Ok(Some(true))
    );
    assert_eq!(
        ray_crosses(&controls, [0.8, 0.6], &mut work(1_000_000), 0),
        Ok(Some(false))
    );
    assert!(ray_crosses(&controls, [0.2, 0.6], &mut work(600), 0).is_err());
}

#[test]
fn exhausted_face_budget_does_not_visit_the_borrowed_lasso_or_call_visibility() {
    // The pin counts the vertices read; any read here fails the test.
    struct Untouched;
    impl RegionBoundary for Untouched {
        fn crossing(&self) -> bool {
            false
        }
        fn rect_bounds(&self) -> [f64; 4] {
            [-1., -1., 21., 21.]
        }
        fn vertices(&self) -> impl ExactSizeIterator<Item = [f64; 2]> + Clone {
            [[-1., -1.], [21., -1.], [21., 21.], [-1., 21.]]
                .into_iter()
                .inspect(|_| panic!("an exhausted query read the borrowed lasso"))
        }
    }
    let face = square_with_hole();
    for budget in [0, 1, 3] {
        assert!(
            face.takes(&projection(), &Untouched, &mut work(budget))
                .is_err()
        );
        assert!(
            face.has_visible(
                &projection(),
                &Untouched,
                &mut work(budget),
                &mut |_, _| panic!("unexpected point query"),
                &mut |_, _| panic!("unexpected hull query")
            )
            .is_err()
        );
    }
}

#[test]
fn trim_clearance_keeps_subnormal_quadratic_crossings() {
    // Every x-coefficient is the smallest positive double: the curve lies on the
    // rectangle's left side throughout its y overlap.
    let s = f64::from_bits(1);
    let controls = [0., 0.5, 1.].map(|y| [s, y, 0., 1.]);
    assert!(
        !curve_clear(
            &controls,
            [s, 0.375, 2. * s, 0.625],
            &mut work(1_000_000),
            0
        )
        .unwrap()
    );
    assert!(curve_clear(&controls, [s, 2., 2. * s, 3.], &mut work(1_000_000), 0).unwrap());
}

#[test]
fn native_chart_cut_keeps_parameter_and_half_net_in_step() {
    let mut tile = square_with_hole().tiles.remove(0);
    tile.uv[0] = [1., 1f64.next_up()];
    assert!(split_tile(&tile, 0, &mut work(1_000_000)).is_err());
    tile.uv[0][1] = tile.uv[0][1].next_up();
    let [a, b] = split_tile(&tile, 0, &mut work(1_000_000)).unwrap();
    assert_eq!(a.uv[0][1], 1f64.next_up());
    assert_eq!(a.uv[0][1], b.uv[0][0]);
    // Three ulps have no representable midpoint: the ties-to-even cut is two ulps from the
    // start, 2/3 of the chart.
    tile.uv[0][1] = tile.uv[0][1].next_up();
    let [a, b] = split_tile(&tile, 0, &mut work(1_000_000)).unwrap();
    assert_eq!(a.uv[0][1], 1f64.next_up().next_up());
    assert_eq!(b.uv[0][0], a.uv[0][1]);
    let expected = 20. * (2. / 3.);
    let [x, _, _, w] = a.bounded_controls().nth(1).unwrap();
    let x = x.div_ulp(w);
    assert!(x.lo <= expected && expected <= x.hi && x.lo > 10.);
}

#[test]
fn single_trimmed_patch_excludes_the_discarded_near_plane_crossing() {
    // The pin's bilinear spline over the unit square is this plane; only u in [1/2, 1] is
    // the face, and the near plane crosses the discarded half.
    let surface = NativeSurface::Plane {
        origin: Point3::new(0., 0., 0.),
        du: scx_num::vector3d::Vec3::new(1., 0., 0.),
        dv: scx_num::vector3d::Vec3::new(0., 1., 0.),
    };
    let uv = [[0.5, 1.], [0., 1.]];
    let mut builder = FaceBuilder::new(surface, uv, 0, &mut work(1_000_000)).unwrap();
    for piece in wire(&[[0.5, 0.], [1., 0.], [1., 1.], [0.5, 1.]]) {
        builder.append(vec![TrimPiece::stored(piece)]).unwrap();
    }
    let face = builder.finish().unwrap();
    assert_eq!(face.tiles[0].uv, uv);
    let mut proj = projection();
    proj.matrix[0][3] = 1.;
    proj.matrix[3][3] = -0.25;
    assert!(
        face.takes(
            &proj,
            &region(false, [-1_000., -1_000.], [1_000., 1_000.]),
            &mut work(1_000_000)
        )
        .unwrap()
    );
}
