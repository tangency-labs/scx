// Written for solidcorex. Apache-2.0.
//! R10K5's net sweeps against closed forms: a line swung on a circle is a cylinder or a cone,
//! the translational sweep of two lines is a plane, and the derivative strip is the curve
//! plus the field.

use scx_num::fmath;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use crate::sweeps::SweepError;
use scx_num::vector3d::Vec3;

use crate::{Boundary, Net, NurbsSurface, ParamAxis};

const AT: [Approach; 2] = [Approach::Above, Approach::Above];

fn line<const D: usize>(a: [f64; D], b: [f64; D]) -> NurbsCurve<D> {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![a, b],
        None,
    )
    .unwrap()
}

/// The unit circle in the plane, rational quadratic on nine points.
fn unit_circle() -> NurbsCurve<2> {
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let points = vec![
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsCurve::new(
        KnotVector::new(2, knots).unwrap(),
        points,
        Some(vec![1.0, s, 1.0, s, 1.0, s, 1.0, s, 1.0]),
    )
    .unwrap()
}

fn grid() -> impl Iterator<Item = [f64; 2]> {
    (0..=8).flat_map(|i| (0..=16).map(move |j| [f64::from(i) / 8.0, f64::from(j) / 16.0]))
}

#[test]
fn a_vertical_line_swung_on_a_circle_is_a_cylinder() {
    let (r, h) = (1.5, 4.0);
    let s = NurbsSurface::swung(&line([r, 0.0], [r, h]), &unit_circle(), 1.0).unwrap();
    for uv in grid() {
        let [x, y, z] = s.point(uv, AT).unwrap();
        assert!((fmath::hypot(x, y) - r).abs() < 1e-14, "{uv:?}");
        assert!((z - h * uv[0]).abs() < 1e-14, "{uv:?}");
    }
    let twice = NurbsSurface::swung(&line([r, 0.0], [r, h]), &unit_circle(), 2.0).unwrap();
    let [x, y, _] = twice.point([0.3, 0.7], AT).unwrap();
    assert!((fmath::hypot(x, y) - 2.0 * r).abs() < 1e-14);
}

#[test]
fn a_slanted_line_swung_on_a_circle_is_a_cone() {
    let (r, h) = (2.0, 3.0);
    let s = NurbsSurface::swung(&line([0.0, 0.0], [r, h]), &unit_circle(), 1.0).unwrap();
    assert!(s.weights().is_some());
    for uv in grid() {
        let [x, y, z] = s.point(uv, AT).unwrap();
        assert!((fmath::hypot(x, y) - z * r / h).abs() < 1e-14, "{uv:?}");
    }
    assert!(matches!(
        NurbsSurface::swung(&line([0.0, 0.0], [r, h]), &unit_circle(), f64::NAN),
        Err(SweepError::Scale { .. })
    ));
}

#[test]
fn the_translational_sweep_of_two_lines_is_a_plane() {
    let (a, b) = ([1.0, 2.0, -0.5], [-0.3, 0.4, 2.0]);
    let s = NurbsSurface::translational(&line([0.0; 3], a), &line([0.5, 0.5, 0.5], b)).unwrap();
    for [u, v] in grid() {
        let p = s.point([u, v], AT).unwrap();
        let want: [f64; 3] = core::array::from_fn(|k| u * a[k] + 0.5 + v * (b[k] - 0.5));
        for (x, y) in p.iter().zip(want) {
            assert!((x - y).abs() < 1e-14);
        }
    }
}

#[test]
fn the_translational_sweep_is_the_sum_of_its_curves() {
    // The pin's test: a line along x and a line of uniform weight 2 up the y-z diagonal.
    let s = line([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let t = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [0.0, 2.0, 1.0]],
        Some(vec![2.0, 2.0]),
    )
    .unwrap();
    let sur = NurbsSurface::translational(&s, &t).unwrap();
    let p = sur.point([1.0, 1.0], AT).unwrap();
    assert_eq!(p, [1.0, 2.0, 1.0]);
    assert_eq!(sur.weights().unwrap().get(1, 1), Some(&2.0));
    // The pin's swung half: the profile in [x, z], the trajectory in [x, y], weights' product.
    let sw = NurbsSurface::swung(
        &line([0.0, 0.0], [1.0, 0.0]),
        &NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0], [0.0, 2.0]],
            Some(vec![2.0, 2.0]),
        )
        .unwrap(),
        2.0,
    )
    .unwrap();
    assert_eq!(sw.weights().unwrap().get(1, 1), Some(&2.0));
    // A rational section: the circle plus a line is a cylinder's patch.
    let lift = line([0.0, 0.0], [0.0, 0.0]);
    let tube = NurbsSurface::translational(&unit_circle(), &lift).unwrap();
    for uv in grid() {
        let [x, y] = tube.point(uv, AT).unwrap();
        assert!((fmath::hypot(x, y) - 1.0).abs() < 1e-14);
    }
}

#[test]
fn the_derivative_strip_is_the_curve_and_the_field() {
    // The pin's test.
    let cur = line([0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let field = line([1.0, 0.0, 0.0], [2.0, 0.0, 0.0]);
    let s = NurbsSurface::derivative_strip(&cur, &field, Boundary::UMin).unwrap();
    assert_eq!(s.points().get(1, 1), Some(&[2.0, 1.0, 0.0]));
    let s = NurbsSurface::derivative_strip(&cur, &field, Boundary::VMax).unwrap();
    assert_eq!(s.points().get(0, 0), Some(&[-1.0, 0.0, 0.0]));
    assert_eq!(s.points().get(0, 1), Some(&[0.0, 0.0, 0.0]));
    // Each side: the boundary is the curve and the cross derivative the field.
    for side in Boundary::ALL {
        let s = NurbsSurface::derivative_strip(&cur, &field, side).unwrap();
        for i in 0..=4 {
            let t = f64::from(i) / 4.0;
            let (on, off) = match side {
                Boundary::UMin => ([0.0, t], [1.0, t]),
                Boundary::UMax => ([1.0, t], [0.0, t]),
                Boundary::VMin => ([t, 0.0], [t, 1.0]),
                Boundary::VMax => ([t, 1.0], [t, 0.0]),
            };
            let c = cur.point(t, Approach::Above).unwrap();
            let v = field.point(t, Approach::Above).unwrap();
            let p = s.point(on, AT).unwrap();
            let q = s.point(off, AT).unwrap();
            let sign = if matches!(side, Boundary::UMin | Boundary::VMin) {
                1.0
            } else {
                -1.0
            };
            for k in 0..3 {
                assert!((p[k] - c[k]).abs() < 1e-15);
                assert!((q[k] - (c[k] + sign * v[k])).abs() < 1e-15);
            }
        }
    }
    let other = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap(),
        vec![[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        None,
    )
    .unwrap();
    assert_eq!(
        NurbsSurface::derivative_strip(&cur, &other, Boundary::UMin).unwrap_err(),
        SweepError::FieldKnots
    );
}

/// A degree-1 by degree-1 surface on the net `rows x cols` of `points`, rational with
/// `weights`.
fn net(rows: usize, points: Vec<[f64; 3]>, weights: Option<Vec<f64>>) -> NurbsSurface<3> {
    let cols = points.len() / rows;
    let knots = |n: usize| {
        let mut k = vec![0.0];
        k.extend((0..n).map(|i| i as f64));
        k.push((n - 1) as f64);
        KnotVector::new(1, k).unwrap()
    };
    let weights = weights.map(|w| Net::new(rows, cols, w).unwrap());
    NurbsSurface::new(
        knots(rows),
        knots(cols),
        Net::new(rows, cols, points).unwrap(),
        weights,
    )
    .unwrap()
}

/// A net swept by one translation names its direction, across rows or columns and with
/// equal paired weights; a pair off the translation by an ulp, unequal paired weights,
/// or a net swept in neither direction names none.
#[test]
fn a_net_swept_by_one_translation_names_its_axis() {
    let base = [[0.0, 0.0, 0.0], [1.0, 0.5, 0.0], [2.0, 0.0, 0.0]];
    let up = |p: [f64; 3]| [p[0], p[1], p[2] + 3.0];
    let rows: Vec<[f64; 3]> = base
        .iter()
        .copied()
        .chain(base.iter().map(|&p| up(p)))
        .collect();
    let z = Vec3::new(0.0, 0.0, 1.0);
    assert_eq!(net(2, rows.clone(), None).extrusion_axis(), Some(z));
    let cols: Vec<[f64; 3]> = base.iter().flat_map(|&p| [p, up(p)]).collect();
    assert_eq!(net(3, cols, None).extrusion_axis(), Some(z));
    let w = vec![1.0, 0.5, 1.0, 1.0, 0.5, 1.0];
    assert_eq!(net(2, rows.clone(), Some(w)).extrusion_axis(), Some(z));
    let mut off = rows.clone();
    off[4][2] = f64::from_bits(off[4][2].to_bits() + 1);
    assert_eq!(net(2, off, None).extrusion_axis(), None);
    let unequal = vec![1.0, 0.5, 1.0, 1.0, 0.7, 1.0];
    assert_eq!(net(2, rows, Some(unequal)).extrusion_axis(), None);
    let bent: Vec<[f64; 3]> = (0_u8..9)
        .map(|i| [f64::from(i % 3), f64::from(i / 3), f64::from(i % 2)])
        .collect();
    assert_eq!(net(3, bent, None).extrusion_axis(), None);
}

/// A net is extruded along the direction one translation sweeps it in, a parallelogram along both.
/// One whose rulings differ by the last bit, or whose paired weights do, is along neither.
#[test]
fn a_net_is_extruded_along_the_direction_one_translation_sweeps_it() {
    let base = [[0.0, 0.0, 0.0], [1.0, 0.5, 0.0], [2.0, 0.0, 0.0]];
    let by = |k: f64| base.iter().map(move |p| [p[0] * k, p[1], p[2] + 3.0]);
    let swept = |k: f64| base.iter().copied().chain(by(k)).collect::<Vec<_>>();
    assert_eq!(along(&net(2, swept(1.0), None)), [true, false]);
    let columns = base.iter().flat_map(|&p| [p, [p[0], p[1], p[2] + 3.0]]);
    assert_eq!(along(&net(3, columns.collect(), None)), [false, true]);
    let mut off = swept(1.0);
    off[4][2] = off[4][2].next_up();
    let off = net(2, off, None);
    assert_eq!(along(&off), [false, false]);
    assert!(
        off.extruded_past(ParamAxis::U, 1e-6)
            .is_some_and(|x| x > 1e3)
    );
    assert_eq!(along(&net(2, swept(0.5), None)), [false, false]);
    let unequal = vec![1.0, 0.5, 1.0, 1.0, 0.7, 1.0];
    assert_eq!(along(&net(2, swept(1.0), Some(unequal))), [false, false]);
    let paired = vec![1.0, 0.5, 1.0, 1.0, 0.5, 1.0];
    assert_eq!(along(&net(2, swept(1.0), Some(paired))), [true, false]);
    let flat = |x: f64| {
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [3.0, 0.0, 1.0],
            [x, 2.0, 1.0],
        ]
    };
    assert_eq!(along(&net(2, flat(3.0), None)), [true, true]);
    assert_eq!(along(&net(2, flat(2.0), None)), [false, false]);
    // rows of one translation, columns not of one weight a pair
    let rows = Some(vec![1.0, 0.5, 1.0, 0.5]);
    assert_eq!(along(&net(2, flat(3.0), rows)), [true, false]);
}

/// Two rulings far from the origin that differ by 8 last places meet 4 of their lengths on: a net
/// that converges, so slowly that its corners' own rounding hides it, is not extruded that way
/// (its two sides here are 32 and 24 last places apart, and at `u` 4 none). Nor is it the
/// other way, nor its transpose.
#[test]
fn a_net_far_out_that_converges_to_a_line_is_not_extruded() {
    let (x, h) = (2_147_483_648.0, 1.0 / 2_097_152.0);
    let [a, b, c, d] = [
        [x, 0.0, 0.0],
        [x + 32.0 * h, 0.0, 0.0],
        [x, 1.0, 0.0],
        [x + 24.0 * h, 1.0, 0.0],
    ];
    for (points, converging) in [
        (vec![a, b, c, d], ParamAxis::U),
        (vec![a, c, b, d], ParamAxis::V),
    ] {
        let s = net(2, points, None);
        assert_eq!(s.extruded_past(ParamAxis::U, 1e-6), None);
        assert_eq!(s.extruded_past(ParamAxis::V, 1e-6), None);
        // whatever is allowed of the place, not as far as the sides meet
        assert_eq!(s.extruded_past(converging, f64::INFINITY), None);
    }
    // the same place, its sides parallel
    let e = [x + 32.0 * h, 1.0, 0.0];
    assert_eq!(along(&net(2, vec![a, b, c, e], None)), [true, true]);
}

/// Two rulings nearly along the section between them: each section leads on across the sheet at every
/// `u`, and yet the sections fold over one another past `u = -4`, `v` in the sheet's own domain. With
/// `S = (u + 256 v, d (258 + u) v, 0)`, `d = 2^-23`, `S_u x S_v` is `d (258 + u - 256 v)` along
/// `z`, zero at `(-4, 254 / 256)`. Not extruded that way for any length, nor its transpose.
#[test]
fn a_net_whose_sections_cross_past_its_side_is_not_extruded() {
    let d = 1.0 / 8_388_608.0;
    let at = |u: f64, v: f64| [u + 256.0 * v, d * (258.0 + u) * v, 0.0];
    let [a, b, c, e] = [at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)];
    let turned = |u: f64, v: f64| {
        let [x, y, _] = at(u, v);
        let (su, sv) = ([1.0, d * v], [256.0, d * (258.0 + u)]);
        (x, y, su[0] * sv[1] - su[1] * sv[0])
    };
    assert!(turned(0.0, 1.0).2 > 0.0 && turned(-4.0, 254.0 / 256.0).2 == 0.0);
    assert!(turned(-5.0, 1.0).2 < 0.0);
    for (points, along) in [
        (vec![a, b, c, e], ParamAxis::U),
        (vec![a, c, b, e], ParamAxis::V),
    ] {
        let s = net(2, points, None);
        assert_eq!(s.extruded_past(along, 1e-6), None);
        assert_eq!(s.extruded_past(along, f64::INFINITY), None);
    }
}

fn along(s: &NurbsSurface<3>) -> [bool; 2] {
    [ParamAxis::U, ParamAxis::V].map(|a| s.extruded_past(a, 1e-6) == Some(f64::INFINITY))
}

/// A turned wall, its rulings apart by its rounding, is an extrusion for a finite way, given by the
/// tolerance and by its narrowest leg. At that length it is still one: each section is the
/// first moved, within the tolerance, and leads on across the wall throughout.
#[test]
fn a_turned_net_is_extruded_as_far_as_its_rounding_allows() {
    let turn = |[x, y, z]: [f64; 3]| {
        let (c, s) = (0.764_842_187_284_488_4, 0.644_217_687_237_691);
        [x * c - y * s, x * s + y * c, z].map(|k| k + 0.1)
    };
    let rows = |lift: [f64; 3], base: &[[f64; 3]]| -> Vec<[f64; 3]> {
        let up = base.iter().map(|p| [0, 1, 2].map(|k| p[k] + lift[k]));
        base.iter().copied().chain(up).map(turn).collect()
    };
    let flat = [[0.0, 0.0, 0.0], [7.0, 0.0, 0.0]];
    let bent = [[0.0, 0.0, 0.0], [1.0, 0.5, 0.0], [3.0, 0.0, 0.0]];
    let lift = [0.3, 10.0, 3.0];
    for (base, weights) in [
        (&flat[..], None),
        (&bent[..], None),
        (&bent[..], Some(vec![1.0, 0.7, 1.0, 1.0, 0.7, 1.0])),
    ] {
        let wall = net(2, rows(lift, base), weights);
        for tol in [1e-6, 1e-9] {
            let past = wall.extruded_past(ParamAxis::U, tol).unwrap();
            assert!(past.is_finite() && past > 1e3, "{past}");
            // the section there, by its control points
            let p = |i: usize, j: usize| Vec3::from_array(*wall.points().get(i, j).unwrap());
            let d0 = p(1, 0) - p(0, 0);
            for t in [-past, 1.0 + past] {
                for j in 0..base.len() {
                    let off = (p(1, j) - p(0, j) - d0) * t;
                    assert!(off.length() <= tol, "{t} {j}: {off:?}");
                }
            }
        }
        // no wider than its legs: a tolerance of any size gives a length short of the meeting
        let far = wall.extruded_past(ParamAxis::U, f64::INFINITY).unwrap();
        assert!(far.is_finite() && far > 1e9, "{far}");
        assert_eq!(wall.extruded_past(ParamAxis::U, 1e-17), None);
    }
    // a wall that doubles back is only what an exact one is
    let back = [[0.0, 0.0, 0.0], [3.0, 0.5, 0.0], [2.0, 1.0, 0.0]];
    let wall = net(2, rows(lift, &back), None);
    assert_eq!(wall.extruded_past(ParamAxis::U, 1e-6), None);
}

/// A ruled net's rulings pair its two rows (or, failing that, its two columns) point by
/// point; a three by three net has none.
#[test]
fn a_ruled_net_pairs_its_rows_or_columns() {
    let base = [[0.0, 0.0, 0.0], [1.0, 0.5, 0.0], [2.0, 0.0, 0.0]];
    let up = |p: [f64; 3]| [p[0], p[1], p[2] + 3.0];
    let rows: Vec<[f64; 3]> = base
        .iter()
        .copied()
        .chain(base.iter().map(|&p| up(p)))
        .collect();
    assert_eq!(
        net(2, rows, None).ruling_pairs(),
        Some(vec![[(0, 0), (1, 0)], [(0, 1), (1, 1)], [(0, 2), (1, 2)]])
    );
    let cols: Vec<[f64; 3]> = base.iter().flat_map(|&p| [p, up(p)]).collect();
    assert_eq!(
        net(3, cols, None).ruling_pairs(),
        Some(vec![[(0, 0), (0, 1)], [(1, 0), (1, 1)], [(2, 0), (2, 1)]])
    );
    let bent: Vec<[f64; 3]> = (0_u8..9)
        .map(|i| [f64::from(i % 3), f64::from(i / 3), f64::from(i % 2)])
        .collect();
    assert_eq!(net(3, bent, None).ruling_pairs(), None);
}
/// A net swept by one translation to within a tolerance names its direction where the exact
/// test does not (row PF117: a loft's rational net carries rounding): a pair off by an ulp, or
/// by less than the tolerance, still names it; a pair off by more, unequal paired weights, or
/// a net swept in neither direction names none.
#[test]
fn a_net_swept_to_within_a_tolerance_names_its_axis() {
    let base = [[0.0, 0.0, 0.0], [1.0, 0.5, 0.0], [2.0, 0.0, 0.0]];
    let up = |p: [f64; 3]| [p[0], p[1], p[2] + 3.0];
    let rows: Vec<[f64; 3]> = base
        .iter()
        .copied()
        .chain(base.iter().map(|&p| up(p)))
        .collect();
    let z = Vec3::new(0.0, 0.0, 1.0);
    let tol = 1e-9;
    assert_eq!(net(2, rows.clone(), None).extrusion_within(tol), Some(z));
    let w = vec![1.0, 0.5, 1.0, 1.0, 0.5, 1.0];
    let mut off = rows.clone();
    off[4][2] = f64::from_bits(off[4][2].to_bits() + 1);
    assert_eq!(net(2, off.clone(), Some(w.clone())).extrusion_axis(), None);
    assert_eq!(net(2, off, Some(w)).extrusion_within(tol), Some(z));
    let mut near = rows.clone();
    near[4][0] += 0.5 * tol;
    assert_eq!(net(2, near, None).extrusion_within(tol), Some(z));
    let mut far = rows.clone();
    far[4][0] += 2.0 * tol;
    assert_eq!(net(2, far, None).extrusion_within(tol), None);
    let unequal = vec![1.0, 0.5, 1.0, 1.0, 0.7, 1.0];
    assert_eq!(net(2, rows, Some(unequal)).extrusion_within(tol), None);
    let bent: Vec<[f64; 3]> = (0_u8..9)
        .map(|i| [f64::from(i % 3), f64::from(i / 3), f64::from(i % 2)])
        .collect();
    assert_eq!(net(3, bent, None).extrusion_within(tol), None);
}

/// The unit circle in the `[x, z]` plane moved to centre `[cx, 0]` with radius `r`.
fn circle_at(cx: f64, r: f64) -> NurbsCurve<2> {
    let c = unit_circle();
    NurbsCurve::new(
        c.knot_vector().clone(),
        c.points()
            .iter()
            .map(|[x, z]| [cx + r * x, r * z])
            .collect(),
        c.weights().map(<[f64]>::to_vec),
    )
    .unwrap()
}

#[test]
fn a_rational_profile_swung_on_a_circle_is_a_torus() {
    // TG9: a circle of radius 1 about [3, 0] in the [x, z] plane (rational on both parameters
    // of the swung net, weights the products), swung about z: the torus. The scale stretches the
    // radius from the axis, so with scale s a point is on the torus of the unscaled profile
    // once its distance from the axis is divided by s.
    for scale in [1.0, 2.0, 0.5] {
        let s = NurbsSurface::swung(&circle_at(3.0, 1.0), &unit_circle(), scale).unwrap();
        assert!(s.weights().is_some());
        for uv in grid() {
            let [x, y, z] = s.point(uv, AT).unwrap();
            let tube = fmath::hypot(fmath::hypot(x, y) / scale - 3.0, z);
            assert!((tube - 1.0).abs() < 1e-13, "{scale} {uv:?} {tube}");
        }
    }
}

#[test]
fn a_rational_profile_swung_on_a_circle_is_a_sphere_with_its_angles() {
    // TG9: a circle of radius 2 centred on the axis swung on the unit circle: every point is
    // 2 from the origin, and the swing angle is the trajectory's own (the point's azimuth is
    // that of `trajectory(v)`, the profile's x sign aside).
    let profile = circle_at(0.0, 2.0);
    let trajectory = unit_circle();
    let s = NurbsSurface::swung(&profile, &trajectory, 1.0).unwrap();
    for uv in grid() {
        let [x, y, z] = s.point(uv, AT).unwrap();
        assert!(
            (scx_num::vector3d::sqrt(x * x + y * y + z * z) - 2.0).abs() < 1e-13,
            "{uv:?}"
        );
        let [px, pz] = profile.point(uv[0], Approach::Above).unwrap();
        let [a, b] = trajectory.point(uv[1], Approach::Above).unwrap();
        let want = [px * a, px * b, pz];
        assert!(
            (x - want[0]).abs() + (y - want[1]).abs() + (z - want[2]).abs() < 1e-13,
            "{uv:?}"
        );
    }
}
