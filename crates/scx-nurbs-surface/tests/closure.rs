// Written for solidcorex. Apache-2.0.
//! Truth tests for row `PT70` (`scx_nurbs_surface::closure`): a surface's closure,
//! periodicity and knot-line joins against surfaces whose answers are known in closed form.
//! A rational cylinder closes in u with a G2, C1 seam (a circle's curvature is the same
//! everywhere; its quarter arcs mirror each other, so the speed matches across the seam and
//! the along-curve acceleration flips); it is open in v. A plane patch is open both ways. A
//! circle of radius 1e-10 passes as closed within 1e-9, a hairpin of the same size does not.
//! A crease of 45 degrees is G0; a straight line whose speed jumps is G2 and C0; a planar net
//! kinked in one direction (a herringbone) is G1; a single knot of a cubic is C2. A plane
//! 2e-4 wide 1e5 from the origin is not periodic (the pin's #18634).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::closure::join_lines;
use scx_nurbs_surface::closure::{
    BASIS, End, JOIN_ANGLE_DEG, Join, Order, Tol, closed_exactly, closed_exactly_axis,
    closed_to_rounding, closes, closure, ends_within, join, knot_joins, periodic, third_join,
};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

type P = [f64; 3];

fn kv(degree: usize, knots: &[f64]) -> KnotVector {
    KnotVector::new(degree, knots.to_vec()).unwrap()
}

/// A tensor surface: `rows` along u (each a list of points along v).
fn surface(
    u: KnotVector,
    v: KnotVector,
    rows: &[Vec<P>],
    w: Option<&[Vec<f64>]>,
) -> NurbsSurface<3> {
    let (r, c) = (rows.len(), rows[0].len());
    let pts = Net::new(r, c, rows.concat()).unwrap();
    let w = w.map(|w| Net::new(r, c, w.concat()).unwrap());
    NurbsSurface::new(u, v, pts, w).unwrap()
}

/// The nine-point rational circle of radius `r` about the z axis at height `z`, with its
/// weights (four quarter arcs).
fn circle(r: f64, z: f64) -> (Vec<P>, Vec<f64>) {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let xy = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let pts = xy.iter().map(|&(x, y)| [r * x, r * y, z]).collect();
    let w = (0..9).map(|i| if i % 2 == 1 { h } else { 1.0 }).collect();
    (pts, w)
}

const CIRCLE_U: [f64; 12] = [
    0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
];

/// A cylinder of radius `r`, height 1: u round the circle, v up the axis.
fn cylinder(r: f64) -> NurbsSurface<3> {
    let (bottom, w) = circle(r, 0.0);
    let (top, _) = circle(r, 1.0);
    let rows: Vec<Vec<P>> = bottom.iter().zip(&top).map(|(a, b)| vec![*a, *b]).collect();
    let ws: Vec<Vec<f64>> = w.iter().map(|&x| vec![x, x]).collect();
    surface(
        kv(2, &CIRCLE_U),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        &rows,
        Some(&ws),
    )
}

/// The bilinear plane patch `[x0, x0 + wide] x [0, 1]` at z = 0.
fn plane(x0: f64, wide: f64) -> NurbsSurface<3> {
    let rows = vec![
        vec![[x0, 0.0, 0.0], [x0, 1.0, 0.0]],
        vec![[x0 + wide, 0.0, 0.0], [x0 + wide, 1.0, 0.0]],
    ];
    let k = kv(1, &[0.0, 0.0, 1.0, 1.0]);
    surface(k.clone(), k, &rows, None)
}

/// A degree-1-in-u strip through the points `xz` (u rows), one unit deep in y.
fn strip(xz: &[(f64, f64, f64)], knots: &[f64]) -> NurbsSurface<3> {
    let rows: Vec<Vec<P>> = xz
        .iter()
        .map(|&(x, y, z)| vec![[x, y, z], [x, y + 1.0, z]])
        .collect();
    surface(kv(1, knots), kv(1, &[0.0, 0.0, 1.0, 1.0]), &rows, None)
}

#[test]
fn a_cylinder_closes_round_its_axis_g2_and_c1() {
    let s = cylinder(2.0);
    let c = closure(&s, ParamAxis::U, Tol::Scaled);
    assert!(c.closed);
    let seam = c.seam.expect("a circle's seam joins");
    assert_eq!(seam.geometric, Order::Two);
    assert_eq!(seam.parametric, Order::One);
    assert_eq!(
        c.basis,
        Basis::Sampled {
            owed: Owed::SurfaceClosure
        }
    );
    let v = closure(&s, ParamAxis::V, Tol::Scaled);
    assert!(!v.closed);
    assert_eq!(v.seam, None);
}

#[test]
fn a_cylinder_is_periodic_round_its_axis_only() {
    let s = cylinder(2.0);
    assert!(periodic(&s, ParamAxis::U).periodic);
    assert!(!periodic(&s, ParamAxis::V).periodic);
}

#[test]
fn a_plane_patch_is_open_and_not_periodic() {
    let s = plane(0.0, 3.0);
    for axis in [ParamAxis::U, ParamAxis::V] {
        assert!(!closure(&s, axis, Tol::Scaled).closed);
        assert!(!closure(&s, axis, Tol::Within(1.0)).closed);
        assert!(!periodic(&s, axis).periodic);
    }
    assert_eq!(periodic(&s, ParamAxis::U).basis, BASIS);
}

#[test]
fn a_narrow_plane_far_away_is_not_periodic() {
    // 2e-4 wide at 1e5: its ends are within the scaled zero there, and so is its middle,
    // but its gap is past EFF_ZERO.
    let s = plane(1.0e5, 2.0e-4);
    assert!(!periodic(&s, ParamAxis::U).periodic);
}

#[test]
fn a_tiny_circle_closes_and_a_tiny_hairpin_does_not() {
    let r = 1.0e-10;
    let tol = Tol::Within(1.0e-9);
    assert!(closure(&cylinder(r), ParamAxis::U, tol).closed);
    // The hairpin: out 1e-10 along x and back, a quadratic in u.
    let rows = vec![
        vec![[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        vec![[r, 0.0, 0.0], [r, 0.0, 1.0]],
        vec![[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
    ];
    let s = surface(
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        &rows,
        None,
    );
    assert!(!closure(&s, ParamAxis::U, tol).closed);
    // `closes` is `closure`'s answer from points alone.
    assert!(!closes(&s, ParamAxis::U, tol));
    assert!(closes(&cylinder(r), ParamAxis::U, tol));
}

/// Row `PT70b`: the iso curves at the ends of u of a cylinder are the same circle (its first
/// and last rows and weights are equal), so they are one curve exactly; the ends of v are
/// circles a unit apart.
#[test]
fn a_cylinders_seam_is_one_curve_exactly() {
    let s = cylinder(2.0);
    assert!(ends_within(&s, ParamAxis::U, 0.0));
    assert!(!ends_within(&s, ParamAxis::V, 0.5));
    // a unit apart exactly: the certificate is rounded outward
    assert!(ends_within(&s, ParamAxis::V, 1.0 + 1e-12));
    assert!(closes(&s, ParamAxis::U, Tol::Scaled));
    assert!(!closes(&s, ParamAxis::V, Tol::Scaled));
}

/// Row `PT70b`: a flat strip whose last row is its first moved `d` in y: the two end iso
/// curves are lines a distance `d` apart at every parameter (polynomial, the difference is
/// the rows' difference), so they are one curve within `d` and not within less.
#[test]
fn ends_moved_apart_are_within_their_distance_only() {
    let d = 1.0e-4;
    let rows = vec![
        vec![[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        vec![[1.0, 0.5, 0.0], [1.0, 0.5, 1.0]],
        vec![[0.0, d, 0.0], [0.0, d, 1.0]],
    ];
    let s = surface(
        kv(1, &[0.0, 0.0, 0.5, 1.0, 1.0]),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        &rows,
        None,
    );
    assert!(ends_within(&s, ParamAxis::U, d * (1.0 + 1e-12)));
    assert!(!ends_within(&s, ParamAxis::U, 0.5 * d));
}

/// Row `PT70b` (`scx_make::face_nurbs`'s old check compared points only): the end rows of a
/// quadratic in v have the same points `(0,0) (1,1) (0,2)` but middle weights 1 and 3. At
/// `v = 1/2` a curve is `(P0 + 2w P1 + P2) / (2 + 2w)`, so `x = 2w / (2 + 2w)`: `1/2` against
/// `3/4`. The two ends are different curves, a quarter apart there, and `ends_within` does not
/// show them one.
#[test]
fn equal_points_with_other_weights_are_not_one_curve() {
    let row = vec![[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 2.0, 0.0]];
    let mut moved = row.clone();
    for p in &mut moved {
        p[2] = 5.0;
    }
    let rows = vec![row.clone(), moved, row];
    let w = vec![
        vec![1.0, 1.0, 1.0],
        vec![1.0, 1.0, 1.0],
        vec![1.0, 3.0, 1.0],
    ];
    let s = surface(
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        &rows,
        Some(&w),
    );
    let at = |u: f64| s.point([u, 0.5], [Approach::Above; 2]).unwrap();
    let (a, b) = (at(0.0), at(1.0));
    assert!(
        (a[0] - 0.5).abs() < 1e-12 && (b[0] - 0.75).abs() < 1e-12,
        "{a:?} {b:?}"
    );
    assert!(!ends_within(&s, ParamAxis::U, 0.1));
    assert!(!ends_within(&s, ParamAxis::U, 0.0));
}

#[test]
fn a_crease_is_g0() {
    // Flat to x = 1, then up at 45 degrees.
    let s = strip(
        &[(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (2.0, 0.0, 1.0)],
        &[0.0, 0.0, 1.0, 2.0, 2.0],
    );
    let k = knot_joins(&s, ParamAxis::U);
    assert_eq!(k.at.len(), 1);
    assert_eq!(k.at[0].0, 1.0);
    let j = k.at[0].1.unwrap();
    assert_eq!((j.geometric, j.parametric), (Order::Zero, Order::Zero));
    assert_eq!(k.min, Some(j));
    // Across v there is no interior knot.
    let v = knot_joins(&s, ParamAxis::V);
    assert!(v.at.is_empty());
    assert_eq!(v.min, Some(Join::TOP));
}

#[test]
fn a_speed_jump_on_a_flat_strip_is_g2_and_c0() {
    // Straight along x, one unit in the first span and two in the second.
    let s = strip(
        &[(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (3.0, 0.0, 0.0)],
        &[0.0, 0.0, 1.0, 2.0, 2.0],
    );
    let j = knot_joins(&s, ParamAxis::U).at[0].1.unwrap();
    assert_eq!((j.geometric, j.parametric), (Order::Two, Order::Zero));
}

#[test]
fn a_herringbone_is_g1() {
    // A planar net (z = 0) whose u lines turn at u = 1: the surface has one tangent plane.
    let s = strip(
        &[(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (2.0, 1.0, 0.0)],
        &[0.0, 0.0, 1.0, 2.0, 2.0],
    );
    let j = knot_joins(&s, ParamAxis::U).at[0].1.unwrap();
    assert_eq!((j.geometric, j.parametric), (Order::One, Order::Zero));
}

#[test]
fn a_cubic_across_a_single_knot_is_c2() {
    // y = 0 and 1 rows of a cubic in u through (x, x^3 / 10)-like points: any net of
    // degree 3 with a simple knot is C2 there.
    let xz = [
        (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.5),
        (2.0, 0.0, -0.3),
        (3.0, 0.0, 0.8),
        (4.0, 0.0, 0.1),
    ];
    let s = strip_cubic(&xz);
    let j = knot_joins(&s, ParamAxis::U).at[0].1.unwrap();
    assert_eq!(j, Join::TOP);
}

fn strip_cubic(xz: &[(f64, f64, f64)]) -> NurbsSurface<3> {
    let rows: Vec<Vec<P>> = xz
        .iter()
        .map(|&(x, y, z)| vec![[x, y, z], [x, y + 1.0, z]])
        .collect();
    surface(
        kv(3, &[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        &rows,
        None,
    )
}

fn end(p: [f64; 3], d1: [f64; 3], d2: [f64; 3]) -> End {
    End {
        point: Vec3::from_array(p),
        d1: Vec3::from_array(d1),
        d2: Vec3::from_array(d2),
    }
}

#[test]
fn joins_of_curve_ends() {
    let o = [0.0; 3];
    // Apart: no join.
    assert_eq!(
        join(
            &end(o, [1.0, 0.0, 0.0], o),
            &end([1e-3, 0.0, 0.0], [1.0, 0.0, 0.0], o),
            JOIN_ANGLE_DEG
        ),
        None
    );
    // A right-angle corner: G0.
    let j = join(
        &end(o, [1.0, 0.0, 0.0], o),
        &end(o, [0.0, 1.0, 0.0], o),
        JOIN_ANGLE_DEG,
    )
    .unwrap();
    assert_eq!((j.geometric, j.parametric), (Order::Zero, Order::Zero));
    // Two arcs of the unit circle at (1, 0, 0), one at twice the speed: curvature 1 both, G2;
    // the first derivatives differ, C0.
    let a = end([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]);
    let b = end([1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [-4.0, 0.0, 0.0]);
    let j = join(&a, &b, JOIN_ANGLE_DEG).unwrap();
    assert_eq!((j.geometric, j.parametric), (Order::Two, Order::Zero));
    // The unit circle against the circle of radius 1/2 tangent there: G1 only.
    let c = end([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-2.0, 0.0, 0.0]);
    let j = join(&a, &c, JOIN_ANGLE_DEG).unwrap();
    assert_eq!((j.geometric, j.parametric), (Order::One, Order::One));
    // The same end twice: C2.
    assert_eq!(join(&a, &a, JOIN_ANGLE_DEG), Some(Join::TOP));
}

// The proved period (88 `PT700c`): a cylinder's u ends are one circle, so it takes the
// domain's length as its period there and evaluates past either end on the other copy; its
// v ends are two circles, so it is refused there.

#[test]
fn a_cylinder_takes_its_period_round_its_axis_only() {
    use scx_num::domain::ParamDomain;
    use scx_nurbs_surface::NurbsSurfaceError;
    let c = cylinder(2.0);
    assert_eq!(c.period(ParamAxis::U), None);
    let p = c.clone().with_period(ParamAxis::U).unwrap();
    assert_eq!(p.period(ParamAxis::U), Some(1.0));
    assert_eq!(
        p.param_domain(ParamAxis::U),
        ParamDomain::periodic(1.0, 0.0).unwrap()
    );
    assert!(matches!(
        c.clone().with_period(ParamAxis::V),
        Err(NurbsSurfaceError::NotClosed { axis: ParamAxis::V })
    ));
    let both = c.clone().with_periods();
    assert_eq!(both.period(ParamAxis::U), Some(1.0));
    assert_eq!(both.period(ParamAxis::V), None);
    let open = plane(0.0, 1.0).with_periods();
    assert_eq!(open.period(ParamAxis::U), None);
    assert_eq!(open.period(ParamAxis::V), None);
}

#[test]
fn past_an_end_the_periodic_cylinder_is_the_other_copy() {
    use scx_nurbs::Approach::{Above, Below};
    let p = cylinder(2.0).with_period(ParamAxis::U).unwrap();
    let at = |u: f64, s| p.point([u, 0.5], [s, Above]).unwrap();
    // Whole periods of a dyadic parameter are exact: the same bits as the base copy.
    for (past, base) in [(1.25, 0.25), (-0.25, 0.75), (3.125, 0.125), (-1.875, 0.125)] {
        assert_eq!(at(past, Above), at(base, Above), "{past}");
    }
    // An end approached from outside is read at the other end.
    assert_eq!(at(0.0, Below), at(1.0, Below));
    assert_eq!(at(1.0, Above), at(0.0, Above));
    // On the circle of radius 2 everywhere (closed form).
    for u in [-0.4, 1.1, 2.7] {
        let q = at(u, Above);
        assert!(
            ((q[0] * q[0] + q[1] * q[1]).sqrt() - 2.0).abs() < 1e-14,
            "{u}"
        );
    }
}

#[test]
fn an_enclosure_across_the_cut_holds_both_sides() {
    use scx_num::interval::Ivl;
    use scx_nurbs::Approach::Above;
    let p = cylinder(2.0).with_period(ParamAxis::U).unwrap();
    let b = p.point_over([Ivl::new(0.9, 1.1), Ivl::from(0.5)], [Above, Above]);
    for u in [0.9, 0.95, 1.0, 0.0, 0.05, 0.1] {
        let q = p.point([u, 0.5], [Above, Above]).unwrap();
        for k in 0..3 {
            assert!(b[k].lo <= q[k] && q[k] <= b[k].hi, "{u} {k}");
        }
    }
    // Both sides of angle 0: y of both signs.
    assert!(b[1].lo < 0.0 && b[1].hi > 0.0, "{b:?}");
}

// The period goes with the parameters (PF717): a curve run on past the cut of a closed net is
// still on the net's image. The image's own proof is not asked: moved far off, the rounding
// scale it is measured by changes.
#[test]
fn an_image_keeps_the_period() {
    use scx_num::math::Affine;
    use scx_nurbs::Approach::Above;
    let p = cylinder(2.0).with_period(ParamAxis::U).unwrap();
    let map = Affine::rotation(Point3::new(3.0, 1.0, 2.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let moved = p.transformed(&map).unwrap();
    assert_eq!(moved.period(ParamAxis::U), Some(1.0));
    assert_eq!(moved.period(ParamAxis::V), None);
    let on = |s: &NurbsSurface<3>, u, v| s.point([u, v], [Above, Above]).unwrap();
    assert_eq!(on(&moved, 1.25, 0.5), on(&moved, 0.25, 0.5));
    let [x, y, z] = on(&p, 1.25, 0.5);
    let want = map.apply(Point3::new(x, y, z));
    let [x, y, z] = on(&moved, 1.25, 0.5);
    assert!(want.distance(Point3::new(x, y, z)) < 1e-14);
    // Read backwards, and with u and v exchanged.
    let back = p.reversed(ParamAxis::U);
    assert_eq!(back.period(ParamAxis::U), Some(1.0));
    assert_eq!(on(&back, -1.25, 0.5), on(&p, 1.25, 0.5));
    let swapped = p.swapped();
    assert_eq!(swapped.period(ParamAxis::U), None);
    assert_eq!(swapped.period(ParamAxis::V), Some(1.0));
    assert_eq!(on(&swapped, 0.5, 1.25), on(&p, 1.25, 0.5));
    // A net without a period has none after.
    let open = cylinder(2.0).transformed(&map).unwrap();
    assert_eq!(open.period(ParamAxis::U), None);
}

/// Edits that keep the parameters keep the period (PF827): a knot inserted or the degree
/// raised in either direction, and a split across the other direction. A split across the
/// periodic direction ends each piece there, so it has none.
#[test]
fn edits_that_keep_the_parameters_keep_the_period() {
    use scx_nurbs::Approach::Above;
    let p = cylinder(2.0).with_period(ParamAxis::U).unwrap();
    let on = |s: &NurbsSurface<3>, u, v| s.point([u, v], [Above, Above]).unwrap();
    let near = |a: [f64; 3], b: [f64; 3]| Point3::from_array(a).distance(Point3::from_array(b));
    let edits = [
        p.insert_knot(ParamAxis::U, 0.3, 1).unwrap(),
        p.insert_knot(ParamAxis::V, 0.5, 1).unwrap(),
        p.elevate(ParamAxis::U, 1).unwrap(),
        p.elevate(ParamAxis::V, 2).unwrap(),
    ];
    for e in &edits {
        assert_eq!(e.period(ParamAxis::U), Some(1.0));
        assert_eq!(e.period(ParamAxis::V), None);
        // Past the cut it is the other copy, and the same surface as before the edit.
        assert!(near(on(e, 1.25, 0.4), on(e, 0.25, 0.4)) < 1e-14);
        assert!(near(on(e, 1.25, 0.4), on(&p, 1.25, 0.4)) < 1e-13);
    }
    let (below, above) = p.split(ParamAxis::V, 0.5).unwrap();
    for piece in [&below, &above] {
        assert_eq!(piece.period(ParamAxis::U), Some(1.0));
        assert_eq!(piece.period(ParamAxis::V), None);
    }
    let (below, above) = p.split(ParamAxis::U, 0.5).unwrap();
    for piece in [&below, &above] {
        assert_eq!(piece.period(ParamAxis::U), None);
    }
    // Without a period there is none after.
    let open = cylinder(2.0).insert_knot(ParamAxis::U, 0.3, 1).unwrap();
    assert_eq!(open.period(ParamAxis::U), None);
}

/// A maker's nets take their period where they are smooth across the cut too (PF717): proved
/// of the control points, whatever the weights and the speed on the two sides, and not where
/// the net turns there, if only by 1e-3.
#[test]
fn a_smooth_cut_gives_the_period_and_a_creased_one_does_not() {
    use std::sync::Arc;
    let given = |s: NurbsSurface<3>| {
        let s = Arc::new(s).with_smooth_periods();
        [s.period(ParamAxis::U), s.period(ParamAxis::V)]
    };
    assert_eq!(given(cylinder(2.0)), [Some(1.0), None]);
    assert_eq!(given(cylinder(2.0).swapped()), [None, Some(1.0)]);
    let (half, _) = cylinder(2.0).split(ParamAxis::U, 0.5).unwrap();
    assert_eq!(given(half), [None, None]);
    // A drop: one cubic from a point and back to it, its ends at `turn` to each other, leaving
    // at one speed and arriving at two thirds of it.
    let drop = |turn: f64| {
        let (s, c) = fmath::sin_cos(turn);
        let ring = [[0.0, 0.0], [3.0, 0.0], [-2.0 * c, 2.0 * s], [0.0, 0.0]];
        let rows: Vec<Vec<P>> = ring
            .iter()
            .map(|&[x, y]| vec![[x, y, 0.0], [x, y, 1.0]])
            .collect();
        surface(
            kv(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]),
            kv(1, &[0.0, 0.0, 1.0, 1.0]),
            &rows,
            None,
        )
    };
    for (turn, period) in [(0.0, Some(1.0)), (1e-3, None), (1.0, None), (3.0, None)] {
        assert!(drop(turn).with_period(ParamAxis::U).is_ok(), "{turn}");
        assert_eq!(given(drop(turn)), [period, None], "{turn}");
    }
    // A net with nothing to record is neither copied nor unshared.
    let open = Arc::new(plane(0.0, 1.0));
    let same = Arc::clone(&open).with_smooth_periods();
    assert!(Arc::ptr_eq(&open, &same));
}

/// The copies of a periodic net, one net with no period, are the surface read past its cut at
/// every parameter, in either direction; an open direction has none.
#[test]
fn the_copies_of_a_periodic_net_are_the_surface_past_its_cut() {
    let side = [Approach::Above; 2];
    let round = cylinder(2.0).with_period(ParamAxis::U).unwrap();
    for (s, axis, other) in [
        (round.clone(), ParamAxis::U, ParamAxis::V),
        (round.swapped(), ParamAxis::V, ParamAxis::U),
    ] {
        for (from, to) in [(0, 0), (0, 1), (-1, 0), (1, 1), (-1, 1)] {
            let r = s.repeated(axis, from..=to).unwrap();
            let (long, gap) = (r.surface, r.gap);
            assert!(gap <= 1e-14, "{gap}");
            assert_eq!(long.period(axis), None);
            let d = long.knot_vector(axis).domain();
            assert_eq!([d.min(), d.max()], [f64::from(from), f64::from(to + 1)]);
            for i in 0..=64 {
                let t = d.min() + (d.max() - d.min()) * f64::from(i) / 64.0;
                let uv = match axis {
                    ParamAxis::U => [t, 0.3],
                    ParamAxis::V => [0.3, t],
                };
                let (p, q) = (long.point(uv, side).unwrap(), s.point(uv, side).unwrap());
                let off = (Vec3::from_array(p) - Vec3::from_array(q)).length();
                assert!(off <= 1e-14, "{from}..={to} at {t}: {off}");
            }
        }
        assert!(s.repeated(other, 0..=1).is_none());
        #[allow(clippy::reversed_empty_ranges)]
        let none = s.repeated(axis, 1..=0);
        assert!(none.is_none());
    }
}

/// A net whose end rows are apart by what a stated period allows, its first span short: the
/// copies past its cut are within the stated bounds of it, in the points, the first partials and
/// the mixed one, with weights and without, and the bounds are of the size that is reached. The
/// last case's ends share their points and not their weights, which move the net by themselves
/// (row `PF7922`: they were taken to stay, and the bounds were all 0); its bounds hold for any
/// net of that reach, and this one comes to less of them.
#[test]
fn the_copies_bounds_hold_where_the_ends_are_apart() {
    use scx_nurbs::Approach::Above;
    // Round and back, the last point a little off the first, in two directions.
    let ring = [
        [3.0, 0.0],
        [3.0, 0.02],
        [2.0, 3.0],
        [-3.0, 2.0],
        [-2.0, -3.0],
        [3.0, -1.0],
        [3.0, 0.0],
    ];
    let heights = [(1.0, 0.0), (1.5, 1.0), (1.2, 2.0), (0.8, 4.0)];
    let points = |off: f64| -> Vec<P> {
        ring.iter()
            .enumerate()
            .flat_map(|(i, [x, y])| {
                heights.iter().enumerate().map(move |(j, (w, z))| {
                    let d = if i == 6 { off } else { 0.0 };
                    // Opposite ways at neighbours: the most the partial across can move.
                    let d = if j % 2 == 0 { d } else { -d };
                    [w * x + d, w * y, *z]
                })
            })
            .collect()
    };
    let weights: Vec<f64> = (0..28)
        .map(|k| [1.0, 1.6, 0.7, 1.2][k % 4] * [1.0, 0.8, 1.3][(k / 4) % 3])
        .collect();
    let moved: Vec<f64> = (weights.iter().enumerate())
        .map(|(k, w)| match (k < 24, k % 2) {
            (true, _) => *w,
            (false, 0) => w * (1.0 + 1e-9),
            (false, _) => w * (1.0 - 1e-9),
        })
        .collect();
    for (off, w, loose) in [
        (5.0e-8, None, 30.0),
        (5.0e-8, Some(weights), 30.0),
        (0.0, Some(moved), 1000.0),
    ] {
        let s = NurbsSurface::new(
            kv(2, &[0.0, 0.0, 0.0, 0.01, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0]),
            kv(2, &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]),
            Net::new(7, 4, points(off)).unwrap(),
            w.map(|w| Net::new(7, 4, w).unwrap()),
        )
        .unwrap();
        assert!(s.clone().with_period(ParamAxis::U).is_err());
        let s = s.with_stated_period(ParamAxis::U).unwrap();
        for (s, axis) in [(s.clone(), ParamAxis::U), (s.swapped(), ParamAxis::V)] {
            let r = s.repeated(axis, 0..=1).unwrap();
            // the copy kept whole is the surface itself, up to its own two cuts (row PF7502)
            for whole in -1..=1 {
                let long = s.copies_about(axis, -1..=1, whole).unwrap();
                for k in 0..=50 {
                    let side = if k == 50 { Approach::Below } else { Above };
                    let t = 4.0 * (f64::from(whole) + f64::from(k) / 50.0);
                    for c in [0.0, 0.3, 0.6, 1.0] {
                        let (uv, sides) = match axis {
                            ParamAxis::U => ([t, c], [side, Above]),
                            ParamAxis::V => ([c, t], [Above, side]),
                        };
                        let (p, q) = (long.point(uv, sides).unwrap(), s.point(uv, sides).unwrap());
                        let off = (Vec3::from_array(p) - Vec3::from_array(q)).length();
                        assert!(off < 1e-13, "{whole} at {t}, {c}: {off:e}");
                    }
                }
            }
            let mut most = [0.0_f64; 4];
            for i in 0..=200 {
                // Most of them in the first span past the cut.
                let t = if i <= 100 {
                    4.0 + 0.01 * f64::from(i) / 100.0
                } else {
                    4.01 + 3.9 * f64::from(i - 100) / 100.0
                };
                for j in 0..=20 {
                    let c = f64::from(j) / 20.0;
                    let uv = match axis {
                        ParamAxis::U => [t, c],
                        ParamAxis::V => [c, t],
                    };
                    let a = r.surface.jet::<2>(uv, [Above; 2]).unwrap();
                    let b = s.jet::<2>(uv, [Above; 2]).unwrap();
                    for (m, (x, y)) in most.iter_mut().zip([(0, 0), (1, 0), (0, 1), (1, 1)]) {
                        let d = Vec3::from_array(a.get(x, y).unwrap())
                            - Vec3::from_array(b.get(x, y).unwrap());
                        *m = m.max(d.length());
                    }
                }
            }
            let bounds = [r.gap, r.slopes[0], r.slopes[1], r.twist];
            for (m, b) in most.iter().zip(bounds) {
                assert!(
                    *m <= b * (1.0 + 1e-3) && b <= loose * m,
                    "{most:?} {bounds:?}"
                );
            }
        }
    }
}

/// The most the copies `from..=to` of `s` along `axis` are from it, over what
/// [`NurbsSurface::repeated`] states: the points, the partials along and across, and the mixed
/// one. The net is read at the parameter's own place in the domain, the copy at that place moved by
/// whole periods, both exactly: `at` are parameters of the domain with exact moves. Beside a
/// full knot (`jump`: its place and what the partial along jumps by there) the
/// jump is allowed as [`Repeated::shift`] says, and no farther off than that.
fn worst_part(
    s: &NurbsSurface<3>,
    axis: ParamAxis,
    (from, to): (i32, i32),
    at: &[f64],
    jump: Option<(f64, f64)>,
) -> [f64; 4] {
    use scx_nurbs::Approach::Above;
    let r = s.repeated(axis, from..=to).unwrap();
    let period = s.period(axis).unwrap();
    let [su, sv] = r.slopes;
    let (along, across) = match axis {
        ParamAxis::U => (su, sv),
        ParamAxis::V => (sv, su),
    };
    let stated = [r.gap, along, across, r.twist];
    let mut worst = [0.0_f64; 4];
    for k in from..=to {
        for &t in at {
            let moved = t + f64::from(k) * period;
            assert_eq!(moved - f64::from(k) * period, t, "an exact move");
            for c in [0.0, 0.3, 1.0] {
                let read = |s: &NurbsSurface<3>, t: f64| {
                    let uv = match axis {
                        ParamAxis::U => [t, c],
                        ParamAxis::V => [c, t],
                    };
                    let j = s.jet::<2>(uv, [Above; 2]).unwrap();
                    let d = |x: usize, y: usize| match axis {
                        ParamAxis::U => Vec3::from_array(j.get(x, y).unwrap()),
                        ParamAxis::V => Vec3::from_array(j.get(y, x).unwrap()),
                    };
                    [d(0, 0), d(1, 0), d(0, 1), d(1, 1)]
                };
                let (a, b) = (read(&r.surface, moved), read(s, t));
                for (i, m) in worst.iter_mut().enumerate() {
                    let d = (a[i] - b[i]).length();
                    let beside = jump.filter(|(at, _)| i == 1 && (t - at).abs() <= r.shift);
                    let most = stated[i] + beside.map_or(0.0, |(_, by)| by);
                    if d > 0.0 {
                        *m = m.max(d / most);
                    }
                }
            }
        }
    }
    worst
}

/// Row `PF7983` (review 1244C): a knot moved by a whole period rounds, and the copy there is not
/// the net moved. The closed triangle (0, 0), (100, 0), (0, 100), its first knot at `h = 2^-32 +
/// 2^-53`: moved by the period 1, exact, it is stored at `1 + 2^-32`. At `2^-33` past the cut the
/// copy is half way along its first side, at x = 50, and the net at `50 / (1 + 2^-21)`, 2.38e-5
/// less, their slopes `100 / 2^-32` and `100 / h`. Both were stated 0, for the copy beside the
/// domain and for the one alone. Between the two places of the corner the net is still on the
/// first side and the copy on the second.
#[test]
fn a_copy_s_knots_that_round_are_counted() {
    let two = |n: i32| 2.0_f64.powi(n);
    let h = two(-32) + two(-53);
    let s = surface(
        kv(1, &[0.0, 0.0, h, 0.5, 1.0, 1.0]),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        &[[0.0, 0.0], [100.0, 0.0], [0.0, 100.0], [0.0, 0.0]]
            .map(|[x, y]| vec![[x, y, 0.0], [x, y, 7.0]]),
        None,
    )
    .with_period(ParamAxis::U)
    .unwrap();
    // half way along the first side of the copy, its corner, and the middles of the other sides
    let at = [two(-33), two(-32), 0.25, 0.75];
    for (s, axis, other) in [
        (s.clone(), ParamAxis::U, ParamAxis::V),
        (s.swapped(), ParamAxis::V, ParamAxis::U),
    ] {
        for copies in [(0, 1), (1, 1)] {
            let r = s.repeated(axis, copies.0..=copies.1).unwrap();
            assert_eq!(r.surface.knot_vector(axis).domain().max(), 2.0);
            assert!(r.shift >= two(-53) && r.shift <= two(-53) * (1.0 + 1e-12));
            let index = |a: ParamAxis| usize::from(a == ParamAxis::V);
            let truth = 50.0 - 50.0 / (1.0 + two(-21));
            assert!(truth > 2.38e-5 && r.gap >= truth && r.gap <= 64.0 * truth);
            let truth = 100.0 / two(-32) - 100.0 / h;
            let along = r.slopes[index(axis)];
            assert!(along >= truth && along <= 128.0 * truth, "{along} {truth}");
            assert!(r.slopes[index(other)] < 1.0);
            // the corner's jump: from 100 a first span to (-100, 100) a second one
            let corner = Some((two(-32), 100.0 / two(-32) + 400.0));
            let worst = worst_part(&s, axis, copies, &at, corner);
            assert!(worst.iter().all(|&w| w <= 1.0), "{worst:?}");
            assert!(worst[0] > 0.0 && worst[1] > 0.0, "{worst:?}");
        }
        // the domain itself moves nothing
        let r = s.repeated(axis, 0..=0).unwrap();
        assert_eq!(
            (r.gap, r.slopes, r.twist, r.shift),
            (0.0, [0.0; 2], 0.0, 0.0)
        );
    }
}

/// Row `PF7983` (review 1248T): the slopes and the twist are stated side by side. The corner of a
/// closed triangle that opens out along its height is at `2^-32 + 2^-53`, and in copy 1 at `1 +
/// 2^-32`. Each side of the copy's corner is within what is stated of the same side of the net's.
/// At one parameter between the two places the copy is past the corner and the net before it: the
/// partial along and the mixed one are farther apart than stated, by no more than the copy's jump;
/// the points and the partial across are within it there too.
#[test]
fn a_corner_that_straddles_a_moved_knot_is_bounded_side_by_side() {
    use scx_nurbs::Approach::{Above, Below};
    let two = |n: i32| 2.0_f64.powi(n);
    let h = two(-32) + two(-53);
    let s = surface(
        kv(1, &[0.0, 0.0, h, 0.5, 1.0, 1.0]),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        &[[0.0, 0.0], [100.0, 0.0], [0.0, 100.0], [0.0, 0.0]]
            .map(|[x, y]| vec![[x, y, 0.0], [1.5 * x, 1.5 * y, 7.0]]),
        None,
    )
    .with_period(ParamAxis::U)
    .unwrap();
    for (s, axis) in [(s.clone(), ParamAxis::U), (s.swapped(), ParamAxis::V)] {
        let r = s.repeated(axis, 0..=1).unwrap();
        // the point, the partials along and across, and the mixed one
        let read = |s: &NurbsSurface<3>, t: f64, side: Approach| {
            let (uv, sides) = match axis {
                ParamAxis::U => ([t, 0.25], [side, Above]),
                ParamAxis::V => ([0.25, t], [Above, side]),
            };
            let j = s.jet::<2>(uv, sides).unwrap();
            [(0, 0), (1, 0), (0, 1), (1, 1)].map(|(x, y)| {
                Vec3::from_array(match axis {
                    ParamAxis::U => j.get(x, y).unwrap(),
                    ParamAxis::V => j.get(y, x).unwrap(),
                })
            })
        };
        let apart = |a: [Vec3; 4], b: [Vec3; 4]| [0, 1, 2, 3].map(|i| (a[i] - b[i]).length());
        let [su, sv] = r.slopes;
        let stated = match axis {
            ParamAxis::U => [r.gap, su, sv, r.twist],
            ParamAxis::V => [r.gap, sv, su, r.twist],
        };
        let corner = 1.0 + two(-32);
        assert!(r.surface.knot_vector(axis).knots().contains(&corner));
        assert!(h - two(-32) <= r.shift);
        let [before, after] = [Below, Above].map(|side| read(&r.surface, corner, side));
        for (copy, side) in [(before, Below), (after, Above)] {
            let off = apart(copy, read(&s, h, side));
            assert!((0..4).all(|i| off[i] <= stated[i]), "{off:?} {stated:?}");
        }
        let jump = apart(after, before);
        let off = apart(after, read(&s, two(-32), Above));
        for i in [1, 3] {
            assert!(off[i] > 100.0 * stated[i], "{off:?} {stated:?}");
            assert!(off[i] <= stated[i] + jump[i], "{off:?} {stated:?} {jump:?}");
        }
        assert!(
            off[0] <= stated[0] && off[2] <= stated[2],
            "{off:?} {stated:?}"
        );
    }
}

/// The same bounds on nets that bend, with weights and without: a cubic loop on two
/// knots close to its cut whose moves round, in the copies a face reaches; 0 on knots that move
/// exactly; and none where a span is no longer than the rounding.
#[test]
fn the_bounds_hold_on_curved_copies_whose_knots_round() {
    let near = 2.0_f64.powi(-20);
    // knots that take every bit there is below 1/4: a move by 1 rounds them
    let (a, b) = (near + 2.0_f64.powi(-53), near * 1.5 + 2.0_f64.powi(-54));
    let ring = [
        [3.0, 0.0],
        [3.0, 1.0],
        [2.0, 3.0],
        [-3.0, 2.0],
        [-2.0, -3.0],
        [1.0, -4.0],
        [3.0, -1.0],
        [3.0, 0.0],
    ];
    let rows = ring.map(|[x, y]| vec![[x, y, 0.0], [1.5 * x, y, 2.0], [x, 1.2 * y, 5.0]]);
    let weights: Vec<Vec<f64>> = [1.0, 0.8, 1.3, 0.7, 1.1, 0.9, 1.2, 1.0]
        .map(|w| vec![w, 1.4 * w, 0.8 * w])
        .to_vec();
    let v = kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let cubic =
        |a: f64, b: f64, c: f64| kv(3, &[0.0, 0.0, 0.0, 0.0, a, b, 0.25, c, 1.0, 1.0, 1.0, 1.0]);
    for w in [None, Some(weights.as_slice())] {
        let of = |u: KnotVector| {
            let s = surface(u, v.clone(), &rows, w);
            s.with_period(ParamAxis::U).unwrap()
        };
        let s = of(cubic(a, b, 0.5));
        let at: Vec<f64> = (0..=32)
            .map(|i| near * f64::from(i) / 16.0)
            .chain((1..32).map(|i| f64::from(i) / 32.0))
            .collect();
        for (s, axis) in [(s.clone(), ParamAxis::U), (s.swapped(), ParamAxis::V)] {
            for copies in [(0, 1), (1, 1), (-1, 0), (2, 3)] {
                let worst = worst_part(&s, axis, copies, &at, None);
                assert!(worst.iter().all(|&w| w <= 1.0), "{copies:?} {worst:?}");
                assert!(worst[0] > 0.0 && worst[1] > 0.0, "{copies:?} {worst:?}");
            }
        }
        let r = of(cubic(0.125, 0.1875, 0.5)).repeated(ParamAxis::U, -1..=1);
        let r = r.unwrap();
        assert_eq!(
            (r.gap, r.slopes, r.twist, r.shift),
            (0.0, [0.0; 2], 0.0, 0.0)
        );
    }
    // a first span of a float and a half of 1, moved there
    let ulp = 2.0_f64.powi(-52);
    let s = surface(cubic(1.5 * ulp, 0.125, 0.5), v, &rows, None);
    let s = s.with_period(ParamAxis::U).unwrap();
    assert!(s.repeated(ParamAxis::U, 0..=1).is_none());
}

/// Where a net is cut into faces: at a knot it is only C0 across, where the partials of the two
/// sides do not run one way. A joint between collinear lines, of one length or of two, or
/// between a circle's quarter arcs is no cut; a corner, a line turning back, and a row a net of
/// degree 1 turns at are.
#[test]
fn a_net_is_cut_where_its_partials_jump() {
    let net = |x: [P; 3], rise: [f64; 3]| {
        let rows: Vec<Vec<P>> = x
            .iter()
            .map(|&[a, b, _]| rise.iter().map(|&z| [a, b, z]).collect())
            .collect();
        let k = kv(1, &[0.0, 0.0, 1.0, 2.0, 2.0]);
        surface(k.clone(), k, &rows, None)
    };
    let cuts = |s: &NurbsSurface<3>| [s.cuts(ParamAxis::U), s.cuts(ParamAxis::V)];
    let even = [[0.0; 3], [5.0, 0.0, 0.0], [10.0, 0.0, 0.0]];
    let longer = [[0.0; 3], [4.0, 0.0, 0.0], [10.0, 0.0, 0.0]];
    let corner = [[0.0; 3], [5.0, 0.0, 0.0], [5.0, 5.0, 0.0]];
    let back = [[0.0; 3], [5.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
    let (level, uneven) = ([0.0, 1.0, 2.0], [0.0, 1.0, 3.0]);
    assert_eq!(cuts(&net(even, level)), [vec![], vec![]]);
    assert_eq!(cuts(&net(longer, level)), [vec![], vec![]]);
    assert_eq!(cuts(&net(corner, uneven)), [vec![1.0], vec![]]);
    assert_eq!(cuts(&net(back, level)), [vec![1.0], vec![]]);
    assert_eq!(cuts(&cylinder(2.0)), [vec![], vec![]]);
    // Unequal lines over equal ones: the factor between the two sides differs along the joint.
    let k = kv(1, &[0.0, 0.0, 1.0, 2.0, 2.0]);
    let rows: Vec<Vec<P>> = [(0.0, 0.0), (4.0, 5.0), (10.0, 10.0)]
        .map(|(x, y)| vec![[x, 0.0, 0.0], [y, 0.0, 1.0]])
        .to_vec();
    let line = kv(1, &[0.0, 0.0, 1.0, 1.0]);
    assert_eq!(
        cuts(&surface(k.clone(), line.clone(), &rows, None)),
        [vec![], vec![]]
    );
    // The same with a corner at one end only.
    let rows: Vec<Vec<P>> = [(0.0, 0.0), (4.0, 1.0), (10.0, 0.0)]
        .map(|(x, y)| vec![[x, 0.0, 0.0], [x, y, 1.0]])
        .to_vec();
    assert_eq!(
        cuts(&surface(k, line.clone(), &rows, None)),
        [vec![1.0], vec![]]
    );
    // A line of length 5 and the quarter arc of radius 5 tangent to it: two shapes.
    let k = kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]);
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let rows: Vec<Vec<P>> = [(-5.0, 0.0), (-2.5, 0.0), (0.0, 0.0), (5.0, 0.0), (5.0, 5.0)]
        .map(|(x, y)| vec![[x, y, 0.0], [x, y, 1.0]])
        .to_vec();
    let weights = [1.0, 1.0, 1.0, w, 1.0].map(|w| vec![w; 2]).to_vec();
    assert_eq!(
        cuts(&surface(k, line, &rows, Some(&weights))),
        [vec![1.0], vec![]]
    );
}

// The third derivative of a join (the pin's G3 and C3 grades): the unit circle's third
// derivative at (1, 0, 0) is (0, -1, 0), and the Taylor test reads a join's third derivatives
// against the second order's reparametrisation.
#[test]
fn third_order_of_curve_ends() {
    let a = end([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]);
    let t = Vec3::new(0.0, -1.0, 0.0);
    let g = join(&a, &a, JOIN_ANGLE_DEG).unwrap();
    // the same end twice: C3
    let j = third_join(&a, &a, (t, t), g);
    assert!(j.geometric && j.parametric);
    // a third derivative along the tangent: the same Taylor series reparametrised, G3 not C3
    let j = third_join(&a, &a, (t, t + Vec3::new(0.0, 0.5, 0.0)), g);
    assert!(j.geometric && !j.parametric);
    // a third derivative across it: not G3
    let j = third_join(&a, &a, (t, t + Vec3::new(1e-3, 0.0, 0.0)), g);
    assert!(!j.geometric && !j.parametric);
    // the same circle at twice the speed: d1, d2, d3 of c(2s) are (0, 2, 0), (-4, 0, 0),
    // (0, -8, 0): G3 (a reparametrisation of one curve), not C3
    let b = end([1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [-4.0, 0.0, 0.0]);
    let g = join(&a, &b, JOIN_ANGLE_DEG).unwrap();
    let j = third_join(&a, &b, (t, Vec3::new(0.0, -8.0, 0.0)), g);
    assert!(j.geometric && !j.parametric);
    // only a geometric G2 join is graded further
    let c = end([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-2.0, 0.0, 0.0]);
    let g = join(&a, &c, JOIN_ANGLE_DEG).unwrap();
    assert_eq!(g.geometric, Order::One);
    assert!(!third_join(&a, &c, (t, t), g).geometric);
    // second derivatives (+-1e200, 1, 0) along equal unit tangents are G2 (curvature 1) but not
    // G3 by the Taylor test, whose gap is about 6e200; the overflowing gap must not pass
    let ahead = end([1.0, 1.0, 0.0], [1.0, 0.0, 0.0], [1e200, 1.0, 0.0]);
    let behind = end([1.0, 1.0, 0.0], [1.0, 0.0, 0.0], [-1e200, 1.0, 0.0]);
    let g = join(&ahead, &behind, 1.0).unwrap();
    assert_eq!(g.geometric, Order::Two);
    assert!(!third_join(&ahead, &behind, (Vec3::ZERO, Vec3::ZERO), g).geometric);
}

/// The pin's `find_knots_by_max_continuity`: a crease at 1 (C0), an even straight run on at 2
/// (smooth), a speed jump at 3 (G1G2, below C1 on the pin's ladder).
#[test]
fn knots_up_to_a_join_follow_the_pin_s_ladder() {
    let s = strip(
        &[
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (2.0, 0.0, 1.0),
            (3.0, 0.0, 2.0),
            (5.0, 0.0, 4.0),
        ],
        &[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0],
    );
    let k = knot_joins(&s, ParamAxis::U);
    let c0 = Join {
        geometric: Order::Zero,
        parametric: Order::Zero,
    };
    let g1g2 = Join {
        geometric: Order::Two,
        parametric: Order::Zero,
    };
    let c1 = Join {
        geometric: Order::One,
        parametric: Order::One,
    };
    assert_eq!(k.knots_up_to(c0, false), [1.0]);
    assert_eq!(k.knots_up_to(g1g2, false), [1.0, 3.0]);
    assert_eq!(k.knots_up_to(c1, false), [1.0, 3.0]);
    assert_eq!(k.knots_up_to(Join::TOP, false), [1.0, 2.0, 3.0]);
    assert_eq!(k.knots_up_to(g1g2, true), [3.0]);
    assert_eq!(k.knots_up_to(c1, true), Vec::<f64>::new());
}

/// The rows and weights of [`cylinder`] of radius `r`.
fn cylinder_rows(r: f64) -> (Vec<Vec<P>>, Vec<Vec<f64>>) {
    let (bottom, w) = circle(r, 0.0);
    let (top, _) = circle(r, 1.0);
    let rows = bottom.iter().zip(&top).map(|(a, b)| vec![*a, *b]).collect();
    (rows, w.iter().map(|&x| vec![x, x]).collect())
}

/// A cylinder of radius 2 whose last row in u (the seam's second copy) has its top weight
/// moved to `top`: the end iso curves' points are equal, their weights apart.
fn cylinder_top_weight(top: f64) -> NurbsSurface<3> {
    let (rows, mut ws) = cylinder_rows(2.0);
    let n = ws.len();
    ws[n - 1][1] = top;
    surface(
        kv(2, &CIRCLE_U),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        &rows,
        Some(&ws),
    )
}

/// Row `PF1840`: end rows whose weights are apart by rounding (two ulps on one weight, as a
/// face image's net carries) are one curve within the derived bound `max |P_i - Q_i| + 2 e /
/// (1 - e) max |Q_i - Q_0|` (here `0 + ~4 ulp x 1`), so the cylinder takes its period; they are
/// not one curve exactly.
#[test]
fn end_weights_apart_by_rounding_are_one_curve_within_the_bound() {
    use scx_num::domain::ParamDomain;
    let two_ulps = f64::from_bits(1.0_f64.to_bits() + 2);
    let c = cylinder_top_weight(two_ulps);
    assert!(ends_within(&c, ParamAxis::U, 1e-15));
    assert!(!ends_within(&c, ParamAxis::U, 0.0));
    let p = c.with_period(ParamAxis::U).unwrap();
    assert_eq!(p.period(ParamAxis::U), Some(1.0));
    assert_eq!(
        p.param_domain(ParamAxis::U),
        ParamDomain::periodic(1.0, 0.0).unwrap()
    );
}

/// Row `PF1840`'s near miss: a weight apart by `1e-6` bounds the ends' distance by `2e-6 / (1
/// - 1e-6)` (the rows are 1 tall): within `2.1e-6`, not within `2e-6`, and far over the
/// rounding scale `3e-9`, so no period.
#[test]
fn end_weights_apart_past_rounding_are_refused() {
    use scx_nurbs_surface::NurbsSurfaceError;
    let c = cylinder_top_weight(1.0 + 1e-6);
    assert!(ends_within(&c, ParamAxis::U, 2.1e-6));
    assert!(!ends_within(&c, ParamAxis::U, 2.0e-6));
    assert!(matches!(
        c.with_period(ParamAxis::U),
        Err(NurbsSurfaceError::NotClosed { axis: ParamAxis::U })
    ));
}

/// The gap at the cut of a net that repeats (row `PF7262`): nothing for end rows equal to the
/// bit; with a weight of one end apart by 1e-6, the derived bound of 2e-6 on rows 1 tall, and no
/// less than the ends are apart, along either axis.
#[test]
fn the_gap_at_a_cut_bounds_how_far_its_ends_are_apart() {
    assert_eq!(cylinder_top_weight(1.0).cut_gap(ParamAxis::U), Some(0.0));
    let c = cylinder_top_weight(1.0 + 1e-6);
    let gap = c.cut_gap(ParamAxis::U).unwrap();
    assert!((2.0e-6..2.1e-6).contains(&gap), "{gap}");
    assert_eq!(c.swapped().cut_gap(ParamAxis::V), Some(gap));
    let most = (0..=100)
        .map(|i| {
            let v = f64::from(i) / 100.0;
            let [p, q] = [0.0, 1.0]
                .map(|u| Vec3::from_array(c.point([u, v], [Approach::Above; 2]).unwrap()));
            (p - q).length()
        })
        .fold(0.0_f64, f64::max);
    assert!(0.0 < most && most <= gap, "{most} {gap}");
}

/// Past an open end of the other direction the two ends of an axis part from each other as the end
/// span's formula goes on: over a last span of the length `2^-30` whose rows are `g` apart at its end,
/// by `2 g` as far again, along either axis. Inside the domain it is the gap at the cut.
#[test]
fn the_gap_at_a_cut_grows_past_an_open_end() {
    let (g, h) = (1e-9, 1.0 / 1_073_741_824.0);
    let points = |i: usize, j: usize| {
        let x = [0.0, 1.0, 1.0, if j == 2 { -g } else { 0.0 }][i];
        [x, [0.0, 0.0, 1.0, 0.0][i], [0.0, 1.0 - h, 1.0][j]]
    };
    let all = (0..4).flat_map(|i| (0..3).map(move |j| points(i, j)));
    let s = NurbsSurface::new(
        kv(1, &[0.0, 0.0, 0.3, 0.6, 1.0, 1.0]),
        kv(1, &[0.0, 0.0, 1.0 - h, 1.0, 1.0]),
        Net::new(4, 3, all.collect()).unwrap(),
        None,
    )
    .unwrap();
    let t = s.swapped();
    let over = |lo: f64, hi: f64| {
        let gap = s.cut_gap_over(ParamAxis::U, (lo, hi)).unwrap();
        assert_eq!(t.cut_gap_over(ParamAxis::V, (lo, hi)), Some(gap));
        gap
    };
    assert_eq!(Some(over(0.0, 1.0)), s.cut_gap(ParamAxis::U));
    assert!((g..1.000_001 * g).contains(&over(0.0, 1.0)));
    assert!((g..1.000_001 * g).contains(&over(0.0, 1.0 + f64::EPSILON)));
    // `1 + 2 r` for the hull of a line's two poles, of which one alone is apart here: `1 + r`.
    let far = over(0.0, 1.0 + h);
    assert!((2.0 * g..3.000_01 * g).contains(&far), "{far:e}");
    assert!((g..1.01 * g).contains(&over(-1e-3, 1.0)));
}

/// The same bound of rational nets of degree 2, of equal and of unequal end weights, is no less than
/// the ends are apart at any place out to it, and none is given where the weights allow a pole.
#[test]
fn the_gap_past_an_open_end_holds_for_weights() {
    let mut read = 0;
    for (tilt, heavy) in [(0.0, 1.0), (0.0, 1.5), (1e-3, 1.0), (1e-3, 1.5)] {
        let row = |i: usize, j: usize| {
            let end = if i == 3 { 1.0 } else { 0.0 };
            let w = [1.0, heavy, 1.0][j] * (1.0 + end * tilt * [1.0, -1.0, 0.5][j]);
            let p = [
                [0.0, 2.0, 2.0, 0.0][i] + end * [1e-3, -1e-3, 1e-3][j],
                [0.0, 0.0, 1.0, 0.0][i],
                [0.0, 1.0, 1.5][j],
            ];
            (p, w)
        };
        let all: Vec<_> = (0..4)
            .flat_map(|i| (0..3).map(move |j| (i, j)))
            .map(|(i, j)| row(i, j))
            .collect();
        let s = NurbsSurface::new(
            kv(1, &[0.0, 0.0, 0.3, 0.6, 1.0, 1.0]),
            kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
            Net::new(4, 3, all.iter().map(|a| a.0).collect()).unwrap(),
            Some(Net::new(4, 3, all.iter().map(|a| a.1).collect()).unwrap()),
        )
        .unwrap();
        for by in [0.0, 1e-3, 0.03, 0.1, 0.2] {
            let gap = s.cut_gap_over(ParamAxis::U, (-by, 1.0 + by)).unwrap();
            for i in 0..=200 {
                let v = -by + (1.0 + 2.0 * by) * f64::from(i) / 200.0;
                let [p, q] = [0.0, 1.0].map(|u| {
                    let side = [Approach::Above; 2];
                    Vec3::from_array(s.point([u, v], side).unwrap())
                });
                let apart = (p - q).length();
                assert!(apart <= gap, "{tilt} {heavy} {by} {v}: {apart:e} {gap:e}");
                read += 1;
            }
        }
        let far = s.cut_gap_over(ParamAxis::U, (0.0, 3.0));
        assert_eq!(far.is_none(), heavy > 1.0, "{far:?}");
    }
    assert_eq!(read, 4 * 5 * 201);
}

/// `2^40` and the spacing of the floats there, `2^-12`: a coordinate 2^40 mm out, stored over a
/// weight of 1.5, takes numerators whose quotients round to one point.
const FAR: f64 = 1_099_511_627_776.0;
const STEP: f64 = 1.0 / 4096.0;

/// A loop of four flat sides, linear both ways, given by its homogeneous end rows: `x` and the
/// weights of the first and the last row at the two ends across, `y` 0 and `z` from 0 to 1
/// times `tall` there.
fn loop_with_ends(x: [[f64; 2]; 2], w: [[f64; 2]; 2], tall: f64) -> NurbsSurface<3> {
    let end = |k: usize| [0, 1].map(|j| [x[k][j], 0.0, tall * j as f64 * w[k][j]]);
    let side = |dx: f64, y: f64| [0.0, 1.0].map(|z| [1.5 * (FAR + dx), 1.5 * y, 1.5 * tall * z]);
    let rows = [
        end(0),
        side(8.0, 0.0),
        side(8.0, 8.0),
        side(0.0, 8.0),
        end(1),
    ];
    let weights = [w[0], [1.5; 2], [1.5; 2], [1.5; 2], w[1]];
    NurbsSurface::from_homogeneous(
        kv(1, &[0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        Net::new(5, 2, rows.concat()).unwrap(),
        Net::new(5, 2, weights.concat()).unwrap(),
    )
    .unwrap()
}

/// The gap of `s` at its cut, the same along either axis.
fn gap_both_ways(s: &NurbsSurface<3>) -> f64 {
    let gap = s.cut_gap(ParamAxis::U).unwrap();
    assert_eq!(s.swapped().cut_gap(ParamAxis::V), Some(gap));
    gap
}

/// Review 1239J: the end rows of a net made from homogeneous points may store one row of control
/// points and be two curves (row `PF7262`). Numerators `1.5 C + d` and `1.5 C + 2 d` over 1.5
/// both store `C + d`; the curves are `d / 1.5` apart, and the period is proved all the same.
#[test]
fn the_gap_at_a_cut_reads_the_homogeneous_points() {
    let (one, two) = (1.5 * FAR + STEP, 1.5 * FAR + 2.0 * STEP);
    let s = loop_with_ends([[one; 2], [two; 2]], [[1.5; 2]; 2], 1.0);
    for j in 0..2 {
        assert_eq!(s.points().get(0, j), s.points().get(4, j));
    }
    let apart = STEP / 1.5;
    let gap = gap_both_ways(&s);
    assert!(apart <= gap && gap <= apart * (1.0 + 1e-12), "{gap}");
    let gap = gap_both_ways(&s.with_period(ParamAxis::U).unwrap());
    assert!(apart <= gap, "{gap}");
    // the same homogeneous rows: nothing, though the quotient is no float
    let s = loop_with_ends([[one; 2]; 2], [[1.5; 2]; 2], 1.0);
    assert_eq!(gap_both_ways(&s), 0.0);
}

/// The same with weights that differ. One numerator over 1.5 and over the float below it: the
/// quotients are `2 d / 3` apart (to a relative 1e-15) and store one point. And quotients equal
/// pair by pair, `C + 2 d / 3` and `C + 4 d / 3`, all stored `C + d`: only the row's own length
/// tells the curves apart, `d / 9` halfway across, where weights 1.5 and 3 take `10 d / 9` and
/// equal ones `d`.
#[test]
fn the_gap_at_a_cut_reads_the_homogeneous_points_under_unequal_weights() {
    let stored_as_one = |s: &NurbsSurface<3>| {
        for (i, j) in [(0, 0), (0, 1), (4, 0), (4, 1)] {
            assert_eq!(s.points().get(i, j).unwrap()[0], FAR + STEP);
        }
    };
    let one = 1.5 * FAR + STEP;
    let below = 1.5_f64.next_down();
    let s = loop_with_ends([[one; 2]; 2], [[1.5; 2], [below; 2]], 1.0);
    stored_as_one(&s);
    let gap = gap_both_ways(&s);
    let apart = 2.0 / 3.0 * STEP;
    assert!((gap - apart).abs() <= 1e-9 * apart, "{gap}");

    let two = 1.5 * FAR + 2.0 * STEP;
    let s = loop_with_ends([[one, 2.0 * two], [one, two]], [[1.5, 3.0], [1.5; 2]], 0.0);
    stored_as_one(&s);
    let gap = gap_both_ways(&s);
    // the bound: the last weight half its twin, so twice the row's length of `2 d / 3`
    // (the quotients under weights 1.5 and 3 are enclosed to a few floats)
    assert!((4.0 / 3.0 * STEP..8.0 * STEP).contains(&gap), "{gap}");
}

/// Whether the ends of `s` are one curve to `tol`, the same along either axis.
fn within_both_ways(s: &NurbsSurface<3>, tol: f64) -> bool {
    let within = ends_within(s, ParamAxis::U, tol);
    assert_eq!(ends_within(&s.swapped(), ParamAxis::V, tol), within);
    within
}

/// Row `PF7922` (review 1241F): no closure is stated past what evaluation reads. The prism above,
/// whichever end holds the larger numerator and on either side of the origin, stores one row of
/// control points at both ends and is open by `d / 1.5`: it is not closed exactly nor within less,
/// it takes its period as closed to rounding, and its copies state the gap and stay within it.
/// The same numerators at both ends are closed exactly.
#[test]
fn a_closure_is_proved_on_the_homogeneous_points() {
    let (one, two) = (1.5 * FAR + STEP, 1.5 * FAR + 2.0 * STEP);
    let apart = STEP / 1.5;
    for (a, b) in [(one, two), (two, one), (-one, -two), (-two, -one)] {
        let s = loop_with_ends([[a; 2], [b; 2]], [[1.5; 2]; 2], 1.0);
        assert_eq!(s.points().get(0, 0), s.points().get(4, 0));
        for tol in [0.0, 2e-5, apart * (1.0 - 1e-12)] {
            assert!(!within_both_ways(&s, tol), "{tol}");
        }
        assert!(within_both_ways(&s, apart * (1.0 + 1e-12)));
        for (s, axis) in [(s.clone(), ParamAxis::U), (s.swapped(), ParamAxis::V)] {
            assert_eq!(closed_exactly(&s, axis), None);
            assert_eq!(closed_exactly_axis(&s), None);
            let s = s.with_period(axis).unwrap();
            let r = s.repeated(axis, 0..=1).unwrap();
            assert!(apart <= r.gap && r.gap <= apart * (1.0 + 1e-12));
            assert!(r.slopes.iter().all(|&m| m > 0.0));
            // the copies hold the net's homogeneous points as they are
            let x = r.surface.weighted_points().unwrap();
            let far = match axis {
                ParamAxis::U => x.get(4, 0),
                ParamAxis::V => x.get(0, 4),
            };
            assert_eq!(far.unwrap()[0], b);
        }
        let s = loop_with_ends([[a; 2]; 2], [[1.5; 2]; 2], 1.0);
        assert!(within_both_ways(&s, 0.0));
        assert_eq!(closed_exactly_axis(&s), Some((ParamAxis::U, 1.0)));
        assert_eq!(closed_exactly_axis(&s.swapped()), Some((ParamAxis::V, 1.0)));
        let r = s.with_period(ParamAxis::U).unwrap();
        assert_eq!(r.repeated(ParamAxis::U, 0..=1).unwrap().gap, 0.0);
    }
}

/// Row `PF7922`: ends closed to rounding only, one numerator a float from its twin, take their
/// period and are not closed exactly.
#[test]
fn ends_a_rounding_apart_take_the_period_and_are_not_closed_exactly() {
    let one = 1.5 * FAR + STEP;
    let s = loop_with_ends([[one; 2], [one, one.next_up()]], [[1.5; 2]; 2], 1.0);
    assert_eq!(closed_exactly(&s, ParamAxis::U), None);
    assert!(!within_both_ways(&s, 0.0));
    assert!(s.with_period(ParamAxis::U).is_ok());
}

/// Row `PF7922` (review 1241F): the scale a period is proved to is not overclaimed at its edge.
/// Ends at `-2^-90` and at the scale `s` are `s + 2^-90` apart, which rounds to `s`: no period, at
/// the scale of [`NurbsSurface::with_period`] and of [`NurbsSurface::with_stated_period`], in either
/// order, with weights of 1 and without. A little less than the scale takes it.
#[test]
fn ends_apart_by_a_hair_more_than_the_scale_take_no_period() {
    let hair = -(2.0_f64.powi(-90));
    let net = |x: [f64; 2], rational: bool| {
        let row = |x: f64, y: f64| vec![[x, y, 0.0], [x, y, 1.0]];
        let rows = vec![row(x[0], 0.0), row(1.0, 0.0), row(0.0, 1.0), row(x[1], 0.0)];
        let ones = vec![vec![1.0; 2]; 4];
        surface(
            kv(1, &[0.0, 0.0, 0.25, 0.5, 1.0, 1.0]),
            kv(1, &[0.0, 0.0, 1.0, 1.0]),
            &rows,
            rational.then_some(&ones[..]),
        )
    };
    // the largest coordinate is 1
    let own = 1000.0 * scx_num::math::EFF_ZERO * (1.0 + 1.0);
    let stated = 1e-8 * (1.0 + 1.0);
    let takes = |s: &NurbsSurface<3>, axis, at_own: bool| {
        let s = s.clone();
        if at_own {
            s.with_period(axis)
        } else {
            s.with_stated_period(axis)
        }
        .is_ok()
    };
    for (scale, at_own) in [(own, true), (stated, false)] {
        assert_eq!(scale - hair, scale);
        for rational in [false, true] {
            for (x, closed) in [
                ([hair, scale], false),
                ([scale, hair], false),
                ([0.0, scale * (1.0 - 1e-12)], true),
                ([scale * (1.0 - 1e-12), 0.0], true),
                ([0.0, scale * (1.0 + 1e-12)], false),
            ] {
                let s = net(x, rational);
                assert_eq!(takes(&s, ParamAxis::U, at_own), closed, "{x:?} {rational}");
                let s = s.swapped();
                assert_eq!(takes(&s, ParamAxis::V, at_own), closed, "{x:?} {rational}");
            }
        }
    }
}

/// The cylinder with its u knots scaled to `[a, b]` (`a + t (b - a)` for the circle's `t`).
fn cylinder_over(a: f64, b: f64) -> NurbsSurface<3> {
    let (rows, ws) = cylinder_rows(2.0);
    let knots: Vec<f64> = CIRCLE_U
        .iter()
        .map(|&t| match t {
            0.0 => a,
            1.0 => b,
            t => a + t * (b - a),
        })
        .collect();
    surface(
        kv(2, &knots),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        &rows,
        Some(&ws),
    )
}

/// Row `PF1840`: a net over a face's box starting a rounding below 0 (`[-1.1102230246251569e-14,
/// 31.41592653589792]`, the PF1827 wall) has no exact float length; its period is `fl(b - a)`,
/// within half an ulp of the true length.
#[test]
fn an_inexact_length_takes_the_rounded_period() {
    let (a, b) = (-1.1102230246251569e-14, 31.41592653589792);
    assert_ne!(scx_num::eft::two_sum(b, -a).1, 0.0);
    let p = cylinder_over(a, b).with_period(ParamAxis::U).unwrap();
    assert_eq!(p.period(ParamAxis::U), Some(b - a));
    assert_eq!(p.period(ParamAxis::U), Some(31.41592653589793));
}

/// Where the length is an exact difference the period is that length, as before row
/// `PF1840`.
#[test]
fn an_exact_length_takes_the_exact_period() {
    use scx_num::domain::ParamDomain;
    let (a, b) = (0.5, 1.5);
    assert_eq!(scx_num::eft::two_sum(b, -a), (1.0, 0.0));
    let p = cylinder_over(a, b).with_period(ParamAxis::U).unwrap();
    assert_eq!(p.period(ParamAxis::U), Some(1.0));
    assert_eq!(
        p.param_domain(ParamAxis::U),
        ParamDomain::periodic(1.0, 0.5).unwrap()
    );
}

/// A surface of three rows along u (degree 1, knots `0 0 1 2 2`, one interior knot at 1) and
/// `cols` columns along v (`v_degree` on `v_knots`): row `i` of column `k` is `(i x_k, y_k,
/// z_k)` with `x_k = 0` for a pole column (all three rows at one point) and `1` otherwise.
/// An iso line along u at a v is a blend of the columns, a pole where it blends poles only.
fn poled(v_degree: usize, v_knots: &[f64], cols: &[(bool, f64, f64)]) -> NurbsSurface<3> {
    let rows: Vec<Vec<P>> = (0..3)
        .map(|i| {
            cols.iter()
                .map(|&(pole, y, z)| [if pole { 0.0 } else { f64::from(i) }, y, z])
                .collect()
        })
        .collect();
    surface(
        kv(1, &[0.0, 0.0, 1.0, 2.0, 2.0]),
        kv(v_degree, v_knots),
        &rows,
        None,
    )
}

/// The quadratic `0 0 0 1 1 2 2 2` in v: its value at `1` is the third column's, at `0` the
/// first's, at `2` the fifth's, at `0.5` the blend `1/4, 1/2, 1/4` of the first three.
const DOUBLED: [f64; 8] = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];

/// The pin's `calculate_continuities` skips a degenerate iso line (one whose control box is
/// within `EFF_ZERO`). With no line read yet and the sample before it tried, a line halfway
/// back replaces it: the first column a pole (the line at `v = 0`) and the third one too (the
/// line at the doubled knot `v = 1` is the third column), so the first two samples are
/// poles and the line at `0.5`, a blend with the middle column, is read in their place; the
/// last sample is read as itself.
#[test]
fn a_pole_at_the_first_two_breakpoints_reads_the_line_halfway_back() {
    let s = poled(
        2,
        &DOUBLED,
        &[
            (true, 0.0, 0.0),
            (false, 1.0, 0.5),
            (true, 2.0, 0.0),
            (false, 3.0, -0.5),
            (false, 4.0, 0.0),
        ],
    );
    assert_eq!(join_lines(&s, ParamAxis::U), [0.5, 2.0]);
    // across the interior knot of u the line at 0.5 is read: straight, evenly spaced
    let k = knot_joins(&s, ParamAxis::U);
    assert_eq!(k.at, [(1.0, Some(Join::TOP))]);
    assert_eq!(k.min, Some(Join::TOP));
    // along v the samples are u's breakpoints 0, 1, 2: no pole among the lines along v
    assert_eq!(join_lines(&s, ParamAxis::V), [0.0, 1.0, 2.0]);
}

/// A pole at a sample after a line has been read is skipped without a retry: the line
/// halfway back is read only while nothing has been read yet.
#[test]
fn a_pole_at_a_middle_breakpoint_is_skipped_and_not_replaced() {
    let s = poled(
        1,
        &[0.0, 0.0, 1.0, 2.0, 2.0],
        &[(false, 0.0, 0.0), (true, 1.0, 1.0), (false, 2.0, 0.0)],
    );
    assert_eq!(join_lines(&s, ParamAxis::U), [0.0, 2.0]);
    // the last sample a pole: the same, the lines before it read
    let s = poled(
        1,
        &[0.0, 0.0, 1.0, 2.0, 2.0],
        &[(false, 0.0, 0.0), (false, 1.0, 1.0), (true, 2.0, 0.0)],
    );
    assert_eq!(join_lines(&s, ParamAxis::U), [0.0, 1.0]);
}

/// When the line halfway back is a pole too (the first three columns all poles, so the blend
/// at `0.5` is one) nothing is read at it; the next sample is then tried with the first
/// sample's line already behind it. Every column a pole: no line is read, and the joins are
/// unknown at the knot and at the minimum.
#[test]
fn poles_all_the_way_leave_no_line_to_read() {
    let cols = [
        (true, 0.0, 0.0),
        (true, 1.0, 0.0),
        (true, 2.0, 0.0),
        (false, 3.0, 0.0),
        (false, 4.0, 1.0),
    ];
    let s = poled(2, &DOUBLED, &cols);
    assert_eq!(join_lines(&s, ParamAxis::U), [2.0]);
    let all: Vec<_> = cols.iter().map(|&(_, y, z)| (true, y, z)).collect();
    let s = poled(2, &DOUBLED, &all);
    assert_eq!(join_lines(&s, ParamAxis::U), Vec::<f64>::new());
    let k = knot_joins(&s, ParamAxis::U);
    assert_eq!(k.at, [(1.0, None)]);
    assert_eq!(k.min, None);
}

/// Pin #33669 (`elevate_keeps_the_surface_when_knots_are_ulps_apart`): a bicubic whose
/// interior knots 0.5 and its third ulp above sit in both directions, raised by 1 to 3 in
/// either direction, is the same surface at a 41 x 41 grid from either side.
#[test]
fn a_raised_degree_keeps_the_surface_when_two_knots_are_ulps_apart() {
    use scx_nurbs::Approach;
    let a = 0.5_f64;
    let b = f64::from_bits(a.to_bits() + 3);
    let u = vec![0.0, 0.0, 0.0, 0.0, 0.3, a, b, 1.0, 1.0, 1.0, 1.0];
    let mut pts = Vec::new();
    for i in 0..7 {
        for j in 0..7 {
            let (x, y) = (f64::from(i), f64::from(j));
            pts.push([x, y, fmath::sin(x * 1.3 - y * 0.7)]);
        }
    }
    let kv = || KnotVector::new(3, u.clone()).unwrap();
    let s = NurbsSurface::new(kv(), kv(), Net::new(7, 7, pts).unwrap(), None).unwrap();
    for axis in [ParamAxis::U, ParamAxis::V] {
        for times in 1..=3 {
            let e = s.elevate(axis, times).unwrap();
            for i in 0..=40 {
                for j in 0..=40 {
                    let uv = [f64::from(i) / 40.0, f64::from(j) / 40.0];
                    for side in [Approach::Below, Approach::Above] {
                        let (p, q) = (
                            s.point(uv, [side; 2]).unwrap(),
                            e.point(uv, [side; 2]).unwrap(),
                        );
                        let d =
                            ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2))
                                .sqrt();
                        assert!(d < 1e-12, "{axis:?} x{times} at {uv:?}: {d}");
                    }
                }
            }
        }
    }
}

/// Row `PF6337` (t2 1256F): the bound of a net against its mirror image holds at every parameter.
/// Knots a rounding off each other's mirror, `-a` and `a + d` with `d` lost beside 1: read
/// backward, the poles agree with their images while the points at `u = 0` are `20 d / (2 a + d)`
/// apart, 1.9e-5. With `d = 0` the knots are exact mirrors and the image is the net itself.
#[test]
fn a_mirror_image_s_bound_holds_where_the_knots_only_round_to_a_mirror() {
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::X).unwrap();
    let a = 2.0_f64.powi(-37);
    let sheet = |d: f64| {
        let rows = [-20.0, -10.0, 10.0, 20.0].map(|x| vec![[x, 0.0, 0.0], [x, 5.0, 0.0]]);
        let u = kv(1, &[-1.0, -1.0, -a, a + d, 1.0, 1.0]);
        surface(u, kv(1, &[0.0, 0.0, 1.0, 1.0]), &rows, None)
    };
    let d = 2.0_f64.powi(-56);
    assert!(
        a + d > a && 1.0 - (a + d) == 1.0 - a,
        "the rounding under test"
    );
    let apart = 20.0 * d / (2.0 * a + d);
    assert!(apart > 1.9e-5);
    let gap = sheet(d).image_gap(&mirror);
    assert!(gap.is_none_or(|g| g >= apart), "{gap:?} under {apart}");
    let even = sheet(0.0).image_gap(&mirror).unwrap();
    assert!(even < 1e-12, "{even}");
}

/// `s` over its domain moved by `by` along u: the same net, its u knots moved.
fn moved_u(s: &NurbsSurface<3>, by: f64) -> NurbsSurface<3> {
    let u: Vec<f64> = s.knots(ParamAxis::U).iter().map(|k| k + by).collect();
    let v = s.knot_vector(ParamAxis::V).clone();
    let u = KnotVector::new(s.degree(ParamAxis::U), u).unwrap();
    NurbsSurface::new(u, v, s.points().clone(), s.weights().cloned()).unwrap()
}

/// How far a joined net may lie from its pieces in these tests, mm.
const ONE: f64 = 1e-8;

/// A cylinder cut at two places, each piece's knots a rounding off the cut, is one closed net
/// again (row `PF9081`): each piece is the net over its own part, and the net closes.
#[test]
fn pieces_of_a_cylinder_run_on_into_the_cylinder() {
    let (u, whole) = (ParamAxis::U, cylinder(3.0));
    let (lo, hi) = whole.knot_vector(u).ends();
    let at = |t: f64| lo + t * (hi - lo);
    let (a, rest) = whole.split(u, at(0.2)).unwrap();
    let (b, c) = rest.split(u, at(0.7)).unwrap();
    let hair = 4.0 * f64::EPSILON;
    let (b, c) = (moved_u(&b, -hair), moved_u(&c, hair));
    let joined = a.run_on(&b, u, ONE).unwrap().run_on(&c, u, ONE).unwrap();
    assert!(joined.closes(u));
    // a rounding between two pieces does not add up along the ring: it ends where the last does
    assert_eq!(
        joined.knot_vector(u).ends(),
        (lo, c.knot_vector(u).ends().1)
    );
    for i in 0..=40 {
        for v in [0.0, 0.3, 1.0] {
            let t = at(f64::from(i) / 40.0);
            let at = |s: &NurbsSurface<3>| {
                Point3::from_array(s.point([t, v], [Approach::Above; 2]).unwrap())
            };
            let gap = at(&joined).distance(at(&whole));
            assert!(gap < 1e-13, "{t} {v}: {gap}");
        }
    }
    // a piece cut a little before the last one's end is the same net over what they share
    let (_, early) = whole.split(u, at(0.19)).unwrap();
    let over = a.run_on(&early, u, ONE).unwrap();
    assert_eq!(over.knot_vector(u).ends(), (lo, hi));
    assert!(over.closes(u));
    // and one of another net there is not
    let off = cylinder(3.0 + 1e-6).split(u, at(0.19)).unwrap().1;
    assert!(a.run_on(&off, u, ONE).is_none());
    // not round the other way, and not over a piece left out
    assert!(b.run_on(&a, u, ONE).is_none());
    assert!(a.run_on(&c, u, ONE).is_none());
}

/// Two nets that share a line and make a crease along it, or stand a hair more than the closure's
/// scale apart, are not pieces of one.
#[test]
fn a_crease_or_a_step_is_not_run_over() {
    let knots = [0.0, 0.0, 1.0, 1.0];
    let u = ParamAxis::U;
    let flat = strip(&[(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)], &knots);
    let next = |z0: f64, z1: f64| {
        let s = strip(&[(1.0, 0.0, z0), (2.0, 0.0, z1)], &knots);
        moved_u(&s, 1.0)
    };
    assert!(flat.run_on(&next(0.0, 0.0), u, ONE).is_some());
    assert!(flat.run_on(&next(0.0, 0.01), u, ONE).is_none());
    assert!(flat.run_on(&next(1e-8, 1e-8), u, ONE).is_none());
}

/// Two overlapping nets with the same rows whose knots differ inside the overlap are 2/3 mm apart
/// there at one parameter, in one plane: not one net. The same surface written on another knot
/// there is.
#[test]
fn an_overlap_with_other_inner_knots_is_another_net() {
    let u = ParamAxis::U;
    let on = |knots: &[f64], x: [f64; 4]| strip(&x.map(|x| (x, 0.0, 0.0)), knots);
    let a = on(&[0.0, 0.0, 1.0, 1.25, 2.0, 2.0], [0.0, 1.0, 2.0, 3.0]);
    let b = on(&[1.0, 1.0, 1.75, 2.0, 3.0, 3.0], [1.0, 2.0, 3.0, 4.0]);
    let x = |s: &NurbsSurface<3>, u: f64| s.point([u, 0.5], [Approach::Above; 2]).unwrap()[0];
    assert!((x(&a, 1.5) - x(&b, 1.5) - 2.0 / 3.0).abs() < 1e-12);
    assert!(a.run_on(&b, u, ONE).is_none());
    let same = on(&[1.0, 1.0, 1.25, 2.0, 3.0, 3.0], [1.0, 2.0, 3.0, 4.0]);
    let more = same.insert_knot(u, 1.6, 1).unwrap();
    for next in [&same, &more] {
        let joined = a.run_on(next, u, ONE).unwrap();
        for (t, want) in [(0.5, x(&a, 0.5)), (1.5, x(&a, 1.5)), (2.5, x(next, 2.5))] {
            assert!((x(&joined, t) - want).abs() < 1e-12, "{t}");
        }
    }
}

/// What two pieces may be apart by is a length: far out, where the closure's scale is over a
/// millimetre, a step of a tenth is not run over, and nor is a gap in the parameters that is a
/// rounding of them and a tenth on the surface.
#[test]
fn a_step_within_the_rounding_scale_is_not_run_over_far_out() {
    let u = ParamAxis::U;
    let far = f64::from(1_u32 << 30);
    let part = |knots: [f64; 2], x: [f64; 2], z: f64| {
        let [a, b] = knots;
        strip(&x.map(|x| (x, 0.0, z)), &[a, a, b, b])
    };
    let flat = part([0.0, 1.0], [far, far + 1.0], 0.0);
    let next = |z| part([1.0, 2.0], [far + 1.0, far + 2.0], z);
    // (the bound has the rounding of numbers as large in it)
    assert!(flat.run_on(&next(0.0), u, 1e-4).is_some());
    assert!(flat.run_on(&next(0.1), u, 1e-4).is_none());
    // a unit of the parameter is 1e8 mm: 1e-9 of it is a tenth of one
    let long = |from: f64| part([from, 2.0], [1e8, 2e8], 0.0);
    let first = part([0.0, 1.0], [0.0, 1e8], 0.0);
    assert!(first.run_on(&long(1.0), u, 1e-4).is_some());
    assert!(first.run_on(&long(1.0 + 1e-9), u, 1e-4).is_none());
}

/// Weights too small to compare show nothing: two rational nets over one overlap whose ratios both
/// come out zero are not one for it.
#[test]
fn weights_that_vanish_in_a_ratio_show_no_common_scale() {
    let u = ParamAxis::U;
    let net = |knots: &[f64], x: [f64; 3], w: [f64; 3]| {
        let rows: Vec<Vec<P>> = x
            .iter()
            .map(|&x| vec![[x, 0.0, 0.0], [x, 1.0, 0.0]])
            .collect();
        let w: Vec<Vec<f64>> = w.iter().map(|&w| vec![w, w]).collect();
        surface(kv(1, knots), kv(1, &[0.0, 0.0, 1.0, 1.0]), &rows, Some(&w))
    };
    let a = net(
        &[0.0, 0.0, 1.0, 2.0, 2.0],
        [0.0, 1.0, 2.0],
        [1e-200, 1e-200, 1e-200],
    );
    let b = net(
        &[1.0, 1.0, 2.0, 3.0, 3.0],
        [1.0, 2.0, 3.0],
        [1e200, 3e200, 3e200],
    );
    assert!(a.run_on(&b, u, ONE).is_none());
}

/// Two nets one of which says that it repeats: past its cut it is read on its next copy, so the
/// other is compared with that copy and not with its end piece run on.
#[test]
fn a_net_that_repeats_is_compared_past_its_cut_on_its_copy() {
    let u = ParamAxis::U;
    let open = cylinder(3.0);
    let round = open.clone().with_period(u).unwrap();
    let (lo, hi) = open.knot_vector(u).ends();
    let over = |a: f64, b: f64| scx_num::extent2d::Extent2d::from_bounds(a, 0.0, b, 1.0).unwrap();
    let inside = over(lo, hi);
    assert!(round.apart_repeating(&open, inside).unwrap() < 1e-11);
    let past = over(hi - 0.1, hi + 0.1);
    assert!(round.apart_repeating(&round, past).unwrap() < 1e-11);
    assert!(round.apart_repeating(&open, past).unwrap() > 1e-4);
    assert!(
        round
            .apart_repeating(&open, over(hi, hi + 3.0 * (hi - lo)))
            .is_none()
    );
}

/// The bound over the cut holds past the ends the other way too: the step at the cut, 1e-9 wide on
/// the net's own domain, is widened 20 times by the short end span run on over 1e-6.
#[test]
fn the_step_at_the_cut_is_bounded_past_the_other_ends() {
    let xy = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, 0.0]];
    let mut rows: Vec<Vec<P>> = (xy.iter())
        .map(|p| [0.0, 0.999_999_9, 1.0].map(|z| [p[0], p[1], z]).to_vec())
        .collect();
    rows[4][2] = [1e-9, 0.0, 1.0];
    let open = surface(
        kv(1, &[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]),
        kv(1, &[0.0, 0.0, 0.999_999_9, 1.0, 1.0]),
        &rows,
        None,
    );
    let u = ParamAxis::U;
    let round = open.with_period(u).unwrap();
    let long = round.repeated(u, -1..=1).unwrap().surface;
    let past = 1.000_001_9;
    let point = |s: &NurbsSurface<3>, at| s.point(at, [Approach::Above; 2]).unwrap();
    let apart = |a: &NurbsSurface<3>, b: &NurbsSurface<3>, at| {
        let (p, q) = (point(a, at), point(b, at));
        (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>().sqrt()
    };
    assert!(apart(&round, &long, [4.0, past]) > 1.98e-8);
    for (over, least) in [(1.0, 9.9e-10), (past, 1.98e-8)] {
        let along = scx_num::extent2d::Extent2d::from_bounds(3.9, 0.0, 4.1, over).unwrap();
        let across = scx_num::extent2d::Extent2d::from_bounds(0.0, 3.9, over, 4.1).unwrap();
        for bound in [
            round.apart_repeating(&long, along),
            long.apart_repeating(&round, along),
            (round.swapped()).apart_repeating(&long.swapped(), across),
            (long.swapped()).apart_repeating(&round.swapped(), across),
        ] {
            // (the step, and how far the two are apart)
            let bound = bound.unwrap();
            assert!(bound > least && bound < 2.1 * least, "{over} {bound:e}");
        }
    }
}

/// The box of all the poles holds the net past its open ends too, there wider than theirs, and is
/// theirs over the domain; with weights too, and `None` where they are too far apart for a bound.
#[test]
fn the_box_of_the_poles_holds_a_net_past_its_open_ends() {
    let rows: Vec<Vec<P>> = (0..5)
        .map(|i| {
            (0..3)
                .map(|j| [f64::from(i), f64::from(j), f64::from(i * j % 3)])
                .collect()
        })
        .collect();
    let w: Vec<Vec<f64>> = (0..5)
        .map(|i| (0..3).map(|j| 1.0 + 0.1 * f64::from((i + j) % 2)).collect())
        .collect();
    let u = || kv(3, &[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]);
    let v = || kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    for w in [None, Some(&w[..])] {
        let s = surface(u(), v(), &rows, w);
        let mut paid = 0;
        let poles = s.pole_box(|n| {
            paid += n;
            Ok::<_, ()>(())
        });
        let poles = poles.unwrap().unwrap();
        assert_eq!(paid, if w.is_some() { 45 } else { 15 });
        assert!(s.pole_box(|_| Err(())).is_err());
        let [lo, hi] = s.box_past(&poles, (0.0, 1.0), (0.0, 1.0)).unwrap();
        for (x, y) in [(lo, [0.0; 3]), (hi, [4.0, 2.0, 2.0])] {
            let x = [x.x, x.y, x.z];
            assert!((0..3).all(|k| (x[k] - y[k]).abs() < 1e-14), "{x:?}");
        }
        let (ru, rv) = ((-0.05, 1.05), (-0.1, 1.1));
        let [lo, hi] = (s.box_past(&poles, ru, rv).unwrap()).map(|p| [p.x, p.y, p.z]);
        for i in 0..=40 {
            for j in 0..=40 {
                let at = |(a, b): (f64, f64), i: i32| a + (b - a) * f64::from(i) / 40.0;
                let p = s
                    .point([at(ru, i), at(rv, j)], [Approach::Above; 2])
                    .unwrap();
                assert!((0..3).all(|k| lo[k] <= p[k] && p[k] <= hi[k]), "{p:?}");
            }
        }
        // The net does leave its poles' box there, so the wider one is needed.
        let far = s.point([1.05, 1.1], [Approach::Above; 2]).unwrap();
        assert!(far[0] > 4.0 && far[1] > 2.0, "{far:?}");
        assert_eq!(
            s.box_past(&poles, (0.0, 50.0), (0.0, 1.0)).is_some(),
            w.is_none()
        );
    }
}

/// PF11373: whether a closed net steps at its cut is known from the moment its period is, on a dense
/// net too, whose rows no later question reads: rows equal to the bit do not step, and one late point a
/// rounding off, or one late weight, does. A net made from it that keeps the period has its own answer.
#[test]
fn a_closed_net_knows_whether_it_steps_at_its_cut() {
    let many = 5_000_u32;
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
    let mut across = vec![0.0];
    across.extend((0..many).map(f64::from));
    across.push(f64::from(many - 1));
    let across = KnotVector::new(1, across).unwrap();
    let at = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
    let closed = |off: f64, weight: Option<f64>| {
        let points = at
            .iter()
            .flat_map(|&[x, y]| (0..many).map(move |j| [x, y, f64::from(j) / 1024.0]));
        let mut points: Vec<_> = points.collect();
        points.last_mut().unwrap()[1] += off;
        let n = points.len();
        let weights = weight.map(|last| {
            let mut w = vec![1.0; n];
            *w.last_mut().unwrap() = last;
            Net::new(5, many as usize, w).unwrap()
        });
        let points = Net::new(5, many as usize, points).unwrap();
        let net = NurbsSurface::new(u.clone(), across.clone(), points, weights).unwrap();
        assert!(!net.steps_at_cut(ParamAxis::U));
        net.with_period(ParamAxis::U).unwrap()
    };
    let one = 1.0_f64;
    for (net, steps) in [
        (closed(0.0, None), false),
        (closed(1e-13, None), true),
        (closed(0.0, Some(1.0)), false),
        (closed(0.0, Some(one.next_up())), true),
    ] {
        assert_eq!(net.steps_at_cut(ParamAxis::U), steps);
        assert!(!net.steps_at_cut(ParamAxis::V));
        assert_eq!(net.cut_gap(ParamAxis::U) != Some(0.0), steps);
        assert_eq!(net.clone().steps_at_cut(ParamAxis::U), steps);
        assert_eq!(net.reversed(ParamAxis::U).steps_at_cut(ParamAxis::U), steps);
        assert_eq!(net.reversed(ParamAxis::V).steps_at_cut(ParamAxis::U), steps);
        let swapped = net.swapped();
        assert_eq!(swapped.steps_at_cut(ParamAxis::V), steps);
        assert!(!swapped.steps_at_cut(ParamAxis::U));
        let finer = net.insert_knot(ParamAxis::U, 0.5, 1).unwrap();
        assert_eq!(finer.steps_at_cut(ParamAxis::U), steps);
        let open = net.clone().opened([true, false]);
        assert!(!open.steps_at_cut(ParamAxis::U));
    }
    // moved far off the gap is lost in the rounding, and the ends are one row there
    let far = closed(1e-13, None).less([0.0, 1e6, 0.0]).unwrap().0;
    assert_eq!(far.period(ParamAxis::U), Some(4.0));
    assert!(!far.steps_at_cut(ParamAxis::U));
}

/// An open band of degree one each way, its cut parted by `g` in y alone, `x` from the origin.
fn band_open_by(g: f64, x: f64, weight: Option<f64>) -> NurbsSurface<3> {
    let round = [
        [0.0, 0.0],
        [1.0, 0.0],
        [1.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [0.0, g],
    ];
    let points: Vec<[f64; 3]> = (round.iter())
        .flat_map(|p| [0.0, 1.0].map(|z| [p[0] + x, p[1], z]))
        .collect();
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let weights = weight.map(|w| {
        let mut all = vec![1.0; 12];
        all[10..].fill(w);
        Net::new(6, 2, all).unwrap()
    });
    NurbsSurface::new(u, v, Net::new(6, 2, points).unwrap(), weights).unwrap()
}

/// How `s` closes along u to rounding, no farther open than `most`, and the points read for it.
fn rounded(s: &NurbsSurface<3>, most: f64) -> (Option<f64>, usize) {
    let mut read = 0;
    let Ok(c) = closed_to_rounding(s, ParamAxis::U, most, |n| {
        read += n;
        Ok::<_, core::convert::Infallible>(())
    });
    (c.map(|c| c.length), read)
}

/// Row `PF12844`: an opening is no rounding for standing far from the origin. Rounding there is.
#[test]
fn an_open_band_is_open_wherever_it_stands() {
    for x in [0.0, 1e3, 1e5, 1e6] {
        for g in [1.1e-4, 2e-5, 1e-6] {
            assert_eq!(rounded(&band_open_by(g, x, None), 1e-6).0, None, "{g} {x}");
        }
        // two units in the last place of the largest coordinate
        let ulps = 2.0 * f64::EPSILON * (1.0 + x);
        assert_eq!(
            rounded(&band_open_by(ulps, x, None), 1e-6).0,
            Some(5.0),
            "{x}"
        );
        // but never by more than the caller's tolerance
        assert_eq!(rounded(&band_open_by(ulps, x, None), 0.25 * ulps).0, None);
    }
    let bits = |k: f64| Some(1.0 + k * f64::EPSILON);
    assert_eq!(
        rounded(&band_open_by(0.0, 0.0, bits(32.0)), 1e-6).0,
        Some(5.0)
    );
    assert_eq!(
        rounded(&band_open_by(0.0, 0.0, Some(1.0 + 1e-9)), 1e-6).0,
        None
    );
}

/// A net of 100,000 points: open, its first pair of points tells; open past that pair, its end rows
/// do; closed to rounding, every point is read once, and a refusal to pay ends it.
#[test]
fn an_open_net_is_not_walked_to_be_told_open() {
    let (rows, cols) = (1_000_usize, 100_usize);
    let net = |open: &dyn Fn(usize) -> f64, heavy: f64| {
        let mut points = Vec::with_capacity(rows * cols);
        for i in 0..rows {
            #[allow(clippy::cast_precision_loss)]
            let a = core::f64::consts::TAU * (i % (rows - 1)) as f64 / (rows - 1) as f64;
            for j in 0..cols {
                let by = if i == rows - 1 { open(j) } else { 0.0 };
                #[allow(clippy::cast_precision_loss)]
                points.push([fmath::cos(a) + by, fmath::sin(a), j as f64]);
            }
        }
        let mut weights = vec![1.0; rows * cols];
        weights[(rows - 1) * cols..].fill(heavy);
        let line = |n: usize| {
            #[allow(clippy::cast_precision_loss)]
            let inner = (0..n).map(|i| i as f64);
            #[allow(clippy::cast_precision_loss)]
            let end = (n - 1) as f64;
            KnotVector::new(1, [0.0].into_iter().chain(inner).chain([end]).collect()).unwrap()
        };
        let points = Net::new(rows, cols, points).unwrap();
        let weights = Net::new(rows, cols, weights).unwrap();
        NurbsSurface::new(line(rows), line(cols), points, Some(weights)).unwrap()
    };
    let bits = 1.0 + 4.0 * f64::EPSILON;
    assert_eq!(rounded(&net(&|_| 1e-3, bits), 1e-6), (None, 0));
    let past = |j: usize| if j == 0 { 0.0 } else { 1e-3 };
    let (l, read) = rounded(&net(&past, bits), 1e-6);
    assert!(l.is_none() && read <= 10 * cols, "{read}");
    let closed = net(&|_| 0.0, bits);
    let (l, read) = rounded(&closed, 1e-6);
    assert!(
        l.is_some() && read >= rows * cols && read <= rows * cols + 10 * cols,
        "{read}"
    );
    let mut left = 50_000_usize;
    let spent = closed_to_rounding(&closed, ParamAxis::U, 1e-6, |n| {
        left = left.checked_sub(n).ok_or("spent")?;
        Ok(())
    });
    assert_eq!(spent, Err("spent"));
}

/// Rows of 32,768 points whose first pair is one: whichever way they close, no more than a block is
/// read unasked, and an exactly closed net costs its rows alone.
#[test]
fn a_long_end_row_is_paid_for_in_blocks() {
    let cols = 32_768_usize;
    let round = [
        [0.0, 0.0],
        [1.0, 0.0],
        [1.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [0.0, 0.0],
    ];
    #[allow(clippy::cast_precision_loss)]
    let height = |j: usize| j as f64 / (cols - 1) as f64;
    let v: Vec<f64> = [0.0]
        .into_iter()
        .chain((0..cols).map(height))
        .chain([1.0])
        .collect();
    let net = |g: f64| {
        let points: Vec<[f64; 3]> = (round.iter().enumerate())
            .flat_map(|(i, p)| {
                (0..cols).map(move |j| {
                    let by = if i == 5 && j > 0 { g } else { 0.0 };
                    [p[0], p[1] + by, height(j)]
                })
            })
            .collect();
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0]).unwrap();
        let v = KnotVector::new(1, v.clone()).unwrap();
        let ones = Net::new(6, cols, vec![1.0; 6 * cols]).unwrap();
        NurbsSurface::new(u, v, Net::new(6, cols, points).unwrap(), Some(ones)).unwrap()
    };
    let all = 6 * cols;
    for (g, exact, least, most) in [
        (0.0, Some(true), cols, 2 * cols),
        (5e-7, None, all, all + 3 * cols),
        (2e-5, None, cols, 2 * cols),
    ] {
        let net = net(g);
        let (mut read, mut largest, mut asked) = (0, 0, 0);
        let Ok(got) = closed_to_rounding(&net, ParamAxis::U, 1e-6, |n| {
            (read, largest, asked) = (read + n, largest.max(n), asked + 1);
            Ok::<_, core::convert::Infallible>(())
        });
        assert_eq!(got.map(|c| c.exact), exact, "{g}");
        assert!((least..=most).contains(&read), "{g}: {read}");
        assert!(
            largest <= 1024 && asked >= cols / 64,
            "{g}: {largest} {asked}"
        );
        let spent = closed_to_rounding(&net, ParamAxis::U, 1e-6, |_| Err("spent"));
        assert_eq!(spent, Err("spent"), "{g}");
    }
}
