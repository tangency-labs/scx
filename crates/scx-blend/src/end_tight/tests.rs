// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

use super::*;

/// The surface of degree 1 along `u` and 2 along `v` through the rows `rows` (one per knot
/// step of `v`), each given at `u = 0` and `u = 1`.
fn sheet(v: Vec<f64>, rows: &[[Point3; 2]]) -> Surface {
    let net = [0, 1]
        .iter()
        .flat_map(|&i| rows.iter().map(move |r| r[i].to_array()))
        .collect();
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(2, v).unwrap();
    let net = Net::new(2, rows.len(), net).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
}

/// Whether `s` over its unit square is shown tighter near `p` than a ball of radius `radius`
/// on the side `S_u x S_v` points to, or else the other.
fn shown(s: &Surface, p: Point3, radius: f64, along: bool) -> bool {
    shown_within(s, (p, 1e-9), radius, along)
}

/// Whether `s` over its unit square is shown to hold a ball of radius `radius` near `p` on the
/// side `S_u x S_v` points to, or else the other.
fn held(s: &Surface, p: Point3, radius: f64, along: bool) -> bool {
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let mut budget = Budget::unlimited();
    no_tighter_near(s, whole, (p, 1e-9), (radius, along), &mut budget).unwrap()
}

/// [`shown`], the crossing's place within the given reach of the point.
fn shown_within(s: &Surface, near: (Point3, f64), radius: f64, along: bool) -> bool {
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let mut budget = Budget::unlimited();
    tighter_near(s, whole, near, (radius, along), &mut budget).unwrap()
}

/// `z = 0.4 y^2` for `y` from 0 to `w`, 65536 long, its parameters sheared by `h` along its
/// length: the surface is the same for every `h`, of curvature 0.8 at `y = 0`. The metric's
/// `E G - F^2` rounds away at `h = 65536`, and the closed form for the principal curvature
/// reads 1.167 there. No shear lets a ball of radius 1 be called too large, and none hides
/// that one of radius 1.5 is.
#[test]
fn a_shear_of_the_parameters_changes_nothing() {
    let s = 65536.0;
    let w = 1.8e-8 * s;
    for h in [0.0, s] {
        let row = |lean: f64, y: f64, z: f64| [0.0, s].map(|x| Point3::new(x + lean, y, z));
        let sheet = sheet(
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            &[
                row(0.0, 0.0, 0.0),
                row(0.5 * h, 0.5 * w, 0.0),
                row(h, w, 0.4 * w * w),
            ],
        );
        let p = Point3::new(0.5 * s, 0.0, 0.0);
        assert!(!shown(&sheet, p, 1.0, true), "h = {h}, radius 1");
        assert!(shown(&sheet, p, 1.5, true), "h = {h}, radius 1.5");
        assert!(!shown(&sheet, p, 1.5, false), "h = {h}, the other side");
        assert!(held(&sheet, p, 1.0, true), "h = {h}, radius 1 is held");
        assert!(!held(&sheet, p, 1.5, true), "h = {h}, radius 1.5 is not");
        assert!(
            held(&sheet, p, 1.5, false),
            "h = {h}, held on the other side"
        );
        // the plan's `f64` reading, turned to the ball's side
        let uv = Point2::new(0.5, 0.0);
        let k = crate::trace::curvature_toward(&sheet, uv, Vec3::new(0.0, 0.0, 1.0));
        assert!((k - 0.8).abs() < 1e-9, "h = {h}: {k}");
    }
}

/// A sheet whose curvature steps from 1.2 to 0.8 at the knot line `y = 1/2`: a crossing on
/// the line may be on either side of it, so a ball of radius 1 is not shown too large there,
/// though a foot on the tighter side reads so. Off the line each side answers for itself.
#[test]
fn a_crossing_on_a_knot_line_answers_for_both_sides() {
    let (sheet, at) = (stepped(), on_stepped);
    assert!(!shown(&sheet, at(0.5), 1.0, true), "on the line");
    assert!(shown(&sheet, at(0.4), 1.0, true), "the tighter side");
    assert!(!shown(&sheet, at(0.6), 1.0, true), "the flatter side");
    assert!(shown(&sheet, at(0.5), 1.5, true), "both sides tighter");
    assert!(!held(&sheet, at(0.5), 1.0, true), "nor held, on the line");
    assert!(held(&sheet, at(0.6), 1.0, true), "held on the flatter side");
    assert!(held(&sheet, at(0.5), 0.8, true), "both sides flatter");
}

/// The sheet of [`a_crossing_on_a_knot_line_answers_for_both_sides`].
fn stepped() -> Surface {
    let row = |y: f64, z: f64| [0.0, 1.0].map(|x| Point3::new(x, y, z));
    sheet(
        vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        &[
            row(0.0, 0.15),
            row(0.25, 0.0),
            row(0.75, 0.0),
            row(1.0, 0.1),
        ],
    )
}

/// The point of [`stepped`] at `y`, in the middle of its width.
fn on_stepped(y: f64) -> Point3 {
    let d = y - 0.5;
    Point3::new(0.5, y, if d < 0.0 { 0.6 } else { 0.4 } * d * d)
}

/// A crossing certified on the edge's curve still has the way from the curve to the face
/// across to go. The curvature of [`stepped`] steps between the two reaches: from 3/4 of the
/// accuracy short of the edge's curve and again as much on to the trim, the trim is on the
/// flatter side, where one accuracy alone sees the tighter side only.
#[test]
fn the_way_on_to_the_face_across_is_counted() {
    for accuracy in [1e-6, 1e-4] {
        let p = on_stepped(0.5 - 1.5 * accuracy);
        assert!(
            shown_within(&stepped(), (p, accuracy), 1.0, true),
            "one accuracy, {accuracy}: the tighter side alone"
        );
        let whole = whole_reach(0.0, accuracy, 0.0, accuracy);
        assert!(whole >= 2.0 * accuracy);
        assert!(
            !shown_within(&stepped(), (p, whole), 1.0, true),
            "both, {accuracy}: the flatter side too"
        );
    }
}

/// The crossing counts as past the End's plane only by more than the tolerance with the
/// crossing's bound, the vertex's and the tangent's all against it.
#[test]
fn a_crossing_is_past_the_plane_only_beyond_every_error() {
    let v = Point3::new(7.0, 3.0, -2.0);
    let (tol, p_within, v_within) = (1e-3, 2e-4, 3e-4);
    let edge = tol + p_within + v_within;
    let past = |by: f64, into: Vec3<Ivl>| {
        let p = v + Vec3::new(-by, 5.0, 0.0);
        before_plane((p, p_within), (v, v_within), into).is_some_and(|a| a.hi < -tol)
    };
    for long in [1.0, 40.0] {
        let into = lifted(Vec3::new(long, 0.0, 0.0));
        assert!(past(edge + 1e-9, into), "just past, length {long}");
        assert!(!past(edge - 1e-9, into), "just short, length {long}");
        assert!(!past(-edge, into), "before it, length {long}");
        // a tangent known to 1e-4 moves the plane by 5e-4 at 5 along it
        let e = 1e-4 * long;
        let loose = Vec3::new(Ivl::from(long), Ivl::new(-e, e), Ivl::from(0.0));
        assert!(!past(edge + 4.9e-4, loose), "within the tangent's error");
        assert!(past(edge + 5.1e-4, loose), "beyond it");
    }
}

/// The direction in which a curve leaves its end holds the first derivative there, wherever the
/// curve stands and whichever way it is stored (t2 1379D). The curve leaves its end upward and turns
/// down a little on. 2^30 mm along x the plain tangent took the second derivative, which points down.
/// Mirrored, it leaves downward, and that is shown at both places too.
#[test]
fn the_way_off_an_end_is_the_first_derivatives_wherever_the_curve_stands() {
    let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    for h in [0.0, scx_num::fmath::powi(2.0, 30)] {
        for up in [1.0, -1.0] {
            let poles = vec![
                [h, 0.0, 0.0],
                [h, 0.0003, 0.0003 * up],
                [h, 0.001, -0.001 * up],
            ];
            let back = poles.iter().rev().copied().collect();
            for (poles, start) in [(poles, true), (back, false)] {
                let c = Curve::Nurbs(Arc::new(
                    scx_nurbs::NurbsCurve::new(knots(), poles, None).unwrap(),
                ));
                let z = into(&c, whole, start).z;
                let what = format!("at {h}, up {up}, from its start {start}: {z:?}");
                assert!((z * Ivl::from(up)).lo > 0.0, "{what}");
                assert!(z.lo <= 0.0006 * up && 0.0006 * up <= z.hi, "{what}");
            }
        }
    }
}

/// Where the first derivative vanishes at the end, no side is shown.
#[test]
fn an_end_with_no_first_derivative_shows_no_side() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let poles = vec![[0.0; 3], [0.0; 3], [0.0, 0.0, 1.0]];
    let c = Curve::Nurbs(Arc::new(
        scx_nurbs::NurbsCurve::new(knots, poles, None).unwrap(),
    ));
    let z = into(&c, Extent1d::new(0.0, 1.0).unwrap(), true).z;
    assert!(z.lo <= 0.0 && 0.0 <= z.hi, "{z:?}");
}
