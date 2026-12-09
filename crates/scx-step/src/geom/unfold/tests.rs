// Written for solidcorex. Apache-2.0.
//! The pin's unfold tests (`topology_tests.rs`, #19471), on scx's curves and nets.

use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::net_turns_back;

use super::{curve, surface, unfold_line};

fn accuracy(mm: f64) -> Length {
    Length::from_mm(mm)
}

fn spline(knots: &[f64], points: &[[f64; 3]], weights: Option<&[f64]>) -> NurbsCurve<3> {
    let degree = knots.len() - points.len() - 1;
    NurbsCurve::new(
        KnotVector::new(degree, knots.to_vec()).unwrap(),
        points.to_vec(),
        weights.map(<[f64]>::to_vec),
    )
    .unwrap()
}

/// The farthest `a` and `b` lie apart over 201 even parameters of [0, 1].
fn moved_by(a: &NurbsCurve<3>, b: &NurbsCurve<3>) -> f64 {
    (0..=200)
        .map(|k| f64::from(k) / 200.0)
        .map(|t| {
            let (p, q) = (
                a.point(t, Approach::Below).unwrap(),
                b.point(t, Approach::Below).unwrap(),
            );
            Point3::from(p).distance(Point3::from(q))
        })
        .fold(0.0, f64::max)
}

const KNOTS: [f64; 9] = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];

/// A cubic along x whose third control point steps back `back` mm against the polygon's way
/// (and `off` along y), its ends at x = 0 and 10.
fn wiggle(back: f64, off: f64) -> [[f64; 3]; 5] {
    [
        [0.0, 0.0, 0.0],
        [4.0, 0.0, 0.0],
        [4.0 - back, off, 0.0],
        [7.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
    ]
}

/// The pin's `a_control_polygon_that_turns_back_within_the_tolerance_is_unfolded`: a step
/// back within the allowance has its inner point moved onto its neighbour, the curve moving by
/// at most the step with its ends kept, and nothing left that turns back; a step back longer
/// than the allowance, a polygon that does not turn back, and a step that turns less than the
/// check's 170 degrees are left as they are. A rational point keeps its weight.
#[test]
fn a_control_polygon_that_turns_back_within_the_accuracy_is_unfolded() {
    let tol = accuracy(1e-3);
    let near = spline(&KNOTS, &wiggle(5e-4, 0.0), None);
    let unfolded = curve(&near, tol)
        .unwrap()
        .expect("a step back within the accuracy");
    let p = unfolded.points();
    assert_eq!(p[2], [4.0, 0.0, 0.0], "onto its neighbour");
    assert_eq!((p[0], p[4]), ([0.0; 3], [10.0, 0.0, 0.0]), "the ends stay");
    assert_eq!(
        p.iter().zip(near.points()).filter(|(a, b)| a != b).count(),
        1
    );
    let by = moved_by(&near, &unfolded);
    assert!(by <= 5e-4 * (1.0 + 1e-12), "moved {by}");
    assert!(
        curve(&unfolded, tol).unwrap().is_none(),
        "nothing left to unfold"
    );

    let left = |back: f64, off: f64| curve(&spline(&KNOTS, &wiggle(back, off), None), tol).unwrap();
    assert!(left(2e-3, 0.0).is_none(), "farther back than the accuracy");
    assert!(left(-5e-4, 0.0).is_none(), "no step back");
    // 5e-4 back and 2e-4 aside turns about 158 degrees: under the check's 170.
    assert!(left(5e-4, 2e-4).is_none(), "turns less than 170 degrees");

    let weights = [1.0, 0.5, 2.0, 1.0, 1.0];
    let rational = spline(&KNOTS, &wiggle(5e-4, 0.0), Some(&weights));
    let unfolded = curve(&rational, tol)
        .unwrap()
        .expect("a rational step back");
    assert_eq!(unfolded.points()[2], [4.0, 0.0, 0.0]);
    assert_eq!(
        unfolded.weights(),
        Some(&weights[..]),
        "each point keeps its weight"
    );
}

/// The pin's `a_control_net_that_turns_back_within_the_tolerance_is_unfolded`: a row that
/// steps back within the allowance has that point moved onto its neighbour, the other row
/// kept, the surface moving by at most the step (the bound returned), and the net no longer
/// folds as the check reads it.
#[test]
fn a_control_net_that_turns_back_within_the_accuracy_is_unfolded() {
    let tol = accuracy(1e-3);
    let row = |y: f64, back: f64| {
        [
            [0.0, y, 0.0],
            [4.0, y, 0.0],
            [4.0 - back, y, 0.0],
            [7.0, y, 0.0],
            [10.0, y, 0.0],
        ]
    };
    let points: Vec<[f64; 3]> = row(0.0, 0.0).into_iter().chain(row(5.0, 5e-4)).collect();
    let net = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(3, KNOTS.to_vec()).unwrap(),
        Net::new(2, 5, points).unwrap(),
        None,
    )
    .unwrap();
    assert!(net_turns_back(&net), "the file's net folds");
    let (unfolded, bound) = surface(&net, tol).unwrap().expect("a row that steps back");
    assert_eq!(unfolded.points().get(1, 2), Some(&[4.0, 5.0, 0.0]));
    assert_eq!(
        unfolded.points().row(0),
        net.points().row(0),
        "the other row stays"
    );
    assert!(
        (bound.mm() - 5e-4).abs() <= 1e-15,
        "the step back: {bound:?}"
    );
    let mut by = 0.0_f64;
    for i in 0..=10 {
        for j in 0..=100 {
            let uv = [f64::from(i) / 10.0, f64::from(j) / 100.0];
            let side = [Approach::Below; 2];
            let (p, q) = (
                net.point(uv, side).unwrap(),
                unfolded.point(uv, side).unwrap(),
            );
            by = by.max(Point3::from(p).distance(Point3::from(q)));
        }
    }
    assert!(by <= 5e-4 * (1.0 + 1e-12), "moved {by}");
    assert!(!net_turns_back(&unfolded), "the check reads no fold");
    assert!(surface(&unfolded, tol).unwrap().is_none());
}

/// The pin's `a_run_back_to_a_polygons_last_point_is_moved_onto_it`: a run back that reaches
/// the last point keeps that end, and the run's points from the end of the last forward step
/// are moved onto it together, each within the allowance of where it was; nothing that turns
/// back is left. A run back farther than the allowance from its points' places is left so.
#[test]
fn a_run_back_to_a_polygons_last_point_is_moved_onto_it() {
    let tol = accuracy(1e-3);
    let bezier = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let points = [
        [0.0, 0.0, 0.0],
        [4.0, 0.0, 0.0],
        [3.9996, 0.0, 0.0],
        [3.9992, 0.0, 0.0],
    ];
    let given = spline(&bezier, &points, None);
    let unfolded = curve(&given, tol).unwrap().expect("a run back to the end");
    assert_eq!(
        unfolded.points(),
        &[
            [0.0, 0.0, 0.0],
            [3.9992, 0.0, 0.0],
            [3.9992, 0.0, 0.0],
            [3.9992, 0.0, 0.0]
        ]
    );
    assert!(
        curve(&unfolded, tol).unwrap().is_none(),
        "nothing left that turns back"
    );
    let quartic = [0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0];
    let far_points = [
        [0.0, 0.0, 0.0],
        [4.0, 0.0, 0.0],
        [3.9994, 0.0, 0.0],
        [3.9988, 0.0, 0.0],
        [3.9985, 0.0, 0.0],
    ];
    if let Some(c) = curve(&spline(&quartic, &far_points, None), tol).unwrap() {
        assert!(
            c.points()
                .iter()
                .zip(&far_points)
                .all(|(a, b)| (a[0] - b[0]).abs() <= 1e-3),
            "{:?}",
            c.points()
        );
    }
}

/// The pin's `a_control_point_moved_by_its_row_and_its_column_stays_within_the_tolerance`:
/// every move is bounded against the net as the file wrote it, so the centre point its row
/// moves to 3.9994 is not carried on by its column to 3.9988, 1.2 µm from its place.
#[test]
fn a_control_point_moved_by_its_row_and_its_column_stays_within_the_accuracy() {
    let tol = accuracy(1e-3);
    let points = vec![
        [0.0, -1.0, 0.0],
        [3.9988, 0.0, 0.0],
        [5.0, -1.0, 0.0],
        [0.0, 0.0, 0.0],
        [4.0, 0.0, 0.0],
        [3.9994, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [3.9989, 0.0, 0.0],
        [5.0, 1.0, 0.0],
    ];
    let bezier = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let net = NurbsSurface::new(
        bezier(),
        bezier(),
        Net::new(3, 3, points.clone()).unwrap(),
        None,
    )
    .unwrap();
    let (unfolded, bound) = surface(&net, tol)
        .unwrap()
        .expect("a row that steps back to its end");
    for (p, q) in unfolded.points().points().iter().zip(&points) {
        let d = Point3::from(*p).distance(Point3::from(*q));
        assert!(d <= 1e-3, "a point moved {d}: {:?}", unfolded.points());
    }
    assert!(bound.mm() <= 1e-3);
}

/// A cubic from x = 0 to 10 whose first control step runs `run` back along -x (and `aside`
/// along +y) before the polygon goes forward to `second`, 7 and 10.
fn run_out(run: f64, aside: f64, second: f64) -> [[f64; 3]; 5] {
    [
        [0.0, 0.0, 0.0],
        [-run, aside, 0.0],
        [second, 0.0, 0.0],
        [7.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
    ]
}

/// The pin's
/// `a_run_out_of_a_polygons_first_point_that_the_next_step_turns_back_past_is_turned_the_way_it_goes`:
/// the run out is mirrored through the first point, which stays; the curve keeps its speed at
/// its start, now the way it goes, moves by at most twice the run, and nothing that turns back
/// is left. A mirror farther than the allowance, a step back that carries the polygon past its
/// first point by no more than the run, and a polygon that does not turn back are left as they
/// are. A rational point keeps its weight.
#[test]
fn a_run_out_of_a_polygons_first_point_that_the_next_step_turns_back_past_is_turned_the_way_it_goes()
 {
    let tol = accuracy(1e-3);
    let near = spline(&KNOTS, &run_out(2e-4, 1e-9, 4.0), None);
    let unfolded = curve(&near, tol)
        .unwrap()
        .expect("a run out within the accuracy");
    let p = unfolded.points();
    assert_eq!(
        p[1],
        [2e-4, -1e-9, 0.0],
        "its mirror image through the first point"
    );
    assert_eq!((p[0], p[4]), ([0.0; 3], [10.0, 0.0, 0.0]), "the ends stay");
    let by = moved_by(&near, &unfolded);
    assert!(by <= 4e-4 * (1.0 + 1e-9), "moved {by}");
    let [_, d0] = near.derivs::<2>(0.0, Approach::Above).unwrap();
    let [_, d1] = unfolded.derivs::<2>(0.0, Approach::Above).unwrap();
    let speed = |d: [f64; 3]| Point3::from(d).distance(Point3::new(0.0, 0.0, 0.0));
    assert!(
        (speed(d0) - speed(d1)).abs() <= 1e-12 * speed(d0),
        "the same speed at the start"
    );
    assert!(
        d0[0] < 0.0 && d1[0] > 0.0,
        "now leaving the way the curve goes"
    );
    assert!(
        curve(&unfolded, tol).unwrap().is_none(),
        "nothing left that turns back"
    );

    let left = |run: f64, second: f64| {
        curve(&spline(&KNOTS, &run_out(run, 0.0, second), None), tol).unwrap()
    };
    assert!(
        left(6e-4, 4.0).is_none(),
        "its mirror image farther than the accuracy"
    );
    // 2e-4 out, then back to 1e-4 past the first point: no farther than the run.
    assert!(
        left(2e-4, 1e-4).is_none(),
        "not carried past the first point by more than the run"
    );
    assert!(left(-2e-4, 4.0).is_none(), "no step back");

    let weights = [1.0, 0.5, 2.0, 1.0, 1.0];
    let rational = spline(&KNOTS, &run_out(2e-4, 0.0, 4.0), Some(&weights));
    let unfolded = curve(&rational, tol).unwrap().expect("a rational run out");
    assert_eq!(unfolded.points()[1], [2e-4, 0.0, 0.0], "mirrored");
    assert_eq!(unfolded.weights(), Some(&weights[..]), "keeping its weight");
}

/// A line of a different length from its original is left as it is (the pin's guard).
#[test]
fn a_line_not_the_length_of_its_original_is_left_as_it_is() {
    let original = [Point3::new(0.0, 0.0, 0.0), Point3::new(4.0, 0.0, 0.0)];
    let mut line = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(4.0, 0.0, 0.0),
        Point3::new(3.9995, 0.0, 0.0),
        Point3::new(7.0, 0.0, 0.0),
    ];
    let was = line;
    unfold_line(&mut line, &original, 1e-3);
    assert_eq!(line, was);
}

/// A two-row bicubic net whose first row runs straight along y = 2 and whose second row is
/// `row`, on the pin's knots for its #25890 test.
fn net_with_row(row: &[[f64; 3]]) -> NurbsSurface<3> {
    let straight = (0..6).map(|i| [f64::from(i), 2.0, 0.0]);
    let points: Vec<[f64; 3]> = straight.chain(row.iter().copied()).collect();
    NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(2, 6, points).unwrap(),
        None,
    )
    .unwrap()
}

/// The pin's `an_equal_length_foldback_and_zigzag_in_control_net_are_unfolded` (#25890): an
/// out-and-back of equal steps, and a zigzag whose step back is longer than the step before
/// it, both within the allowance, are straightened on a bracket's chord; every point stays
/// within the allowance of the file's, the check reads no fold, and nothing is left to
/// unfold. An out-and-back farther than the allowance is left as it is.
#[test]
fn an_equal_length_foldback_and_a_zigzag_in_a_control_net_are_unfolded() {
    let tol = accuracy(1e-3);
    let check = |row: [[f64; 3]; 6]| {
        let net = net_with_row(&row);
        assert!(net_turns_back(&net), "the file's net folds: {row:?}");
        let (unfolded, bound) = surface(&net, tol)
            .unwrap()
            .expect("a fold within the accuracy");
        assert!(bound.mm() > 0.0 && bound.mm() <= 1e-3, "{bound:?}");
        for (p, q) in unfolded.points().row(1).unwrap().iter().zip(&row) {
            let d = Point3::from(*p).distance(Point3::from(*q));
            assert!(d <= 1e-3 + 1e-12, "a point moved {d}");
        }
        assert!(!net_turns_back(&unfolded), "the check reads no fold");
        assert!(surface(&unfolded, tol).unwrap().is_none(), "nothing left");
    };
    // Out and back by equal steps: x = 2 -> 2.0005 -> 2 -> 2.
    check([
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0005, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [5.0, 0.0, 0.0],
    ]);
    // A zigzag whose step back is longer than the step before it.
    check([
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0004, 0.0, 0.0],
        [1.9997, 0.0, 0.0],
        [2.0005, 0.0, 0.0],
        [5.0, 0.0, 0.0],
    ]);
    let far = net_with_row(&[
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.002, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [5.0, 0.0, 0.0],
    ]);
    assert!(
        surface(&far, tol).unwrap().is_none(),
        "farther than the accuracy"
    );
}

/// The pin's same test, its long case: a long polygon that zigzags farther than the allowance
/// everywhere comes back unchanged after the bounded search. (Its overflow case, a weight of
/// 8.988e307, is not portable: scx's curve refuses such a point when it is built, before any
/// unfolding, `NurbsError::PointNotFinite`.)
#[test]
fn a_long_unfixable_polygon_is_left() {
    let tol = accuracy(1e-3);
    let n = 2_000_u32;
    let long: Vec<[f64; 3]> = (0..n)
        .map(|i| [f64::from(i) - if i % 2 == 1 { 0.5 } else { 0.0 }, 0.0, 0.0])
        .collect();
    let mut long_knots = vec![0.0; 4];
    long_knots.extend((1..=n - 4).map(|i| f64::from(i) / f64::from(n - 3)));
    long_knots.extend([1.0; 4]);
    assert!(
        curve(&spline(&long_knots, &long, None), tol)
            .unwrap()
            .is_none()
    );
}

/// The bracket pass alone: an out-and-back of equal steps inside a line is moved onto the
/// chord of the narrowest bracket round it (here the run's two outer points, held at x = 2),
/// and a line with nothing that turns back is left as it is.
#[test]
fn an_out_and_back_of_equal_steps_is_moved_onto_its_brackets_chord() {
    let p = |x: f64| Point3::new(x, 0.0, 0.0);
    let original = [p(0.0), p(2.0), p(2.0005), p(2.0), p(2.0), p(5.0)];
    let mut line = original;
    unfold_line(&mut line, &original, 1e-3);
    assert_eq!(line, [p(0.0), p(2.0), p(2.0), p(2.0), p(2.0), p(5.0)]);
    let straight = [p(0.0), p(1.0), p(3.0), p(5.0)];
    let mut kept = straight;
    unfold_line(&mut kept, &straight, 1e-3);
    assert_eq!(kept, straight);
}
