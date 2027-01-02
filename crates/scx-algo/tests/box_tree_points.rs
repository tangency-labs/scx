// Written for solidcorex. Apache-2.0.
//! A box tree over points answers a "within `tol` of this point" query with every point at
//! distance `tol` or less, in ascending index order (the pin's spatial-index
//! `candidates_preserve_order_and_boundaries`, research 81 §20). The truth is the exact
//! distance on a line of points a whole unit apart: points `x` with `|x - p| <= tol` are
//! the integers in a closed interval, so a point at exactly `tol` is in the answer.

#![allow(clippy::pedantic, clippy::unwrap_used, clippy::indexing_slicing)]

use scx_algo::box_tree::{Bounds, BoxTree};
use scx_base::hash::Rng;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;

fn point_box(p: Point3) -> Extent3d {
    Extent3d::from_point(p).unwrap()
}

#[test]
fn a_point_query_holds_every_point_within_tol_in_index_order() {
    let points: Vec<Point3> = (0..1000)
        .map(|i| Point3::new(f64::from(i), 0.0, 0.0))
        .collect();
    let boxes: Vec<Extent3d> = points.iter().copied().map(point_box).collect();
    let tree = BoxTree::new(&boxes);
    for px in [500.0, 500.5] {
        let p = Point3::new(px, 0.0, 0.0);
        for tol in [0.0, 0.5, 1.0, 2.5] {
            let found = tree.overlapping(&point_box(p), tol);
            assert!(found.windows(2).all(|w| w[0] < w[1]), "{px} {tol}");
            // The integers x with |x - px| <= tol, exactly: every one is found, including
            // those at distance exactly tol.
            let exact: Vec<usize> = points
                .iter()
                .enumerate()
                .filter(|(_, q)| (q.x - px).abs() <= tol)
                .map(|(i, _)| i)
                .collect();
            for i in &exact {
                assert!(
                    found.contains(i),
                    "point {i} at tol {tol} from {px} missing"
                );
            }
            // The box test is by coordinate, so on this line it is the exact answer.
            assert_eq!(found, exact, "{px} {tol}");
        }
    }
    // A point at exactly `tol` is held; a hair past is not.
    let p = Point3::new(500.0, 0.0, 0.0);
    assert!(tree.overlapping(&point_box(p), 1.0).contains(&501));
    assert!(!tree.overlapping(&point_box(p), 1.0 - 1e-9).contains(&501));
}

/// An interval that may hold a NaN bound, which no extent does.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Span(f64, f64);

impl Bounds for Span {
    type Axis = ();
    const AXES: &'static [()] = &[()];
    fn lo(&self, (): ()) -> f64 {
        self.0
    }
    fn hi(&self, (): ()) -> f64 {
        self.1
    }
    fn union(&self, other: &Self) -> Self {
        Self(self.0.min(other.0), self.1.max(other.1))
    }
    fn are_disjoint(&self, other: &Self, tol: f64) -> bool {
        self.0 - other.1 > tol || other.0 - self.1 > tol
    }
}

/// An item that had a NaN bound at the build stays out of the tree: after a refit the queries
/// find it by its new box, and `bounds` is still the union of the boxes in the tree.
#[test]
fn an_item_that_had_a_nan_is_found_after_a_refit_and_is_not_in_the_bounds() {
    let nan = Span(f64::NAN, 1.0);
    let new = Span(10.0, 11.0);
    let mut tree = BoxTree::new(&[Span(0.0, 1.0), nan]);
    assert_eq!(tree.bounds(), Some(Span(0.0, 1.0)));
    assert!(tree.refit(1, new));
    assert_eq!(tree.overlapping(&new, 0.0), [1]);
    assert_eq!(tree.bounds(), Some(Span(0.0, 1.0)));

    let mut alone = BoxTree::new(&[nan]);
    assert!(alone.refit(0, new));
    assert_eq!(alone.overlapping(&new, 0.0), [0]);
    assert_eq!(alone.bounds(), None);
}

#[test]
fn intervals_no_farther_apart_than_tol_are_found() {
    let ivl = |a, b| Extent1d::new(a, b).unwrap();
    let tree = BoxTree::new(&[ivl(0.0, 1.0), ivl(1.5, 2.0), ivl(4.0, 5.0)]);
    // the first two are 0.5 apart, the last two 2
    assert_eq!(tree.self_pairs(0.0), []);
    assert_eq!(tree.self_pairs(0.25), []);
    assert_eq!(tree.self_pairs(0.5), [(0, 1)]);
    assert_eq!(tree.self_pairs(2.0), [(0, 1), (1, 2)]);
    assert_eq!(tree.overlapping(&ivl(0.0, 1.0), 1.0), [0, 1]);
    // an overlap of 0.5 is found, unless a tolerance below 0 asks for a deeper one
    assert_eq!(tree.overlapping(&ivl(0.5, 1.25), 0.25), [0, 1]);
    assert_eq!(tree.overlapping(&ivl(0.5, 1.25), 0.0), [0]);
    assert_eq!(tree.overlapping(&ivl(0.5, 1.25), -0.5), [0]);
    assert_eq!(tree.overlapping(&ivl(0.5, 1.25), -0.75), []);
}

/// An interval answers as a flat and a solid box do that differ on that one axis only, for a
/// tolerance of either sign, none, infinite or NaN. The other sides are longer than any finite
/// tolerance here, so that they never decide.
#[test]
fn intervals_read_the_tolerance_as_boxes_do() {
    let side = Extent1d::new(-100.0, 100.0).unwrap();
    let mut rng = Rng::new(7);
    let (mut apart, mut met) = (0, 0);
    for round in 0..200 {
        // in every other round the ends and tolerances are quarters, so that many are equal
        let mut at = |reach: f64| {
            let v = reach * rng.next_signed_unit();
            if round % 2 == 0 {
                (4.0 * v).round() / 4.0
            } else {
                v
            }
        };
        let ivls: Vec<Extent1d> = (0..24)
            .map(|_| {
                let a = at(10.0);
                Extent1d::spanning(a, a + at(2.0)).unwrap()
            })
            .collect();
        let flat: Vec<Extent2d> = ivls
            .iter()
            .map(|&x| Extent2d::from_intervals(x, side))
            .collect();
        let solid: Vec<Extent3d> = ivls
            .iter()
            .map(|&x| Extent3d::from_intervals(x, side, side))
            .collect();
        let trees = (
            BoxTree::new(&ivls),
            BoxTree::new(&flat),
            BoxTree::new(&solid),
        );
        let t = at(3.0);
        for tol in [t, -t, 0.0, f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            for i in 0..ivls.len() {
                for j in 0..ivls.len() {
                    let one = Bounds::are_disjoint(&ivls[i], &ivls[j], tol);
                    let two = Bounds::are_disjoint(&flat[i], &flat[j], tol);
                    let three = Bounds::are_disjoint(&solid[i], &solid[j], tol);
                    assert_eq!(
                        (one, one),
                        (two, three),
                        "{:?} {:?} {tol}",
                        ivls[i],
                        ivls[j]
                    );
                    if one { apart += 1 } else { met += 1 }
                }
                let found = trees.0.overlapping(&ivls[i], tol);
                assert_eq!(found, trees.1.overlapping(&flat[i], tol), "{tol}");
                assert_eq!(found, trees.2.overlapping(&solid[i], tol), "{tol}");
            }
            let pairs = trees.0.self_pairs(tol);
            assert_eq!(pairs, trees.1.self_pairs(tol), "{tol}");
            assert_eq!(pairs, trees.2.self_pairs(tol), "{tol}");
        }
    }
    assert!(apart > 100_000 && met > 100_000, "{apart} {met}");
}
