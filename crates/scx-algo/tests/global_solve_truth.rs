// Written for solidcorex. Apache-2.0.
//! The global solver's accumulator, culling tests and traversal (research 81 §41, TP-geom-b).
//! Expectations are closed forms (the perspective image of a point, the projected distance
//! `|N x V x N| = |N|^2 |V_perp|`, the nearest and farthest pair of boxes by the boxes
//! themselves) or invariants (the answer does not depend on the order candidates arrive in, a
//! solve visits every node of a tree it culls nothing from, once). No number is read from the
//! pin.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::disallowed_methods
)]

use std::sync::atomic::{AtomicU64, Ordering};

use scx_algo::error::{SolveError, SolveFailure};
use scx_algo::global_solve::{
    Accumulator, Branch, BranchSolver, Join, Keep, LOOKS_A_UNIT, Looks, Next, Operation,
    SolveOptions, may_contain, record_nodes, solve,
};
use scx_algo::solution::{
    Contact, Pairing, Prefer, Solution, SolutionKind, SolutionObject, SortKey, identical,
};
use scx_algo::split_tree::{NodeId, SplitTree};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

#[derive(Debug, Clone, Copy, PartialEq)]
struct Obj;

impl SolutionObject for Obj {
    fn parameter_count(&self) -> Option<usize> {
        Some(1)
    }
    fn parameter_interval(&self, axis: usize) -> Option<Extent1d> {
        (axis == 0).then(|| Extent1d::spanning(0.0, 1.0)).flatten()
    }
    fn tolerance(&self) -> f64 {
        1e-6
    }
}

type Sol = Solution<Obj>;

fn boxed(min: [f64; 3], max: [f64; 3]) -> Extent3d {
    Extent3d::spanning(
        Point3::new(min[0], min[1], min[2]),
        Point3::new(max[0], max[1], max[2]),
    )
    .unwrap()
}

const CONTACTS: [Contact; 4] = [
    Contact::Unclassified,
    Contact::Crossing,
    Contact::Touching,
    Contact::Undecided,
];

fn point(value: f64, p0: f64, contact: Contact) -> Sol {
    let mut s: Sol = Solution::point(value, [p0]).with_objects([Some(Obj)]);
    s.contact = contact;
    s
}

fn range(v0: f64, p0: f64, v1: f64, p1: f64, contact: Contact) -> Sol {
    let mut s: Sol = Solution::range((v0, [p0]), (v1, [p1])).with_objects([Some(Obj)]);
    s.contact = contact;
    s
}

fn absorbed(a: Contact, b: Contact) -> Contact {
    if a == Contact::Unclassified && b == Contact::Unclassified {
        Contact::Unclassified
    } else {
        Contact::Undecided
    }
}

/// An intersection point that lies inside a range and is tighter than the range's ends splits the
/// range there into two ranges that touch at the point; each carries the range's and the
/// point's contact combined as for a range that takes in another solution. The pieces cover the
/// original range exactly.
#[test]
fn an_intersection_point_inside_a_range_splits_it_in_two() {
    for rc in CONTACTS {
        for pc in CONTACTS {
            let mut acc = Accumulator::new(SolveOptions::new(Operation::Intersect, 1e-6));
            acc.add_sorted(
                &range(1e-3, 0.0, 1e-3, 2.0, rc),
                SortKey::ByFirstParameter,
                Join::Overlapping,
            );
            acc.add_sorted(
                &point(1e-9, 1.0, pc),
                SortKey::ByFirstParameter,
                Join::Overlapping,
            );
            let s = acc.solutions();
            assert_eq!(s.len(), 2, "{rc:?} {pc:?}");
            assert!(s.iter().all(|x| x.kind() == SolutionKind::Range));
            assert_eq!((s[0].start().param(0), s[0].end().param(0)), (0.0, 1.0));
            assert_eq!((s[1].start().param(0), s[1].end().param(0)), (1.0, 2.0));
            assert_eq!(s[0].contact, absorbed(rc, pc), "{rc:?} {pc:?}");
            assert_eq!(s[1].contact, absorbed(rc, pc), "{rc:?} {pc:?}");
        }
    }
}

/// A solution of two parameters, from `from` to `to`.
fn range2(v0: f64, from: [f64; 2], v1: f64, to: [f64; 2], contact: Contact) -> Sol {
    let mut s: Sol = Solution::range((v0, from), (v1, to)).with_objects([Some(Obj)]);
    s.contact = contact;
    s
}

/// A tight point inside a range splits it whichever of the two is added first and whichever
/// stands first in the list, below zero and above. The first parameters tie, so the second ones
/// decide the order: the point is first where the second parameter falls along the range. The two
/// parts are in that order too. A point that is not tight, a point at an end of the range, and
/// any other search leave one range.
#[test]
fn a_tight_point_splits_a_range_wherever_it_stands_in_the_list() {
    let (u, both) = (Contact::Unclassified, Contact::Undecided);
    let key = SortKey::ByAllParameters;
    let added = |op, pair: [Sol; 2]| {
        let mut acc = Accumulator::new(SolveOptions::new(op, 1e-6));
        for s in &pair {
            acc.add_sorted(s, key, Join::Overlapping);
        }
        acc.into_solutions()
    };
    for (from, to) in [(-2.0, -1.0), (2.0, 3.0)] {
        for (side, point_first) in [(1.0, true), (-1.0, false)] {
            let (start, mid, end) = ([from, side], [from + 1e-6, 0.0], [to, -side]);
            let whole = range2(1e-3, start, 1e-3, end, Contact::Crossing);
            let at = |value: f64, p: [f64; 2]| -> Sol {
                Solution::point(value, p).with_objects([Some(Obj)])
            };
            let to_point = range2(1e-3, start, 0.0, mid, both);
            let from_point = range2(0.0, mid, 1e-3, end, both);
            let parts = if point_first {
                [from_point, to_point]
            } else {
                [to_point, from_point]
            };
            let one = [range2(1e-3, start, 1e-3, end, both)];
            let (tight, slack) = (at(0.0, mid), at(0.2, mid));
            let ends = [at(1e-3, start), at(1e-3, end)];
            for swapped in [false, true] {
                let pair = |p: Sol| if swapped { [p, whole] } else { [whole, p] };
                let name = format!("from {from}, point first {point_first}, swapped {swapped}");
                assert_eq!(added(Operation::Intersect, pair(tight)), parts, "{name}");
                assert_eq!(added(Operation::Find, pair(tight)), one, "{name}");
                for p in [slack, ends[0], ends[1]] {
                    assert_eq!(added(Operation::Intersect, pair(p)), one, "{name}");
                }
            }
        }
    }
    // the same by the first parameter, for a range that runs down
    let down = [range(0.0, 1.0, 1e-3, 0.0, u), range(1e-3, 3.0, 0.0, 1.0, u)];
    for swapped in [false, true] {
        let mut pair = [range(1e-3, 3.0, 1e-3, 0.0, u), point(0.0, 1.0, u)];
        if swapped {
            pair.reverse();
        }
        assert_eq!(added(Operation::Intersect, pair), down, "{swapped}");
    }
}

/// A tight point a ten-thousandth of the way along a range splits it on both sides of zero, in both
/// orders of adding and for both joins, on a tolerance of 0. Its first parameter ties with the
/// range's start and its second is the lower one, so the point stands first.
#[test]
fn a_tight_point_near_a_falling_range_s_start_splits_it() {
    let u = Contact::Unclassified;
    for from in [-2.0, -0.5, 0.5] {
        let (start, mid, end) = ([from, 2.0], [from + 1e-6, 1.9999], [from + 0.01, 1.0]);
        let whole = range2(5e-6, start, 5e-6, end, u);
        let tight: Sol = Solution::point(1e-9, mid).with_objects([Some(Obj)]);
        let parts = [
            range2(1e-9, mid, 5e-6, end, u),
            range2(5e-6, start, 1e-9, mid, u),
        ];
        for join in [Join::Touching, Join::Overlapping] {
            for pair in [[whole, tight], [tight, whole]] {
                let mut acc = Accumulator::new(SolveOptions::new(Operation::Intersect, 0.0));
                for s in &pair {
                    acc.add_sorted(s, SortKey::ByAllParameters, join);
                }
                assert_eq!(
                    acc.solutions(),
                    parts,
                    "{from} {join:?} {:?}",
                    pair[0].kind()
                );
            }
        }
    }
}

/// By the first parameter, a point that starts within the tie's band of a range's start goes before
/// it, whichever of the two is added first. Their values differ, so they stay two solutions.
#[test]
fn a_point_ties_with_a_range_s_start_in_both_orders_of_adding() {
    let u = Contact::Unclassified;
    for from in [-2.0, -0.5, 0.5, 2.0] {
        let long = range(1e-6, from, 3e-6, from + 0.01, u);
        for off in [1.3e-12, -1.3e-12] {
            let at = point(0.5, from + off, u);
            for pair in [[long, at], [at, long]] {
                let mut acc = Accumulator::new(SolveOptions::new(Operation::Intersect, 0.0));
                for s in &pair {
                    acc.add_sorted(s, SortKey::ByFirstParameter, Join::Touching);
                }
                assert_eq!(
                    acc.solutions(),
                    [at, long],
                    "{from} {off} {:?}",
                    pair[0].kind()
                );
            }
        }
    }
}

/// Two parameters whose difference is at the edge of the tie's band, inside it by the scale of the
/// one and outside by the scale of the other, tie in both orders of adding: the point stands first,
/// by its second parameter or as a point. So it is for the first parameter, for the next one that
/// settles a tie, and on both sides of zero.
#[test]
fn the_band_of_a_tie_is_the_same_whichever_is_added_first() {
    use SortKey::{ByAllParameters, ByFirstParameter};
    let u = Contact::Unclassified;
    let lone = |p: [f64; 2]| -> Sol { Solution::point(1e-9, p).with_objects([Some(Obj)]) };
    let long = |s: [f64; 2], e: [f64; 2]| range2(5e-6, s, 5e-6, e, u);
    let off = 1.499_999_25e-6;
    let cases = [
        // (key, range, point, whether the point stands first)
        (
            ByAllParameters,
            long([-0.5, 2.0], [-0.49, 1.0]),
            lone([-0.499_998_500_000_75, 0.0]),
            true,
        ),
        (
            ByFirstParameter,
            long([0.0, 2.0], [0.01, 1.0]),
            lone([1e-12, 0.0]),
            true,
        ),
        // the second parameters tie as well, so the first that differs at all decides
        (
            ByAllParameters,
            long([0.0, -0.5], [0.01, -1.0]),
            lone([-1e-9, -0.5 + off]),
            true,
        ),
        (
            ByAllParameters,
            long([0.0, 0.5], [0.01, 1.0]),
            lone([1e-9, 0.5 - off]),
            false,
        ),
    ];
    for (k, (key, long, lone, point_first)) in cases.into_iter().enumerate() {
        for pair in [[long, lone], [lone, long]] {
            let mut acc = Accumulator::new(SolveOptions::new(Operation::Intersect, 0.0));
            for s in &pair {
                acc.add_sorted(s, key, Join::Touching);
            }
            let want = if point_first {
                [lone, long]
            } else {
                [long, lone]
            };
            assert_eq!(acc.solutions(), want, "{k} {:?}", pair[0].kind());
        }
    }
}

/// Two tight points in one range make three parts in every order of adding, also where both
/// points stand before the range: the part that the first point becomes holds the second.
#[test]
fn two_tight_points_split_a_range_in_three_in_every_order() {
    let u = Contact::Unclassified;
    let (p, q) = (point(1e-9, 1.0, u), point(2e-9, 2.0, u));
    let up = [
        range(1e-9, 1.0, 2e-9, 2.0, u),
        range(2e-9, 2.0, 1e-3, 3.0, u),
        range(1e-3, 0.0, 1e-9, 1.0, u),
    ];
    let down = [
        range(1e-9, 1.0, 1e-3, 0.0, u),
        range(2e-9, 2.0, 1e-9, 1.0, u),
        range(1e-3, 3.0, 2e-9, 2.0, u),
    ];
    let cases = [
        (SortKey::BySolutionValue, [0.0, 3.0], up),
        (SortKey::BySolutionValue, [3.0, 0.0], down),
        (SortKey::ByFirstParameter, [3.0, 0.0], down),
    ];
    for (key, [from, to], parts) in cases {
        let all = [p, q, range(1e-3, from, 1e-3, to, u)];
        for order in ORDERS {
            let mut acc = Accumulator::new(SolveOptions::new(Operation::Intersect, 1e-6));
            for i in order {
                acc.add_sorted(&all[i], key, Join::Overlapping);
            }
            assert_eq!(acc.solutions(), parts, "{key:?} {from} {order:?}");
        }
    }
}

/// Any other search takes a point inside a range into the range: one range, the original, its
/// contact combined with the point's.
#[test]
fn a_point_inside_a_range_is_absorbed_unless_the_search_is_an_intersection() {
    for rc in CONTACTS {
        for pc in CONTACTS {
            let mut acc = Accumulator::new(SolveOptions::new(Operation::Find, 1e-6));
            acc.add_sorted(
                &range(1e-3, 0.0, 1e-3, 2.0, rc),
                SortKey::ByFirstParameter,
                Join::Overlapping,
            );
            acc.add_sorted(
                &point(1e-9, 1.0, pc),
                SortKey::ByFirstParameter,
                Join::Overlapping,
            );
            let s = acc.solutions();
            assert_eq!(s.len(), 1);
            assert_eq!((s[0].start().param(0), s[0].end().param(0)), (0.0, 2.0));
            assert_eq!(s[0].contact, absorbed(rc, pc));
        }
    }
}

/// Points arrive in any order and are kept sorted by the first parameter; a range that arrives
/// over both takes them in.
#[test]
fn points_are_sorted_and_a_range_over_them_absorbs_them() {
    let mut acc = Accumulator::new(SolveOptions::new(Operation::Find, 1e-6));
    for p in [3.0, 1.0, 2.0] {
        acc.add_sorted(
            &point(0.0, p, Contact::Unclassified),
            SortKey::ByFirstParameter,
            Join::Overlapping,
        );
    }
    let firsts: Vec<f64> = acc.solutions().iter().map(|s| s.start().param(0)).collect();
    assert_eq!(firsts, [1.0, 2.0, 3.0]);
    // a point repeated is not added twice
    acc.add_sorted(
        &point(0.0, 2.0, Contact::Unclassified),
        SortKey::ByFirstParameter,
        Join::Overlapping,
    );
    assert_eq!(acc.solutions().len(), 3);
    // a range over the first two takes them in and leaves the third
    acc.add_sorted(
        &range(0.0, 0.5, 0.0, 2.5, Contact::Unclassified),
        SortKey::ByFirstParameter,
        Join::Overlapping,
    );
    let s = acc.solutions();
    assert_eq!(s.len(), 2);
    assert_eq!(s[0].kind(), SolutionKind::Range);
    assert_eq!((s[0].start().param(0), s[0].end().param(0)), (0.5, 2.5));
    assert_eq!(s[1].start().param(0), 3.0);
    // a range over the rest
    acc.add_sorted(
        &range(0.0, 0.0, 0.0, 9.0, Contact::Unclassified),
        SortKey::ByFirstParameter,
        Join::Overlapping,
    );
    assert_eq!(acc.solutions().len(), 1);
    assert_eq!(
        (
            acc.solutions()[0].start().param(0),
            acc.solutions()[0].end().param(0)
        ),
        (0.0, 9.0)
    );
}

/// Every order in which three things can be added.
const ORDERS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

/// Where the first parameters tie (equal, or within a millionth), the next one that differs
/// decides the order, whatever the sign of the parameters and the order added. The same lists
/// are sorted around `at` and around `-at`.
#[test]
fn parameters_below_minus_one_are_sorted_as_those_above() {
    // each list in its order, as steps from `at`
    let lists = [
        [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 2.0, 0.0]],
        [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 2.0]],
        [[2e-7, 0.0, 0.0], [0.0, 1.0, 0.0], [1e-7, 2.0, 0.0]],
        [[0.0, 2e-7, 0.0], [0.0, 0.0, 1.0], [0.0, 1e-7, 2.0]],
        [[0.0, 2.0, 0.0], [3.0, 1.0, 0.0], [8.0, 0.0, 0.0]],
    ];
    for at in [-10.0, -5.5, -2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0, 5.5, 10.0] {
        for key in [SortKey::ByAllParameters, SortKey::ByValueWithParameter] {
            for list in lists {
                let sorted: [Sol; 3] = list.map(|p| Solution::point(0.0, p.map(|x| at + x)));
                for order in ORDERS {
                    let mut acc = Accumulator::new(SolveOptions::new(Operation::Find, 1e-6));
                    for i in order {
                        acc.add_sorted(&sorted[i], key, Join::Overlapping);
                    }
                    assert_eq!(acc.solutions(), sorted, "{at} {key:?} {order:?}");
                }
            }
        }
    }
}

/// A point goes before a range with the same start, whatever the sign of the start and whichever
/// is added first. Their values differ, so the range does not take the point in.
#[test]
fn a_point_goes_before_a_range_with_its_start_below_minus_one_too() {
    for at in [-10.0, -2.0, -1.0, -0.5, 0.0, 1.0, 10.0] {
        let u = Contact::Unclassified;
        let sorted = [point(1.0, at, u), range(0.0, at, 0.0, at + 0.5, u)];
        for order in [[0, 1], [1, 0]] {
            let mut acc = Accumulator::new(SolveOptions::new(Operation::Find, 1e-6));
            for i in order {
                acc.add_sorted(&sorted[i], SortKey::ByFirstParameter, Join::Overlapping);
            }
            assert_eq!(acc.solutions(), sorted, "{at} {order:?}");
        }
    }
}

/// `n` points at the parameters 0, 2, 4, ...
fn spaced_points(n: usize) -> Accumulator<Obj> {
    let mut acc = Accumulator::new(SolveOptions::new(Operation::Intersect, 0.0));
    for k in 0..n {
        let at = 2.0 * f64::from(u32::try_from(k).unwrap());
        acc.add_sorted(
            &point(0.0, at, Contact::Unclassified),
            SortKey::ByAllParameters,
            Join::Touching,
        );
    }
    assert_eq!(acc.solutions().len(), n);
    acc
}

/// A range over all the held points takes them all in, for any number of points
/// (`bug:ranges-stay-apart-from-a-hundred-on`).
#[test]
fn a_range_takes_in_every_point_that_it_covers_however_many_are_held() {
    for n in [1, 98, 99, 100, 250] {
        let mut acc = spaced_points(n);
        acc.add_sorted(
            &range(0.0, 0.0, 0.0, 900.0, Contact::Unclassified),
            SortKey::ByAllParameters,
            Join::Touching,
        );
        let s = acc.solutions();
        assert_eq!(s.len(), 1, "{n} points");
        assert_eq!((s[0].start().param(0), s[0].end().param(0)), (0.0, 900.0));
    }
}

/// Two ranges that touch become one, for any number of solutions beside them.
#[test]
fn ranges_that_touch_are_joined_however_many_solutions_are_held() {
    for n in [0, 97, 98, 99, 250] {
        let mut acc = spaced_points(n);
        for (from, to) in [(700.0, 701.0), (701.0, 702.0)] {
            acc.add_sorted(
                &range(0.0, from, 0.0, to, Contact::Unclassified),
                SortKey::ByAllParameters,
                Join::Touching,
            );
        }
        let s = acc.solutions();
        assert_eq!(s.len(), n + 1, "{n} points");
        assert_eq!((s[n].start().param(0), s[n].end().param(0)), (700.0, 702.0));
    }
}

/// A new point replaces a held one that the caller's test says is the same, and it lies in a held
/// range. The replacement joins nothing; the next insertion does.
#[test]
fn a_replaced_duplicate_that_lies_in_a_range_goes_into_it_at_the_next_insertion() {
    let mut acc: Accumulator<Obj> = Accumulator::new(SolveOptions::new(Operation::Find, 1e-6));
    let key = SortKey::ByFirstParameter;
    let near = |a: &Sol, b: &Sol| {
        let both_points = a.kind() == SolutionKind::Point && b.kind() == SolutionKind::Point;
        if both_points && (a.start().param(0) - b.start().param(0)).abs() <= 1.0 {
            Pairing::Identical(Prefer::First)
        } else {
            Pairing::DifferentParameters
        }
    };
    acc.add_sorted(
        &range(0.0, 10.0, 0.0, 12.0, Contact::Unclassified),
        key,
        Join::Touching,
    );
    for (at, held) in [(9.5, 2), (10.5, 2), (90.0, 2)] {
        let new = point(0.0, at, Contact::Unclassified);
        acc.add_sorted_by(&new, key, Join::Touching, near);
        assert_eq!(acc.solutions().len(), held, "after the point at {at}");
    }
    let s = acc.solutions();
    assert_eq!((s[0].start().param(0), s[0].end().param(0)), (10.0, 12.0));
    assert_eq!(s[1].start().param(0), 90.0);
}

/// The joins compare only the solutions that changed. The answer is that of an accumulator that
/// knows nothing about the held solutions, and thus compares all the pairs.
#[test]
fn joins_that_skip_the_compared_pairs_give_the_answer_of_all_pairs() {
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut draw = |n: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state % n
    };
    let mut longest = 0;
    for round in 0..60 {
        let op = [Operation::Intersect, Operation::Find][round % 2];
        let options = SolveOptions::new(op, 1e-6);
        let mut acc: Accumulator<Obj> = Accumulator::new(options);
        for _ in 0..200 {
            let mut number = |n: u64| f64::from(u32::try_from(draw(n)).unwrap());
            let (from, long, tight) = (number(400), number(3), number(2));
            let new = if number(3) == 0.0 {
                // a range that runs down stands after the points in it
                let mut ends = [from, from + long + 1.0];
                if number(2) == 0.0 {
                    ends.reverse();
                }
                range(1e-3, ends[0], 1e-3, ends[1], Contact::Unclassified)
            } else {
                point(1e-3 * tight, from + 0.5 * long, Contact::Unclassified)
            };
            let join = if number(20) == 0.0 {
                Join::Overlapping
            } else {
                Join::Touching
            };
            if number(10) == 0.0 {
                acc.push(new);
                continue;
            }
            let known = SolveOptions {
                incumbent_sq: Some(acc.best_sq()),
                ..options
            };
            let mut all = Accumulator::with_solutions(known, acc.solutions().to_vec());
            all.add_sorted(&new, SortKey::ByAllParameters, join);
            acc.add_sorted(&new, SortKey::ByAllParameters, join);
            assert_eq!(acc.solutions(), all.solutions(), "round {round}");
            longest = longest.max(acc.solutions().len());
        }
    }
    assert!(longest > 100, "{longest}");
}

/// A join of a solution that was compared before removes it, and the solutions after it move up:
/// the first one that was not compared is still compared. Here ranges of both directions make
/// one from 6 down to 3. The point 7 is not in it. It is tighter than the ends of the range from
/// 6 to 8, and splits it.
#[test]
fn a_point_still_splits_its_range_after_joins_before_it() {
    let u = Contact::Unclassified;
    let given = vec![
        range(1e-9, 5.0, 0.0, 4.0, u),
        range(0.0, 6.0, 1e-3, 4.0, u),
        range(1e-3, 6.0, 0.0, 8.0, u),
        point(1e-9, 7.0, u),
        range(1e-3, 5.0, 1e-9, 3.0, u),
    ];
    let options = SolveOptions::new(Operation::Intersect, 1e-6);
    let mut acc = Accumulator::with_solutions(options, given);
    acc.add_sorted(
        &range(1.0, 5.0, 1e-9, 6.0, u),
        SortKey::ByAllParameters,
        Join::Touching,
    );
    let ends: Vec<_> = acc
        .solutions()
        .iter()
        .map(|s| (s.start().param(0), s.end().param(0)))
        .collect();
    assert_eq!(ends, [(6.0, 3.0), (6.0, 7.0), (7.0, 8.0)]);
}

/// An object that counts how often two of its kind are compared, and sets a stop at a count.
#[derive(Clone, Copy)]
struct Counted<'a> {
    seen: &'a AtomicU64,
    stop_at: u64,
    stop: &'a Stop,
}

impl PartialEq for Counted<'_> {
    fn eq(&self, _: &Self) -> bool {
        if self.seen.fetch_add(1, Ordering::Relaxed) + 1 == self.stop_at {
            self.stop.set();
        }
        true
    }
}

impl SolutionObject for Counted<'_> {
    fn parameter_count(&self) -> Option<usize> {
        Some(1)
    }
    fn parameter_interval(&self, axis: usize) -> Option<Extent1d> {
        (axis == 0).then(|| Extent1d::spanning(0.0, 1.0)).flatten()
    }
    fn tolerance(&self) -> f64 {
        1e-6
    }
}

#[derive(Debug, PartialEq)]
enum Ended {
    Exhausted,
    Stopped,
}

impl From<Exhausted> for Ended {
    fn from(_: Exhausted) -> Self {
        Self::Exhausted
    }
}

impl From<Stopped> for Ended {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

/// `held` ranges apart from each other, then `added` one by one, paid from `budget`: what is held
/// at the end, and how the insertions ended.
fn paid<'a>(
    held: u32,
    added: &[(f64, f64, f64)],
    object: Counted<'a>,
    budget: &mut Budget,
) -> (Accumulator<Counted<'a>>, Result<(), Ended>) {
    let make = |&(value, from, to): &(f64, f64, f64)| {
        if from == to {
            Solution::point(value, [from]).with_objects([Some(object)])
        } else {
            Solution::range((value, [from]), (value, [to])).with_objects([Some(object)])
        }
    };
    let apart = |k: u32| make(&(1.0, 4.0 * f64::from(k), 4.0 * f64::from(k) + 1.0));
    let options = SolveOptions::new(Operation::Intersect, 1e-6);
    let mut acc = Accumulator::with_solutions(options, (0..held).map(apart).collect());
    let mut looks = Looks::new();
    let (key, join) = (SortKey::ByAllParameters, Join::Touching);
    for new in added.iter().map(make) {
        let before = Accumulator::with_solutions(options, acc.solutions().to_vec());
        let end = acc.add_sorted_paid(&new, key, join, &mut looks, budget, object.stop);
        if end.is_err() {
            return (acc, end);
        }
        // without a stop, the answer is that of the walk over all the pairs
        if object.stop_at == 0 {
            let mut all = before;
            all.add_sorted(&new, key, join);
            assert_eq!(all.solutions().len(), acc.solutions().len());
            assert!(all == acc, "after {}", new.start().param(0));
        }
    }
    (acc, Ok(()))
}

/// The paid insertion gives the answer of the walk over all the pairs, or an error: with too small
/// a grant, and with a stop that is set during a walk. Neither lets it run on. The three streams are
/// duplicates and then a new range, a point that splits a range and then one that lets the two parts
/// join again, and one more range beside a long list.
#[test]
fn a_paid_insertion_ends_soon_after_its_grant_or_a_stop() {
    const HELD: u32 = 1500;
    let new = (1.0, 9000.0, 9010.0);
    let mut repeats = vec![(1.0, 28.0, 29.0); 60];
    repeats.push(new);
    let tight = (1e-9, 9005.0, 9005.0);
    let split = vec![new, tight, (1.0, 9500.0, 9500.0)];
    for (added, ends) in [(repeats, 1501), (split, 1502), (vec![new], 1501)] {
        let (seen, clear) = (AtomicU64::new(0), Stop::new());
        let stops: [Stop; 4] = Default::default();
        let object = |stop_at, stop| Counted {
            seen: &seen,
            stop_at,
            stop,
        };
        let mut budget = Budget::unlimited();
        let (whole, end) = paid(HELD, &added, object(0, &clear), &mut budget);
        assert_eq!((end, whole.solutions().len()), (Ok(()), ends));
        // each of the pairs of the given list is looked at once
        let cost = budget.used();
        assert!(
            cost > u64::from(HELD * HELD / 2) / LOOKS_A_UNIT as u64,
            "{cost}"
        );

        for grant in [0, 1, cost / 2, cost - 1] {
            let mut budget = Budget::new(grant);
            let (_, end) = paid(HELD, &added, object(0, &clear), &mut budget);
            assert_eq!(end, Err(Ended::Exhausted), "{grant} of {cost}");
            // the charge that did not fit is the one block that was next
            assert!(budget.used() <= grant + 3, "{} of {grant}", budget.used());
        }
        let mut budget = Budget::new(cost);
        assert_eq!(paid(HELD, &added, object(0, &clear), &mut budget).1, Ok(()));

        seen.store(0, Ordering::Relaxed);
        let never = object(u64::MAX, &clear);
        assert_eq!(
            paid(HELD, &added, never, &mut Budget::unlimited()).1,
            Ok(())
        );
        let compared = seen.load(Ordering::Relaxed);
        let at = [1, compared / 3, compared / 2, compared - 5000];
        for (stop_at, stop) in at.into_iter().zip(&stops) {
            seen.store(0, Ordering::Relaxed);
            let mut budget = Budget::unlimited();
            let (mut left, end) = paid(HELD, &added, object(stop_at, stop), &mut budget);
            assert_eq!(end, Err(Ended::Stopped), "at {stop_at} of {compared}");
            let after = seen.load(Ordering::Relaxed) - stop_at;
            // a pair of ranges compares its objects three times at most
            assert!(after <= 3 * LOOKS_A_UNIT as u64, "{after} after the stop");
            // what is left knows nothing about its pairs, and the next insertion walks them all
            let mut all = Accumulator::with_solutions(*left.options(), left.solutions().to_vec());
            let far = Solution::point(1.0, [1e5]).with_objects([Some(object(0, &clear))]);
            for acc in [&mut left, &mut all] {
                acc.add_sorted(&far, SortKey::ByAllParameters, Join::Touching);
            }
            assert!(left == all);
        }
    }
}

/// A repeated answer costs the scan for duplicates and no more, now or at the next insertion: also
/// when each repeat is a little better than the held one and replaces it.
#[test]
fn repeated_answers_do_not_make_the_next_insertion_dear() {
    const HELD: u32 = 4096;
    for better in [0.0, 1e-9] {
        let options = SolveOptions::new(Operation::Intersect, 1e-6);
        let mut acc: Accumulator<Obj> = Accumulator::new(options);
        let (mut looks, mut budget, stop) = (Looks::new(), Budget::unlimited(), Stop::new());
        let mut add = |acc: &mut Accumulator<Obj>, value: f64, from: f64| {
            let new = range(value, from, value, from + 1.0, Contact::Unclassified);
            let before = budget.used();
            let (key, join) = (SortKey::ByAllParameters, Join::Touching);
            acc.add_sorted_paid::<Ended>(&new, key, join, &mut looks, &mut budget, &stop)
                .unwrap();
            budget.used() - before
        };
        for k in 0..HELD {
            add(&mut acc, 1.0, 4.0 * f64::from(k));
        }
        let scan = u64::from(HELD) / LOOKS_A_UNIT as u64;
        for k in 1..=200 {
            let cost = add(&mut acc, 1.0 - better * f64::from(k), 28.0);
            assert!(cost <= scan + 1, "repeat {k}: {cost}");
        }
        // the scan for duplicates, the search for the place, the rows and one row of pairs
        let cost = add(&mut acc, 1.0, 9e4);
        assert!(cost <= 5 * scan, "{cost}");
        assert_eq!(acc.solutions().len(), 4097);
    }
}

/// One insertion with a grant of its own: how it ended, and the units used.
fn granted(acc: &mut Accumulator<Obj>, new: &Sol, key: SortKey, grant: u64) -> (bool, u64) {
    let (mut looks, mut budget, stop) = (Looks::new(), Budget::new(grant), Stop::new());
    let join = Join::Touching;
    let end = acc.add_sorted_paid::<Ended>(new, key, join, &mut looks, &mut budget, &stop);
    assert!(matches!(end, Ok(()) | Err(Ended::Exhausted)), "{end:?}");
    (end.is_ok(), budget.used())
}

/// A join pays for the move of the solutions after the removed one before it changes anything.
#[test]
fn a_join_that_the_grant_does_not_cover_is_not_made() {
    let u = Contact::Unclassified;
    let mut given = vec![range(1.0, 0.0, 1.0, 1.0, u), range(1.0, 1.0, 1.0, 2.0, u)];
    given.extend((2..4096).map(|i| {
        let from = 4.0 * f64::from(i);
        range(1.0, from, 1.0, from + 1.0, u)
    }));
    let options = SolveOptions::new(Operation::Intersect, 1e-6);
    let new = range(1.0, 30000.0, 1.0, 30001.0, u);
    // two scans of the 4,096 fit in 8 units, and the move of 4,095 does not
    let mut acc = Accumulator::with_solutions(options, given.clone());
    assert!(!granted(&mut acc, &new, SortKey::ByAllParameters, 8).0);
    assert_eq!(acc.solutions().len(), 4097);
    assert_eq!(acc.solutions()[0], given[0]);
    assert_eq!(acc.solutions()[1], given[1]);
    // the next insertion makes the join
    let far = range(1.0, 40000.0, 1.0, 40001.0, u);
    acc.add_sorted(&far, SortKey::ByAllParameters, Join::Touching);
    assert_eq!(acc.solutions().len(), 4097);
    assert_eq!(acc.solutions()[0].end().param(0), 2.0);
}

/// A new index before many pending ones pays for their move; an index that is there pays nothing.
#[test]
fn a_better_duplicate_before_many_pending_ones_pays_for_their_move() {
    let u = Contact::Unclassified;
    let options = SolveOptions::new(Operation::Intersect, 1e-6);
    let mut acc = Accumulator::with_solutions(options, vec![range(1.0, 0.0, 1.0, 1.0, u)]);
    for i in 1..=4096 {
        let from = 4.0 * f64::from(i);
        acc.push(range(1.0, from, 1.0, from + 1.0, u));
    }
    let better = |by: f64| range(1.0 - by, 0.0, 1.0 - by, 1.0, u);
    let key = SortKey::ByAllParameters;
    let mut short = acc.clone();
    assert!(!granted(&mut short, &better(1e-9), key, 0).0);
    assert_eq!(short.solutions()[0].value(), 1.0);
    assert_eq!(granted(&mut acc, &better(1e-9), key, 4), (true, 4));
    assert_eq!(acc.solutions()[0].value(), 1.0 - 1e-9);
    assert_eq!(granted(&mut acc, &better(2e-9), key, 0), (true, 0));
    assert_eq!(acc.solutions()[0].value(), 1.0 - 2e-9);
}

/// A better answer that drops the held ones pays for each that it drops.
#[test]
fn a_better_answer_pays_for_the_ones_it_drops() {
    let u = Contact::Unclassified;
    let key = SortKey::ByValueWithParameter;
    let mut held: Accumulator<Obj> = Accumulator::new(SolveOptions::new(Operation::Minimize, 1e-6));
    for i in 1..=1024 {
        held.add_sorted(&point(1.0, f64::from(i), u), key, Join::Touching);
    }
    assert_eq!(held.solutions().len(), 1024);
    let best = point(0.0, 0.0, u);
    // the insertion and its walk are 4 units and a few looks, the dropped ones a fifth
    assert!(!granted(&mut held.clone(), &best, key, 4).0);
    assert_eq!(granted(&mut held, &best, key, 5), (true, 5));
    assert_eq!(held.solutions(), [best]);
}

/// Two accumulators with the same options, best value and solutions are equal, whatever their
/// joins have compared: a repeated answer changes nothing.
#[test]
fn a_repeated_answer_leaves_an_equal_accumulator() {
    let acc = spaced_points(3);
    let mut again = acc.clone();
    for _ in 0..5 {
        again.add_sorted(
            &point(0.0, 2.0, Contact::Unclassified),
            SortKey::ByAllParameters,
            Join::Touching,
        );
    }
    assert_eq!(acc, again);
    let options = *acc.options();
    assert_eq!(
        acc,
        Accumulator::with_solutions(options, acc.solutions().to_vec())
    );
    again.push(point(0.0, 9.0, Contact::Unclassified));
    assert_ne!(acc, again);
}

/// A maximising search that knows no answer starts at 0 and a minimising one at infinity; a
/// given incumbent is kept.
#[test]
fn the_best_so_far_starts_where_the_search_direction_says() {
    let new = |op| Accumulator::<Obj>::new(SolveOptions::new(op, 1e-6)).best_sq();
    assert_eq!(new(Operation::Maximize), 0.0);
    assert_eq!(new(Operation::ProjectedMaximize { normal: Vec3::Z }), 0.0);
    assert_eq!(new(Operation::Minimize), f64::INFINITY);
    assert_eq!(new(Operation::Find), f64::INFINITY);
    let mut o = SolveOptions::new(Operation::Maximize, 1e-6);
    o.incumbent_sq = Some(4.0);
    assert_eq!(Accumulator::<Obj>::new(o).best_sq(), 4.0);
}

/// A tree of two unit-wide leaves from `x0`, split under a root.
fn pair(x0: f64) -> SplitTree<usize> {
    let mut t = SplitTree::new();
    let a = t
        .leaf(boxed([x0, 0.0, 0.0], [x0 + 1.0, 1.0, 1.0]), 0)
        .unwrap();
    let b = t
        .leaf(boxed([x0 + 1.0, 0.0, 0.0], [x0 + 2.0, 1.0, 1.0]), 1)
        .unwrap();
    t.split(
        boxed([x0, 0.0, 0.0], [x0 + 2.0, 1.0, 1.0]),
        usize::MAX,
        [a, b],
    )
    .unwrap();
    t
}

/// Records every branch the solve reaches a local solve for, in order, and adds nothing.
struct Visits {
    order: Vec<[NodeId; 2]>,
}

impl BranchSolver<usize, Obj, 2> for Visits {
    type Error = ();
    fn local_solve(
        &mut self,
        branch: &Branch<'_, usize, 2>,
        found: &mut Accumulator<Obj>,
        _: &mut Budget,
    ) -> Result<Next, SolveError<()>> {
        self.order.push(*branch.ids());
        Ok(record_nodes(branch, found))
    }
}

fn run(op: Operation, a: &SplitTree<usize>, b: &SplitTree<usize>) -> Vec<[NodeId; 2]> {
    let mut hooks = Visits { order: Vec::new() };
    let found = solve(
        [a, b],
        Accumulator::new(SolveOptions::new(op, 1e-9)),
        &mut hooks,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    // nothing is culled, so every leaf pair is reached and recorded once
    assert_eq!(found.solutions().len(), 4);
    assert_eq!(hooks.order.len(), 4);
    hooks.order
}

/// A search for the largest distance reaches the farthest pair of leaves first; a search for the
/// smallest, the nearest pair; both visit each of the four pairs exactly once.
#[test]
fn a_search_visits_the_extreme_pair_of_leaves_first() {
    let (a, b) = (pair(0.0), pair(5.0));
    let boxes = |ids: &[NodeId; 2]| {
        [
            *a.get(ids[0]).unwrap().bbox(),
            *b.get(ids[1]).unwrap().bbox(),
        ]
    };
    let far = run(Operation::Maximize, &a, &b);
    let near = run(Operation::Minimize, &a, &b);
    for order in [&far, &near] {
        let mut seen: Vec<_> = order.iter().map(|i| (i[0].index(), i[1].index())).collect();
        seen.sort_unstable();
        seen.dedup();
        assert_eq!(seen.len(), 4);
    }
    let dist = |ids: &[NodeId; 2], f: fn(&Extent3d, &Extent3d) -> f64| {
        let [x, y] = boxes(ids);
        f(&x, &y)
    };
    let all: Vec<_> = far.clone();
    let max_all = all
        .iter()
        .map(|i| dist(i, Extent3d::max_distance_squared))
        .fold(f64::MIN, f64::max);
    assert_eq!(dist(&far[0], Extent3d::max_distance_squared), max_all);
    let min_all = all
        .iter()
        .map(|i| dist(i, Extent3d::min_distance_squared))
        .fold(f64::MAX, f64::min);
    assert_eq!(dist(&near[0], Extent3d::min_distance_squared), min_all);
    assert_ne!(far[0], near[0]);
}

/// A solve of an empty tree is invalid input, however many trees are given and wherever the empty
/// one is.
#[test]
fn a_tree_with_no_root_is_invalid_input() {
    let empty: SplitTree<usize> = SplitTree::new();
    let full = pair(0.0);
    for (a, b) in [(&empty, &full), (&full, &empty), (&empty, &empty)] {
        let r = solve(
            [a, b],
            Accumulator::new(SolveOptions::new(Operation::Find, 1e-9)),
            &mut Visits { order: Vec::new() },
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        let e = r.unwrap_err();
        assert!(matches!(e.error, SolveError::InvalidInput { .. }));
        assert!(e.found.solutions().is_empty());
    }
}

/// One node of a chain of nested splits, `depth` deep: a solve walks it without a bound on the
/// depth, reaches each leaf once, and charges one unit to the budget for every node.
#[test]
fn a_very_deep_tree_is_solved_without_a_depth_bound() {
    struct Leaves;
    impl BranchSolver<usize, Obj, 1> for Leaves {
        type Error = ();
        fn local_solve(
            &mut self,
            branch: &Branch<'_, usize, 1>,
            found: &mut Accumulator<Obj>,
            _: &mut Budget,
        ) -> Result<Next, SolveError<()>> {
            Ok(record_nodes(branch, found))
        }
    }
    let depth = 50_000_usize;
    let mut t = SplitTree::new();
    let mut below = t.leaf(boxed([0.0; 3], [1.0; 3]), 0).unwrap();
    for i in 1..=depth {
        let side = t.leaf(boxed([0.0; 3], [1.0; 3]), i).unwrap();
        below = t
            .split(boxed([0.0; 3], [1.0; 3]), usize::MAX, [below, side])
            .unwrap();
    }
    assert_eq!(t.root(), Some(below));
    assert_eq!(t.len(), 2 * depth + 1);
    let mut budget = Budget::unlimited();
    let found = solve(
        [&t],
        Accumulator::new(SolveOptions::new(Operation::Find, 1e-9)),
        &mut Leaves,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(found.solutions().len(), depth + 1);
    assert_eq!(budget.used(), u64::try_from(t.len()).unwrap());
    // every leaf is reached once
    let mut items: Vec<usize> = found
        .solutions()
        .iter()
        .map(|s| *t.get(s.tree_nodes()[0].unwrap()).unwrap().item())
        .collect();
    items.sort_unstable();
    assert!(items.iter().copied().eq(0..=depth));
}

/// A solve that failed leaves nothing behind in the call: the same inputs solved again give the
/// same answer as a first solve.
#[test]
fn a_failed_solve_leaves_no_state_to_restore() {
    let (a, b) = (pair(0.0), pair(5.0));
    let opts = SolveOptions::new(Operation::Find, 1e-9);
    let first = solve(
        [&a, &b],
        Accumulator::new(opts),
        &mut Visits { order: vec![] },
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let cut = solve(
        [&a, &b],
        Accumulator::new(opts),
        &mut Visits { order: vec![] },
        &mut Budget::new(1),
        &Stop::new(),
    )
    .unwrap_err();
    assert!(matches!(
        cut.error,
        SolveError::Failed {
            failure: SolveFailure::BranchesExhausted { .. },
            ..
        }
    ));
    let again = solve(
        [&a, &b],
        Accumulator::new(opts),
        &mut Visits { order: vec![] },
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(first, again);
    assert_eq!(opts.keep, Keep::All);
}

/// The perspective image of a point `(x, 0, z)` on the plane `z = 1` from an eye at the origin
/// is `(x / z, 0, 1)`. Two boxes whose images are apart cannot meet and are culled when they are
/// points (their image spheres have radius zero); boxes whose images overlap are never culled.
#[test]
fn perspective_culling_keeps_what_overlaps_and_drops_distinct_points() {
    let op = Operation::PerspectiveIntersect {
        plane_point: Point3::new(0.0, 0.0, 1.0),
        normal: UnitVec3::Z,
        eye: Point3::new(0.0, 0.0, 0.0),
    };
    let may = |a: [f64; 2], b: [f64; 2]| {
        let ba = boxed([a[0], 0.0, 2.0], [a[1], 0.0, 2.0]);
        let bb = boxed([b[0], 0.0, 2.0], [b[1], 0.0, 2.0]);
        may_contain(&op, &[ba, bb], 0.0, f64::INFINITY)
    };
    // soundness: images (the x extents halved, at z = 2) that overlap are kept
    let grid: Vec<[f64; 2]> = (0..8)
        .flat_map(|i| (i..8).map(move |j| [f64::from(i) * 0.5, f64::from(j) * 0.5]))
        .collect();
    for a in &grid {
        for b in &grid {
            let overlap = a[0] / 2.0 <= b[1] / 2.0 && b[0] / 2.0 <= a[1] / 2.0;
            if overlap {
                assert!(may(*a, *b), "{a:?} {b:?} overlap");
            }
        }
    }
    // two points with distinct images are culled both ways; the same point is kept
    let p = [1.75, 1.75];
    let far = [3.0, 3.0];
    assert!(!may(p, far));
    assert!(!may(far, p));
    assert!(may(p, p));
    // a point on the other box's extent is kept, whichever box is the point
    let whole = [0.0, 2.0];
    assert!(may(p, whole));
    assert!(may(whole, p));
}

/// The image of a sphere is an ellipse, and it can be larger than the images of the offsets of
/// the center in the plane. The corner `(1, 1, 2)` of the cube and the point `(0.5, 0.5, 1)` are
/// on one line through the eye, thus their images are the same point and the pair is kept. The
/// point `(1.5, 1.5, 1)` is outside the image of the cube, which ends at `(0.5, 0.5, 1)`.
#[test]
fn perspective_test_keeps_a_corner_on_the_line_of_a_point() {
    let op = Operation::PerspectiveIntersect {
        plane_point: Point3::new(0.0, 0.0, 1.0),
        normal: UnitVec3::Z,
        eye: Point3::new(0.0, 0.0, 0.0),
    };
    let cube = boxed([-1.0, -1.0, 2.0], [1.0, 1.0, 4.0]);
    let point = |x: f64| boxed([x, x, 1.0], [x, x, 1.0]);
    assert!(may_contain(&op, &[cube, point(0.5)], 0.0, f64::INFINITY));
    assert!(may_contain(&op, &[point(0.5), cube], 0.0, f64::INFINITY));
    assert!(!may_contain(&op, &[cube, point(1.5)], 0.0, f64::INFINITY));
    assert!(!may_contain(&op, &[point(1.5), cube], 0.0, f64::INFINITY));
}

/// Two corners `eye + k v` and `eye + l v` have the same image. All numbers are whole numbers
/// times a power of two, thus the corners are exact. A box at each corner, in each direction
/// and also through the plane of the eye, is kept with the tolerance 0. Small boxes are dropped
/// when one of them moves to the side by its depth: its image moves by the 16 units between the
/// eye and the plane, and the two images are smaller. Above 1e138 no pair is dropped.
#[test]
fn perspective_test_keeps_boxes_with_corners_on_one_line_through_the_eye() {
    let mut state = 7_u64;
    let mut whole = |low: i32, high: i32| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        let steps = u64::from(low.abs_diff(high)) + 1;
        f64::from(low) + f64::from(u32::try_from((state >> 33) % steps).unwrap())
    };
    for scale in [-400, 0, 40, 400, 480, 1000].map(|e| 2_f64.powi(e)) {
        let at = |p: [f64; 3], side: [f64; 3]| {
            let end = [p[0] + side[0], p[1] + side[1], p[2] + side[2]];
            boxed(
                std::array::from_fn(|i| p[i].min(end[i]) * scale),
                std::array::from_fn(|i| p[i].max(end[i]) * scale),
            )
        };
        for i in 0..2000 {
            let eye = [whole(-64, 64), whole(-64, 64), whole(-64, 64)];
            let v = [whole(-64, 64), whole(-64, 64), whole(16, 64)];
            let (k, l) = (whole(1, 8), whole(1, 8));
            let op = Operation::PerspectiveIntersect {
                plane_point: Point3::new(0.0, 0.0, (eye[2] + 16.0) * scale),
                normal: UnitVec3::Z,
                eye: Point3::new(eye[0] * scale, eye[1] * scale, eye[2] * scale),
            };
            let on_line = |k: f64| [eye[0] + k * v[0], eye[1] + k * v[1], eye[2] + k * v[2]];
            let (p, q) = (on_line(k), on_line(l));
            let mut sides =
                |most: i32| [whole(-most, most), whole(-most, most), whole(-most, most)];
            let pair = [at(p, sides(64)), at(q, sides(64))];
            assert!(
                may_contain(&op, &pair, 0.0, f64::INFINITY),
                "{scale:e} {i}: {op:?} {pair:?}"
            );
            if scale < 1e130 {
                let aside = [q[0] + l * v[2], q[1], q[2]];
                let inward = |s: [f64; 3]| [s[0], s[1], s[2].abs()];
                let pair = [at(p, inward(sides(1))), at(aside, inward(sides(1)))];
                assert!(
                    !may_contain(&op, &pair, 0.0, f64::INFINITY),
                    "{scale:e} {i}: {op:?} {pair:?}"
                );
            }
        }
    }
}

/// Points of one line through a far eye have the same image, and no box around them hides the
/// rounding: only the margin holds them. It follows the size of the eye, not that of the points.
#[test]
fn perspective_test_keeps_points_on_one_line_through_a_far_eye() {
    let normal = Vec3::new(2.0, 1.0, 2.0).normalized().unwrap();
    for far in [1.0, 1e3, 1e6, 1e9] {
        for i in 1..=200 {
            let v = [f64::from(i % 7), f64::from(i % 11), f64::from(i % 13 + 1)];
            let on_line = |k: f64| v.map(|x| k * x);
            let eye = on_line(-8.0 * far);
            let op = Operation::PerspectiveIntersect {
                plane_point: Point3::new(1.0, 2.0, 3.0),
                normal,
                eye: Point3::new(eye[0], eye[1], eye[2]),
            };
            let point = |k: f64| boxed(on_line(k), on_line(k));
            let pair = [point(1.0), point(f64::from(i % 5 + 2))];
            assert!(may_contain(&op, &pair, 0.0, f64::INFINITY), "{far:e} {i}");
        }
    }
}

/// A thin box beside the plane through the eye has an image at `1e12` times its size. The square
/// of that is above the doubles from the size 1e142, and a distance that is infinite is above
/// each radius. The box and its own corner are kept at each size.
#[test]
fn perspective_test_keeps_a_corner_of_a_thin_box_beside_the_eye_at_any_size() {
    for size in [1e-130, 1.0, 1e100, 1e137, 1e139, 1e145, 1e152, 1e300] {
        let op = Operation::PerspectiveIntersect {
            plane_point: Point3::new(0.0, 0.0, size),
            normal: UnitVec3::Z,
            eye: Point3::new(0.0, 0.0, 0.0),
        };
        for depth in [1e-13, 2e-13, 4e-13, 1e-12, 1e-10].map(|part| part * size) {
            let (low, high) = (0.7 * depth, 1.3 * depth);
            let thin = boxed([size, 0.0, low], [size, 0.0, high]);
            let corner = boxed([size, 0.0, low], [size, 0.0, low]);
            assert!(
                may_contain(&op, &[thin, corner], 0.0, f64::INFINITY),
                "{size:e} {depth:e}"
            );
            assert!(
                may_contain(&op, &[corner, thin], 0.0, f64::INFINITY),
                "{size:e} {depth:e}"
            );
        }
    }
}

/// The projected distance of `(x, 0, 7)` along `N = (0, 0, s)` is `|N x V x N| = s^2 x`; the
/// segment `x in [2, 4]` from the origin so has its least projected distance `2 s^2` and its
/// greatest `4 s^2`. A branch is kept when it may beat the incumbent by less than the tolerance
/// (which is in the units of the distance, not of space), and dropped when its best possible
/// value is worse. A normal that is zero or not finite decides nothing, and keeps the branch.
#[test]
fn projected_extremes_are_bounded_in_the_units_of_the_objective() {
    let origin = boxed([0.0; 3], [0.0; 3]);
    let segment = boxed([2.0, 0.0, 7.0], [4.0, 0.0, 7.0]);
    let may = |op: fn(Vec3) -> Operation, normal: Vec3, incumbent: f64, tol: f64| {
        may_contain(&op(normal), &[origin, segment], tol, incumbent * incumbent)
    };
    let min = |normal| Operation::ProjectedMinimize { normal };
    let max = |normal| Operation::ProjectedMaximize { normal };
    for s in [0.5, 1.0, 2.0, -2.0] {
        let normal = Vec3::Z * s;
        let q = s * s;
        // the least value is 2q: a branch can beat an incumbent above it, not one below
        assert!(may(min, normal, 2.5 * q, 0.0));
        assert!(!may(min, normal, 1.5 * q, 0.0));
        // the greatest value is 4q
        assert!(may(max, normal, 3.5 * q, 0.0));
        assert!(!may(max, normal, 4.5 * q, 0.0));
        // the tolerance is in the same units
        assert!(may(min, normal, 2.0 * q - 0.0625, 0.125));
        assert!(!may(min, normal, 2.0 * q - 0.25, 0.125));
        assert!(may(max, normal, 4.0 * q + 0.0625, 0.125));
        assert!(!may(max, normal, 4.0 * q + 0.25, 0.125));
    }
    for normal in [Vec3::ZERO, Vec3::new(f64::INFINITY, 0.0, 0.0)] {
        assert!(may(min, normal, 1.0, 0.0));
        assert!(may(max, normal, 1.0, 0.0));
    }
}

/// The three directed operations.
fn directed_operations(normal: Vec3, direction: Vec3) -> [Operation; 3] {
    [
        Operation::DirectedMinimize { normal, direction },
        Operation::SignedDirectedMinimize { normal, direction },
        Operation::DirectedMaximize { normal, direction },
    ]
}

/// Two cubes with a common corner have two points at the distance 0, so no directed test may
/// refuse them, at any size and with the tolerance 0. The line of the centres is across the
/// plane that the first test measures from, so the two spheres only touch there: the rounding
/// alone decides.
#[test]
fn directed_tests_keep_cubes_that_share_a_corner() {
    // the cross product of the two is along (1, 1, 1)
    let (normal, direction) = (Vec3::new(1.0, -1.0, 0.0), Vec3::new(1.0, 1.0, -2.0));
    for size in [1e-9, 1e-3, 1.0, 1e5, 1e6, 1e9, 1e12] {
        for (k, op) in directed_operations(normal, direction).iter().enumerate() {
            let mut refused = 0;
            for i in 1..=200 {
                let t = f64::from(i) * 0.37 / 74.0;
                let c = [0.31 * t * size, -0.17 * t * size, 0.23 * size];
                let (h, g) = (t * size, (1.0 - 0.7 * t) * size);
                let a = boxed(c.map(|x| x - h), c);
                let b = boxed(c, c.map(|x| x + g));
                refused += u32::from(!may_contain(op, &[a, b], 0.0, 0.0));
            }
            assert_eq!(refused, 0, "operation {k}, size {size:e}");
        }
    }
}

/// Two points `k d` apart along a whole direction `d`, seen along a whole normal across it: the
/// square of their distance is the whole number `k^2 |d|^2`. At the tolerance 0 no directed
/// test may refuse the pair at that best, and each refuses it at a best 1% better.
#[test]
fn directed_tests_keep_a_pair_at_the_best_distance() {
    let mut refused = [0; 4];
    for i in 1..=500_i32 {
        let whole = |x: i32| Vec3::new(f64::from(x), f64::from(x * 7 % 101 - 50), 3.0);
        let direction = whole(i % 89 - 44);
        let normal = direction.cross(whole(i % 97 + 50));
        let k = f64::from(i % 8 + 1);
        let at = |t: f64| {
            let p = Point3::new(f64::from(i * 1000), -77_777.0, f64::from(i * 31)) + direction * t;
            boxed([p.x, p.y, p.z], [p.x, p.y, p.z])
        };
        let (a, b) = (at(0.0), at(k));
        let square = k * k * direction.length_squared();
        let [min, signed, max] = directed_operations(normal, direction);
        for (r, (op, boxes, best, better)) in refused.iter_mut().zip([
            (min, [a, b], square, 0.99),
            (signed, [a, b], square, 0.99),
            (signed, [b, a], -square, 1.01),
            (max, [a, b], square, 1.01),
        ]) {
            *r += i32::from(!may_contain(&op, &boxes, 0.0, best));
            assert!(!may_contain(&op, &boxes, 0.0, best * better), "{op:?} {i}");
        }
    }
    assert_eq!(refused, [0; 4]);
}

/// The directed tests read the tolerance: a distance within it of the best is kept, and so is a
/// pair that misses the direction by less; farther ones are refused, also for small boxes.
#[test]
fn directed_tests_widen_by_the_tolerance() {
    let at = |x: f64, y: f64| boxed([x, y, 0.0], [x, y, 0.0]);
    let [min, signed, max] = directed_operations(Vec3::Z, Vec3::X);
    let may =
        |op: &Operation, x: f64, y: f64| may_contain(op, &[at(0.0, 0.0), at(x, y)], 1e-3, 1.0);
    for op in [min, signed] {
        assert!(may(&op, 1.0005, 0.0));
        assert!(!may(&op, 1.0015, 0.0));
    }
    assert!(may(&max, 0.9995, 0.0));
    assert!(!may(&max, 0.9985, 0.0));
    for op in [min, signed, max] {
        assert!(may(&op, 1.0, 0.0005));
        assert!(!may(&op, 1.0, 0.0015));
        // a miss of 1e-4, with no tolerance
        let small = [at(0.0, 0.0), at(0.0, 1e-4)];
        assert!(!may_contain(&op, &small, 0.0, 0.0));
    }
}

fn bits(b: [u64; 3]) -> Vec3 {
    let [x, y, z] = b.map(f64::from_bits);
    Vec3::new(x, y, z)
}

/// The box from two corners and the answer of `op` for it, all from bits: the least corner and
/// the greatest corner of each box, then the tolerance and the best squared value.
fn kept(op: &Operation, a: [[u64; 3]; 2], b: [[u64; 3]; 2], tol: u64, best_sq: u64) -> bool {
    let at = |c: [u64; 3]| Point3::ORIGIN + bits(c);
    let of = |c: [[u64; 3]; 2]| Extent3d::spanning(at(c[0]), at(c[1])).unwrap();
    let (tol, best_sq) = (f64::from_bits(tol), f64::from_bits(best_sq));
    may_contain(op, &[of(a), of(b)], tol, best_sq)
}

const NO_BEST: u64 = 0x7ff0000000000000;

/// Pairs that a search found: each has a point of each box at the tolerance or at the best, by
/// arithmetic with 106 bits. The start of the ray is far from the second box (1e3, 1e5, 1e7).
#[test]
fn rayfire_keeps_a_pair_at_the_limit_with_a_far_start() {
    // direction, first box, second box, tolerance, best
    let pairs = [
        (
            [0x3fe2094744046eff, 0x3fe18a1269bdefd4, 0xbfe3c67eca9478a1],
            [
                [0xc0813c850207c044, 0xc080c3223d2f12cc, 0x4082e9ad4d867ccb],
                [0xc081305320460c0c, 0xc080b6f05b6d5e94, 0x4082f5df2f483103],
            ],
            [
                [0xbfc8ca24bd07e85e, 0xbfd0b330e807b5e0, 0xbfd478b9baca61a7],
                [0x3fc17cadacdc7e06, 0x3fbc441b5d55968a, 0x3fd3e30ce0594fe7],
            ],
            0x3e136e8a38000000,
            NO_BEST,
        ),
        (
            [0xbfe786c8bcbd589e, 0xbfe58f5a891d9ab3, 0x3fb30d2ee49e58d9],
            [
                [0x4086faf7d310cb01, 0x40850a6f383d7360, 0xc0528d87fa58a60a],
                [0x408709397a571a62, 0x408518b0df83c2c1, 0xc0521b7ac0262b03],
            ],
            [
                [0xbfcbb2d21a00a848, 0xbfe98186968eb910, 0x3fcaafa1d27eb700],
                [0x3fc57cac0cc4f846, 0xbfdc798d44fb25e0, 0x3fcfaa303837371e],
            ],
            0x3e112e0be826d695,
            0x412e847ffffd4fae,
        ),
        (
            [0xbfe714878d031541, 0x3fc987cd38cc0ed6, 0xbfe539ffd7505a89],
            [
                [0x40f17ef7d46c7c02, 0xc0d35a7c1ebcfefc, 0x40f0173e0aba6160],
                [0x40f17ef95f1d64c7, 0xc0d35a75f3f95bea, 0x40f0173f956b4a25],
            ],
            [
                [0x3fb129ec1cbde01f, 0xbfb15efb2f34d022, 0xbfaea162a96e79fd],
                [0x3fb129ec1dd21fc0, 0xbfb15efb2ef89b72, 0xbfaea162a6f18681],
            ],
            0x3e14a4033c86da53,
            NO_BEST,
        ),
        (
            [0x3f89a7ef6b1a3a75, 0x3fe8a701bec669e3, 0x3fe46605e9f64f8c],
            [
                [0xc0936b804ce7b722, 0xc0f2ac7af790fd36, 0xc0eee71558a16ded],
                [0xc0936485074dc4f9, 0xc0f2ac5f0a7a956d, 0xc0eee6dd7e749e5c],
            ],
            [
                [0x3feca15a6e440c00, 0xbfd2f91a00d6e5c5, 0x3fe2c6915021056d],
                [0x3fedac48f02d3f02, 0x3ffb5164efb4b971, 0x4001f558ed47fea4],
            ],
            0x3e112e0be826d695,
            0x42025c5f912bb898,
        ),
        (
            [0x3fdda139a1d73c64, 0xbfec2baa7500a560, 0x3fba75436fdbafaa],
            [
                [0xc150dfb240977939, 0x41600af5356bff0f, 0xc12e229701e80418],
                [0xc150dfb21b1bac8d, 0x41600af54829e565, 0xc12e2295d6099eb5],
            ],
            [
                [0xbfefe6b6096af17a, 0x3fc4cd6b35fffecc, 0xbfe16839a056501a],
                [0xbfefe6b6096af16b, 0x3fc4cd6b35fffeeb, 0xbfe16839a056501a],
            ],
            0x3e355f5b2f54ea59,
            NO_BEST,
        ),
        (
            [0x3fe2c668598d3ebd, 0xbfe990568ad9d419, 0x3fc0f72d5937543d],
            [
                [0xc1560255c772512f, 0x415df7a242d1e0ef, 0xc133e3504a91b5ac],
                [0xc15602556ee7159d, 0x415df7a29b5d1c81, 0xc133e34ee864c763],
            ],
            [
                [0x3fdf6f9f35d6ff39, 0x3fd741a860ddd3f3, 0xbfe32e5271300000],
                [0x3fe4a8678e948065, 0x3fe25aae94111605, 0xbfe210a4af67392c],
            ],
            0x3e112e0be826d695,
            0x42d5fca62377debe,
        ),
    ];
    for (i, (direction, a, b, tol, best_sq)) in pairs.into_iter().enumerate() {
        let direction = bits(direction);
        let op = Operation::Rayfire { direction };
        assert!(kept(&op, a, b, tol, best_sq), "pair {i}");
    }
}

/// Boxes with a common corner that a search found, with the pivot far from them (1e3, 1e5, 1e7).
/// The corner is in the two boxes, at one distance from the axis.
#[test]
fn pivot_test_keeps_boxes_that_share_a_corner_with_a_far_pivot() {
    // axis, pivot, first box, second box, tolerance
    let pairs = [
        (
            [0x3fc0a1c4a7d5e992, 0xbfef989d98ea13e7, 0xbfb72da1711576c3],
            [0xc090f0aa93ccf012, 0x408a158160d27826, 0x4075b2851b028f0c],
            [
                [0xc001ac64ac5d910f, 0x3fca3e38f71709ac, 0x3f9f3d9746d7284e],
                [0x3fb29c8d83f4e1b6, 0x3fe1f8d099edf8a0, 0x3fe4a078ef13726a],
            ],
            [
                [0x3fb29c8d83f4e1b6, 0x3fe1f8d099edf8a0, 0xbfdc58ca665fbfdc],
                [0x3ffd4f8f31e34de5, 0x3feac4f88972a212, 0x3f9f3d9746d7284e],
            ],
            0x3d6c1a0000000000,
        ),
        (
            [0x3fdcd6d579adc625, 0xbfc770e0b83ae3ef, 0xbfebf5a0e9045c31],
            [0x40dc8a9f3d8b48d8, 0x40f6d4f7736cd9f4, 0xc0dd14a2bbaa5b79],
            [
                [0x3fdf1a5dc6ebb448, 0x3fdb1ac31d1d44d0, 0xbfe13b9aec3851d5],
                [0x3fe23a705761412f, 0x3feb17fb07575d97, 0xbfdf8cd8d7f3a232],
            ],
            [
                [0x3fd26b84793832ce, 0xbfe28743d248a26a, 0xbfdf8cd8d7f3a232],
                [0x3fdf1a5dc6ebb448, 0x3fdb1ac31d1d44d0, 0xbfd8a4a765c0e6a6],
            ],
            0x3dd93a8900000000,
        ),
        (
            [0x3fb6dff4884d615c, 0x3fb1b5d1e647dbf3, 0xbfefcb866a1e9bbd],
            [0x41627ce7d2fe0960, 0x41518a50b0b72f60, 0xc156f2959240f40e],
            [
                [0x3fd107771c699def, 0x3fd00cd61f75715f, 0x3fd3bfdd280d315b],
                [0x3fe48a449ecb310a, 0x3fdaf3157e0b9328, 0x3fd6abd997093048],
            ],
            [
                [0xbfd56363da699def, 0xbf95c19eb917e990, 0x3fce2a2bcf3cbed4],
                [0x3fd107771c699def, 0x3fd00cd61f75715f, 0x3fd3bfdd280d315b],
            ],
            0x3e4649d92dffffff,
        ),
    ];
    for (i, (axis, pivot, a, b, tol)) in pairs.into_iter().enumerate() {
        let pivot = Point3::ORIGIN + bits(pivot);
        let axis = bits(axis);
        let op = Operation::SignedPivotMinimize { axis, pivot };
        assert!(kept(&op, a, b, tol, NO_BEST), "pair {i}");
    }
}

/// The same for the test that turns the boxes into a plane around an axis: a common corner, and
/// a point of the axis far from the boxes.
#[test]
fn rotated_test_keeps_boxes_that_share_a_corner_with_a_far_point() {
    // axis, x axis, point, first box, second box, tolerance
    let pairs = [
        (
            [0x3fe03bcd98d99779, 0xbfd81e32462f3c24, 0xbfe8ccdb79265d60],
            [0x3fe5368b1053d3d7, 0x3fe7d94ba54dfe61, 0x3fb2503dba0eaf86],
            [0xc08ed727eed3c12a, 0xc08e2b901d83c77d, 0xc076397c05aa9e5d],
            [
                [0xbfdd360487abe633, 0x3fe2d65a1104705d, 0xbfdfbdbd674b59b4],
                [0x3fef2628ddfa1fe8, 0x4000a99aea1e0ce8, 0xbfdc38752cca37d4],
            ],
            [
                [0xc003c7669b04c2bb, 0xbff84990654f2630, 0xbfe25a3c8489da17],
                [0xbfdd360487abe633, 0x3fe2d65a1104705d, 0xbfdfbdbd674b59b4],
            ],
            0x3d71b88000000000,
        ),
        (
            [0x3fd8bb2c8556338e, 0xbfd958833d468f9b, 0x3feaa7b03e8583cb],
            [0xbfe75e49a495f6d7, 0xbfe5db5809b235b0, 0x3f8cbffaaf433490],
            [0x40f7d0068c07f6b2, 0x40f642ca4b5463ff, 0xc0f0899bc5dec6d2],
            [
                [0xc0009e7613cea1f5, 0xc000128b518ad4b1, 0xbfd8498eff473a88],
                [0x3fd38e3100510fa1, 0x3fdc8dbef16a833a, 0xbfb51d6129e02fb0],
            ],
            [
                [0x3fd38e3100510fa1, 0x3fdc8dbef16a833a, 0xbfe101a109b3a677],
                [0x3ff8654b64b6bc17, 0x3ffb3ca747489b80, 0xbfd8498eff473a88],
            ],
            0x3ddf1c69ffffffff,
        ),
        (
            [0x3fea7fafa9d7245e, 0xbfd5a56930f42e34, 0xbfdc9cee94a97c3d],
            [0xbfe1ca8d03a63463, 0xbfe32065f4086d66, 0xbfe27bd4787c7c93],
            [0x4162c0e31ce0b897, 0x4162a37c9b63562a, 0x4162b7dd5439598d],
            [
                [0xbfee18a990bd39ba, 0x3fe153325b5292c5, 0xbfaff2a8272b3e58],
                [0x3fc4942ac73c5270, 0x3ffe0560f5dfff26, 0x3ff3e0f111b959f2],
            ],
            [
                [0xc0007e3f0e9982c0, 0xbfea297b0c6bebff, 0xbff64071bd46a60d],
                [0xbfee18a990bd39ba, 0x3fe153325b5292c5, 0xbfaff2a8272b3e58],
            ],
            0x3e48c97773ffffff,
        ),
    ];
    for (i, (axis, x_axis, point, a, b, tol)) in pairs.into_iter().enumerate() {
        let op = Operation::RotatedProjectedIntersect {
            point: Point3::ORIGIN + bits(point),
            axis: bits(axis).normalized().unwrap(),
            x_axis: bits(x_axis).normalized().unwrap(),
        };
        assert!(kept(&op, a, b, tol, NO_BEST), "pair {i}");
    }
}

/// The pair of the same search for a directed test: a common corner, coordinates up to 18023.
#[test]
fn directed_minimum_keeps_large_boxes_that_share_a_corner() {
    let x = 2475.997369070776;
    let z = -44.6048106816753;
    let a = boxed(
        [-18023.02452163581, -2021.2287968685043, -17373.31034501551],
        [x, 16882.335928979326, z],
    );
    let b = boxed(
        [x, -16358.216953717156, z],
        [18023.024521608593, -2021.2287968685043, 13097.96642500795],
    );
    let op = Operation::DirectedMinimize {
        normal: Vec3::new(-0.37708131890268226, 0.3695864983821603, 0.8492440751328365),
        direction: Vec3::new(0.684065962489507, 0.7292925101813719, -0.013645275983209488),
    };
    assert!(may_contain(&op, &[a, b], 1e-9, f64::INFINITY));
}

/// Two cubes with a common corner, on the diagonal of the cubes, with the tolerance 0. The
/// spheres only touch, so the rounding alone decides, and it grows with the distance of the
/// pivot, of the point and of the boxes from the origin. Cubes that are apart are refused.
#[test]
fn sphere_tests_keep_cubes_that_share_a_corner_at_any_distance() {
    // across the diagonal (1, 1, 1) of the cubes
    let across = Vec3::new(1.0, -1.0, 0.0).normalized().unwrap();
    let diagonal = Vec3::new(1.0, 1.0, 1.0).normalized().unwrap();
    for far in [1.0, 1e3, 1e5, 1e7] {
        for i in 1..=200 {
            let t = f64::from(i) * 0.37 / 74.0;
            let away = Point3::new(-far * (0.3 + t), -far * (1.1 - 0.4 * t), -0.7 * far);
            let cubes = |c: Point3, gap: f64| {
                let (h, g) = (0.2 + t, 1.3 - t);
                let low = c - Vec3::new(h, h, h);
                let high = c + Vec3::new(gap, gap, gap);
                [
                    Extent3d::spanning(low, c).unwrap(),
                    Extent3d::spanning(high, high + Vec3::new(g, g, g)).unwrap(),
                ]
            };
            let near = Point3::new(0.31 * t, -0.17 * t, 0.23);
            for (op, c) in [
                (
                    Operation::SignedPivotMinimize {
                        axis: *across,
                        pivot: away,
                    },
                    near,
                ),
                (
                    Operation::RotatedProjectedIntersect {
                        point: away,
                        // the rotated test compares heights along the axis only
                        axis: diagonal,
                        x_axis: across,
                    },
                    near,
                ),
                (Operation::ProjectedIntersect { normal: across }, away),
                (Operation::ProjectedMinimize { normal: *across }, away),
                (
                    Operation::Signed3dDirectedMinimize { direction: *across },
                    away,
                ),
            ] {
                assert!(
                    may_contain(&op, &cubes(c, 0.0), 0.0, 0.0),
                    "{op:?} {far:e} {i}"
                );
                // the pivot is not on the diagonal: the distances differ by less than the gap
                assert!(
                    !may_contain(&op, &cubes(c, 1.0), 0.0, 0.0),
                    "{op:?} {far:e} {i}, apart"
                );
            }
        }
    }
}

/// A box of one rounding step whose middle rounds to its high corner: each sphere test keeps
/// it with its low corner, a point of the box.
#[test]
fn sphere_tests_keep_a_box_of_one_rounding_step_with_its_corner() {
    let e = f64::EPSILON;
    let whole = boxed([1.0 + e; 3], [1.0 + 2.0 * e; 3]);
    let corner = boxed([1.0 + e; 3], [1.0 + e; 3]);
    let across = Vec3::new(1.0, -1.0, 0.0).normalized().unwrap();
    for op in [
        Operation::ProjectedMinimize { normal: *across },
        Operation::ProjectedIntersect { normal: across },
        Operation::Signed3dDirectedMinimize { direction: *across },
        Operation::Rayfire { direction: *across },
        Operation::DirectedMinimize {
            normal: Vec3::Z,
            direction: *across,
        },
    ] {
        assert!(may_contain(&op, &[corner, whole], 0.0, 0.0), "{op:?}");
    }
}

/// Two boxes that share the origin are kept at each size: from about 1e154 the square of the
/// distance of their centres is infinite, and more than any radius. The same where only the point
/// on the axis is that far. Boxes that are apart are refused at an ordinary size.
#[test]
fn sphere_tests_keep_boxes_that_share_a_point_at_any_size() {
    let (z, x) = (UnitVec3::Z, UnitVec3::X);
    let turned = |point| Operation::RotatedProjectedIntersect {
        point,
        axis: z,
        x_axis: x,
    };
    let pivoted = |pivot| Operation::SignedPivotMinimize { axis: *z, pivot };
    let o = Point3::ORIGIN;
    let mut operations = vec![
        Operation::ProjectedIntersect { normal: z },
        turned(o),
        pivoted(o),
        Operation::Signed3dDirectedMinimize { direction: *z },
        Operation::Rayfire { direction: *x },
        Operation::ProjectedMinimize { normal: *z },
    ];
    operations.extend(directed_operations(Vec3::Y, *z));
    let line = |a: f64, b: f64| boxed([a, 0.0, 0.0], [b, 0.0, 0.0]);
    for op in &operations {
        for s in [1.0, 1e100, 1e149, 1e151, 2_f64.powi(512), 1e200, 1e300] {
            // no best yet
            let best = if op.maximizes() { 0.0 } else { f64::INFINITY };
            for pair in [[line(-s, 0.0), line(0.0, s)], [line(0.0, s), line(-s, 0.0)]] {
                // the ray starts at the lowest corner of the first box: only the first order meets
                if matches!(op, Operation::Rayfire { .. }) && pair[0].x_min() == 0.0 {
                    continue;
                }
                assert!(may_contain(op, &pair, 0.0, best), "{op:?} {s:e}");
            }
        }
    }
    for far in [1e151, 1e200, 1e300] {
        let away = Point3::new(far, far, 0.0);
        for op in [turned(away), pivoted(away)] {
            let pair = [line(-1.0, 0.0), line(0.0, 1.0)];
            assert!(may_contain(&op, &pair, 0.0, f64::INFINITY), "{op:?}");
        }
    }
    let apart = [line(-1.0, 0.0), line(1.0, 2.0)];
    let seen = Operation::ProjectedIntersect { normal: z };
    assert!(!may_contain(&seen, &apart, 0.0, f64::INFINITY));
}

/// A turn about the axis brings together two points that are as far along it and as far from it.
/// So the boxes from -1 to 0 and from 1 to 2 across the axis meet after half a turn, whichever
/// way the picture's x axis points, also where that is not square to the axis. Boxes apart along
/// the axis never meet.
#[test]
fn rotated_test_keeps_boxes_that_a_turn_brings_together() {
    let line = |a: f64, b: f64| boxed([a, 0.0, 0.0], [b, 0.0, 0.0]);
    let at = |x: f64, y: f64| boxed([x, y, 0.0], [x, y, 0.0]);
    let unit = |x: f64, y: f64, z: f64| Vec3::new(x, y, z).normalized().unwrap();
    let may = |axis, x_axis, a: Extent3d, b: Extent3d| {
        let op = Operation::RotatedProjectedIntersect {
            point: Point3::ORIGIN,
            axis,
            x_axis,
        };
        let [one, other] = [[a, b], [b, a]].map(|p| may_contain(&op, &p, 0.0, f64::INFINITY));
        assert_eq!(one, other, "{op:?} {a:?} {b:?}");
        one
    };
    let pictures = [
        UnitVec3::X,
        UnitVec3::Y,
        unit(-1.0, 0.0, 0.0),
        unit(3.0, 4.0, 0.0),
        unit(-5.0, 12.0, 0.0),
        unit(1.0, -1.0, 0.0),
    ];
    for x_axis in pictures {
        let z = UnitVec3::Z;
        assert!(may(z, x_axis, line(-1.0, 0.0), line(1.0, 2.0)));
        assert!(may(z, x_axis, at(-1.0, 0.0), at(1.0, 0.0)));
        // a quarter turn, and another
        assert!(may(z, x_axis, at(1.0, 0.0), at(0.0, -1.0)));
        assert!(may(z, x_axis, at(5.0, 0.0), at(-3.0, 4.0)));
        // apart along the axis
        let low = boxed([-1.0, 0.0, 0.0], [0.0, 0.0, 0.0]);
        let high = boxed([-1.0, 0.0, 1.5], [0.0, 0.0, 1.5]);
        assert!(!may(z, x_axis, low, high));
    }
    // a picture axis that is not square to the axis: the two hold the origin
    for x_axis in [unit(0.6, 0.8, 0.0), unit(1e-6, 1.0, 0.0), UnitVec3::Y] {
        assert!(may(UnitVec3::X, x_axis, line(-1.0, 0.0), line(0.0, 1.0)));
    }
    // seen along a line, with no turn, the boxes from -1 to 0 and from 2 to 3 are apart
    let seen = Operation::ProjectedIntersect {
        normal: UnitVec3::Z,
    };
    for pair in [
        [line(-1.0, 0.0), line(2.0, 3.0)],
        [line(2.0, 3.0), line(-1.0, 0.0)],
    ] {
        assert!(!may_contain(&seen, &pair, 0.0, f64::INFINITY));
    }
}

/// The same for the perspective test, also where only the eye or the plane's point is that far.
#[test]
fn perspective_test_keeps_a_common_corner_at_any_size() {
    for s in [1e130, 1e137, 1e139, 2_f64.powi(512), 1e300] {
        for (pair, plane, eye) in [
            (s, [0.0, 0.0, 1.0], [0.0; 3]),
            (1.0, [s, 0.0, 1.0], [0.0; 3]),
            (1.0, [0.0, 0.0, 1.0], [s, 0.0, 0.0]),
            (1.0, [0.0, 0.0, 1.0], [0.0, 0.0, -s]),
        ] {
            let op = Operation::PerspectiveIntersect {
                plane_point: Point3::new(plane[0], plane[1], plane[2]),
                normal: UnitVec3::Z,
                eye: Point3::new(eye[0], eye[1], eye[2]),
            };
            let boxes = [
                boxed([-pair, 0.0, 1.0], [0.0, 0.0, 2.0]),
                boxed([0.0, 0.0, 1.0], [pair, 0.0, 2.0]),
            ];
            assert!(
                may_contain(&op, &boxes, 0.0, f64::INFINITY),
                "{op:?} {pair:e}"
            );
        }
    }
}

/// Two points one apart along the direction are kept, however short or long the direction is:
/// one with no usable length gives no foot, which is not a foot at the start. Across the
/// direction they are refused at an ordinary length.
#[test]
fn signed_direction_test_keeps_points_along_a_direction_of_any_length() {
    let at = |x: f64| boxed([x, 0.0, 0.0], [x, 0.0, 0.0]);
    for length in [
        1e-300, 1e-160, 1e-14, 1e-12, 1.0, 1e12, 1e99, 1e101, 1e160, 1e300,
    ] {
        let along = Operation::Signed3dDirectedMinimize {
            direction: Vec3::X * length,
        };
        assert!(
            may_contain(&along, &[at(0.0), at(1.0)], 0.0, 4.0),
            "{length:e}"
        );
        assert!(
            may_contain(&along, &[at(1.0), at(0.0)], 0.0, -0.5),
            "{length:e}"
        );
        let ray = Operation::Rayfire {
            direction: Vec3::X * length,
        };
        if length <= 1e-14 || length >= 1e101 {
            assert!(
                may_contain(&ray, &[at(0.0), at(1.0)], 0.0, 4.0),
                "{length:e}"
            );
        }
    }
    for length in [1e-11, 1.0, 1e12, 1e99] {
        let across = Operation::Signed3dDirectedMinimize {
            direction: Vec3::Y * length,
        };
        assert!(
            !may_contain(&across, &[at(0.0), at(1.0)], 0.0, 4.0),
            "{length:e}"
        );
    }
}

/// A maximising search keeps the true maximum whichever of two nearly equal candidates arrives
/// first, and the best squared value is that maximum's square. The candidates differ in value
/// by less than the tolerance and in parameter by less than a ten thousandth of the interval, so
/// they are one solution: the larger one.
#[test]
fn the_interior_maximum_is_kept_whatever_the_arrival_order() {
    let interior = point(0.42578125, 0.50001, Contact::Unclassified);
    let boundary = point(0.425781242, 0.5, Contact::Unclassified);
    let opts = SolveOptions {
        operation: Operation::Maximize,
        keep: Keep::All,
        tolerance: 1e-5,
        incumbent_sq: Some(0.0),
    };
    let mut kept = Vec::new();
    for order in [[interior, boundary], [boundary, interior]] {
        let mut acc = Accumulator::new(opts);
        for c in &order {
            acc.add_sorted(c, SortKey::BySolutionValue, Join::Overlapping);
        }
        let first = acc.solutions()[0];
        assert_eq!(first.value(), 0.42578125);
        assert_eq!(first.start().param(0), 0.50001);
        assert_eq!(acc.best_sq(), 0.42578125 * 0.42578125);
        kept.push(acc.solutions().len());
    }
    // the same set is kept in both orders
    assert_eq!(kept[0], kept[1]);

    // through a solve over two leaves of a curve's tree, in both assignments of the candidates
    struct TwoLeaves([Sol; 2]);
    impl BranchSolver<usize, Obj, 2> for TwoLeaves {
        type Error = ();
        fn local_solve(
            &mut self,
            branch: &Branch<'_, usize, 2>,
            found: &mut Accumulator<Obj>,
            _: &mut Budget,
        ) -> Result<Next, SolveError<()>> {
            let leaf = *branch.nodes()[1].item();
            if let Some(s) = self.0.get(leaf) {
                found.add_sorted(s, SortKey::BySolutionValue, Join::Overlapping);
            }
            Ok(Next::Done)
        }
    }
    let mut points = SplitTree::new();
    points.leaf(boxed([0.0; 3], [0.0; 3]), 0).unwrap();
    let mut curve = SplitTree::new();
    let c1 = curve.leaf(boxed([0.0; 3], [0.5, 1.0, 0.0]), 0).unwrap();
    let c2 = curve
        .leaf(boxed([0.5, 0.0, 0.0], [1.0, 1.0, 0.0]), 1)
        .unwrap();
    curve
        .split(boxed([0.0; 3], [1.0, 1.0, 0.0]), usize::MAX, [c1, c2])
        .unwrap();
    for leaves in [[boundary, interior], [interior, boundary]] {
        let found = solve(
            [&points, &curve],
            Accumulator::new(opts),
            &mut TwoLeaves(leaves),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let first = found.solutions()[0];
        assert_eq!(
            (first.value(), first.start().param(0)),
            (0.42578125, 0.50001)
        );
        assert_eq!(found.solutions().len(), kept[0]);
    }
}

/// Of two solutions that are one, a maximising search keeps the larger value, a minimising one the
/// smaller, in either argument order; an exact tie keeps the one already held (the second); a
/// value apart by more than the tolerance is another solution. The three maximising operations
/// all read it the same.
#[test]
fn identical_solutions_prefer_the_larger_value_when_maximising() {
    let hi = point(0.42578125, 0.50001, Contact::Unclassified);
    let lo = point(0.425781245, 0.5, Contact::Unclassified);
    assert_eq!(identical(&hi, &lo, true), Pairing::Identical(Prefer::First));
    assert_eq!(
        identical(&lo, &hi, true),
        Pairing::Identical(Prefer::Second)
    );
    assert_eq!(
        identical(&hi, &lo, false),
        Pairing::Identical(Prefer::Second)
    );
    assert_eq!(
        identical(&lo, &hi, false),
        Pairing::Identical(Prefer::First)
    );
    let tie = point(0.42578125, 0.50002, Contact::Unclassified);
    assert_eq!(
        identical(&hi, &tie, true),
        Pairing::Identical(Prefer::Second)
    );
    assert_eq!(
        identical(&hi, &tie, false),
        Pairing::Identical(Prefer::Second)
    );
    let far = point(
        0.42578125 - 2.0 * scx_num::math::EFF_ZERO_SQRT,
        0.50001,
        Contact::Unclassified,
    );
    assert_eq!(identical(&hi, &far, true), Pairing::DifferentCounts);

    let v = Vec3::Z;
    for op in [
        Operation::Maximize,
        Operation::DirectedMaximize {
            normal: v,
            direction: Vec3::X,
        },
        Operation::ProjectedMaximize { normal: v },
    ] {
        assert!(op.maximizes());
        for order in [[hi, lo], [lo, hi]] {
            let mut opts = SolveOptions::new(op, 1e-5);
            opts.incumbent_sq = Some(0.0);
            let mut acc = Accumulator::new(opts);
            for c in &order {
                acc.add_sorted(c, SortKey::BySolutionValue, Join::Overlapping);
            }
            assert_eq!(acc.solutions().len(), 1);
            assert_eq!(acc.solutions()[0].value(), 0.42578125);
        }
    }
    assert!(!Operation::Minimize.maximizes());
}

/// The pin's #34117 `every_maximising_operation_resets_a_big_best_answer` (docs/12
/// `global-solver-reads-wrong-objects`): every maximising search with no incumbent starts at 0,
/// so a solve of two split trees finds its pairs, whichever of the three maximising operations
/// it is (the pin kept `ProjectedMaximize` at its "none" sentinel and found nothing).
#[test]
fn every_maximising_operation_starts_at_zero_and_finds_its_pairs() {
    let (a, b) = (pair(0.0), pair(5.0));
    let along = Vec3::Z;
    for op in [
        Operation::Maximize,
        Operation::DirectedMaximize {
            normal: along,
            direction: Vec3::X,
        },
        Operation::ProjectedMaximize { normal: along },
    ] {
        assert_eq!(
            Accumulator::<Obj>::new(SolveOptions::new(op, 1e-9)).best_sq(),
            0.0
        );
        let mut hooks = Visits { order: Vec::new() };
        let found = solve(
            [&a, &b],
            Accumulator::new(SolveOptions::new(op, 1e-9)),
            &mut hooks,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(!found.solutions().is_empty(), "{op:?}: no solution");
    }
}

/// The pin's #34117 `a_rayfire_split_reads_the_split_trees_children`: a ray solve whose ray tree
/// (tree 0) has children and whose target is one lone leaf splits tree 0 by its own children
/// (the pin read tree 1's missing children and failed). The ray along x from the pair's boxes
/// reaches the leaf at x = 3..4.
#[test]
fn a_rayfire_split_reads_the_split_trees_children() {
    let ray = pair(0.0);
    let mut target = SplitTree::new();
    target
        .leaf(boxed([3.0, 0.0, 0.0], [4.0, 1.0, 1.0]), 0)
        .unwrap();
    let mut hooks = Visits { order: Vec::new() };
    let found = solve(
        [&ray, &target],
        Accumulator::new(SolveOptions::new(
            Operation::Rayfire { direction: Vec3::X },
            1e-9,
        )),
        &mut hooks,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(!hooks.order.is_empty());
    assert!(
        hooks
            .order
            .iter()
            .all(|ids| ray.get(ids[0]).unwrap().is_leaf())
    );
    assert!(!found.solutions().is_empty());
}
