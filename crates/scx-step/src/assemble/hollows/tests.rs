// Written for solidcorex. Apache-2.0.
//! What the shells' places rest on, and what the asking may cost.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::frame::Frame;
use scx_num::units::Length;

use super::*;
use HollowDoubt::{AroundUntold, FacesOutward, Meets as Met, Open};
use Lie::{Around, Beside, Cross, Within};

/// The places of `n` shells, those of `inward` facing inward, that lie as `lies` say.
fn told(n: usize, inward: &[usize], lies: &[(usize, usize, Lie)]) -> Vec<Place> {
    let inward: Vec<bool> = (0..n).map(|i| inward.contains(&i)).collect();
    let mut budget = Budget::unlimited();
    Known::of(n, lies.iter().copied())
        .places(&inward, &mut budget, &Stop::new())
        .unwrap()
}

/// A solid 0 with a hollow 1, a solid 2 loose in it and its hollow 3. Where something crosses the
/// hollow 1, or whether it does is open, it is none, and what rests on it is not placed.
#[test]
fn what_rests_on_a_shell_that_is_not_placed_is_not_placed() {
    let nested = [
        (0, 1, Around(false)),
        (0, 2, Around(false)),
        (0, 3, Around(false)),
        (1, 2, Around(false)),
        (1, 3, Around(false)),
        (2, 3, Around(false)),
    ];
    let right = [
        Place::Apart,
        Place::HollowOf(0),
        Place::LooseIn(1),
        Place::HollowOf(2),
    ];
    assert_eq!(told(4, &[1, 3], &nested), right);
    for (lie, why) in [(Cross([false; 2]), Met), (Lie::Open, Open)] {
        let mut lies = nested.to_vec();
        lies.extend([(0, 4, Around(false)), (1, 4, lie)]);
        let want = [
            Place::Apart,
            Place::Untold(Some(4), why),
            Place::Untold(Some(1), AroundUntold),
            Place::Untold(Some(2), AroundUntold),
            Place::Untold(Some(1), why),
        ];
        assert_eq!(told(5, &[1, 3, 4], &lies), want);
    }
    // Loose solids may touch the hollow's wall, a hollow its solid's not.
    let mut lies = nested;
    lies[3].2 = Around(true);
    assert_eq!(told(4, &[1, 3], &lies), right);
    lies[0].2 = Around(true);
    let want = [
        Place::Apart,
        Place::Untold(Some(0), Met),
        Place::Untold(Some(1), AroundUntold),
        Place::Untold(Some(2), AroundUntold),
    ];
    assert_eq!(told(4, &[1, 3], &lies), want);
}

/// Two solids that run into each other: the hollow of one is still its hollow, and a shell in both
/// has no innermost shell around it.
#[test]
fn solids_that_cross_keep_their_own_hollows() {
    let own = [
        (0, 1, Cross([false, true])),
        (0, 2, Around(false)),
        (1, 2, Beside),
    ];
    let want = [
        Place::Apart,
        Place::Untold(Some(0), Met),
        Place::HollowOf(0),
    ];
    assert_eq!(told(3, &[2], &own), want);
    let both = [
        (0, 1, Cross([false; 2])),
        (0, 2, Around(false)),
        (1, 2, Around(false)),
    ];
    let want = [Place::Apart, Place::Apart, Place::Untold(None, Open)];
    assert_eq!(told(3, &[2], &both), want);
    let out = [(0, 1, Within(false))];
    assert_eq!(
        told(2, &[], &out),
        [Place::Untold(Some(1), FacesOutward), Place::Apart]
    );
}

/// A shell whose box is not known may be near every other, from either side; the search for the
/// others is held to its budget and ends at the stop.
#[test]
fn a_shell_without_a_box_is_near_all() {
    let cube = |low: f64| {
        let p = |x| Point3::new(x, x, x);
        Extent3d::from_corners(p(low), p(low + 1.0)).unwrap()
    };
    let boxes = [
        Some(cube(0.0)),
        None,
        Some(cube(9.0)),
        Some(cube(9.5)),
        None,
    ];
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    let pairs = settled(near(&boxes, || go_on(&mut budget, &stop)))
        .unwrap()
        .unwrap();
    let want = [
        (0, 1),
        (0, 4),
        (1, 2),
        (1, 3),
        (1, 4),
        (2, 3),
        (2, 4),
        (3, 4),
    ];
    assert_eq!(pairs, want);
    let crowd = vec![Some(cube(0.0)); 3000];
    let mut small = Budget::new(1000);
    assert!(
        settled(near(&crowd, || go_on(&mut small, &stop)))
            .unwrap()
            .is_none()
    );
    assert_eq!(small.used(), 1001);
}

/// The stop is asked while the pairs of a dense crossing are gathered, not after: 3,000 faces that
/// all meet 3,000 others.
#[test]
fn a_stop_ends_the_gathering_of_pairs() {
    let p = |x| Point3::new(x, x, x);
    let one = Extent3d::from_corners(p(0.0), p(1.0)).unwrap();
    let tree = BoxTree::new(&vec![one; 3000]);
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    let mut asked = 0;
    let found = tree.pairs_until(&tree, 0.0, || {
        asked += 1;
        if asked == 500 {
            stop.set();
        }
        go_on(&mut budget, &stop)
    });
    assert!(matches!(settled(found), Err(BuildError::Cancelled)));
    assert_eq!((asked, budget.used()), (500, 499));
}

/// Of what is left at most half is taken, though a charge that failed counts as used in the half:
/// of 10 units 5 for a question of 12 faces. No unit short of the whole question places a shell,
/// a half that ends early is counted, and a stop is no spent budget.
#[test]
fn the_asking_takes_no_more_than_its_half() {
    let doc = Document::default();
    let size = [1.0; 3].map(Length::from_mm);
    let body = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let mut shells = body.shells().map(|s| (s.region().is_outside(), s.id()));
    let (a, b) = (shells.next().unwrap(), shells.next().unwrap());
    let (out, inside) = if a.0 { (a.1, b.1) } else { (b.1, a.1) };
    let shell = Closed {
        plan: 0,
        pair: ShellPair {
            out,
            inside,
            signed: Some(inside),
        },
        inward: true,
    };
    let stop = Stop::new();
    for left in [0, 1, 10, 24, 100] {
        let mut budget = Budget::new(left + 7);
        budget.charge(7).unwrap();
        let mut own = PlainCx::new();
        let mut cx = own.cx_stopping(&doc, &stop);
        let places = places(&body, &[shell; 2], &mut budget, &mut cx).unwrap();
        if left <= 10 {
            assert_eq!(cx.scratch.overruns(), 1, "{left}");
        }
        assert!(
            places.iter().all(|p| matches!(p, Place::Untold(_, Open))),
            "{left}: {places:?}"
        );
        assert_eq!(budget.used(), 7 + left / 2);
        assert_eq!(budget.remaining(), left - left / 2);
        // A solid's voids are asked of on the same terms, and none is told that was not asked.
        let mut budget = Budget::new(left);
        let mut own = PlainCx::new();
        let mut cx = own.cx_stopping(&doc, &stop);
        let lie = voids(&body, &[shell], &[shell; 3], &mut budget, &mut cx).unwrap();
        assert_eq!(budget.used(), left / 2);
        if left <= 24 {
            assert_eq!((lie, cx.scratch.overruns()), (vec![Void::Unasked; 3], 1));
        }
    }
    stop.set();
    let mut budget = Budget::new(10);
    let mut own = PlainCx::new();
    let stopped = places(
        &body,
        &[shell; 2],
        &mut budget,
        &mut own.cx_stopping(&doc, &stop),
    );
    assert!(matches!(stopped, Err(BuildError::Cancelled)));
    assert_eq!(budget.used(), 0);
}
