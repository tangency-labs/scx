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
        both: false,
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
            assert_eq!(
                (lie.lies, lie.doubts, lie.unasked, cx.scratch.overruns()),
                (vec![Void::Unasked; 3], Vec::new(), 3, 1)
            );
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

/// A cube of 100 and the cubes of `cubes`, each from its low corner by its size, in one body, each
/// a shell of the list.
fn cubes(cubes: &[([f64; 3], f64)]) -> (Brep, Vec<Closed>) {
    let doc = Document::default();
    let mut draft = Draft::new();
    for &(low, size) in [([0.0; 3], 100.0)].iter().chain(cubes) {
        let [x, y, z] = low;
        let at = Frame::new(
            Point3::new(x, y, z),
            scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
            scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
        );
        let size = [size; 3].map(Length::from_mm);
        let cube = scx_make::block(&at.unwrap(), size, &mut PlainCx::new().cx(&doc));
        draft.append(&cube.unwrap().body).unwrap();
    }
    let (body, _) = draft.finish(&doc).unwrap();
    let closed = (body.faces().step_by(6).enumerate())
        .map(|(plan, f)| {
            let [a, b] = [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s));
            let outside = |s: ShellId| body.shell(s).unwrap().region().is_outside();
            let (out, inside) = if outside(a.id()) {
                (a.id(), b.id())
            } else {
                (b.id(), a.id())
            };
            Closed {
                plan,
                pair: ShellPair {
                    out,
                    inside,
                    signed: Some(inside),
                },
                inward: false,
                both: false,
            }
        })
        .collect();
    (body, closed)
}

/// What is told of the voids `list` on a budget of twice `half`, and what was used of the half.
fn asked(body: &Brep, list: &[Closed], half: u64) -> (Voids, u64) {
    let (doc, stop) = (Document::default(), Stop::new());
    let mut budget = Budget::new(half * 2);
    let mut own = PlainCx::new();
    let mut cx = own.cx_stopping(&doc, &stop);
    let told = voids(body, &list[..1], &list[1..], &mut budget, &mut cx).unwrap();
    (told, budget.used())
}

/// Voids beside each other are held against those near them alone: four times as many cost no more
/// than five times as much. Those that all lie in each other are asked of in pairs.
#[test]
fn voids_apart_cost_by_their_number() {
    let grid = |n: usize| {
        let at = |k: usize| [k % 10, k / 10 % 10, k / 100].map(|i| 1.0 + 9.0 * i as f64);
        cubes(&(0..n).map(|k| (at(k), 2.0)).collect::<Vec<_>>())
    };
    let used = [100, 400].map(|n| {
        let (body, list) = grid(n);
        let (told, used) = asked(&body, &list, 1 << 40);
        assert_eq!(told.lies, vec![Void::Kept; n]);
        assert_eq!((told.doubts, told.unasked), (Vec::new(), 0));
        used
    });
    assert!(used[1] <= 5 * used[0], "{used:?}");
}

/// On the units it uses each void is told, and on fewer it is told the same or counted: one in
/// another, one listed twice, one that crosses another.
#[test]
fn on_fewer_units_a_void_is_told_the_same_or_counted() {
    let (body, list) = cubes(&[
        ([10.0; 3], 20.0),
        ([15.0; 3], 5.0),
        ([10.0; 3], 20.0),
        ([50.0; 3], 10.0),
        ([55.0; 3], 10.0),
    ]);
    let (told, used) = asked(&body, &list, 1 << 40);
    let want = [
        Void::Kept,
        Void::Within(0),
        Void::Again(0, false),
        Void::Kept,
        Void::Kept,
    ];
    assert_eq!(told.lies, want);
    assert_eq!((&told.doubts[..], told.unasked), (&[(3, 4, Met)][..], 0));
    for half in 0..=used {
        let (less, spent) = asked(&body, &list, half);
        assert!(spent <= half, "{half} of {used}");
        for (k, lie) in less.lies.iter().enumerate() {
            assert!([Void::Unasked, Void::Kept, want[k]].contains(lie));
        }
        let all = less == told;
        assert!(all || less.unasked > 0, "{half} of {used}: {less:?}");
        assert!(all || half < used);
        // A quarter of it does not suffice.
        assert!(!all || 4 * half > used);
    }
}

/// What `pairs` say of voids that lie to the solid as `lies` and face as `inward` says, each once.
fn of(lies: Vec<Void>, inward: &[bool], pairs: &[(usize, usize, Pair)]) -> Voids {
    let facing: Vec<Facing> = inward.iter().map(|&i| facing(i)).collect();
    Voids::of(lies, &facing, pairs, &mut || Ok(())).unwrap()
}

fn facing(inward: bool) -> Facing {
    Facing {
        inward,
        both: false,
        read: true,
    }
}

/// What the pairs say: the first of three that are the same stays, what lies in two is left out for
/// the one that stays, and of what is left out nothing more is said. A void that is not told to be
/// in the solid holds none, and nor does one that faces the other way.
#[test]
fn what_pairs_say_of_voids() {
    let kept = |n: usize| vec![Void::Kept; n];
    let same = [(0, 1, Pair::Same), (0, 2, Pair::Same), (1, 2, Pair::Same)];
    let told = of(kept(3), &[true; 3], &same);
    let again = Void::Again(0, false);
    assert_eq!(told.lies, [Void::Kept, again, again]);
    // The same where not each two were asked.
    let told = of(kept(3), &[true, false, true], &same[1..]);
    assert_eq!(told.lies, [Void::Kept, Void::Again(0, true), again]);
    // 0 in 1 in 2, and 0 crosses 3, which is apart from the others.
    let nested = [
        (0, 1, Pair::Within),
        (0, 2, Pair::Within),
        (0, 3, Pair::Meet),
        (1, 2, Pair::Within),
        (1, 3, Pair::Apart),
        (2, 3, Pair::Apart),
    ];
    let told = of(kept(4), &[true; 4], &nested);
    let want = [Void::Within(2), Void::Within(2), Void::Kept, Void::Kept];
    assert_eq!((told.lies, told.doubts), (want.to_vec(), Vec::new()));
    // Where 1 may be a piece of material, 0 may be a hollow in it, though 2 faces as 0 does.
    let told = of(kept(4), &[true, false, true, true], &nested);
    assert_eq!(told.lies, kept(4));
    let doubts = [
        (0, 1, FacesOutward),
        (0, 2, AroundUntold),
        (0, 3, Met),
        (1, 2, FacesOutward),
    ];
    assert_eq!(told.doubts, doubts);
    // 0 crosses 3, which faces the other way: what 0 is hangs on it, what 1 is does not.
    let told = of(kept(4), &[true, true, true, false], &nested);
    let want = [Void::Kept, Void::Within(2), Void::Kept, Void::Kept];
    assert_eq!(told.lies, want);
    assert_eq!(told.doubts, [(0, 2, AroundUntold), (0, 3, Met)]);
    let crossing = Void::Doubt(0, Met);
    let around = [(0, 1, Pair::Around)];
    let told = of(vec![crossing, Void::Kept], &[true; 2], &around);
    assert_eq!(told.lies, [crossing, Void::Kept]);
    assert_eq!(told.doubts, [(1, 0, AroundUntold)]);
    // One void not asked of counts once, whether by itself or in a pair, and not where it is gone.
    let unasked = [
        (0, 1, Pair::Unasked),
        (0, 2, Pair::Unasked),
        (1, 2, Pair::Within),
    ];
    let told = of(kept(3), &[true; 3], &unasked);
    assert_eq!((told.unasked, told.doubts), (2, Vec::new()));
    // One not told to be clear of a void that faces the other way is not left out.
    let told = of(
        kept(3),
        &[true, false, true],
        &[(0, 1, Pair::Unasked), (0, 2, Pair::Within)],
    );
    assert_eq!((told.lies, told.unasked), (kept(3), 2));
    // 0 is told to lie in 1 before 1 is told to lie in 2: it is said to lie in one that stays.
    let chain = [
        (0, 1, Pair::Within),
        (0, 2, Pair::Unasked),
        (1, 2, Pair::Within),
    ];
    let told = of(kept(3), &[true; 3], &chain);
    assert_eq!(told.lies, [Void::Within(2), Void::Within(2), Void::Kept]);
    // A void that was not read may be about any, and one listed both ways faces neither.
    for (both, read) in [(true, true), (false, false)] {
        let odd = Facing {
            inward: true,
            both,
            read,
        };
        let told = Voids::of(kept(2), &[facing(true), odd], &chain[..1], &mut || Ok(())).unwrap();
        assert_eq!(told.lies, kept(2));
        assert_eq!(told.doubts.len(), 1);
    }
}

/// Every list of four voids of three sizes, each in the next, facing either way: in whatever order
/// they stand, the same sizes stay and the same is said of them.
#[test]
fn what_stays_is_the_same_for_every_order() {
    let mut seen = BTreeMap::new();
    for code in 0..6_usize.pow(4) {
        let list = [code % 6, code / 6 % 6, code / 36 % 6, code / 216].map(|k| (k / 2, k % 2 == 0));
        let mut pairs = Vec::new();
        for j in 0..4 {
            for i in 0..j {
                let pair = match list[i].0.cmp(&list[j].0) {
                    core::cmp::Ordering::Less => Pair::Within,
                    core::cmp::Ordering::Equal => Pair::Same,
                    core::cmp::Ordering::Greater => Pair::Around,
                };
                pairs.push((i, j, pair));
            }
        }
        pairs.sort_unstable_by_key(|p| (p.0, p.1));
        let told = of(vec![Void::Kept; 4], &list.map(|v| v.1), &pairs);
        let stay = (0..4).filter(|&k| !told.lies[k].gone());
        let mut stay: Vec<usize> = stay.map(|k| list[k].0).collect();
        stay.sort_unstable();
        // One of each size at most, and the largest always.
        assert!(stay.is_sorted_by(|a, b| a < b), "{list:?}: {told:?}");
        assert_eq!(stay.last(), list.iter().map(|v| &v.0).max());
        let doubts = told.doubts.iter();
        let mut doubts: Vec<_> = doubts
            .map(|&(i, j, why)| (list[i].0, list[j].0, format!("{why:?}")))
            .collect();
        doubts.sort_unstable();
        let mut kinds = list;
        kinds.sort_unstable();
        let first = seen
            .entry(kinds)
            .or_insert_with(|| (stay.clone(), doubts.clone()));
        assert_eq!(*first, (stay, doubts), "{list:?}");
    }
    assert_eq!(seen.len(), 126);
}

/// What `ask` gives with a poll that fails once it was asked `last` times, and how often it was.
fn polled<T>(last: usize, ask: impl FnOnce(Poll<'_>) -> Result<T>) -> (Result<T>, usize) {
    let mut asked = 0;
    let out = ask(&mut || {
        asked += 1;
        if asked > last {
            return Err(BuildError::Cancelled);
        }
        Ok(())
    });
    (out, asked)
}

/// A pass ended after so many polls: whether it was, and how often it asked.
type Pass<'a> = Box<dyn Fn(usize) -> (bool, usize) + 'a>;

/// The passes over the pairs charge nothing, and each ends at the first poll that fails, wherever
/// that is: 40 and 160 voids of which each two are listed. No poll is followed by more than one pair
/// or the sort of one void's list, so their number grows with the pairs.
#[test]
fn a_stop_ends_each_pass_over_the_pairs() {
    for n in [40_usize, 160] {
        let two = n * (n - 1) / 2;
        // Listed backwards, the later void first.
        let found = || {
            (0..n)
                .rev()
                .flat_map(move |j| (0..j).rev().map(move |i| (j, i)))
        };
        let voids: Vec<u64> = (0..n as u64).collect();
        let of_two = |i: usize, _: usize| Ok(Some(if i == 0 { Pair::Same } else { Pair::Unasked }));
        let rows = after_each(n, found(), &mut || Ok(())).unwrap();
        for (i, row) in rows.iter().enumerate() {
            assert!(row.iter().copied().eq(i + 1..n));
        }
        let pairs = each_two(&rows, &mut || Ok(()), of_two).unwrap();
        assert!(pairs.is_sorted_by_key(|p| (p.0, p.1)) && pairs.len() == two);
        let kept = || vec![Void::Kept; n];
        let faces = vec![facing(true); n];
        let nested: Vec<_> = pairs.iter().map(|p| (p.0, p.1, Pair::Within)).collect();
        let crossing: Vec<_> = pairs.iter().map(|p| (p.0, p.1, Pair::Meet)).collect();
        let told = of(kept(), &vec![true; n], &crossing);
        assert_eq!(told.doubts.len(), two);
        let ended =
            |(out, asked): (Result<()>, usize)| (matches!(out, Err(BuildError::Cancelled)), asked);
        let passes: [(usize, Pass<'_>); 5] = [
            (
                two + n,
                Box::new(|last| ended(polled(last, |p| after_each(n, found(), p).map(drop)))),
            ),
            (
                two,
                Box::new(|last| ended(polled(last, |p| each_two(&rows, p, of_two).map(drop)))),
            ),
            // The voids around each once more.
            (
                4 * two,
                Box::new(|last| {
                    ended(polled(last, |p| {
                        Voids::of(kept(), &faces, &nested, p).map(drop)
                    }))
                }),
            ),
            (
                3 * two,
                Box::new(|last| {
                    ended(polled(last, |p| {
                        Voids::of(kept(), &faces, &crossing, p).map(drop)
                    }))
                }),
            ),
            (
                two + n,
                Box::new(|last| ended(polled(last, |p| told.notes(&[7], &voids, p).map(drop)))),
            ),
        ];
        for (k, (all, pass)) in passes.iter().enumerate() {
            assert_eq!(pass(*all), (false, *all), "{k} of {n}");
            for last in [0, 1, n, all / 2, all - 1] {
                assert_eq!(pass(last), (true, last + 1), "{k} of {n}");
            }
        }
    }
}

/// Fifty cubes that all cross each other, 1,225 pairs. A stop set once they are listed, or once the
/// half is spent and they are only counted, ends the asking there; without one each void is counted.
#[test]
fn a_stop_after_the_listing_and_after_the_half_is_spent() {
    let n = 50;
    let two = n * (n - 1) / 2;
    let low = |k: usize| [10.0 + 0.5 * k as f64; 3];
    let (body, list) = cubes(&(0..n).map(|k| (low(k), 40.0)).collect::<Vec<_>>());
    let doc = Document::default();
    // What is used where the stop is set at the poll `last`, on `half`.
    let ask = |half: u64, last: usize| {
        let (stop, mut budget) = (Stop::new(), Budget::new(half));
        let mut asked = 0;
        let told = Asking {
            body: &body,
            shells: &list[..1],
            budget: &mut budget,
            stop: &stop,
            short: false,
        }
        .voids(&list[1..], &mut || {
            asked += 1;
            if asked == last {
                stop.set();
            }
            stop.check().map_err(|_| BuildError::Cancelled)
        });
        (told, asked, budget.used().min(half))
    };
    // To the end of the listing: a stop at the first poll. Nothing is charged by the passes.
    let (told, asked, listing) = ask(1 << 40, 1);
    assert!(matches!(told, Err(BuildError::Cancelled)));
    assert_eq!(asked, 1);
    assert!(listing >= two as u64);
    let (told, asked, used) = ask(1 << 40, two + n);
    assert!(matches!(told, Err(BuildError::Cancelled)));
    assert_eq!((asked, used), (two + n, listing));
    // A few units more than the listing: spent on the first void, and no pair is asked of.
    let half = listing + 20;
    let (told, all, used) = ask(half, usize::MAX);
    let told = told.unwrap();
    assert_eq!((told.unasked, told.doubts.len(), used), (n, 0, half));
    assert_eq!(told.lies, vec![Void::Unasked; n]);
    assert_eq!(all, 5 * two + n);
    for last in [two + n + 1, two + n + two / 2, 2 * two + n + 1, all] {
        let (told, asked, _) = ask(half, last);
        assert!(matches!(told, Err(BuildError::Cancelled)), "{last}");
        assert_eq!(asked, last);
    }
    // One unit short of the listing nothing is listed.
    let (told, asked, _) = ask(listing - 1, usize::MAX);
    assert_eq!((told.unwrap().unasked, asked), (n, 0));
    // The same through [`voids`], with the stop set before.
    let stop = Stop::new();
    stop.set();
    let mut own = PlainCx::new();
    let mut cx = own.cx_stopping(&doc, &stop);
    let told = voids(
        &body,
        &list[..1],
        &list[1..],
        &mut Budget::unlimited(),
        &mut cx,
    );
    assert!(matches!(told, Err(BuildError::Cancelled)));
}

/// Two faces are held against each other only as far as is paid for: whichever payment fails, it
/// ends the asking as what it is.
#[test]
fn a_payment_that_fails_ends_the_holding_of_faces() {
    let (body, _) = cubes(&[([10.0; 3], 20.0), ([10.0; 3], 20.0)]);
    let of = |k: usize| body.faces().nth(k).unwrap();
    let mut paid = 0;
    let same = same_face(of(6), of(12), &mut |_| {
        paid += 1;
        Ok::<_, ()>(())
    });
    assert_eq!(same, Ok(true));
    for last in 0..paid {
        let mut asked = 0;
        let ended = same_face(of(6), of(12), &mut |_| {
            asked += 1;
            if asked > last { Err("ended") } else { Ok(()) }
        });
        assert_eq!((ended, asked), (Err("ended"), last + 1));
    }
    assert_eq!(same_face(of(6), of(0), &mut |_| Ok::<_, ()>(())), Ok(false));
}
