// Written for solidcorex. Apache-2.0.
//! The tops of bosses in a row written as one face, as a cut across the gaps between them leaves its
//! face: parted at each gap, every reading paid for first. So are their tops under one crown.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::frame::Frame;
use scx_surface::Surface;
use scx_testkit::bodies::made;

use super::super::{Absorbed, Kept, name_parts, named_on, sharing};
use super::*;
use crate::cells::Membership;
use crate::{BooleanOp, boolean};

/// `n` bosses of radius 3 on one plate, each touching the next, their tops one face.
fn row(n: u32) -> Brep {
    row_beside(n, &[])
}

/// [`row`] with bosses on the plate at `[x, radius]` of `others`, clear of it and of each other.
fn row_beside(n: u32, others: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let at = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let size = [6.0 * f64::from(n) + 8.0, 20.0, 2.0].map(Length::from_mm);
    let mut body = made::block(&at(-7.0, -10.0, -2.0), size, &doc)
        .unwrap()
        .body;
    let of_row = (0..n).map(|i| [6.0 * f64::from(i), 3.0]);
    for [x, r] in of_row.chain(others.iter().copied()) {
        let [r, h] = [r, 6.0].map(Length::from_mm);
        let boss = made::cylinder(&at(x, 0.0, -1.0), r, h, &doc);
        let mut plain = PlainCx::new();
        let one = boolean(
            &body,
            &boss.unwrap().body,
            BooleanOp::Union,
            &mut plain.cx(&doc),
        );
        body = one.unwrap().body;
    }
    let ends: Vec<EdgeId> = (body.edges())
        .filter(|e| e.start().point().z > 4.0)
        .filter(|e| {
            (e.fins()).all(|f| matches!(body.face(f.face).unwrap().surface(), Surface::Plane(_)))
        })
        .map(scx_brep::Edge::id)
        .collect();
    as_one(&body, ends)
}

/// `body` with the two faces of each of `ends`, which lie on one surface, one face.
fn as_one(body: &Brep, ends: Vec<EdgeId>) -> Brep {
    let doc = Document::default();
    let mut draft = body.edit();
    for e in ends {
        // the two on one surface, as pieces of the face of a tool are
        let fins: Vec<FaceId> = draft.edge(e).unwrap().fins().map(|f| f.face).collect();
        let on = draft.face(fins[0]).unwrap().surface().clone();
        draft.edit_face(fins[1], |r| r.surface = on).unwrap();
        draft.write_pcurves(fins[1], &doc).unwrap();
        draft.merge_faces_across(e, &BTreeSet::new(), &doc).unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// [`row`] under a crown of radius 100 along it, 4 high over its middle, written as one face.
fn crowned(n: u32) -> Brep {
    let doc = Document::default();
    let at = Frame::new(Point3::new(-10.0, 0.0, -96.0), Vec3::X, -Vec3::Z).unwrap();
    let [r, h] = [100.0, 6.0 * f64::from(n) + 20.0].map(Length::from_mm);
    let crown = made::cylinder(&at, r, h, &doc).unwrap().body;
    let mut plain = PlainCx::new();
    let body = boolean(&row(n), &crown, BooleanOp::Intersect, &mut plain.cx(&doc));
    let body = body.unwrap().body;
    let round = |f: FaceId| match body.face(f).unwrap().surface() {
        Surface::Cylinder(k) => k.radius().mm() > 50.0,
        _ => false,
    };
    let ends: Vec<EdgeId> = (body.edges())
        .filter(|e| e.fins().all(|f| round(f.face)))
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(ends.len(), n as usize - 1);
    as_one(&body, ends)
}

/// What [`part`] makes of `body` with a grant of `units`, and what it took.
fn parted(body: &Brep, units: u64, stop: &Stop) -> (Result<(usize, Brep), BooleanError>, u64) {
    let mut budget = Budget::new(units);
    let mut draft = body.edit();
    let none = Shares::new();
    let with = (Document::default(), Proofs::Prove, true);
    let made = part(&mut draft, &none, with, &mut budget, stop);
    let done = made.map(|m| {
        let new = m.iter().map(|p| p.faces.len() - 1).sum();
        (new, draft.finish(&Document::default()).unwrap().0)
    });
    (done, budget.used())
}

#[test]
fn a_face_through_closed_gaps_is_one_on_each_side_of_them() {
    for (n, body) in [(2, row(2)), (3, row(3)), (2, crowned(2)), (3, crowned(3))] {
        let before = body.faces().len();
        let (done, _) = parted(&body, u64::MAX, &Stop::new());
        let (made, after) = done.unwrap();
        assert_eq!(
            (made, after.faces().len()),
            (n as usize - 1, before + n as usize - 1)
        );
        // and parted once
        assert_eq!(parted(&after, u64::MAX, &Stop::new()).0.unwrap().0, 0);
    }
}

#[test]
fn nothing_is_read_without_a_grant_or_past_a_stop() {
    for body in [row(2), crowned(2)] {
        let stop = Stop::new();
        let (none, used) = parted(&body, 0, &stop);
        assert!(
            matches!(none, Err(BooleanError::Exhausted { .. })),
            "{used}"
        );
        stop.set();
        let (halted, used) = parted(&body, u64::MAX, &stop);
        assert!(matches!(halted, Err(BooleanError::Cancelled)));
        assert_eq!(used, 0);
    }
}

#[test]
fn a_short_grant_is_no_answer() {
    for body in [row(2), crowned(2)] {
        let (_, all) = parted(&body, u64::MAX, &Stop::new());
        for units in 0..all {
            let (short, _) = parted(&body, units, &Stop::new());
            assert!(
                matches!(short, Err(BooleanError::Exhausted { .. })),
                "{units} of {all}"
            );
        }
        assert!(parted(&body, all, &Stop::new()).0.is_ok());
    }
}

#[test]
fn more_bosses_take_as_much_more_work() {
    for made in [row, crowned] {
        let work = |n: u32| parted(&made(n), u64::MAX, &Stop::new()).1;
        let (few, many) = (work(2), work(20));
        assert!(many >= 7 * few, "{few} and {many}");
    }
}

/// Each share is looked at with each part once, each block of looks paid for before it: `s` shares and `p`
/// parts take `s * p`, whichever part a share lies in. A charge that is refused ends it there.
#[test]
fn a_share_is_looked_at_with_each_part_once() {
    for n in [1_usize, 32, 64, 65, 128, 512] {
        let (looks, paid) = (AtomicU64::new(0), AtomicU64::new(0));
        // one share to each part, the last to the first
        let held = |i: usize, j: usize| {
            looks.fetch_add(1, Relaxed);
            assert!(
                looks.load(Relaxed) <= paid.load(Relaxed),
                "{n}: a look before it is paid"
            );
            i + j == n - 1
        };
        let charge = |units: u64| {
            assert!(units <= 64, "{n}: {units} at once");
            paid.fetch_add(units, Relaxed);
            Ok::<(), ()>(())
        };
        let (as_share, lies_in) = sharing([n, n], None, held, charge).unwrap();
        let all = (n * n) as u64;
        assert_eq!((looks.load(Relaxed), paid.load(Relaxed)), (all, all), "{n}");
        for i in 0..n {
            assert_eq!(as_share[i], Some(n - 1 - i));
            assert_eq!(lies_in[i], [n - 1 - i]);
        }
    }
    let looks = AtomicU64::new(0);
    let held = |_: usize, _: usize| {
        looks.fetch_add(1, Relaxed);
        true
    };
    let mut left = 130;
    let short = sharing([2, 100], None, held, |units| {
        left = if units > left {
            Err(units)
        } else {
            Ok(left - units)
        }?;
        Ok::<(), u64>(())
    });
    // 64 and 36 of the first share's; the second's first 64 are refused
    assert_eq!((short, looks.load(Relaxed)), (Err(64), 100));
}

/// The faces of many shares on many parts are gone through in blocks of 64, each after a look at the stop:
/// one that is set ends it there, and nothing is asked to be paid again.
#[test]
fn a_stop_is_heard_while_the_shares_are_named() {
    let (shares, parts) = (40_u32, 200_u32);
    let read = AtomicU64::new(0);
    let each = || {
        (0..shares).map(|i| {
            let on = (0..parts).map(|j| {
                read.fetch_add(1, Relaxed);
                FaceId::from_raw(j)
            });
            ((Side::B, FaceId::from_raw(i)), on)
        })
    };
    let asked = AtomicU64::new(0);
    let all = named_on(each(), |units| {
        assert_eq!(units, 0);
        asked.fetch_add(1, Relaxed);
        Ok::<(), ()>(())
    })
    .unwrap();
    assert_eq!(all.len(), shares as usize);
    assert!(all.values().all(|on| on.len() == parts as usize));
    let blocks = u64::from(shares * (parts + 1)).div_ceil(64);
    assert_eq!(asked.load(Relaxed), blocks);
    // set while a face is read, the first one of all, or one well within
    for at in [1, 64, 1000, 7900] {
        read.store(0, Relaxed);
        let halted = named_on(each(), |_| {
            if read.load(Relaxed) >= at {
                Err(())
            } else {
                Ok(())
            }
        });
        assert_eq!(halted, Err(()));
        let past = read.load(Relaxed) - at;
        assert!(past < 64, "{past} read after the stop at {at}");
    }
    // a share on no part is gone through as well
    let asked = AtomicU64::new(0);
    let none = (0..640).map(|i| ((Side::A, FaceId::from_raw(i)), std::iter::empty()));
    named_on(none, |_| {
        asked.fetch_add(1, Relaxed);
        Ok::<(), ()>(())
    })
    .unwrap();
    assert_eq!(asked.load(Relaxed), 10);
}

/// A part that holds the face's own share is as that one, and any other as the first it holds.
#[test]
fn a_part_is_as_the_own_share_before_any_other() {
    let on = [
        [true, true, false],
        [true, false, true],
        [false, true, true],
    ];
    let found = |own| sharing([3, 3], own, |i, j| on[i][j], |_| Ok::<(), ()>(())).unwrap();
    assert_eq!(found(None).0, [Some(0), Some(0), Some(1)]);
    assert_eq!(found(Some(2)).0, [Some(0), Some(2), Some(2)]);
    assert_eq!(found(Some(2)).1, [[0, 1], [0, 2], [1, 2]]);
}

/// One face over `n` bosses, a merge of their `n` tops, parted at all its gaps at once: each part is kept
/// as the top it is, and each top absorbed leads to its part. What the names take grows as shares times
/// parts; every short grant ends as spent and a stop as cancelled, at whichever look it is heard, and
/// neither writes anything.
#[test]
fn many_parts_of_one_face_are_named_at_once() {
    let whole = (Side::A, FaceId::from_raw(0));
    // the stop is set at look `at`, where one is given; gives the looks too
    let named = |n: u32, units: u64, at: Option<usize>| {
        let body = row(n);
        let top = top_at(&body, [0.0, 0.0]);
        let apart = parted(&body, u64::MAX, &Stop::new()).0.unwrap().1;
        // ids no face has, but for the one that stays
        let id = |i: u32| {
            if i == 0 {
                top
            } else {
                FaceId::from_raw(10_000 + i)
            }
        };
        let of = |i: u32| (Side::B, FaceId::from_raw(20_000 + i));
        let share = |i: u32| Share {
            id: id(i),
            of: of(i),
            rec: (apart
                .face(top_at(&apart, [6.0 * f64::from(i), 0.0]))
                .unwrap())
            .record()
            .clone(),
        };
        let shares: Shares = [(top, (0..n).map(share).collect())].into();
        let mut draft = body.edit();
        let mut free = Budget::new(u64::MAX);
        let with = (Document::default(), Proofs::Prove, true);
        let p = part(&mut draft, &shares, with, &mut free, &Stop::new()).unwrap();
        assert_eq!((p.len(), p[0].faces.len()), (1, n as usize));
        let one = Kept {
            side: whole.0,
            of: whole.1,
            back: false,
            both: None,
            cells: [Membership::A; 2],
        };
        let mut kept = BTreeMap::from([(top, one)]);
        let mut absorbed: Absorbed = (1..n).map(|i| (id(i), (top, of(i).0, of(i).1))).collect();
        let before = draft.clone().finish(&Document::default()).unwrap().1;
        let was = (kept.keys().copied().collect::<Vec<_>>(), absorbed.clone());
        let (mut budget, stop, mut looks) = (Budget::new(units), Stop::new(), 0);
        let done = name_parts(
            &mut draft,
            &mut kept,
            &mut absorbed,
            &shares[&top],
            &p[0],
            |units| {
                if at == Some(looks) {
                    stop.set();
                }
                looks += 1;
                crate::geom::pay(units, &mut budget, &stop)
            },
        );
        if done.is_ok() {
            let after = draft.finish(&Document::default()).unwrap().0;
            for i in 1..n {
                let g = top_at(&after, [6.0 * f64::from(i), 0.0]);
                assert_eq!((kept[&g].side, kept[&g].of), of(i), "{i} of {n}");
                assert_eq!(absorbed[&id(i)].0, g, "{i} of {n}");
            }
        } else {
            let after = draft.finish(&Document::default()).unwrap().1;
            assert!(after == before, "{n}: the history, {units} units, {at:?}");
            assert_eq!((kept.keys().copied().collect(), absorbed), was, "{n}");
        }
        (done, budget.used(), looks)
    };
    for n in [2_u32, 8, 20] {
        let (done, used, _) = named(n, u64::MAX, None);
        done.unwrap();
        let looks = u64::from(n * n);
        // and, for the log, the parts made and each origin of the face with every part
        assert!(
            (looks..=looks + 4 * u64::from(n)).contains(&used),
            "{n}: {used}"
        );
    }
    let (_, all, looks) = named(8, u64::MAX, None);
    for units in [0, 1, 8, 63, 64, all - 1] {
        let (short, ..) = named(8, units, None);
        assert!(
            matches!(short, Err(BooleanError::Exhausted { .. })),
            "{units} of {all}"
        );
    }
    assert!(named(8, all, None).0.is_ok());
    for at in 0..looks {
        let (halted, used, heard) = named(8, u64::MAX, Some(at));
        assert!(
            matches!(halted, Err(BooleanError::Cancelled)),
            "{at} of {looks}"
        );
        assert_eq!(heard, at + 1);
        assert!(at > 0 || used == 0);
    }
}

/// A box from `lo` to `hi`.
fn bar(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    made::block(&at, size, &Document::default()).unwrap().body
}

/// The face of `b` at z = 5 that holds the point `(x, y)`.
fn top_at(b: &Brep, [x, y]: [f64; 2]) -> FaceId {
    let holds = |f: &Face<'_>| {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        let at = p.frame().to_local(Point3::new(x, y, 5.0));
        at.z.abs() < 1e-9 && f.contains_uv(Point2::new(at.x, at.y)) == Some(UvSide::Inside)
    };
    let found: Vec<FaceId> = b.faces().filter(holds).map(Face::id).collect();
    assert_eq!(found.len(), 1, "({x}, {y})");
    found[0]
}

/// Where the face `f` of the first body, or of the second, is in what `done` made, in order.
fn went(done: &scx_brep::op::Done<crate::NoItems>, second: bool, f: FaceId) -> Vec<FaceId> {
    let faces = &done.changes.faces;
    let mut to = if second {
        faces
            .from_operand(scx_brep::Operand::from_raw(1), f)
            .collect()
    } else {
        faces.kept(f)
    };
    to.sort_unstable();
    to
}

/// Bars united with two bosses, about x = 0 and x = 6, whose tops are still one face, each flush with
/// it: the tops are parted, and the top of a bar is followed to the one it lies in, and to no other.
/// So it is for the bar at either boss and for both at once, whichever body is the first, and for the
/// top of a post of the bosses' own body that a bar joins to one of them.
#[test]
fn the_top_of_a_bar_is_followed_to_the_top_it_lies_in() {
    let doc = Document::default();
    let bosses = row(2);
    let left = bar([-5.0, -0.3, -1.0], [-1.5, 0.3, 5.0]);
    let right = bar([7.5, -0.3, -1.0], [11.0, 0.3, 5.0]);
    let unite = |a: &Brep, b: &Brep| {
        let done = boolean(a, b, BooleanOp::Union, &mut PlainCx::new().cx(&doc)).unwrap();
        let full = scx_check::check(
            &done.body,
            &mut PlainCx::new().cx(&doc),
            scx_check::Scope::Full,
        );
        assert!(full.unwrap().is_clean());
        done
    };
    let two = unite(&left, &right).body;
    // on each bar, past its boss
    let on = [[-4.0, 0.0], [10.0, 0.0]];
    let old = top_at(&bosses, [0.0, 0.0]);
    for (bars, there) in [
        (&left, vec![on[0]]),
        (&right, vec![on[1]]),
        (&two, on.to_vec()),
    ] {
        for bars_first in [false, true] {
            let what = format!("{there:?}, the bars first: {bars_first}");
            let done = if bars_first {
                unite(bars, &bosses)
            } else {
                unite(&bosses, bars)
            };
            let mut tops = [[0.0, 2.0], [6.0, 2.0]].map(|p| top_at(&done.body, p));
            tops.sort_unstable();
            assert_ne!(tops[0], tops[1], "{what}");
            for &p in &there {
                let of = top_at(bars, p);
                assert_eq!(
                    went(&done, !bars_first, of),
                    [top_at(&done.body, p)],
                    "{what}, the bar's top at {p:?}"
                );
            }
            assert_eq!(
                went(&done, bars_first, old),
                tops,
                "{what}, the bosses' top"
            );
        }
    }
    // a post of radius 0.5 beside the second boss, its top joined to the bosses' by a bar
    let posted = row_beside(2, &[[11.5, 0.5]]);
    let (post, old) = (top_at(&posted, [11.5, 0.0]), top_at(&posted, [0.0, 0.0]));
    let link = bar([8.5, -0.3, -1.0], [11.5, 0.3, 5.0]);
    for link_first in [false, true] {
        let done = if link_first {
            unite(&link, &posted)
        } else {
            unite(&posted, &link)
        };
        let [near, far] = [[0.0, 0.0], [11.8, 0.0]].map(|p| top_at(&done.body, p));
        let mut both = [near, far];
        both.sort_unstable();
        assert_eq!(
            went(&done, link_first, post),
            [far],
            "{link_first}, the post's top"
        );
        assert_eq!(
            went(&done, link_first, old),
            both,
            "{link_first}, the bosses' top"
        );
        let of = top_at(&link, [10.0, 0.0]);
        assert_eq!(
            went(&done, !link_first, of),
            [far],
            "{link_first}, the bar's top"
        );
    }
}

/// Each loop's boundary is read once, and each hole asked against each outer loop until it is told:
/// what sharing the loops out takes is at least what reading each of them takes, and more for
/// each hole. A short grant ends it as spent and a stop as cancelled.
#[test]
fn the_holes_are_placed_on_the_budget() {
    let doc = Document::default();
    let drilled = |n: u32| {
        (0..n).fold(row(2), |b, i| {
            let at = Point3::new(-1.5 + 0.5 * f64::from(i), 1.0, -3.0);
            let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            let [r, h] = [0.1, 9.0].map(Length::from_mm);
            let drill = made::cylinder(&at, r, h, &doc).unwrap().body;
            let mut plain = PlainCx::new();
            boolean(&b, &drill, BooleanOp::Subtract, &mut plain.cx(&doc))
                .unwrap()
                .body
        })
    };
    // the two tops' outer loops and the holes of the first, as the cut leaves them
    let shared = |n: u32| {
        let (_, body) = parted(&drilled(n), u64::MAX, &Stop::new()).0.unwrap();
        let draft = body.edit();
        let [f, g] = [[0.0, -2.0], [6.0, -2.0]].map(|p| top_at(&body, p));
        let of = |f: FaceId| body.face(f).unwrap().record().loops.clone();
        let loops: Vec<LoopRecord> = of(f).into_iter().chain(of(g)).collect();
        assert_eq!(loops.len(), n as usize + 2);
        let rec = body.face(f).unwrap().record().clone();
        let mut read = 0;
        for lp in &loops {
            let alone = FaceRecord::new(rec.surface.clone(), rec.sides, vec![lp.clone()]);
            PaidRegion::read(alone, &mut |n| {
                read += n;
                Ok::<_, BooleanError>(())
            })
            .unwrap();
        }
        let under = |units: u64, stop: &Stop| {
            let mut budget = Budget::new(units);
            let out = regions(&draft, f, loops.clone(), &mut budget, stop);
            (out.map(|o| o.unwrap().len()), budget.used())
        };
        let (out, all) = under(u64::MAX, &Stop::new());
        assert_eq!(out.unwrap(), 2);
        assert!(
            all >= read + u64::from(n),
            "{n} holes: {all}, and reading them alone {read}"
        );
        for units in 0..all {
            let (short, _) = under(units, &Stop::new());
            assert!(
                matches!(short, Err(BooleanError::Exhausted { .. })),
                "{n} holes: {units} of {all}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let (halted, used) = under(u64::MAX, &stop);
        assert!(matches!(halted, Err(BooleanError::Cancelled)) && used == 0);
        all
    };
    let [none, one, five] = [0, 1, 5].map(shared);
    assert!(
        none < one && five - none >= 4 * (one - none),
        "{none}, {one}, {five}"
    );
}

/// Edges that share an end with the way from (0, 0) to (0.01, 0), their own end a little off it. One that
/// starts on the other side of the way and comes across far from the end is not clear of it, whichever end
/// it shares and whichever way round it is. One that comes across within the zone, or runs outward, is.
#[test]
fn an_edge_that_shares_an_end_is_clear_only_where_it_leaves_there() {
    let way = Way {
        from: Point2::new(0.0, 0.0),
        along: Vec2::new(1.0, 0.0),
        length: 0.01,
        zone: 1e-5,
    };
    // from the shared end, into the way and across it: where the edge starts, and how it goes on
    for (at, d, clear) in [
        ([0.0, -5e-6], [1.0, 0.001], false),
        ([0.0, -5e-6], [1.0, 1.0], true),
        ([0.0, 5e-6], [1.0, 0.001], true),
        ([0.0, 0.0], [1.0, 0.001], true),
        ([5e-6, -5e-6], [-1.0, 0.001], true),
        ([-5e-6, -5e-6], [-1.0, 0.0], true),
        ([2e-5, 0.0], [-1.0, 0.0], false),
    ] {
        for i in 0..8 {
            let (last, mirrored, reversed) = (i & 1 != 0, i & 2 != 0, i & 4 != 0);
            let put = |[x, y]: [f64; 2]| {
                let x = if last { 0.01 - x } else { x };
                Point2::new(x, if mirrored { -y } else { y })
            };
            let [p, q] = [at, [at[0] + d[0], at[1] + d[1]]].map(put);
            let out = Some(if last { 1.0 } else { -1.0 });
            let (ends, shared) = if reversed {
                ([q, p], [None, out])
            } else {
                ([p, q], [out, None])
            };
            let edge = Curve2::Line(Line2::through(ends[0], ends[1]).unwrap());
            let over = Extent1d::new(0.0, 1.0).unwrap();
            let under = |units: u64| {
                let mut budget = Budget::new(units);
                let told = way.is_clear_of(&edge, over, shared, &mut budget, &Stop::new());
                (told, budget.used())
            };
            let (told, all) = under(u64::MAX);
            assert_eq!(told.unwrap(), clear, "{at:?} {d:?}, {i}");
            for units in 0..all {
                let (short, _) = under(units);
                assert!(
                    matches!(short, Err(BooleanError::Exhausted { .. })),
                    "{units} of {all}"
                );
            }
        }
    }
}

/// At an end where the way goes on or turns, as at a seam, no way along is out of it: an edge leaves it to a
/// side, and where it comes across from the other side that is within the zone of the end, either way along.
#[test]
fn an_edge_leaves_an_end_within_a_way_to_a_side() {
    let end = End { at: 0.5, out: 0.0 };
    let leaves = |p: [f64; 2], d: [f64; 2]| end.leaves(1e-5, p.map(Ivl::from), d.map(Ivl::from));
    for along in [1.0, -1.0] {
        assert!(leaves([0.5, 0.0], [along, 1.0]));
        assert!(leaves([0.5, -5e-6], [along, 1.0]));
        assert!(!leaves([0.5, -5e-6], [along, 0.001]));
        assert!(!leaves([0.5, 0.0], [along, 0.0]));
    }
}
