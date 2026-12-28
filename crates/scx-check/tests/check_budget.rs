// Written for solidcorex. Apache-2.0.
//! The Full check's work is charged to its caller (rows `PF3426`, `PF3380`): it notes what it
//! spent on the context's scratch as any operation does, so a caller metering its own budget
//! across the check is charged it; on a budget short of the check it is clean only where every pair
//! was proved, else exhausted or undecided; and a stop set while it runs ends it cancelled. On a real record: the loft to a tangent tip, whose pole corners are
//! proved by the corner reads that polled nothing before.

#![allow(clippy::unwrap_used, clippy::panic, clippy::trivially_copy_pass_by_ref)]

use std::collections::BTreeMap;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{CheckError, Finding, Findings, Scope, check};
use scx_num::budget::{Budget, Stop};
use scx_num::math::Affine;

use crate::faces_cross_curved_joint::{THROUGH, WHOLE, body as joint};

fn record(doc: &Document) -> Brep {
    scx_record::read_text(
        include_str!("data/loft_tangent_tip.scx.txt"),
        doc,
        scx_record::Limits::default(),
    )
    .unwrap()
}

/// The Full check of `body` under `settings` and `stop`, with the work noted on the scratch.
fn run(
    body: &Brep,
    doc: &Document,
    settings: &Settings,
    stop: &Stop,
) -> (Result<Findings, CheckError>, u64) {
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(doc, settings, &mut scratch, stop, &NoTrace);
    let found = check(body, &mut cx, Scope::Full);
    (found, scratch.charged())
}

#[test]
fn the_check_notes_its_work_and_a_metered_caller_is_charged_it() {
    let doc = Document::default();
    let body = record(&doc);
    let (found, charged) = run(&body, &doc, &Settings::new(), &Stop::new());
    let found = found.unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert!(found.spent.work > 0);
    assert_eq!(charged, found.spent.work);
    // a caller holding its own budget across the check is charged what it spent
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut own = Budget::new(u64::MAX / 2);
    let again = cx
        .metered(&mut own, |cx| check(&body, cx, Scope::Full))
        .unwrap();
    assert_eq!(again, found);
    assert_eq!(own.used(), found.spent.work);
}

/// The check of `body` on `limit` units: whether it is clean, which it may be only with the findings
/// of the check on no limit, `full`. Else it ran out, or what is open is open by name, and no
/// finding is another than the full check's.
fn clean_on(body: &Brep, doc: &Document, limit: u64, full: &Findings) -> bool {
    let settings = Settings::new().with_budget(limit);
    let (got, charged) = run(body, doc, &settings, &Stop::new());
    assert!(charged > 0, "{limit}");
    match got {
        Err(CheckError::Exhausted { limit: l }) => {
            assert_eq!(l, limit);
            false
        }
        Err(e) => panic!("{limit}: {e:?}"),
        Ok(f) => {
            assert_eq!(charged, f.spent.work);
            assert!(
                f.list.iter().all(|x| full.list.contains(x)),
                "{limit}: {f:?}"
            );
            if f.undecided.is_empty() {
                assert_eq!((&f.list, f.class), (&full.list, full.class), "{limit}");
                assert_eq!(f.unchecked, full.unchecked, "{limit}");
                assert!(!f.ran_short(), "{limit}: {f:?}");
            } else {
                assert!(f.ran_short(), "{limit}: open and not for the budget: {f:?}");
            }
            f.is_clean()
        }
    }
}

#[test]
fn a_check_on_a_short_budget_is_clean_only_where_every_pair_was_proved() {
    let doc = Document::default();
    let body = record(&doc);
    let full = run(&body, &doc, &Settings::new(), &Stop::new()).0.unwrap();
    assert!(full.is_clean());
    let whole = full.spent.work;
    let mut seen: BTreeMap<u64, bool> = BTreeMap::new();
    let mut ask = |limit: u64| {
        *seen
            .entry(limit)
            .or_insert_with(|| clean_on(&body, &doc, limit, &full))
    };
    for k in 1..=40 {
        ask(whole * k / 32);
    }
    // the least budget it is clean on, and unit steps about it and about the whole check's
    let (mut open, mut clean) = (1, whole);
    while clean - open > 1 {
        let mid = u64::midpoint(open, clean);
        if ask(mid) {
            clean = mid;
        } else {
            open = mid;
        }
    }
    for by in 0..8 {
        ask(clean - by);
        ask(clean + by);
        ask(whole - by);
        ask(whole + by);
    }
    // the four pairs whose search runs out are proved for less than their search takes
    assert!(clean < whole, "{clean} of {whole}");
    // clean on one budget, it is clean on every larger one
    let wrong: Vec<_> = seen.iter().filter(|&(&l, &c)| c != (l >= clean)).collect();
    assert!(wrong.is_empty(), "from {clean} on: {wrong:?}");
}

/// A wall that starts under a curved sheet's edge and comes up through the sheet fails the check, and
/// is clean on no budget.
#[test]
fn a_body_that_fails_the_check_is_clean_on_no_budget() {
    let doc = Document::default();
    let body = joint(WHOLE, THROUGH, &Affine::IDENTITY, false);
    let full = run(&body, &doc, &Settings::new(), &Stop::new()).0.unwrap();
    let cross = |f: &Finding| matches!(f, Finding::FacesCross { .. });
    assert!(full.list.iter().any(cross), "{full:?}");
    let whole = full.spent.work;
    let coarse = (1..=80).map(|k| whole * k / 64);
    for limit in (1..=64).chain(coarse).chain(whole - 8..=whole + 8) {
        assert!(!clean_on(&body, &doc, limit, &full), "{limit}");
    }
}

#[test]
fn a_stop_set_while_the_check_runs_cancels_it() {
    let doc = Document::default();
    let body = record(&doc);
    let clean = run(&body, &doc, &Settings::new(), &Stop::new()).0.unwrap();
    // checks run one after another while another thread sets the stop: each before it is
    // the clean answer, the one it lands in (or the next) is cancelled, never another answer
    let stop = Stop::new();
    let cancelled = std::thread::scope(|s| {
        let stop = &stop;
        s.spawn(move || {
            std::thread::sleep(std::time::Duration::from_millis(20));
            stop.set();
        });
        loop {
            match run(&body, &doc, &Settings::new(), stop).0 {
                Ok(f) => assert_eq!(f, clean),
                Err(e) => break e,
            }
        }
    });
    assert_eq!(cancelled, CheckError::Cancelled);
}

/// A post of radius 10 and height 17, with a 0.75 chamfer tilted by
/// 0.001 radians after placing the post obliquely. The cylinder ends
/// below 16.27 along its axis. The loose chart box reaches past 21,
/// across the top cap. Checking the extension used up the pair share.
#[test]
fn a_charted_cylinder_stops_short_of_the_cap() {
    let doc = Document::default();
    let body = scx_record::read_text(
        include_str!("data/tilted_chamfer.scx.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap();
    assert!(wall.uv_box().unwrap().y_max() > 17.);
    assert!(wall.uv_enclosure().unwrap().y_max() < 16.27);
    let (found, charged) = run(&body, &doc, &Settings::new(), &Stop::new());
    let found = found.unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, scx_check::Class::Solid);
    assert_eq!(charged, found.spent.work);
}

#[test]
fn a_charted_extent_replays_its_search_and_never_caches_an_interruption() {
    use scx_curve::CurveError;
    let doc = Document::default();
    let read = || {
        scx_record::read_text(
            include_str!("data/tilted_chamfer.scx.txt"),
            &doc,
            scx_record::Limits::default(),
        )
        .unwrap()
    };
    let body = read();
    let cylinder = body
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    let stop = Stop::new();
    let cancelled = Stop::new();
    cancelled.set();
    let wall = body.face(cylinder).unwrap();
    let mut all = Budget::unlimited();
    let expected = wall.uv_enclosure_within(&mut all, &stop).unwrap();
    assert!(expected.unwrap().y_max() < 16.27);
    let work = all.used();
    assert!(work > 1);
    // Saturation of an unlimited caller's counter must not turn
    // a real search into a free read for the next caller.
    let fresh = read();
    let f = fresh.face(cylinder).unwrap();
    let mut saturated = Budget::unlimited();
    saturated.record(u64::MAX);
    assert_eq!(
        f.uv_enclosure_within(&mut saturated, &stop).unwrap(),
        expected
    );
    let mut retry = Budget::new(work);
    assert_eq!(f.uv_enclosure_within(&mut retry, &stop).unwrap(), expected);
    assert_eq!(retry.used(), work);
    for warm in [false, true] {
        for grant in [0, work / 2, work - 1, work] {
            let fresh = read();
            let f = fresh.face(cylinder).unwrap();
            if warm {
                assert_eq!(f.uv_enclosure(), expected);
            }
            let mut budget = Budget::new(grant);
            assert!(matches!(
                f.uv_enclosure_within(&mut budget, &cancelled),
                Err(CurveError::Stopped)
            ));
            assert_eq!(budget.used(), 0);
            let got = f.uv_enclosure_within(&mut budget, &stop);
            if grant < work {
                assert!(matches!(got, Err(CurveError::Exhausted(_))));
                assert_eq!(budget.used(), grant + 1);
            } else {
                assert_eq!(got.unwrap(), expected);
                assert_eq!(budget.used(), work);
            }
            let mut retry = Budget::new(work);
            assert_eq!(f.uv_enclosure_within(&mut retry, &stop).unwrap(), expected);
            assert_eq!(retry.used(), work);
        }
    }
}

/// The post of [`a_charted_cylinder_stops_short_of_the_cap`], read anew: no cell filled.
fn post(doc: &Document) -> Brep {
    scx_record::read_text(
        include_str!("data/tilted_chamfer.scx.txt"),
        doc,
        scx_record::Limits::default(),
    )
    .unwrap()
}

/// Several pairs of one check ask the same wall for its enclosure, and each is charged the
/// search, whoever ran it: a check of a body just read and one of a body whose faces were all
/// asked before spend the same and leave the same pairs open for the same cause, at every
/// limit. None short of what a clean check needs is clean.
#[test]
fn a_check_ends_at_the_same_unit_on_a_body_read_before() {
    let doc = Document::default();
    let full = run(&post(&doc), &doc, &Settings::new(), &Stop::new())
        .0
        .unwrap()
        .spent
        .work;
    for limit in [0, 1, 30, full / 50, full / 8, full / 3, full - 1, full] {
        let settings = Settings::new().with_budget(limit);
        let (cold, warm) = (post(&doc), post(&doc));
        for f in warm.faces() {
            let _ = f.uv_enclosure();
        }
        let first = run(&cold, &doc, &settings, &Stop::new());
        assert_eq!(first, run(&warm, &doc, &settings, &Stop::new()), "{limit}");
        assert_eq!(first, run(&cold, &doc, &settings, &Stop::new()), "{limit}");
        if limit < full / 2 {
            assert!(!first.0.is_ok_and(|f| f.is_clean()), "{limit}");
        }
    }
}

/// Two threads that ask one face at once each pay the whole search, whichever of them stores it,
/// and one that is a unit short is out of budget beside one that is not.
#[test]
fn two_readers_at_once_are_charged_alike() {
    let doc = Document::default();
    let wall = |b: &Brep| {
        b.faces()
            .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
            .unwrap()
            .id()
    };
    let body = post(&doc);
    let mut all = Budget::unlimited();
    let expected = body
        .face(wall(&body))
        .unwrap()
        .uv_enclosure_within(&mut all, &Stop::new())
        .unwrap();
    let work = all.used();
    for _ in 0..20 {
        let body = post(&doc);
        let (at, stop, start) = (wall(&body), Stop::new(), std::sync::Barrier::new(3));
        std::thread::scope(|s| {
            for grant in [work, work - 1, work] {
                let (body, stop, start) = (&body, &stop, &start);
                s.spawn(move || {
                    let mut budget = Budget::new(grant);
                    start.wait();
                    let got = body
                        .face(at)
                        .unwrap()
                        .uv_enclosure_within(&mut budget, stop);
                    assert_eq!(budget.used(), work);
                    if grant < work {
                        assert!(matches!(got, Err(scx_curve::CurveError::Exhausted(_))));
                    } else {
                        assert_eq!(got.unwrap(), expected);
                    }
                });
            }
        });
    }
}
