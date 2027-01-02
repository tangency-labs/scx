// Written for solidcorex. Apache-2.0.
//! The tops of bosses in a row written as one face, as a cut across the gaps between them leaves its
//! face: parted at each gap, every reading paid for first. So are their tops under one crown.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::frame::Frame;
use scx_surface::Surface;
use scx_testkit::bodies::made;

use super::*;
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
