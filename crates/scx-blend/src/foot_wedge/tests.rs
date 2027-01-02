// Written for solidcorex. Apache-2.0.
//! The wedge's work (row `PF14242`): a budget that ends in the checks of the filled part, and a stop there, come out of
//! the whole blend as themselves.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::{Mutex, PoisonError};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use super::*;
use crate::{BlendOptions, Chamfer, Size, blend_with};

/// One finish of a filled part: what its budget had left before and after.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Finish {
    before: u64,
    after: Option<u64>,
}

/// What a blend's finishes are to do and did, by the address of its stop.
struct Watched {
    stop: usize,
    /// The stop is set as the first of them begins.
    sets: bool,
    seen: Vec<Finish>,
}

static WATCHED: Mutex<Vec<Watched>> = Mutex::new(Vec::new());

fn watched<T>(stop: &Stop, f: impl FnOnce(&mut Watched) -> T) -> Option<T> {
    let key = core::ptr::from_ref(stop).addr();
    let mut all = WATCHED.lock().unwrap_or_else(PoisonError::into_inner);
    all.iter_mut().find(|w| w.stop == key).map(f)
}

/// A finish begins.
pub(super) fn finishing(budget: &Budget, stop: &Stop) {
    watched(stop, |w| {
        w.seen.push(Finish {
            before: budget.remaining(),
            after: None,
        });
        if w.sets {
            stop.set();
        }
    });
}

/// It has ended.
pub(super) fn ended(budget: &Budget, stop: &Stop) {
    watched(stop, |w| {
        if let Some(last) = w.seen.last_mut() {
            last.after = Some(budget.remaining());
        }
    });
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(body: &Brep, p: Point3) -> EdgeId {
    let on = |e: &scx_brep::Edge<'_>| {
        let [a, b] = [e.start().point(), e.end().point()];
        ((p - a).length() + (b - p).length() - (b - a).length()).abs() < 1e-9
    };
    body.edges().find(on).unwrap().id()
}

/// The round, or the chamfer for a chord, of the edge at `p`, under `limit` units, the stop set at the wedge's finish where `sets`; with the
/// finishes seen.
fn blended(
    body: &Brep,
    (p, size, section): (Point3, f64, Section),
    (limit, sets, proofs): (u64, bool, Proofs),
) -> (Result<(Brep, u64), InsertError>, Vec<Finish>) {
    let doc = Document::default();
    let settings = Settings::new().with_budget(limit).with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let key = core::ptr::from_ref(&stop).addr();
    let watch = Watched {
        stop: key,
        sets,
        seen: Vec::new(),
    };
    WATCHED
        .lock()
        .unwrap_or_else(PoisonError::into_inner)
        .push(watch);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![at(body, p)],
        size: match section {
            Section::Circle => Size::Radius(mm(size)),
            _ => Size::Chamfer(Chamfer::Equal(mm(size))),
        },
        section,
    };
    let made = blend_with(body, &[ask], &BlendOptions::default(), &mut cx);
    let mut all = WATCHED.lock().unwrap_or_else(PoisonError::into_inner);
    let mine = all.extract_if(.., |w| w.stop == key).next().unwrap();
    (made.map(|m| (m.done.body, m.done.report.work)), mine.seen)
}

/// An L 12 high, the feet of its inner corner's walls chamfered by 1 and then by 0.8.
fn corner() -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut block = |p: [f64; 3], size: [f64; 3]| {
        let at = Frame::new(Point3::new(p[0], p[1], p[2]), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&at, size.map(mm), &mut cx).unwrap().body
    };
    let all = block([-10.0, -10.0, 0.0], [40.0, 40.0, 12.0]);
    let open = block([0.0, 0.0, -1.0], [31.0, 31.0, 14.0]);
    let mut body = boolean(&all, &open, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    for (p, size) in [
        (Point3::new(15.0, 0.0, 0.0), 1.0),
        (Point3::new(0.0, 15.0, 0.0), 0.8),
    ] {
        let ask = (p, size, Section::Chord);
        let (made, seen) = blended(&body, ask, (u64::MAX, false, Proofs::Sample));
        assert_eq!(seen, [], "a foot's own chamfer fills no wedge");
        body = made.unwrap().0;
    }
    body
}

/// A round and a chamfer of the corner's upright: the checks of the filled part are paid for, one unit less than they
/// need and every smaller grant tried ends the blend as spent, and a stop as they begin ends it as stopped. None goes on
/// to a blend of the part without the wedge.
#[test]
fn a_spent_budget_and_a_stop_in_the_wedge_s_finish_end_the_blend() {
    let body = corner();
    for section in [Section::Circle, Section::Chord] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let ask = (Point3::new(0.0, 0.0, 6.5), 3.0, section);
            let what = format!("{section:?} {proofs:?}");
            let (made, seen) = blended(&body, ask, (u64::MAX, false, proofs));
            let (_, work) = made.unwrap();
            let [Finish { before, after }] = seen[..] else {
                panic!("{what}: {seen:?}");
            };
            let cost = before - after.unwrap();
            assert!(cost > 0, "{what}");
            // what was spent up to the finish, so the least grant that reaches it
            let first = u64::MAX - before;
            assert!(first + cost < work, "{what}: {first} {cost} {work}");
            for short in [1, cost / 2, cost] {
                let limit = first + cost - short;
                let (made, seen) = blended(&body, ask, (limit, false, proofs));
                let kind = made.map(drop).unwrap_err().kind();
                assert_eq!(kind, ErrorKind::Exhausted, "{what}: {short} short");
                assert_eq!(seen.len(), 1, "{what}: {short} short");
                assert_eq!(seen[0].before, cost - short, "{what}");
                assert_eq!(seen[0].after, Some(0), "{what}: {short} short");
            }
            // the whole of it is enough for the finish, and the blend after it has nothing
            let (made, seen) = blended(&body, ask, (first + cost, false, proofs));
            let kind = made.map(drop).unwrap_err().kind();
            assert_eq!(kind, ErrorKind::Exhausted, "{what}");
            assert_eq!(seen[0].before, cost, "{what}");

            let (made, seen) = blended(&body, ask, (u64::MAX, true, proofs));
            let kind = made.map(drop).unwrap_err().kind();
            assert_eq!(kind, ErrorKind::Cancelled, "{what}");
            // one finish, which paid nothing once it was stopped
            let Finish { before, after } = seen[0];
            assert_eq!((seen.len(), after), (1, Some(before)), "{what}");
        }
    }
}

/// The ends of the filled part's finish as the wedge reads them: spent and stopped as themselves, a draft that does not
/// hold as no edit.
#[test]
fn only_a_refused_draft_is_no_edit() {
    let body = corner();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let broken = || {
        let mut d = body.edit();
        let side = body.edges().next().unwrap().id();
        let f = body.edge(side).unwrap().fins().next().unwrap().face;
        d.edit_face(f, |f| {
            for l in &mut f.loops {
                l.uses.retain(|u| u.edge != side);
            }
        })
        .unwrap();
        d
    };
    let refused = finished(broken(), &mut Budget::new(u64::MAX), &cx);
    assert!(matches!(refused, Ok(None)));
    let spent = finished(broken(), &mut Budget::new(0), &cx);
    assert!(matches!(spent, Err(InsertError::Exhausted(_))));
    stop.set();
    let stopped = finished(broken(), &mut Budget::new(u64::MAX), &cx);
    assert!(matches!(stopped, Err(InsertError::Stopped)));
}

/// A plate with 149 holes: each of its loops is paid for before it is read, [`LOOPS`] at a time.
#[test]
fn the_loops_of_a_face_are_paid_for_before_they_are_read() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let corners = [[-1.0, -1.0], [149.0, -1.0], [149.0, 1.0], [-1.0, 1.0]];
    let outline = (0..4).map(|i| {
        let [a, b] = [corners[i], corners[(i + 1) % 4]].map(|[x, y]| Point2::new(x, y));
        Segment::Line { start: a, end: b }
    });
    let holes = (0..149).map(|i| {
        let centre = Point2::new(f64::from(i), 0.0);
        vec![Segment::circle(centre, 0.25, Sense::Forward)]
    });
    let region = Region::new(outline.collect(), holes.collect(), doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(1.0));
    let plate = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx)
        .unwrap()
        .body;
    let f = plate.faces().find(|f| f.loops().len() == 150).unwrap();
    let uses = f.uses().count() as u64;
    let under = |limit: u64| {
        let mut budget = Budget::new(limit);
        let done = pay_uses(f, &mut budget, &cx);
        (done, budget.used())
    };
    let whole = 150 + uses;
    assert!(matches!(under(whole), (Ok(()), used) if used == whole));
    for limit in 0..whole {
        let (done, used) = under(limit);
        assert!(matches!(done, Err(InsertError::Exhausted(_))), "{limit}");
        // no more is read than what one payment past the grant names
        assert!(used <= limit + 2 * LOOPS as u64 + 4, "{limit}: {used}");
    }
    // a grant short of the first block reads no loop
    assert_eq!(under(LOOPS as u64 - 1).1, LOOPS as u64);
    stop.set();
    let mut budget = Budget::new(u64::MAX);
    let done = pay_uses(f, &mut budget, &cx);
    assert!(matches!(done, Err(InsertError::Stopped)));
    assert_eq!(budget.used(), 0);
}
