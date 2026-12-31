// Written for solidcorex. Apache-2.0.
//! What is left between the flanks of a rod's thread and of a hole's, read from their sweeps alone:
//! no face is moved here, so the answers hold whatever the offset makes of its corners. Whole shells
//! are in `tests/thread_land_gone.rs`.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::sync::atomic::{AtomicUsize, Ordering};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, PlainCx};
use scx_make::{Screw, ScrewAxis, screw};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

use super::*;

const LOW: f64 = 4.2;
const HIGH: f64 = 5.0;
const PITCH: f64 = 1.5;

fn bar(from: f64, radius: f64, high: f64, cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(0.0, 0.0, from), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    (scx_make::cylinder(&at, mm(radius), mm(high), cx).unwrap()).body
}

/// `body` less a groove of `turns` turns from the height `from` up, its floor at the radius `floor`
/// and 0.38 wide, its flanks at 30 degrees out to the radius `mouth`.
fn grooved(body: &Brep, [floor, mouth]: [f64; 2], from: f64, turns: f64, cx: &mut Cx<'_>) -> Brep {
    let wide = 0.19 + (mouth - floor).abs() / 3.0_f64.sqrt();
    let corners = [
        [floor, from - 0.19],
        [mouth, from - wide],
        [mouth, from + wide],
        [floor, from + 0.19],
    ]
    .map(Point2::from);
    let next = corners.iter().cycle().skip(1);
    let sides = corners.iter().zip(next).map(|(&a, &b)| Segment::line(a, b));
    let region = Region::new(sides.collect(), vec![], cx.doc.resolution()).unwrap();
    let place = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let motion = Screw {
        pitch: PITCH,
        turns,
        law: vec![],
    };
    let tool = screw(&region, &place, ScrewAxis::of(&place), &motion, cx).unwrap();
    (boolean(body, &tool.body, BooleanOp::Subtract, cx).unwrap()).body
}

/// A rod with a groove from end to end.
pub(in crate::thread_bands) fn threaded(cx: &mut Cx<'_>) -> Brep {
    let rod = bar(0.0, HIGH, 4.0, cx);
    grooved(&rod, [LOW, HIGH + 0.1], -PITCH, 4.9, cx)
}

/// The land left of `body` where every face goes `wall` into it; `None` where no two flanks meet.
fn land(body: &Brep, wall: f64) -> Option<Land> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let work = &mut Work {
        budget: &mut budget,
        stop: &stop,
    };
    flanks_meet(body, |_| -wall, work).unwrap().map(|m| m.land)
}

#[test]
fn the_land_is_read_from_the_sweeps_before_a_face_is_moved() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let rod = threaded(cx);
    // the crest keeps the resolution up to 0.1696345, the root up to 0.9665042
    for (wall, left) in [
        (0.1, None),
        (0.16963, None),
        (0.16964, Some(Land::InPart)),
        (0.9, Some(Land::InPart)),
        (0.9665, Some(Land::InPart)),
        (0.96651, Some(Land::Gone)),
        (1.1, Some(Land::Gone)),
    ] {
        assert_eq!(land(&rod, wall), left, "rod, wall {wall}");
    }
    let hole = {
        let (outer, inner) = (bar(0.0, 9.0, 4.0, cx), bar(-1.0, LOW, 6.0, cx));
        (boolean(&outer, &inner, BooleanOp::Subtract, cx).unwrap()).body
    };
    let hole = grooved(&hole, [HIGH, LOW - 0.1], -PITCH, 4.9, cx);
    for (wall, left) in [
        (0.1, None),
        (0.4, Some(Land::InPart)),
        (1.2, Some(Land::Gone)),
    ] {
        assert_eq!(land(&hole, wall), left, "hole, wall {wall}");
    }
    // less than a turn has no neighbour
    let short = bar(0.0, HIGH, 8.0, cx);
    let short = grooved(&short, [LOW, HIGH + 0.1], 3.5, 0.6, cx);
    assert_eq!(land(&short, 0.3), None);
}

/// By the section moved by hand the land is exactly the resolution at the wall 0.169634517675304, and
/// thinner by 1.15 of what a wall is more. Nearer to it than the widths are enclosed neither is said.
#[test]
fn the_limit_is_the_resolution_itself() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let rod = threaded(cx);
    let limit = 0.169_634_517_675_304;
    assert_eq!(land(&rod, limit - 5.0e-11), None);
    assert_eq!(land(&rod, limit), Some(Land::Unread));
    // 5e-12 thinner than the resolution
    assert_eq!(land(&rod, 0.169_634_517_679_626), Some(Land::InPart));
    assert_eq!(land(&rod, limit + 5.0e-11), Some(Land::InPart));
}

/// Every grant short of what a reading takes ends it, and so does a stop.
#[test]
fn a_reading_pays_before_it_reads() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let rod = threaded(cx);
    let stop = Stop::new();
    let read = |budget: &mut Budget, stop: &Stop| {
        let work = &mut Work { budget, stop };
        let met = flanks_meet(&rod, |_| -1.1, work)?.unwrap();
        assert_eq!(met.land, Land::Gone);
        assert!(met.radii[0] <= LOW - 1.1 && HIGH - 1.1 <= met.radii[1]);
        super::super::turned::runs_through(&rod, &met, work)
    };
    let mut whole = Budget::unlimited();
    assert!(read(&mut whole, &stop).unwrap());
    let took = whole.used();
    for grant in [0, 1, 2, 3, took / 4, took / 2, took - 8, took - 1] {
        let short = read(&mut Budget::new(grant), &stop);
        assert!(
            matches!(short, Err(OffsetError::Exhausted)),
            "{grant} of {took}"
        );
    }
    assert!(read(&mut Budget::new(took), &stop).unwrap());
    // a stop set in the middle: at the first, the third and the last face the reading asks of
    let asked = AtomicUsize::new(0);
    let late = |at: usize| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        asked.store(0, Ordering::Relaxed);
        let moved = |_| {
            if asked.fetch_add(1, Ordering::Relaxed) + 1 == at {
                stop.set();
            }
            -1.1
        };
        let work = &mut Work {
            budget: &mut budget,
            stop: &stop,
        };
        flanks_meet(&rod, moved, work).map(|met| met.is_some())
    };
    assert!(late(0).unwrap());
    for at in [1, 3, asked.load(Ordering::Relaxed)] {
        let stopped = late(at);
        assert!(matches!(stopped, Err(OffsetError::Stopped)), "at {at}");
    }
    stop.set();
    let stopped = read(&mut Budget::unlimited(), &stop);
    assert!(matches!(stopped, Err(OffsetError::Stopped)));
}

/// What the reading took is told where the offset after it is refused.
#[test]
fn a_refused_offset_tells_what_its_reading_took() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let rod = threaded(cx);
    // the top moved past the foot
    let top = (rod.faces())
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().z > 3.0))
        .unwrap()
        .id();
    let asks = [(top, Length::from_mm(-9.0))];
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let work = &mut Work {
        budget: &mut budget,
        stop: &stop,
    };
    assert!(
        flanks_meet(&rod, |f| if f == top { -9.0 } else { 0.0 }, work)
            .unwrap()
            .is_none()
    );
    let read = budget.used();
    assert!(read > 0);
    let before = cx.scratch.unreported();
    let made = crate::join::faces_moved(&rod, &asks, crate::Join::Extend, cx);
    assert!(made.is_err());
    let alone = cx.scratch.unreported() - before;
    let before = cx.scratch.unreported();
    assert!(crate::join::offset_faces_looked(&rod, &asks, cx).is_err());
    assert_eq!(cx.scratch.unreported() - before, alone + read);
    // asked by itself it looks for a notched bevel as well, 9 units here
    let before = cx.scratch.unreported();
    assert!(crate::join::offset_faces_by(&rod, &asks, crate::Join::Extend, cx).is_err());
    assert_eq!(cx.scratch.unreported() - before, alone + read + 9);
}
