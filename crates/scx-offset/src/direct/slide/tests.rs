// Written for solidcorex. Apache-2.0.
//! What reading a cap's rim costs, and that a stop or a spent allowance inside it is told as that.
#![allow(clippy::unwrap_used)]

use super::super::{prepare, waits};
use super::{Brep, CARRIED, Cx, FaceId, FaceSide, Motion, OffsetError, RIM, Request, Surface};
use super::{Vec3, may_carry, slide};
use scx_blend::{BlendAsk, Chamfer, Size};
use scx_brep::Document;
use scx_brep::op::{Event, Scratch, Settings, Trace};
use scx_num::{
    budget::Stop, frame::Frame, math::Affine, units::Length, vector2d::Point2, vector3d::Point3,
};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

/// Counts the phase `name`, and stops the caller at the `at`-th.
struct Watch<'a> {
    stop: &'a Stop,
    name: &'static str,
    at: usize,
    seen: AtomicUsize,
}

impl Trace for Watch<'_> {
    fn event(&self, event: Event) {
        if event == Event::Phase(self.name) && self.seen.fetch_add(1, Relaxed) + 1 == self.at {
            self.stop.set();
        }
    }
}

/// What `f` gives on `limit` units, stopped at the `at`-th phase `name` (0: never), what it
/// charged and how often that phase was reached.
fn asked<T>(
    limit: u64,
    (name, at): (&'static str, usize),
    f: impl FnOnce(&mut Cx<'_>) -> T,
) -> (T, u64, usize) {
    let doc = Document::default();
    let settings = Settings::new().with_budget(limit);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let seen = AtomicUsize::new(0);
    let watch = Watch {
        stop: &stop,
        name,
        at,
        seen,
    };
    let out = f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &watch));
    (out, scratch.charged(), watch.seen.into_inner())
}

fn free<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    asked(u64::MAX, (RIM, 0), f).0
}

/// The flat of `b` at height `z`, looking up.
fn top(b: &Brep, z: f64) -> FaceId {
    let up = |f: &scx_brep::Face<'_>| {
        matches!(f.surface(), Surface::Plane(p)
            if p.frame().z().as_vec().cross(Vec3::Z).length() < 1e-9
                && (p.frame().origin().z - z).abs() < 1e-9)
            && !f.shell(FaceSide::Front).region().is_solid()
    };
    b.faces().find(up).unwrap().id()
}

fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    let p = p.iter().map(|&[x, y]| Point2::new(x, y));
    let next = p.clone().cycle().skip(1);
    p.zip(next).map(|(a, b)| Segment::line(a, b)).collect()
}

fn extruded(
    frame: &Frame,
    outer: &[[f64; 2]],
    holes: &[[[f64; 2]; 4]],
    span: [f64; 2],
    cx: &mut Cx<'_>,
) -> Brep {
    let holes = holes.iter().map(|h| polygon(h)).collect();
    let region = Region::new(polygon(outer), holes, cx.doc.resolution()).unwrap();
    let [from, to] = span.map(Length::from_mm);
    scx_make::extrude(&region, frame, scx_make::Span::new(from, to), cx)
        .unwrap()
        .body
}

/// `b` with the edge through `at` blended.
fn blended(b: &Brep, at: Point3, size: Size, section: Section, cx: &mut Cx<'_>) -> Brep {
    let on = |e: &scx_brep::Edge<'_>| {
        let (a, z) = (e.start().point(), e.end().point());
        ((at - a).length() + (z - at).length() - (z - a).length()).abs() < 1e-9
    };
    let edges = vec![b.edges().find(on).unwrap().id()];
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    scx_blend::blend(b, &[ask], cx).unwrap().done.body
}

/// A plate from height 0 to 1 with 40 square holes through it.
fn perforated(cx: &mut Cx<'_>) -> Brep {
    let holes: Vec<_> = (0..40)
        .map(|i| [f64::from(i % 8) * 2., f64::from(i / 8) * 2.])
        .map(|[x, y]| [[x, y], [x + 1., y], [x + 1., y + 1.], [x, y + 1.]])
        .collect();
    let outer = [[-1., -1.], [16., -1.], [16., 10.], [-1., 10.]];
    extruded(&Frame::WORLD, &outer, &holes, [0., 1.], cx)
}

/// The end of a [`notched`] block.
#[derive(Clone, Copy, PartialEq)]
enum End {
    /// Along the slide.
    Upright,
    /// Slanted from the cap down, so that no motion carries the round along it.
    Leaning,
    /// Upright but for a slant below the cap, which takes a piece of the round's end.
    Undercut,
}

/// A block with its top at 1.3 and the edge at y = 6.9 rounded by 0.25, a ball of 7 about the
/// origin cut out: the sharp edge is out of the ball and the round is not.
fn notched(end: End, cx: &mut Cx<'_>) -> Brep {
    let mm = Length::from_mm;
    let across = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let foot = if end == End::Leaning { 29.475 } else { 15. };
    let side = [[-16., -18.], [foot, -18.], [15., 1.3], [-16., 1.3]];
    let stock = extruded(&across, &side, &[], [-6.9, 17.], cx);
    let edge = Point3::new(0., 6.9, 1.3);
    let b = blended(&stock, edge, Size::Radius(mm(0.25)), Section::Circle, cx);
    let less = |a: &Brep, b: &Brep, cx: &mut Cx<'_>| {
        let cut = scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Subtract, cx);
        cut.unwrap().body
    };
    let ball = scx_make::sphere(&Frame::WORLD, mm(7.), cx).unwrap().body;
    let b = less(&b, &ball, cx);
    if end != End::Undercut {
        return b;
    }
    // the slant crosses the end at the height 1.15, beside the round
    let wedge = [[-11., -20.], [-16.5, 3.265], [-21., 3.265], [-21., -20.]];
    let wedge = extruded(&across, &wedge, &[], [-10., 20.], cx);
    less(&b, &wedge, cx)
}

/// The cap of `b` put on the same flat 0.1 higher, by [`slide`] alone.
fn raised(b: &Brep, cap: FaceId, cx: &mut Cx<'_>) -> Result<bool, OffsetError> {
    let up = Affine::translation(Vec3::Z * 0.1);
    let to = b.face(cap).unwrap().surface().transformed(&up).unwrap().0;
    slide(b, &[cap], Request::Supports(&[(cap, to)]), &[], cx).map(|made| made.is_some())
}

/// A cap declined after its whole rim is read, on any less than that costs, is `Exhausted`, and a
/// stop as the rim is begun is a stop after no more of it.
fn declined(b: &Brep, cap: FaceId) {
    let uses = b.face(cap).unwrap().uses().count() as u64;
    let (whole, paid, seen) = asked(u64::MAX, (RIM, 0), |cx| raised(b, cap, cx));
    assert_eq!((whole, seen), (Ok(false), 1));
    // a use, the two faces at its edge, and each face beside the cap
    assert!(paid >= 4 * uses && paid <= 5 * uses, "{paid} for {uses}");
    assert_eq!(asked(paid, (RIM, 0), |cx| raised(b, cap, cx)).0, Ok(false));
    for limit in [2, uses, 2 * uses, 3 * uses, paid - 1] {
        let (short, spent, seen) = asked(limit, (RIM, 0), |cx| raised(b, cap, cx));
        assert_eq!((short, seen), (Err(OffsetError::Exhausted), 1), "{limit}");
        assert_eq!(spent, limit + 1);
    }
    let (stopped, spent, _) = asked(u64::MAX, (RIM, 1), |cx| raised(b, cap, cx));
    assert_eq!((stopped, spent), (Err(OffsetError::Stopped), 2));
}

/// A cap with many holes, every face beside it a wall: nothing goes along, and all of it is paid.
#[test]
fn a_rim_of_walls_is_paid_as_it_is_read() {
    let b = free(perforated);
    declined(&b, top(&b, 1.));
}

/// The same with a flat bevel, no named one, that is read last and turns the cap down.
#[test]
fn a_rim_turned_down_by_its_last_face_is_paid_too() {
    let b = free(|cx| {
        let size = Size::Chamfer(Chamfer::Equal(Length::from_mm(0.2)));
        let edge = Point3::new(16., 5., 1.);
        blended(&perforated(cx), edge, size, Section::Chord, cx)
    });
    let cap = top(&b, 1.);
    let rim = b.face(cap).unwrap().uses();
    let last = rim.flat_map(|u| u.edge().fins().map(|a| a.face)).max();
    let bevel = |f: scx_brep::Face<'_>| {
        matches!(f.surface(), Surface::Plane(p)
            if (0.1..0.9).contains(&p.frame().z().as_vec().z.abs()))
    };
    assert!(bevel(b.face(last.unwrap()).unwrap()));
    declined(&b, cap);
}

/// A drag of a cap whose sharp edge is out of the ball: its heal is refused, and whether a motion
/// may still build is read on what that left. Too little for it, or a stop inside it, is told as
/// that, not as the old refusal nor as a drag kept for later: where the reading says yes, and
/// where it says no.
#[test]
fn what_is_left_after_a_refused_heal_pays_for_the_question() {
    for (end, phase) in [(End::Upright, CARRIED), (End::Leaning, RIM)] {
        let b = free(|cx| notched(end, cx));
        let cap = top(&b, 1.3);
        let begun = |limit: u64, at: usize| {
            asked(limit, (phase, at), |cx| {
                prepare(&b, &[cap], cx).map(|p| p.turn.err())
            })
        };
        let carried = end == End::Upright;
        let (made, all, seen) = begun(u64::MAX, 0);
        assert_eq!(made.is_ok(), carried);
        let refusal = made.map_or_else(|e| e, |kept| kept.unwrap());
        assert!(waits(&refusal) && seen > 0, "{refusal:?}");
        let ask = |cx: &mut Cx<'_>| may_carry(&b, &[cap], &refusal, cx);
        let (answer, question, _) = asked(u64::MAX, (RIM, 0), ask);
        assert_eq!(answer, Ok(carried));
        assert!(question > 20 && question < all, "{question} of {all}");
        assert_eq!(begun(all, 0).0.is_ok(), carried);
        let (short, _, seen) = begun(all - 1, 0);
        assert_eq!(short.err(), Some(OffsetError::Exhausted));
        assert!(seen > 0);
        // the heal ends in its refusal at each of these
        for less in [2, question / 4, question / 2] {
            let short = begun(all - less, 0).0;
            assert_eq!(short.err(), Some(OffsetError::Exhausted), "{less}");
        }
        let (stopped, spent, _) = begun(u64::MAX, 1);
        assert_eq!(stopped.err(), Some(OffsetError::Stopped));
        assert!(spent > all - question && spent < all);
    }
}

/// A round whose far end turns the question down after all else is read: a no on all of its cost,
/// and on any less `Exhausted`, never a no.
#[test]
fn a_no_at_the_last_end_of_a_round_is_paid_for() {
    use scx_local::{DeleteRefusal, LocalError, LocalRefusal, NoClosure};
    let b = free(|cx| notched(End::Undercut, cx));
    let cap = top(&b, 1.3);
    let round = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
    let refusal = OffsetError::Local(LocalError::Refused(LocalRefusal::Delete(
        DeleteRefusal::GapDoesNotClose {
            faces: b.faces().filter(round).map(scx_brep::Face::id).collect(),
            why: NoClosure::NoMeet,
        },
    )));
    let ask = |limit: u64, at: usize| {
        asked(limit, (CARRIED, at), |cx| {
            may_carry(&b, &[cap], &refusal, cx)
        })
    };
    let (no, all, seen) = ask(u64::MAX, 0);
    assert_eq!((no, seen), (Ok(false), 2));
    assert_eq!(ask(all, 0).0, Ok(false));
    for limit in 0..all {
        assert_eq!(ask(limit, 0).0, Err(OffsetError::Exhausted), "{limit}");
    }
    for at in [1, 2] {
        let (stopped, spent, _) = ask(u64::MAX, at);
        assert_eq!(stopped, Err(OffsetError::Stopped));
        assert!(spent < all);
    }
}

/// The ball parts the round, so two pieces go along: a stop as the second is begun ends a move.
#[test]
fn a_stop_between_two_carried_rounds_ends_the_move() {
    let b = free(|cx| notched(End::Upright, cx));
    let cap = top(&b, 1.3);
    let by = Request::Motion(Motion::Offset(Length::from_mm(0.05)));
    let run = |at| asked(u64::MAX, (CARRIED, at), |cx| slide(&b, &[cap], by, &[], cx));
    let (made, whole, seen) = run(0);
    assert!(made.unwrap().is_some());
    assert_eq!(seen, 2);
    let (first, second) = (run(1), run(2));
    assert_eq!(first.0.unwrap_err(), OffsetError::Stopped);
    assert_eq!(second.0.unwrap_err(), OffsetError::Stopped);
    assert!(first.1 < second.1 && second.1 < whole);
}

#[test]
fn prepared_band_checks_the_current_sweep_and_fixed_ends() {
    let b = free(perforated);
    let pick = [top(&b, 1.)];
    let drag = free(|cx| prepare(&b, &pick, cx)).unwrap();
    let by = |d| Motion::Offset(Length::from_mm(d));
    let first = free(|cx| drag.apply(by(0.5), cx)).unwrap();
    let plan = drag.band.get().unwrap();
    assert!(plan.at(&b, -1.).is_none());
    assert!(plan.at(&b, -1.5).is_none());
    for movement in [
        by(-0.2),
        Motion::Translate(Vec3::Z * 0.7),
        by(-0.8),
        by(0.5),
    ] {
        let fresh = free(|cx| prepare(&b, &pick, cx)).unwrap();
        let apply = |p: &super::super::Prepared<'_>| {
            asked(u64::MAX, (RIM, 0), |cx| p.apply(movement, cx).unwrap())
        };
        let (warm, work, phases) = apply(&drag);
        let (cold, cost, seen) = apply(&fresh);
        assert!(warm.body.same_content(&cold.body));
        assert_eq!(warm.report, cold.report);
        assert_eq!((work, phases), (cost, seen));
    }
    let (stopped, _, _) = asked(u64::MAX, (RIM, 1), |cx| drag.apply(by(0.5), cx));
    assert!(matches!(stopped, Err(OffsetError::Stopped)));
    let (short, _, _) = asked(1, (RIM, 0), |cx| drag.apply(by(0.5), cx));
    assert!(matches!(short, Err(OffsetError::Exhausted)));
    let again = free(|cx| drag.apply(by(0.5), cx)).unwrap();
    assert!(first.body.same_content(&again.body));
}

#[test]
fn a_prepared_band_cannot_sweep_through_another_lump() {
    let b = free(|cx| {
        let square = [[0., 0.], [4., 0.], [4., 4.], [0., 4.]];
        let low = extruded(&Frame::WORLD, &square, &[], [0., 1.], cx);
        let high = extruded(&Frame::WORLD, &square, &[], [2., 3.], cx);
        scx_brep::compound(&[&low, &high], cx.doc).unwrap().0
    });
    let pick = [top(&b, 1.)];
    let saved = super::PreparedBand::new();
    let try_slide = |d: f64, cached| {
        let movement = Request::Motion(Motion::Offset(Length::from_mm(d)));
        free(|cx| super::slide_with(&b, &pick, movement, &[], cached, cx)).unwrap()
    };
    for d in [0.2, 1., 1.5, 3., 0.3] {
        let warm = try_slide(d, Some(&saved));
        let cold = try_slide(d, None);
        assert_eq!(warm.is_some(), d < 1.);
        assert_eq!(warm.is_some(), cold.is_some());
        if let (Some(a), Some(b)) = (warm, cold) {
            assert!(a.body.same_content(&b.body));
            assert_eq!(a.report, b.report);
        }
    }
}
