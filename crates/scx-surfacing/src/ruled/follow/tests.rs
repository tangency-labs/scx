// Written for solidcorex. Apache-2.0.
//! The work before the first ruling is read: paid for, and ended by a short grant or a stop.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_nurbs::{KnotVector, NurbsCurve};

use super::super::clear::{Asked, clear};
use super::super::{
    Edge, RuledStrip, Rulings, StripError, StripRefusal, planned, without_smooth_joints,
};
use super::{Knots, Way, knots_for, rung};

/// A grant of all there is less this much or less sets the stop on the way ([`late`]).
const LATE: u64 = 1 << 32;

/// Asked by [`super::pay`] before each payment: a grant of `u64::MAX - n` sets the stop once `n` is
/// charged.
pub(super) fn late(budget: &Budget, stop: &Stop) {
    let at = u64::MAX - budget.limit();
    if (1..LATE).contains(&at) && budget.used() >= at {
        stop.set();
    }
}

/// A gently bent cubic of `count` spans, smooth at every knot or, `jointed`, with each knot taken
/// three times; moved up by `up`.
fn dense(count: u32, jointed: bool, up: f64) -> NurbsCurve<3> {
    let copies = if jointed { 3 } else { 1 };
    let mut knots = vec![0.0; 4];
    knots.extend((1..count).flat_map(|k| std::iter::repeat_n(f64::from(k), copies)));
    knots.extend([f64::from(count); 4]);
    let points = knots
        .windows(5)
        .map(|w| {
            let t = (w[1] + w[2] + w[3]) / 3.0;
            [t, 0.001 * t * t + up, 0.0]
        })
        .collect();
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
}

/// A block 1 wide.
fn block() -> Brep {
    let sides = [Length::from_mm(1.0); 3];
    let doc = scx_brep::Document::default();
    scx_make::block(&Frame::WORLD, sides, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// An edge of `body` and a face.
fn beside(body: &Brep) -> Edge<'_> {
    Edge {
        id: body.edges().next().unwrap().id(),
        body,
        face: body.faces().next().unwrap().id(),
        runs: true,
    }
}

type Did = Result<bool, StripError>;

/// What `run` charges with no limit. Every grant short of that ends it, and so does every stop set
/// on the way, no more than `most`, its largest payment, after it.
fn ends_where_told(most: u64, run: &dyn Fn(&mut Budget, &Stop) -> Did) -> u64 {
    let mut whole = Budget::unlimited();
    run(&mut whole, &Stop::new()).unwrap();
    let used = whole.used();
    for part in 1..40 {
        let at = used * part / 40;
        let mut short = Budget::new(at);
        let e = run(&mut short, &Stop::new()).unwrap_err();
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted, "{at}: {e}");
        let mut open = Budget::new(u64::MAX - at);
        let e = run(&mut open, &Stop::new());
        if let Err(e) = e {
            assert_eq!(e.kind(), scx_num::error::ErrorKind::Cancelled, "{at}: {e}");
        }
        assert!(open.used() <= at + most, "{at}: {}", open.used());
    }
    used
}

/// A list of handles of a length no round has, for an edge of 4000 knots: the edge's knots are read
/// once and its joints once more, not for each round.
#[test]
fn a_list_no_round_has_costs_one_reading_of_the_knots() {
    let c = dense(4000, false, 0.0);
    // none of its joints is one the face beside it is asked about
    let body = block();
    let edge = beside(&body);
    let used = ends_where_told(c.knots().len() as u64 / 16 + 1, &|budget, stop| {
        Ok(knots_for(&edge, &c, &c, 5, budget, stop)?.is_some())
    });
    assert!(used <= 2 * (c.knots().len() as u64 / 16 + 1), "{used}");
    // one that a round has is made, a payment a knot
    let two = c.points().len() + 4000;
    let made = knots_for(&edge, &c, &c, two, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(made.unwrap().points().len(), two);
}

/// A list of handles saved before the joints were held once more (until 0.12.0) has the knots it was
/// made for, and one of a round of today's has that round's.
#[test]
fn a_list_of_an_earlier_release_keeps_its_knots() {
    let c = dense(4, false, 0.0);
    let body = block();
    let edge = beside(&body);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut knots = Knots::of(&c, &mut budget, &stop).unwrap();
    knots.ask(&c, &edge, &mut budget, &stop).unwrap();
    for (way, k, points) in [
        (Way::Closing, 6, 367),
        (Way::Closing, 2, 55),
        (Way::Straight, 3, 38),
    ] {
        let made = rung(&c, &knots, k, way, &mut budget, &stop).unwrap();
        assert_eq!(made.points().len(), points);
        let read = knots_for(&edge, &c, &c, points, &mut budget, &stop).unwrap();
        assert_eq!(read.unwrap().knots(), made.knots(), "{way:?} {k}");
    }
}

/// The joints of a dense edge are taken out a payment each, and asking whether a dense strip lies on
/// itself is paid before its pieces are cut and copied.
#[test]
fn preparation_of_a_dense_strip_ends_where_told() {
    let c = dense(300, true, 0.0);
    let each = 1 + c.points().len() as u64 / 64;
    ends_where_told(each, &|budget, stop| {
        Ok(without_smooth_joints(&c, 1e-9, budget, stop)?
            .points()
            .len()
            < c.points().len())
    });
    let (base, top) = (dense(300, false, 0.0), dense(300, false, 1.0));
    let asked = Asked {
        base: &base,
        top: &top,
        place: 0,
        along: None,
        given: true,
        plain: false,
        zone: 1e-5,
    };
    // what two of its curves' meetings take, which poll the stop themselves but do not set it here
    ends_where_told(400, &|budget, stop| clear(&asked, budget, stop));
}

/// Ten thousand lists of handles, none given or all empty, are entries to walk and are paid for
/// before the edges, of which there are none, are looked at.
#[test]
fn a_long_list_of_no_handles_is_paid_for() {
    let (doc, body) = (scx_brep::Document::default(), block());
    for list in [None, Some(Vec::new())] {
        let r = RuledStrip {
            handles: vec![list; 10_000],
            ..RuledStrip::new(1.0, Rulings::Normal)
        };
        let ask = |budget: &mut Budget| {
            let made = planned(&body, &[], &r, None, doc.resolution(), budget, &Stop::new());
            made.map(|_| ()).unwrap_err()
        };
        assert_eq!(
            ask(&mut Budget::unlimited()),
            StripError::Refused(StripRefusal::Edges(0))
        );
        let e = ask(&mut Budget::new(624));
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted, "{e}");
        let mut open = Budget::new(u64::MAX - 1);
        open.charge(1).unwrap();
        let e = ask(&mut open);
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Cancelled, "{e}");
        assert_eq!(open.used(), 1);
    }
}
