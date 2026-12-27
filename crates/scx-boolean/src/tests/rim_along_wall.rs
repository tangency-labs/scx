// Written for solidcorex. Apache-2.0.
//! A rim that runs along a wall of the other body all the way is one overlap with it, from end to end,
//! and never two points with nothing said between them (PF10253).
//!
//! Two walls whose rims are so found on each other are left untraced ([`scx_bodyq::rims_show`]), so
//! whatever they have in common has to be beside a span. Two rods of radius 2 end to end, the upper one
//! leaning by some 1e-6 and moved a little across: its rim leans over the plane of the lower one by up to
//! twice that, and stands off the lower wall by the move.

use scx_bodyq::{BodyqError, RimsKnown, RimsShow, meet_at_rims_on_a_plane, rims_show};
use scx_brep::{Brep, Document, Edge, EdgeShape, Face, Use};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_surface::Surface;

use super::face_face::{X, Z, cyl};
use super::whole::{INTERSECT, SUBTRACT, op};
use super::{cuboid, run};
use crate::contact::Span;
use crate::error::BooleanError;
use crate::faceface::LyingRuns;
use crate::geom::{Operands, Side};

const REACH: f64 = 1e-5;

fn wall(body: &Brep) -> Face<'_> {
    body.faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
}

/// The gap that `spans` leave in an edge on a face.
fn gap(spans: &[Span], of: (Side, Edge<'_>, scx_brep::FaceId)) -> Option<f64> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let runs = LyingRuns::of(spans, &mut budget, &stop).unwrap();
    runs.gap(of, &mut budget, &stop).unwrap()
}

/// The edges of `own`'s wall that lie at height 0, and of each whether every one of 65 places along it is
/// within the reach of a place that a span on `other`'s wall holds.
fn rims(a: &Brep, b: &Brep, side: Side) -> Vec<(bool, bool)> {
    let ops = Operands { a, b };
    let found = run(a, b).unwrap();
    let (own, other) = (wall(ops.of(side)), wall(ops.of(side.other())));
    let flat = |u: &Use<'_>| match u.edge().shape() {
        EdgeShape::Curve { curve, interval } => (0..=8).all(|k| {
            let t = interval.min() + interval.length() * f64::from(k) / 8.0;
            curve.point(t).z.abs() < 1e-3
        }),
        EdgeShape::Collapsed => false,
    };
    let read = |u: Use<'_>| {
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return (false, false);
        };
        let spans = || {
            found
                .spans
                .iter()
                .filter(|s| (s.side, s.edge, s.face) == (side, edge.id(), other.id()))
        };
        let turn = core::f64::consts::TAU;
        let held = (0..=64).all(|k| {
            let t = interval.min() + interval.length() * f64::from(k) / 64.0;
            spans().any(|s| {
                [-turn, 0.0, turn].into_iter().any(|by| {
                    let at = (t + by).clamp(s.t.min(), s.t.max());
                    curve.point(at).distance(curve.point(t)) <= REACH
                })
            })
        });
        let gap = gap(&found.spans, (side, edge, other.id()));
        (gap.is_some_and(|g| g <= REACH / 4.0), held)
    };
    own.uses().filter(flat).map(read).collect()
}

/// What the rims of the two walls show, with the spans stage 2 finds and no cut stated.
fn shown(a: &Brep, b: &Brep) -> Option<RimsShow> {
    shown_by(a, b, &run(a, b).unwrap().spans, REACH)
}

/// The same with these spans and at this reach.
fn shown_by(a: &Brep, b: &Brep, spans: &[Span], reach: f64) -> Option<RimsShow> {
    let (on_a, on_b) = (wall(a), wall(b));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let runs = LyingRuns::of(spans, &mut budget, &stop).unwrap();
    let known = RimsKnown {
        cuts: &[],
        lies: &|k, edge, budget, stop| {
            let (side, face) = [(Side::A, on_b), (Side::B, on_a)][k];
            runs.gap((side, edge, face.id()), budget, stop)
        },
    };
    rims_show(on_a, on_b, reach, known, &mut budget, &stop).unwrap()
}

#[test]
fn a_rim_along_a_wall_all_the_way_is_a_span_of_it_from_end_to_end() {
    let doc = Document::default();
    let lower = cyl([0.0, 0.0, -10.0], Z, X, 2.0, 10.0, doc);
    for lean in [5e-7, 1e-6, 2e-6] {
        for by in [0.0, 1e-6, 3e-6, 4.9e-6, 1.2e-5, 3e-5] {
            let upper = cyl([by, 0.0, 0.0], [lean, 0.0, 1.0], X, 2.0, 10.0, doc);
            for (a, b) in [(&lower, &upper), (&upper, &lower)] {
                let near = by < 5e-6;
                // within half the reach the rims show it, and past that the pair is traced
                assert_eq!(shown(a, b), near.then_some(RimsShow::Along), "{lean} {by}");
                for side in Side::BOTH {
                    let rims = rims(a, b, side);
                    assert_eq!(rims, [(near, near)], "{lean} {by} {side:?}");
                }
            }
        }
    }
}

#[test]
fn a_rim_only_partly_on_a_trimmed_wall_shows_nothing() {
    let doc = Document::default();
    let lower = cyl([0.0, 0.0, -10.0], Z, X, 2.0, 10.0, doc);
    let upper = cyl([1e-6, 0.0, 0.0], [1e-6, 0.0, 1.0], X, 2.0, 10.0, doc);
    // Half of the upper rod, and the rod with a notch in its foot. The lower rim lies along the surface of
    // either wall all the way, and on the wall itself for a part of it. A span is cut to the box of the
    // wall and not to its trim, so it runs over the notch; the notch's own edges come to the plane there,
    // and do not lie along the lower wall.
    let half = cuboid([0.0, -5.0, -1.0], [5.0, 5.0, 11.0], doc);
    let half = op(&upper, &half, INTERSECT, doc).unwrap().body;
    let notch = cuboid([1.0, -0.5, -1.0], [5.0, 0.5, 3.0], doc);
    let notched = op(&upper, &notch, SUBTRACT, doc).unwrap().body;
    let below = cuboid([1.0, -0.5, -3.0], [5.0, 0.5, 1.0], doc);
    let lower_notched = op(&lower, &below, SUBTRACT, doc).unwrap().body;
    for (name, cut, spanned) in [("half", &half, false), ("notched", &notched, true)] {
        for (a, b, side) in [(&lower, cut, Side::A), (cut, &lower, Side::B)] {
            assert_eq!(shown(a, b), None, "{name}");
            assert_eq!(rims(a, b, side), [(spanned, spanned)], "{name}");
        }
    }
    // the notch in the other wall, and in both
    for over in [&upper, &notched] {
        assert_eq!(shown(&lower_notched, over), None);
        assert_eq!(shown(over, &lower_notched), None);
    }
}

/// Two rods end to end, and the spans that say all of each rim lies on the other wall.
fn rods_and_spans() -> ([Brep; 2], Vec<Span>) {
    let doc = Document::default();
    let lower = cyl([0.0, 0.0, -10.0], Z, X, 2.0, 10.0, doc);
    let upper = cyl([1e-6, 0.0, 0.0], [1e-6, 0.0, 1.0], X, 2.0, 10.0, doc);
    let spans = run(&lower, &upper).unwrap().spans;
    ([lower, upper], spans)
}

#[test]
fn a_rim_without_a_span_of_its_own_shows_nothing_however_short() {
    let ([lower, upper], spans) = rods_and_spans();
    assert_eq!(
        shown_by(&lower, &upper, &spans, REACH),
        Some(RimsShow::Along)
    );
    // none at all, those of another face only, and a sampled reading
    let elsewhere = (lower.faces().chain(upper.faces()))
        .map(Face::id)
        .find(|&f| f != wall(&lower).id() && f != wall(&upper).id())
        .unwrap();
    let to = |change: fn(&mut Span, scx_brep::FaceId)| {
        let mut out = spans.clone();
        for s in &mut out {
            change(s, elsewhere);
        }
        out
    };
    let others = [vec![], to(|s, f| s.face = f), to(|s, _| s.ranged = true)];
    // at a wide reach too, that a whole rim fits in
    for reach in [REACH, 10.0] {
        for spans in &others {
            assert_eq!(shown_by(&lower, &upper, spans, reach), None, "{reach}");
        }
    }
    for spans in &others {
        for u in wall(&lower).uses() {
            assert_eq!(gap(spans, (Side::A, u.edge(), wall(&upper).id())), None);
        }
    }

    // A run missing from the upper wall's foot, split into edges each shorter than the reach asked for:
    // three notches 4e-3 wide and high, 4e-3 apart, at a reach of 1e-2.
    let doc = Document::default();
    let mut notched = cyl([0.0, 0.0, 0.0], Z, X, 2.0, 10.0, doc);
    for k in [-1.0, 0.0, 1.0] {
        let y = 8e-3 * k;
        let notch = cuboid([1.0, y - 2e-3, -1.0], [5.0, y + 2e-3, 4e-3], doc);
        notched = op(&notched, &notch, SUBTRACT, doc).unwrap().body;
    }
    let found = run(&lower, &notched).unwrap();
    let short = wall(&notched).uses().filter(|u| {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return false;
        };
        let steps = (0..=8).map(|k| interval.min() + interval.length() * f64::from(k) / 8.0);
        let at: Vec<_> = steps.map(|t| curve.point(t)).collect();
        at.windows(2).map(|w| w[0].distance(w[1])).sum::<f64>() < 5e-3
    });
    let (mut held, mut missing) = (0, 0);
    for u in short {
        match gap(&found.spans, (Side::B, u.edge(), wall(&lower).id())) {
            Some(_) => held += 1,
            None => missing += 1,
        }
    }
    // the pieces between the notches, and three edges of each notch: four of the one the seam comes down in
    assert_eq!((held, missing), (2, 10));
    assert_eq!(shown_by(&lower, &notched, &found.spans, 1e-2), None);
    // nothing but the missing spans says so
    let known = RimsKnown {
        cuts: &[],
        lies: &|_, _, _, _| Ok(Some(0.0)),
    };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let ask = [wall(&lower), wall(&notched)];
    let shown = rims_show(ask[0], ask[1], 1e-2, known, &mut budget, &stop).unwrap();
    assert_eq!(shown, Some(RimsShow::Along));
}

#[test]
fn a_gap_between_two_spans_is_told_and_an_end_without_one_is_not_passed() {
    let doc = Document::default();
    let ([lower, upper], spans) = rods_and_spans();
    let rim = |body: &Brep, spans: &[Span], side: Side| -> Span {
        let on = wall(body);
        let mut own = spans.iter().filter(|s| s.side == side);
        *own.find(|s| on.uses().any(|u| u.edge().id() == s.edge))
            .unwrap()
    };
    // a closed rim of radius 2: a stretch left out inside, and one over the vertex
    let whole = rim(&lower, &spans, Side::A);
    let edge = lower.edge(whole.edge).unwrap();
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        panic!("a rim is a curve");
    };
    let part = |of: Span, lo: f64, hi: f64| Span {
        t: Extent1d::new(lo, hi).unwrap(),
        ..of
    };
    let (lo, hi) = (interval.min(), interval.max());
    let ask = |spans: &[Span]| gap(spans, (Side::A, edge, whole.face)).unwrap();
    let near = |g: f64, want: f64| (want..want * 1.01 + 1e-12).contains(&g);
    let inside = ask(&[part(whole, lo, lo + 1.0), part(whole, lo + 1.001, hi)]);
    assert!(near(inside, 2e-3), "{inside}");
    let over = ask(&[part(whole, lo + 1e-3, hi - 2e-3)]);
    assert!(near(over, 6e-3), "{over}");
    assert!(ask(&[part(whole, lo + 1.0, hi + 1.0)]) < 1e-12);
    // what the gap takes is missing from the climb: a part of the reach passes, and the reach does not
    let cut_by = |gap: f64| {
        let mut out = spans.clone();
        for s in &mut out {
            if (s.side, s.edge, s.face) == (whole.side, whole.edge, whole.face) {
                *s = part(whole, lo + gap / 2.0, hi);
            }
        }
        shown_by(&lower, &upper, &out, REACH)
    };
    assert_eq!(cut_by(REACH / 4.0), Some(RimsShow::Along));
    assert_eq!(cut_by(REACH), None);

    // an open edge is not found at an end that no span reaches
    let half = cuboid([0.0, -5.0, -11.0], [5.0, 5.0, 1.0], doc);
    let half = op(&lower, &half, INTERSECT, doc).unwrap().body;
    let spans = run(&half, &upper).unwrap().spans;
    let whole = rim(&half, &spans, Side::A);
    let edge = half.edge(whole.edge).unwrap();
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        panic!("a rim is a curve");
    };
    let (lo, hi) = (interval.min(), interval.max());
    let ask = |lo, hi| gap(&[part(whole, lo, hi)], (Side::A, edge, whole.face));
    assert_eq!(gap(&spans, (Side::A, edge, whole.face)), Some(0.0));
    assert_eq!(ask(lo, hi), Some(0.0));
    assert_eq!(ask(lo + 1e-9, hi), None);
    assert_eq!(ask(lo, hi - 1e-9), None);
}

#[test]
fn a_long_list_of_spans_is_charged_and_stopped() {
    let ([lower, upper], spans) = rods_and_spans();
    let own = spans[0];
    let far = Span {
        side: own.side.other(),
        ..own
    };
    // a list of other edges' spans runs out of a short budget while it is read, and is read once
    let long = vec![far; 5_000];
    let stop = Stop::new();
    let mut short = Budget::new(100);
    let err = LyingRuns::of(&long, &mut short, &stop).err();
    assert!(
        matches!(err, Some(BooleanError::Exhausted { limit: 100 })),
        "{err:?}"
    );
    let mut budget = Budget::unlimited();
    let runs = LyingRuns::of(long.iter().chain([&own]), &mut budget, &stop).unwrap();
    let edge = [&lower, &upper][usize::from(own.side == Side::B)]
        .edge(own.edge)
        .unwrap();
    let mut few = Budget::new(10);
    assert!(
        runs.gap((own.side, edge, own.face), &mut few, &stop)
            .unwrap()
            .is_some()
    );
    // stopped at the fourth
    let mut read = 0;
    let stopped = long.iter().inspect(|_| {
        read += 1;
        if read == 4 {
            stop.set();
        }
    });
    let err = LyingRuns::of(stopped, &mut budget, &stop).err();
    assert!(matches!(err, Some(BooleanError::Cancelled)), "{err:?}");
    assert_eq!(read, 4);

    // The edge's own stretches count too: a caller short of work is told, and one with enough has the
    // pair traced.
    let many: Vec<Span> = spans.iter().flat_map(|s| vec![*s; 5_000]).collect();
    let runs = LyingRuns::of(&many, &mut budget, &Stop::new()).unwrap();
    let ask = |limit: u64, stop: &Stop| {
        let (a, b) = (wall(&lower), wall(&upper));
        let known = RimsKnown {
            cuts: &[],
            lies: &|k, edge, budget, stop| {
                let (side, face) = [(Side::A, b), (Side::B, a)][k];
                runs.gap((side, edge, face.id()), budget, stop)
            },
        };
        rims_show(a, b, REACH, known, &mut Budget::new(limit), stop)
    };
    let err = ask(2_000, &Stop::new());
    assert!(
        matches!(err, Err(BodyqError::Exhausted { limit: 2_000 })),
        "{err:?}"
    );
    assert!(matches!(ask(1_000_000, &Stop::new()), Ok(None)));
    assert!(matches!(ask(1_000_000, &stop), Err(BodyqError::Cancelled)));
}

#[test]
fn a_wall_that_stands_flat_on_the_plane_is_told_at_little_cost() {
    // A quarter round whose rail lies on the plane z = 1, where its wall is level, and a rod that stands
    // on that plane: the climb fails at the rail, and nothing dearer is asked first.
    let doc = Document::default();
    let round = cyl([0.0, -5.0, 0.0], [0.0, 1.0, 0.0], X, 1.0, 10.0, doc);
    let quarter = cuboid([0.0, -6.0, 0.0], [2.0, 6.0, 2.0], doc);
    let round = op(&round, &quarter, INTERSECT, doc).unwrap().body;
    let rod = cyl([0.0, 0.0, 1.0], Z, X, 2.0, 3.0, doc);
    for (a, b) in [(&round, &rod), (&rod, &round)] {
        let mut budget = Budget::unlimited();
        let near = meet_at_rims_on_a_plane(wall(a), wall(b), REACH, &mut budget, &Stop::new());
        assert_eq!(near.unwrap(), None);
        assert!((20..200).contains(&budget.used()), "{}", budget.used());
    }
}
