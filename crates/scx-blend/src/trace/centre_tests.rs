// Written for solidcorex. Apache-2.0.
//! [`touches_faces`]: what it accepts, and that all it reads is on the caller's budget and stop.
#![allow(clippy::unwrap_used)]

use std::collections::BTreeMap;
use std::sync::Mutex;

use scx_brep::Document;
use scx_num::frame::Sense;
use scx_surface::blend::Blend;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

use super::*;

/// The stops (by address) that are set once so many units are spent.
static STOPS: Mutex<BTreeMap<usize, u64>> = Mutex::new(BTreeMap::new());

fn key(stop: &Stop) -> usize {
    core::ptr::from_ref(stop).addr()
}

pub(crate) fn sets_the_stop(stop: &Stop, used: u64) {
    let at = STOPS.lock().unwrap().get(&key(stop)).copied();
    if at.is_some_and(|at| used >= at) {
        stop.set();
    }
}

/// What `run` gives on a stop that is set once `at` units are spent.
pub(crate) fn stops_after<T>(at: u64, run: impl FnOnce(&Stop) -> T) -> T {
    let stop = Stop::new();
    STOPS.lock().unwrap().insert(key(&stop), at);
    let got = run(&stop);
    STOPS.lock().unwrap().remove(&key(&stop));
    got
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// Two supporting planes still give an exact station beyond the block.
/// The end of the block belongs to both faces, the extension to neither.
#[test]
fn a_ball_on_the_extended_planes_is_not_a_join() {
    let body = made::block(&Frame::WORLD, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body;
    let edge = body.edges().next().unwrap().id();
    let chain = Chain::new(&body, &[edge]).unwrap();
    let tol = body.resolution().approx();
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let traced = crate::trace::trace(
        &body,
        &chain,
        &crate::Size::Radius(mm(1.0)),
        Section::Circle,
        tol,
        &mut budget,
        &stop,
    )
    .unwrap();
    let run = traced.runs().first().unwrap();
    let blend = run.blend();
    let (_, [start, end]) = curve_of(&body, edge).unwrap();
    for (t, want) in [(start, true), (start - (end - start) * 0.1, false)] {
        let ball = blend
            .station_from(t, blend.supports().each_ref().map(|s| s.rail().point(t)))
            .unwrap();
        assert_eq!(
            touches_faces(&body, run, &ball, tol.mm(), &mut budget, &stop).unwrap(),
            want
        );
        // each face is paid for and the stop polled before it is read, on a miss too
        assert!(matches!(
            touches_faces(&body, run, &ball, tol.mm(), &mut Budget::new(0), &stop),
            Err(TraceError::Exhausted(_))
        ));
        let stopped = Stop::new();
        stopped.set();
        assert!(matches!(
            touches_faces(&body, run, &ball, tol.mm(), &mut budget, &stopped),
            Err(TraceError::Stopped)
        ));
    }
}

/// A plate of 100 by 30 by 10 with one hole of radius 3 whose rim comes 3 near the middle of an
/// edge of the top, and `holes` more far from that edge.
fn perforated(holes: usize) -> Brep {
    let doc = Document::default();
    let q = Point2::new;
    let corners = [q(0.0, 0.0), q(100.0, 0.0), q(100.0, 30.0), q(0.0, 30.0)];
    let outer = (0..4).map(|k| Segment::line(corners[k], corners[(k + 1) % 4]));
    let hole = |o: Point2, r: f64| {
        let [a, b] = [q(o.x + r, o.y), q(o.x - r, o.y)];
        let arc = |a, b| Segment::arc(o, a, b, Sense::Reversed);
        vec![arc(a, b), arc(b, a)]
    };
    let far = (0..holes).map(|k| {
        let (i, j) = (k % 24, k / 24);
        #[allow(clippy::cast_precision_loss)] // a few dozen
        hole(q(4.0 + 4.0 * i as f64, 14.0 + 4.0 * j as f64), 1.0)
    });
    let inner = core::iter::once(hole(q(50.0, 6.0), 3.0)).chain(far);
    let region = Region::new(outer.collect(), inner.collect(), doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(10.0));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// [`perforated`] with nothing kept of what was read of its faces.
fn unread(holes: usize) -> Brep {
    let mut body = perforated(holes);
    body.shed_cells();
    assert!(!body.faces().any(scx_brep::Face::uv_box_is_read));
    body
}

fn is_read(body: &Brep, id: FaceId) -> bool {
    body.face(id).unwrap().uv_box_is_read()
}

/// The edge of the top along x, its run of radius 1, and the ball of radius `r` at its middle.
fn at_the_middle(body: &Brep, r: f64) -> (Run, Station) {
    let edge = body
        .edges()
        .find(|e| {
            let ends = e.ends().map(|v| body.vertex(v).unwrap().point());
            ends.iter().all(|p| p.y == 0.0 && p.z == 10.0)
        })
        .unwrap()
        .id();
    let chain = Chain::new(body, &[edge]).unwrap();
    let traced = crate::trace::trace(
        body,
        &chain,
        &crate::Size::Radius(mm(1.0)),
        Section::Circle,
        body.resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let run = traced.runs().first().unwrap().clone();
    let own = run.blend();
    let ball = Blend::new(
        own.supports().clone(),
        own.spine().clone(),
        Size::Constant(mm(r)),
        Section::Circle,
    )
    .unwrap();
    let (_, [a, b]) = curve_of(body, edge).unwrap();
    let t = 0.5 * (a + b);
    let feet = ball.supports().each_ref().map(|s| s.rail().point(t));
    let ball = ball.station_from(t, feet).unwrap();
    (run, ball)
}

/// What a read of the region of each face of `run` takes, and then the look at `ball`'s foot.
fn told(body: &Brep, run: &Run, ball: &Station) -> [[u64; 2]; 2] {
    let [a, b] = run.faces();
    let [p, q] = ball.uv();
    [(a, p), (b, q)].map(|(id, uv)| {
        let face = body.face(id).unwrap();
        let mut region = Budget::unlimited();
        face.read_region_within(&mut region, &Stop::new()).unwrap();
        let mut look = 0;
        let Ok(_) = face.contains_uv_by(uv, |n| {
            look += n;
            Ok::<_, core::convert::Infallible>(())
        });
        [region.used(), look]
    })
}

/// A support with many holes far from the contact is paid for by all its loops before it is
/// read, and the look at the foot by its steps: twice the holes take about twice the work. The
/// foot lies strictly inside, so no edge is looked for. Every grant below the whole ends in a
/// spent budget and leaves a face it could not pay for unread; a stop ends it within the first
/// face too. The sum and the answer are the same where the faces were read before.
#[test]
fn a_perforated_support_is_paid_for_before_it_is_read() {
    let tol = perforated(0).resolution().approx().mm();
    let stop = Stop::new();
    let mut cost = Vec::new();
    for holes in [24, 48] {
        let body = perforated(holes);
        let (run, ball) = at_the_middle(&body, 1.0);
        let ids = run.faces();
        let parts = told(&body, &run, &ball);
        let whole = 2 + parts.iter().flatten().sum::<u64>();
        let top = usize::from(parts[1][0] > parts[0][0]);
        assert!(parts[top][0] >= 3 * holes as u64, "{parts:?}");
        cost.push(parts[top][0]);
        // the units after which each face's region is paid for
        let first = 1 + parts[0][0];
        let second = first + parts[0][1] + 1 + parts[1][0];
        let grants = (0..16).map(|k| whole * k / 16);
        for grant in grants.chain([1, first - 1, first, second - 1, whole - 1]) {
            for warm in [false, true] {
                let b = unread(holes);
                if warm {
                    let _ = ids.map(|id| b.face(id).unwrap().uv_box());
                }
                let mut budget = Budget::new(grant);
                let got = touches_faces(&b, &run, &ball, tol, &mut budget, &stop);
                assert!(matches!(got, Err(TraceError::Exhausted(_))), "{grant}");
                assert_eq!(is_read(&b, ids[0]), warm || grant >= first, "{grant}");
                assert_eq!(is_read(&b, ids[1]), warm || grant >= second, "{grant}");
            }
        }
        for at in [1, first, first + 1, second, second + 1] {
            let (b, stop) = (unread(holes), Stop::new());
            STOPS.lock().unwrap().insert(key(&stop), at);
            let mut budget = Budget::unlimited();
            let got = touches_faces(&b, &run, &ball, tol, &mut budget, &stop);
            STOPS.lock().unwrap().remove(&key(&stop));
            assert!(matches!(got, Err(TraceError::Stopped)), "{at}");
            assert!(budget.used() < whole, "{at}");
            assert_eq!(is_read(&b, ids[0]), at > 1, "{at}");
            assert_eq!(is_read(&b, ids[1]), at >= second, "{at}");
        }
        let b = unread(holes);
        for warm in [false, true] {
            assert_eq!(is_read(&b, ids[0]), warm);
            let mut budget = Budget::new(whole);
            assert!(touches_faces(&b, &run, &ball, tol, &mut budget, &stop).unwrap());
            assert_eq!(budget.used(), whole, "{warm}");
        }
    }
    assert!(2 * cost[1] > 3 * cost[0], "{cost:?}");
}

/// A foot a thousandth past the rim of a hole is off the face: the look at its side and the
/// search over the face's edges after it are on the same budget, whichever of them a grant ends
/// in, and a stop set in the look keeps the search from starting. The more holes, the more both
/// come to. A foot on the rim itself is on the face.
#[test]
fn a_foot_in_a_hole_is_paid_for_to_the_last_edge() {
    let tol = perforated(0).resolution().approx().mm();
    let stop = Stop::new();
    let mut cost = Vec::new();
    for holes in [24, 48] {
        let body = perforated(holes);
        let (run, rim) = at_the_middle(&body, 3.0);
        assert!(touches_faces(&body, &run, &rim, tol, &mut Budget::unlimited(), &stop).unwrap());
        let (run, ball) = at_the_middle(&body, 3.001);
        let parts = told(&body, &run, &ball);
        let ids = run.faces();
        let top = usize::from(parts[1][0] > parts[0][0]);
        let miss = parts[..=top].iter().map(|p| 1 + p[0] + p[1]).sum::<u64>();
        // each edge of the top one unit: four sides, and two arcs a hole
        let edges = 4 + 2 * (holes as u64 + 1);
        let whole = miss + edges;
        for warm in [false, true] {
            let b = unread(holes);
            if warm {
                let _ = ids.map(|id| b.face(id).unwrap().uv_box());
            }
            let mut budget = Budget::new(whole);
            assert!(!touches_faces(&b, &run, &ball, tol, &mut budget, &stop).unwrap());
            assert_eq!(budget.used(), whole, "{warm}");
            let look = miss - parts[top][1];
            for grant in [look, miss - 1, miss, miss + edges / 2, whole - 1] {
                let mut budget = Budget::new(grant);
                let got = touches_faces(&b, &run, &ball, tol, &mut budget, &stop);
                assert!(matches!(got, Err(TraceError::Exhausted(_))), "{grant}");
            }
            for at in [look + 1, miss] {
                let stop = Stop::new();
                STOPS.lock().unwrap().insert(key(&stop), at);
                let mut budget = Budget::unlimited();
                let got = touches_faces(&b, &run, &ball, tol, &mut budget, &stop);
                STOPS.lock().unwrap().remove(&key(&stop));
                assert!(matches!(got, Err(TraceError::Stopped)), "{at}");
                assert!(budget.used() <= miss, "{at}");
            }
        }
        cost.push(whole);
    }
    assert!(2 * cost[1] > 3 * cost[0], "{cost:?}");
}
