// Written for solidcorex. Apache-2.0.
//! On a drum of many sides: the answers are those of a search of every run in turn, the work grows
//! with the chain, and a short grant or a stop ends it at any step.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Mutex;

use super::{Halt, Link, NextRuns};
use crate::EdgePieces;
use scx_brep::{Brep, Document, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made;

/// The searches stopped during their walks, each known by its own [`Stop`], and how many more steps
/// it takes before that is set.
static LEFT: Mutex<Vec<(usize, usize)>> = Mutex::new(Vec::new());

/// Sets `stop` at the step [`stopped_at`] says.
pub(super) fn tick(stop: &Stop) {
    let key = std::ptr::from_ref(stop) as usize;
    if let Some(run) = LEFT.lock().unwrap().iter_mut().find(|r| r.0 == key) {
        match run.1.checked_sub(1) {
            Some(left) => run.1 = left,
            None => stop.set(),
        }
    }
}

/// `run` with its `stop` set at its step `steps`.
fn stopped_at<T>(stop: &Stop, steps: usize, run: impl FnOnce() -> T) -> T {
    let key = std::ptr::from_ref(stop) as usize;
    LEFT.lock().unwrap().push((key, steps));
    let out = run();
    LEFT.lock().unwrap().retain(|r| r.0 != key);
    out
}

/// A run over some edges between two faces.
struct Over(EdgePieces, [FaceId; 2]);

impl Link for Over {
    fn over(&self) -> &EdgePieces {
        &self.0
    }

    fn on(&self) -> [FaceId; 2] {
        self.1
    }
}

/// A drum of `n` sides and the edges round its top, each after the one it shares a vertex with; the
/// top, and one of its sides.
fn drum(n: usize) -> (Brep, Vec<EdgeId>, [FaceId; 2]) {
    let doc = Document::default();
    let turn = |i: usize| core::f64::consts::TAU * f64::from(u32::try_from(i % n).unwrap());
    let at = |i: usize| {
        let a = turn(i) / f64::from(u32::try_from(n).unwrap());
        Point2::new(100.0 * fmath::cos(a), 100.0 * fmath::sin(a))
    };
    let outer = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
    let body = made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body;
    let round = |f: FaceId| (body.edges().filter(|e| e.fins().any(|u| u.face == f))).count();
    let top = (body.faces().map(scx_brep::Face::id))
        .find(|f| round(*f) == n)
        .unwrap();
    let mut left: Vec<EdgeId> = (body.edges())
        .filter(|e| e.fins().any(|f| f.face == top))
        .map(scx_brep::Edge::id)
        .collect();
    let mut ring = vec![left.pop().unwrap()];
    while !left.is_empty() {
        let ends = body.edge(ring[ring.len() - 1]).unwrap().ends();
        let k = (left.iter()).position(|e| {
            body.edge(*e)
                .unwrap()
                .ends()
                .iter()
                .any(|v| ends.contains(v))
        });
        ring.push(left.swap_remove(k.unwrap()));
    }
    let side = body
        .faces()
        .map(scx_brep::Face::id)
        .find(|f| *f != top)
        .unwrap();
    (body, ring, [top, side])
}

/// What a search of every run in turn finds: the first that shares no edge with run `k`, lies on
/// `face` and ends at `v`.
fn in_turn(body: &Brep, runs: &[Over], k: usize, face: FaceId, v: VertexId) -> Option<usize> {
    runs.iter().enumerate().position(|(i, r)| {
        i != k
            && !runs[k].0.meets(&r.0)
            && r.1.contains(&face)
            && r.0.ends(body).is_some_and(|x| x.contains(&v))
    })
}

fn asked(
    next: &mut NextRuns<'_, Over>,
    (k, face, v): (usize, FaceId, VertexId),
    budget: &mut Budget,
) -> Result<Option<usize>, Halt> {
    next.apart(k, face, v, |_, _| true, budget, &Stop::new())
}

/// Runs of one, two and three edges that overlap here and there, one of them no single stretch.
#[test]
fn the_answers_are_those_of_a_search_in_turn() {
    let (b, ring, [top, side]) = drum(14);
    let mut runs: Vec<Over> = Vec::new();
    for (i, long) in [1, 2, 3, 1, 1, 2, 3, 2, 1, 3, 2].into_iter().enumerate() {
        let edges = &ring[i..i + long];
        let on = [[top, side], [side, top], [top, top]][i % 3];
        runs.push(Over(EdgePieces::over(edges), on));
    }
    runs.push(Over(EdgePieces::over(&[ring[0], ring[7]]), [top, side]));
    runs.push(Over(EdgePieces::over(&ring[12..]), [top, side]));
    runs.push(Over(EdgePieces::over(&ring[12..13]), [side, side]));
    let mut next = NextRuns::new(&b, &runs);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (mut found, mut none) = (0, 0);
    for k in 0..runs.len() {
        let ends = next.ends(k, &mut budget, &stop);
        assert_eq!(ends, Ok(runs[k].0.ends(&b)), "{k}");
        for face in [top, side] {
            for v in b.vertices().map(scx_brep::Vertex::id) {
                let want = in_turn(&b, &runs, k, face, v);
                let got = asked(&mut next, (k, face, v), &mut budget).unwrap();
                assert_eq!(got, want, "{k} {face:?} {v:?}");
                *(if got.is_some() { &mut found } else { &mut none }) += 1;
                for edge in [ring[2], ring[13], runs[k].0.lead()] {
                    let taken =
                        |r: &Over, end: usize| r.0.ends(&b).unwrap()[end] == v && r.1[0] == top;
                    let want = runs.iter().enumerate().position(|(i, r)| {
                        let at = r.0.ends(&b).and_then(|x| x.iter().position(|w| *w == v));
                        i != k
                            && !r.0.covers(edge)
                            && r.1.contains(&face)
                            && at.is_some_and(|end| taken(r, end))
                    });
                    let got = next
                        .off(k, edge, face, v, taken, &mut budget, &stop)
                        .unwrap();
                    assert_eq!(got, want, "{k} {edge:?} {face:?} {v:?}");
                }
            }
        }
    }
    assert!(found > 20 && none > 20, "{found} {none}");
    let v = b.edge(ring[0]).unwrap().ends()[0];
    assert_eq!(
        asked(&mut next, (runs.len(), top, v), &mut budget),
        Ok(None)
    );
}

/// What asking takes, all of `asks` on one index.
fn work(b: &Brep, runs: &[Over], asks: &[(usize, FaceId, VertexId)]) -> u64 {
    let mut next = NextRuns::new(b, runs);
    let grant = 1 << 40;
    let mut budget = Budget::new(grant);
    for &ask in asks {
        asked(&mut next, ask, &mut budget).unwrap();
    }
    grant - budget.remaining()
}

/// Each link of a long chain asks at both its ends for a face no run lies on, and for its own, where
/// its neighbour is.
#[test]
fn many_links_that_find_none_are_read_in_proportion() {
    let cost = |n: usize| {
        let (b, ring, [top, side]) = drum(n);
        let runs: Vec<Over> = (ring.iter())
            .map(|&e| Over(EdgePieces::from(e), [top, top]))
            .collect();
        let at = |face| -> Vec<_> {
            (0..n)
                .flat_map(|k| b.edge(ring[k]).unwrap().ends().map(|v| (k, face, v)))
                .collect()
        };
        [work(&b, &runs, &at(side)), work(&b, &runs, &at(top))]
    };
    let (few, many) = (cost(50), cost(200));
    for (few, many) in few.into_iter().zip(many) {
        assert!(few >= 100 && many <= 4 * few, "{few} {many}");
    }
}

/// Two halves of the drum's top, each one link of many edges, with nothing in common but where they end.
fn halves(n: usize) -> (Brep, Vec<Over>, (usize, FaceId, VertexId)) {
    let (b, ring, [top, side]) = drum(2 * n);
    let runs: Vec<Over> = (ring.chunks(n))
        .map(|half| Over(EdgePieces::over(half), [top, side]))
        .collect();
    let v = runs[0].0.ends(&b).unwrap()[1];
    (b, runs, (0, top, v))
}

#[test]
fn two_long_links_apart_are_compared_in_proportion() {
    let cost = |n: usize| {
        let (b, runs, ask) = halves(n);
        let mut next = NextRuns::new(&b, &runs);
        assert_eq!(asked(&mut next, ask, &mut Budget::unlimited()), Ok(Some(1)));
        work(&b, &runs, &[ask])
    };
    let (short, long) = (cost(50), cost(200));
    assert!(short >= 100 && long <= 4 * short, "{short} {long}");
}

/// Every grant under the work, and a stop at every step of it: none is taken for "no such run".
#[test]
fn a_short_grant_and_a_stop_end_the_search_anywhere() {
    let (b, runs, ask @ (k, face, v)) = halves(40);
    let all = work(&b, &runs, &[ask]);
    let on = |grant| asked(&mut NextRuns::new(&b, &runs), ask, &mut Budget::new(grant));
    assert_eq!(on(all), Ok(Some(1)));
    for grant in 0..all {
        assert!(matches!(on(grant), Err(Halt::Exhausted(_))), "{grant}");
    }
    for steps in 0..usize::try_from(all).unwrap() {
        let (stop, mut budget) = (Stop::new(), Budget::unlimited());
        let got = stopped_at(&stop, steps, || {
            NextRuns::new(&b, &runs).apart(k, face, v, |_, _| true, &mut budget, &stop)
        });
        assert_eq!(got, Err(Halt::Stopped), "{steps}");
    }
}

/// The runs at one vertex `v` of a drum: run 0 goes over two edges to it, and the others end there
/// too. Run 1 goes over the second of those edges alone, run 2 over the first and on to it by the
/// second, run 3 lies on another pair of faces, and five more are longer and longer the other way,
/// their faces in turn in either order. With run 0's first edge, the faces and `v`.
fn at_one_vertex() -> (Brep, Vec<Over>, (EdgeId, [FaceId; 2], VertexId)) {
    let (b, ring, [top, side]) = drum(14);
    let to = [ring[13], ring[0]];
    let mut runs = vec![
        Over(EdgePieces::over(&to), [top, side]),
        Over(EdgePieces::over(&to[1..]), [top, side]),
        Over(EdgePieces::over(&to), [side, top]),
        Over(EdgePieces::over(&ring[1..2]), [top, top]),
    ];
    for long in 1..6 {
        let on = [[top, side], [side, top]][long % 2];
        runs.push(Over(EdgePieces::over(&ring[1..=long]), on));
    }
    let v = runs[0].0.ends(&b).unwrap()[1];
    (b, runs, (to[0], [top, side], v))
}

/// Every run that counts is read, whichever way round its faces are, and one that reads none or
/// something else leaves no answer, the last one too; those that do not count change nothing.
#[test]
fn an_answer_all_must_agree_on_is_asked_of_all() {
    let (b, runs, (edge, [top, side], v)) = at_one_vertex();
    let mut next = NextRuns::new(&b, &runs);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut ask = |faces, says: &dyn Fn(usize) -> Option<u8>| {
        let read = |r: &Over| says(runs.iter().position(|x| std::ptr::eq(x, r)).unwrap());
        next.agreed(0, edge, faces, v, read, &mut budget, &stop)
    };
    for faces in [[top, side], [side, top]] {
        assert_eq!(ask(faces, &|_| Some(7)), Ok(Some(7)));
        for odd in 0..runs.len() {
            // the run itself, the one over its first edge, the one on other faces
            let counts = ![0, 2, 3].contains(&odd);
            let want = Ok((!counts).then_some(7));
            for said in [Some(8), None] {
                let got = ask(faces, &|i| if i == odd { said } else { Some(7) });
                assert_eq!(got, want, "{faces:?} {odd} {said:?}");
            }
        }
    }
    assert_eq!(ask([side, side], &|_| Some(7)), Ok(None));
}

/// The last run read says otherwise: a short grant or a stop anywhere before it is told as that,
/// neither as the others' answer nor as none.
#[test]
fn a_late_disagreement_is_not_told_from_a_part_of_the_runs() {
    let (b, runs, (edge, faces, v)) = at_one_vertex();
    let last = runs.len() - 1;
    let read = |r: &Over| Some(std::ptr::eq(r, &raw const runs[last]));
    let on = |budget: &mut Budget, stop: &Stop| {
        NextRuns::new(&b, &runs).agreed(0, edge, faces, v, read, budget, stop)
    };
    let grant = 1 << 40;
    let mut budget = Budget::new(grant);
    assert_eq!(on(&mut budget, &Stop::new()), Ok(None));
    let all = grant - budget.remaining();
    assert_eq!(on(&mut Budget::new(all), &Stop::new()), Ok(None));
    for steps in 0..all {
        let got = on(&mut Budget::new(steps), &Stop::new());
        assert!(matches!(got, Err(Halt::Exhausted(_))), "{steps}");
        let stop = Stop::new();
        let got = stopped_at(&stop, usize::try_from(steps).unwrap(), || {
            on(&mut Budget::unlimited(), &stop)
        });
        assert_eq!(got, Err(Halt::Stopped), "{steps}");
    }
}

/// Each link of a long chain asks at both its ends for a pair of faces no run lies on: the runs
/// elsewhere are not read again for it, and none is asked.
#[test]
fn runs_elsewhere_are_not_read_for_an_answer_all_must_agree_on() {
    let cost = |n: usize| {
        let (b, ring, [top, side]) = drum(n);
        let runs: Vec<Over> = (ring.iter())
            .map(|&e| Over(EdgePieces::from(e), [top, top]))
            .collect();
        [[side, top], [top, side]].map(|faces| {
            let mut next = NextRuns::new(&b, &runs);
            let grant = 1 << 40;
            let mut budget = Budget::new(grant);
            for (k, &edge) in ring.iter().enumerate() {
                for v in b.edge(edge).unwrap().ends() {
                    let read = |_: &Over| -> Option<u8> { panic!("a run on other faces is read") };
                    let got = next.agreed(k, edge, faces, v, read, &mut budget, &Stop::new());
                    assert_eq!(got, Ok(None));
                }
            }
            grant - budget.remaining()
        })
    };
    for (few, many) in cost(50).into_iter().zip(cost(200)) {
        assert!(few >= 100 && many <= 4 * few, "{few} {many}");
    }
}
