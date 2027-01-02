// Written for solidcorex. Apache-2.0.
//! What [`first`] spent is in its report and in the scratch, built or not.

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;

use std::sync::atomic::{AtomicBool, Ordering};

use scx_make::{Span, extrude};
use scx_num::error::ErrorKind;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

use super::*;
use crate::corner::{CornerAt, EdgeTurn};

/// `f` with geometry promotion off, each step on `limit` units, and what it noted in the scratch.
fn noted<T>(limit: Option<u64>, f: impl FnOnce(&mut Cx<'_>) -> T) -> (T, u64) {
    let doc = Document::default();
    let mut settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_geometry_promotion_disabled(true);
    if let Some(limit) = limit {
        settings = settings.with_budget(limit);
    }
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let made = f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    (made, scratch.charged())
}

/// A ball of radius `10 sqrt 2` cut off at `y = 10` and at `z = 10`, every face a net, its two rims
/// that touch rounded by 1: the work of the report is the work noted. On a part of that work
/// nothing is built, and what was spent is noted all the same.
#[test]
fn the_work_is_noted_built_or_not() {
    let mm = Length::from_mm;
    let (smooth, _) = noted(None, |cx| {
        let corner = Frame::new(Point3::new(-20.0, -20.0, -20.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&corner, [40.0, 30.0, 30.0].map(mm), cx).unwrap();
        let ball = scx_make::sphere(&Frame::WORLD, mm(200.0_f64.sqrt()), cx).unwrap();
        let both = boolean(&block.body, &ball.body, BooleanOp::Intersect, cx);
        both.unwrap().body
    });
    let edges = (smooth.faces())
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .flat_map(|f| f.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .collect();
    let body = scx_bodyq::nurbs_twin(&smooth, &[]).unwrap().body;
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let opts = BlendOptions::default();
    let (made, charged) = noted(None, |cx| first(&body, &asks, &opts, cx));
    let work = made.unwrap().unwrap().done.report.work;
    assert_eq!(work, charged);
    for part in [4, 2] {
        let limit = work - work / part;
        let (made, charged) = noted(Some(limit), |cx| first(&body, &asks, &opts, cx));
        let refused = made.map(|m| m.is_ok());
        assert!(
            matches!(
                refused,
                Err(InsertError::Exhausted(_) | InsertError::Plan(PlanError::Exhausted(_)))
            ),
            "{limit}: {refused:?}"
        );
        assert!(charged > limit, "{limit}: {charged}");
    }
}

/// What `walk` costs. It ends out of budget on four shorter grants, before anything is spent at a stop
/// set before it, and at one set while it goes on, which another thread does after one whole walk.
#[allow(clippy::disallowed_types)] // the clock only spreads the stops over the walk; no cost or answer reads it
pub(crate) fn paid_and_polled(
    walk: &(dyn Fn(&mut Budget, &Stop) -> Result<(), ErrorKind> + Sync),
) -> u64 {
    let mut budget = Budget::unlimited();
    walk(&mut budget, &Stop::new()).unwrap();
    let cost = budget.used();
    for limit in [0, 1, cost / 2, cost - 1] {
        let said = walk(&mut Budget::new(limit), &Stop::new());
        assert_eq!(said, Err(ErrorKind::Exhausted), "{limit} of {cost}");
    }
    let start = std::time::Instant::now();
    walk(&mut Budget::new(cost), &Stop::new()).unwrap();
    let whole = start.elapsed();
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::unlimited();
    assert_eq!(walk(&mut budget, &stop), Err(ErrorKind::Cancelled));
    assert_eq!(budget.used(), 0);
    let inside = (0..20_000_u32).any(|k| {
        let (stop, begun) = (Stop::new(), AtomicBool::new(false));
        let used = std::thread::scope(|s| {
            s.spawn(|| {
                while !begun.load(Ordering::Relaxed) {
                    std::thread::yield_now();
                }
                // somewhere in the next walk, however long one takes
                let begun = std::time::Instant::now();
                while begun.elapsed() < whole * (1 + 5 * k % 8) / 8 {
                    core::hint::spin_loop();
                }
                stop.set();
            });
            loop {
                let late = stop.is_set();
                let mut budget = Budget::unlimited();
                if let Err(said) = walk(&mut budget, &stop) {
                    assert_eq!(said, ErrorKind::Cancelled);
                    break budget.used();
                }
                assert!(!late, "a stop set before the walk was not heard");
                begun.store(true, Ordering::Relaxed);
            }
        });
        used > 0 && used < cost
    });
    assert!(inside, "no stop was heard inside the walk");
    cost
}

/// The 20 mm cube.
fn cube() -> Brep {
    let mm = Length::from_mm;
    noted(None, |cx| {
        let made = scx_make::block(&Frame::WORLD, [20.0; 3].map(mm), cx);
        made.unwrap().body
    })
    .0
}

fn asked_at_1(edges: Vec<EdgeId>) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    }]
}

/// What the search costs by itself: a unit an ask, a unit an edge asked, and a unit for each edge at a
/// vertex of theirs, a vertex that two of them share once.
#[test]
fn the_search_costs_the_edges_it_reads() {
    let body = cube();
    let all: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let apart = |a: EdgeId, b: EdgeId| {
        let [a, b] = [a, b].map(|e| body.edge(e).unwrap().ends());
        a.iter().all(|v| !b.contains(v))
    };
    let far = *all.iter().find(|&&e| apart(all[0], e)).unwrap();
    for (edges, vertices) in [(vec![all[0]], 2), (vec![all[0], far], 4), (all.clone(), 8)] {
        let asks = asked_at_1(edges.clone());
        let costs = 1 + edges.len() as u64 + 3 * vertices;
        let mut budget = Budget::unlimited();
        let found = searched(&body, &asks, &mut budget, &Stop::new());
        assert!(found.unwrap().unwrap().1.is_empty());
        assert_eq!(budget.used(), costs, "{} edges", edges.len());
        // noted once, and told to the route that goes on
        let opts = BlendOptions::default();
        let (missed, charged) = noted(None, |cx| first(&body, &asks, &opts, cx));
        assert_eq!(missed.unwrap().err(), Some(costs));
        assert_eq!(charged, costs);
    }
}

/// A search that finds nothing is on the allowance of the route that goes on and in its report. On every
/// grant the cube's edge does as that route does alone on what the search leaves: it is built or refused
/// alike, and the report and the scratch have the search's units more.
#[test]
fn a_search_that_misses_is_on_the_blend_s_allowance() {
    use crate::insert::{past_touching_rims, picked_whole};
    use crate::plan::Earlier;
    let body = cube();
    let asks = asked_at_1(vec![body.edges().next().unwrap().id()]);
    let opts = BlendOptions::default();
    // the readings before it are on the same allowance
    let search = noted(None, |cx| {
        assert!(!crate::rim_after_rim::names_none(&asks, cx).unwrap());
        assert!(
            crate::cone_flat::first(&body, &asks, &opts, cx)
                .unwrap()
                .is_none()
        );
        let before = cx.scratch.charged();
        assert!(first(&body, &asks, &opts, cx).unwrap().is_err());
        assert_eq!(cx.scratch.charged() - before, 8);
    })
    .1;
    let told =
        |made: Result<Blended, InsertError>| made.map(|m| m.done.report.work).map_err(|e| e.kind());
    let (mut built, mut refused) = (0, 0);
    for left in 1..1_500 {
        let (whole, all) = noted(Some(search + left), |cx| {
            told(picked_whole(&body, &asks, &opts, Earlier::default(), cx))
        });
        let (alone, rest) = noted(Some(left), |cx| {
            told(past_touching_rims(
                &body,
                &asks,
                &opts,
                Earlier::default(),
                cx,
            ))
        });
        assert_eq!(whole, alone.map(|w| w + search), "{left}");
        assert_eq!(all, rest + search, "{left}");
        match whole {
            Ok(_) => built += 1,
            Err(_) => refused += 1,
        }
    }
    assert!(built > 0 && refused > 0, "{built} {refused}");
    let (made, charged) = noted(None, |cx| crate::blend(&body, &asks, cx));
    assert_eq!(made.unwrap().done.report.work, charged);
}

/// The allowance of a pick with the readings before it is the operation's own: where it runs out, the
/// scratch counts that ([`scx_brep::op::Scratch::overruns`], row `PF4948`), and where it has enough not.
#[test]
fn a_pick_out_of_budget_is_counted() {
    let body = cube();
    let asks = asked_at_1(vec![body.edges().next().unwrap().id()]);
    let opts = BlendOptions::default();
    let (mut built, mut missed) = (0, Vec::new());
    for limit in 0..1_500 {
        let ((made, overruns), _) = noted(Some(limit), |cx| {
            let earlier = crate::plan::Earlier::default();
            let made = crate::insert::picked_whole(&body, &asks, &opts, earlier, cx);
            (
                made.map(|_| ()).map_err(|e| e.kind()),
                cx.scratch.overruns(),
            )
        });
        match made {
            Ok(()) => {
                assert_eq!(overruns, 0, "{limit}");
                built += 1;
            }
            Err(ErrorKind::Exhausted) if overruns == 0 => missed.push(limit),
            Err(e) => assert_eq!(e, ErrorKind::Exhausted, "{limit}"),
        }
    }
    assert!(built > 0);
    assert!(missed.is_empty(), "{missed:?}");
}

/// The rules of the options are walked at a step each, the one that decides them last, twice as many at twice
/// the cost.
#[test]
fn the_options_are_paid_for_as_they_are_read() {
    let turn = |k: usize, turn| EdgeTurn::new(EdgeId::from_raw(k as u32), turn, 0);
    let at = |k: usize, corner| CornerAt {
        vertex: VertexId::from_raw(k as u32),
        corner,
    };
    let side = Side {
        centre: Point3::new(0.0, 0.0, 0.0),
        radius: 1.0,
        face: FaceId::from_raw(0),
        edge: EdgeId::from_raw(0),
    };
    for n in [4_000, 8_000] {
        let mut turns: Vec<EdgeTurn> = (0..n).map(|k| turn(k, TurnChoice::default())).collect();
        turns[n - 1].turn = TurnChoice::Swept;
        let opts = BlendOptions {
            edge_turns: turns,
            ..BlendOptions::default()
        };
        let cost = paid_and_polled(&|budget, stop| {
            let swept = any_swept(&opts, budget, stop).map_err(|e| e.kind())?;
            assert!(swept);
            Ok(())
        });
        assert_eq!(cost, n as u64);

        let found: Vec<Touching> = (0..n)
            .map(|k| Touching {
                vertex: VertexId::from_raw(k as u32),
                at: Point3::new(0.0, 0.0, 0.0),
                sides: [side; 2],
            })
            .collect();
        let mut corner_at: Vec<CornerAt> = (0..n).map(|k| at(k, CornerChoice::Setback)).collect();
        // the later choice for a vertex holds: only the last touch keeps its corner
        corner_at.extend((0..n - 1).map(|k| at(k, CornerChoice::Auto)));
        let opts = BlendOptions {
            corner_at,
            ..BlendOptions::default()
        };
        let cost = paid_and_polled(&|budget, stop| {
            let last = styled(&opts, &found, budget, stop).map_err(|e| e.kind())?;
            assert_eq!(last, Some(VertexId::from_raw(n as u32 - 1)));
            Ok(())
        });
        assert_eq!(cost, 3 * n as u64 - 1);
    }
}

/// A rim of many arcs is read arc by arc, up to the last, which is not asked or is of another radius of
/// round.
#[test]
fn a_long_rim_is_paid_for_up_to_the_arc_that_is_not_its_own() {
    let radius = 10.0;
    for n in [500, 1_000] {
        let on = |k: usize| {
            let t = core::f64::consts::TAU * (k % n) as f64 / n as f64;
            Point2::new(radius * fmath::cos(t), radius * fmath::sin(t))
        };
        let segs = (0..n)
            .map(|k| Segment::arc(Point2::new(0.0, 0.0), on(k), on(k + 1), Sense::Forward))
            .collect();
        let (body, _) = noted(None, |cx| {
            let region = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
            let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
            extrude(&region, &Frame::WORLD, span, cx).unwrap().body
        });
        let face = body.faces().find(|f| f.uses().count() == n).unwrap();
        let arcs: Vec<EdgeId> = face.uses().map(|u| u.edge().id()).collect();
        let (centre, _) = circle_of(&body, arcs[0]).unwrap();
        let side = Side {
            centre,
            radius,
            face: face.id(),
            edge: arcs[0],
        };
        let whole: Asked = arcs.iter().map(|&e| (e, (0, 1.0))).collect();
        let mut short = whole.clone();
        short.remove(&arcs[n - 1]);
        let mut two = whole.clone();
        two.insert(arcs[n - 1], (0, 2.0));
        for (asked, is_rim) in [(whole, true), (short, false), (two, false)] {
            let cost = paid_and_polled(&|budget, stop| {
                let rim = rim_of(&body, &side, &asked, budget, stop).map_err(|e| e.kind())?;
                assert_eq!(rim.map(|r| r.arcs.len()), is_rim.then_some(n));
                Ok(())
            });
            // the loop, its first arc looked for and each arc
            assert_eq!(cost, n as u64 + 2);
        }
    }
}
