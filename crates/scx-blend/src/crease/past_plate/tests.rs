// Written for solidcorex. Apache-2.0.
//! What is read before a foot is rounded past the floor's sides (row PF10786): which side of a wall
//! the foot is on, wherever the wall's axis has its origin, how far a wall may lean, what the readings
//! cost and how they halt, and what tells that a step harmed the body.

#![allow(clippy::panic, clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_testkit::bodies::made;

use super::*;

/// How far the axis below leans off z towards x: half of what a square wall may.
const LEAN: f64 = 5e-10;

fn free() -> (Budget, Stop) {
    (Budget::unlimited(), Stop::new())
}

fn at(x: f64, y: f64) -> Point3<Ivl> {
    Point3::new(x, y, 0.0).map(Ivl::from)
}

/// The rim of a cylinder of radius 10 on the floor `z = 0` at `x = 10`, seen from points before and past
/// it, on both sides of its material, its axis stored from the floor or from 4e10 away along it.
#[test]
fn the_side_of_a_leaning_cylinder_is_the_same_from_any_origin() {
    let axis = Vec3::new(LEAN, 0.0, 1.0);
    for far in [0.0, 4e10, -4e10] {
        let origin = Point3::ORIGIN + axis * far;
        for inside in [true, false] {
            let told = |x: f64| past((origin, axis, inside), at(10.0, 0.0), at(x, 0.0), 0.0);
            let sign = if inside { 1.0 } else { -1.0 };
            for (x, want) in [(0.0, -100.0), (9.0, -10.0), (11.0, 10.0)] {
                let got = told(x);
                let want = want * sign;
                assert!(
                    (got.lo - want).abs() < 1e-3 && (got.hi - want).abs() < 1e-3,
                    "{far:e} {inside} {x}: {got:?}"
                );
            }
        }
    }
}

/// The same lean moves a wall nothing on a small part and more than the resolution on a large one.
#[test]
fn a_lean_is_held_over_the_height_carried() {
    let axis = Vec3::new(LEAN, 0.0, 1.0);
    let cylinder = Continued::Cone {
        origin: Point3::ORIGIN,
        axis,
        radius: 10.0,
        tan: 0.0,
        inside: true,
    };
    let plane = Continued::Plane {
        at: Point3::ORIGIN,
        normal: Vec3::new(1.0, 0.0, LEAN),
    };
    for wall in [cylinder, plane] {
        assert!(wall.square(Vec3::Z));
        for tall in [20.0, 1e5] {
            let moved = leans(&wall, Vec3::Z, tall);
            assert!(
                moved >= LEAN * tall && moved < 1.001 * LEAN * tall,
                "{moved:e}"
            );
        }
    }
}

/// A foot of `n` boxes along `y` in `[-1, 1]`, at `x = 0`.
fn row(n: usize) -> Boxes {
    let (mut budget, stop) = free();
    let step = 2.0 / n as f64;
    let pieces = (0..n)
        .map(|k| {
            let y = -1.0 + step * k as f64;
            Point3::new(Ivl::new(0.0, 0.1), Ivl::new(y, y + step), Ivl::from(0.0))
        })
        .collect();
    Boxes::over(pieces, &mut budget, &stop).unwrap()
}

/// A wall clear of the foot is told from the one box of all, one it touches or that cuts it from the few
/// boxes there, however finely the foot is divided. No short grant, and no stop, is taken for an
/// answer.
#[test]
fn a_foot_twice_as_divided_is_asked_little_more() {
    let clear = |p: Point3<Ivl>| p.x - Ivl::from(5.0);
    // past the last box alone
    let miss = |p: Point3<Ivl>| p.y - Ivl::from(1.0 - 1e-9);
    let mut last = 0;
    for n in [64, 128, 256] {
        let foot = row(n);
        let (mut budget, stop) = free();
        assert_eq!(
            foot.all_below(clear, &mut budget, &stop).unwrap(),
            Told::Yes
        );
        assert_eq!(budget.used(), 1);
        let (mut budget, stop) = free();
        let told = foot.all_below(miss, &mut budget, &stop).unwrap();
        assert_eq!(told, Told::Open);
        let work = budget.used();
        assert!(work < 20, "{n}: {work}");
        assert!(last == 0 || work <= last + 2, "{n}: {work} after {last}");
        last = work;
        for grant in 0..work {
            let short = foot.all_below(miss, &mut Budget::new(grant), &stop);
            assert!(
                matches!(short, Err(InsertError::Exhausted(_))),
                "{n} {grant}"
            );
        }
        stop.set();
        let stopped = foot.all_below(miss, &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(InsertError::Stopped)));
    }
}

/// A plate whose outline has `n` sides, 1 high, and its top.
fn plate(n: usize) -> (Brep, FaceId) {
    let doc = Document::default();
    let at = |i: usize| {
        let a = std::f64::consts::TAU * (i % n) as f64 / n as f64;
        Point2::new(20.0 * scx_num::fmath::cos(a), 20.0 * scx_num::fmath::sin(a))
    };
    let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
    let body = made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body;
    let top = body
        .faces()
        .map(scx_brep::Face::id)
        .find(|f| crate::runout::outward(&body, *f).is_some_and(|n| n.z > 0.5))
        .unwrap();
    (body, top)
}

/// The outline of a floor of twice the sides costs twice the work, every call of it can be the one that
/// ends it, and a rim that is not the floor's is paid for as the walk that misses it.
#[test]
fn an_outline_is_followed_once() {
    let mut last = 0;
    for n in [12, 24, 48] {
        let (body, top) = plate(n);
        let rim = body.face(top).unwrap().uses().last().unwrap().edge().id();
        let frame = Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap();
        let run = |rim: EdgeId, most: usize| {
            let mut calls = 0;
            let mut step = || {
                let on = calls < most;
                calls += usize::from(on);
                on.then_some(())
            };
            let up = (&BTreeSet::new(), 0.0);
            let floor = [top];
            let found = crate::fill_past_rim::outline_at(&body, &floor, rim, &frame, up, &mut step);
            (found, calls)
        };
        let (found, calls) = run(rim, usize::MAX);
        let (region, along, _) = found.unwrap();
        assert_eq!((region.outer().segments().len(), along.len()), (n, n));
        assert_eq!(along[0], rim);
        assert!(last == 0 || calls == 2 * last, "{n}: {calls} after {last}");
        last = calls;
        for most in 0..calls {
            assert!(run(rim, most).0.is_none(), "{n} {most}");
        }
        // an edge of the bottom
        let far = body
            .edges()
            .find(|e| {
                e.ends()
                    .iter()
                    .all(|v| body.vertex(*v).unwrap().point().z == 0.0)
            })
            .unwrap()
            .id();
        let (found, calls) = run(far, usize::MAX);
        assert!(found.is_none());
        assert_eq!(calls, n);
    }
}

/// What a step may not do to the body, told of its history: a vertex, or a line drawn on the floor, that is
/// gone or another after.
#[test]
fn what_a_step_loses_is_told() {
    let (body, _) = plate(5);
    let none = EntityChanges::<EdgeId>::default();
    let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let one = edges[3];
    let mut removed = none.clone();
    removed.removed.push(one);
    let told = |steps: [&EntityChanges<EdgeId>; 3], near: Near, live: [bool; 3], moved: bool| {
        let (mut budget, stop) = free();
        let was = |i: u32| {
            let e = body.edge(EdgeId::from_raw(i))?.id();
            Some((e, if e == one { near } else { Near::Clear }, 1))
        };
        let [a, b, c] = live.map(|l| move |e: EdgeId| l || e != one);
        // the one is as it was where it is there and `moved` does not say otherwise
        let same = [live[0] && !moved, live[2] && !moved].map(|s| move |e: EdgeId| s || e != one);
        let [d, e] = &same;
        let live: [&dyn Fn(EdgeId) -> bool; 3] = [&a, &b, &c];
        let slots = body.edge_slots();
        nothing_lost(slots, was, steps, live, [d, e], &mut budget, &stop).unwrap()
    };
    let ask = |steps, near, live| told(steps, near, live, false);
    let there = [true; 3];
    // one that is there and another than it was: only one that ends on a rim may be
    assert!(!told([&none; 3], Near::Clear, there, true));
    assert!(told([&none; 3], Near::Ends, there, true));
    assert!(ask([&none; 3], Near::Clear, there));
    for near in [Near::Clear, Near::Ends] {
        assert!(!ask([&removed, &none, &none], near, [false; 3]), "{near:?}");
        assert!(
            !ask([&none, &none, &removed], near, [true, true, false]),
            "{near:?}"
        );
        // the round's own doing
        assert!(
            ask([&none, &removed, &none], near, [true, false, false]),
            "{near:?}"
        );
    }
    assert!(ask([&removed, &none, &none], Near::Taken, [false; 3]));
    let (mut budget, stop) = free();
    assert!(regions_kept(&body, &body, &mut budget, &stop).unwrap());
    let work = budget.used();
    let short = regions_kept(&body, &body, &mut Budget::new(work - 1), &stop);
    assert!(matches!(short, Err(InsertError::Exhausted(_))));
    stop.set();
    let stopped = regions_kept(&body, &body, &mut Budget::unlimited(), &stop);
    assert!(matches!(stopped, Err(InsertError::Stopped)));
    // a second solid that is gone after
    let doc = Document::default();
    let frame = Frame::new(Point3::new(0.0, 0.0, 5.0), Vec3::Z, Vec3::X).unwrap();
    let other = made::cylinder(&frame, Length::from_mm(1.0), Length::from_mm(1.0), &doc);
    let (settings, mut scratch) = (scx_brep::op::Settings::new(), scx_brep::op::Scratch::new());
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
    let two = boolean(&body, &other.unwrap().body, BooleanOp::Union, &mut cx).unwrap();
    let count = |b: &Brep| solids(b, &mut Budget::unlimited(), &stop).unwrap();
    assert_eq!([count(&body), count(&two.body)], [1, 2]);
    let kept = |a: &Brep, b: &Brep| regions_kept(a, b, &mut Budget::unlimited(), &stop).unwrap();
    assert!(kept(&two.body, &two.body));
    assert!(!kept(&two.body, &body));
}

/// An edge that ends on a rim, cut in two by the round: the cut must leave both pieces, whichever of them
/// it would take.
#[test]
fn each_piece_the_round_left_must_stay() {
    let (e, d) = (EdgeId::from_raw(0), EdgeId::from_raw(1));
    let none = EntityChanges::<EdgeId>::default();
    let mut split = none.clone();
    split.split.push(scx_brep::Split {
        from: e,
        pieces: vec![e, d],
    });
    let there = |_: EdgeId| true;
    for near in [Near::Ends, Near::Clear] {
        for lost in [None, Some(e), Some(d)] {
            let mut cut = none.clone();
            cut.removed.extend(lost);
            let left = |x: EdgeId| Some(x) != lost;
            let (mut budget, stop) = free();
            let kept = nothing_lost(
                1,
                |_| Some((e, near, 1)),
                [&none, &split, &cut],
                [&there, &there, &left],
                [&there, &left],
                &mut budget,
                &stop,
            );
            assert_eq!(kept.unwrap(), lost.is_none(), "{near:?} {lost:?}");
        }
    }
}

/// `body` with `holes` slots of deleted entities after its own, of each kind.
fn with_holes(body: &Brep, holes: u32) -> Brep {
    use scx_brep::EntityKind::{Edge, Face, Region, Vertex};
    let mut draft = body.edit();
    for kind in [Region, Face, Edge, Vertex] {
        draft.skip(kind, holes).unwrap();
    }
    draft.finish(&Document::default()).unwrap().0
}

/// The empty slots at the end of a table are paid for as any other, a block at a time: a grant that ends
/// among them is spent there, and a stop is heard.
#[test]
fn a_walk_pays_for_the_slots_left_empty() {
    type Walk<'a> = &'a dyn Fn(&Brep, &mut Budget, &Stop) -> Result<bool, InsertError>;
    let none = EntityChanges::<EdgeId>::default();
    let lost = |b: &Brep, budget: &mut Budget, stop: &Stop| {
        let was = |i: u32| Some((b.edge(EdgeId::from_raw(i))?.id(), Near::Clear, 1));
        let there = |_: EdgeId| true;
        nothing_lost(
            b.edge_slots(),
            was,
            [&none; 3],
            [&there; 3],
            [&there; 2],
            budget,
            stop,
        )
    };
    // each with the tables it walks to their ends
    let walks: [(&str, Walk<'_>, u64); 3] = [
        ("solids", &|b, m, s| Ok(solids(b, m, s)? == 1), 1),
        ("regions", &|b, m, s| regions_kept(b, b, m, s), 3),
        ("lost", &lost, 1),
    ];
    let (dense, _) = plate(5);
    let holes = 65_536;
    let sparse = with_holes(&dense, holes);
    for (name, walk, tables) in walks {
        let cost = |b: &Brep| {
            let (mut budget, stop) = free();
            assert!(walk(b, &mut budget, &stop).unwrap(), "{name}");
            budget.used()
        };
        let (few, all) = (cost(&dense), cost(&sparse));
        assert_eq!(all, few + tables * u64::from(holes), "{name}");
        for grant in [few, all / 2, all - 1] {
            let mut budget = Budget::new(grant);
            let short = walk(&sparse, &mut budget, &Stop::new());
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{name}");
            assert!(budget.used() <= grant + BLOCK as u64, "{name}");
        }
        assert!(walk(&sparse, &mut Budget::new(all), &Stop::new()).unwrap());
        let stop = Stop::new();
        stop.set();
        let halted = walk(&sparse, &mut Budget::unlimited(), &stop);
        assert!(matches!(halted, Err(InsertError::Stopped)), "{name}");
    }
}

/// A step that notes 3 in the scratch and reports 10, or fails, beside 2 no report carries: the blend's
/// budget and one round the blend both see the same, and a grant one short ends it.
#[test]
fn a_step_is_paid_for_once_inside_and_out() {
    let doc = Document::default();
    // what the budget holds after, and the scratch the same
    let run = |grant: u64, fails: bool| {
        let (settings, mut scratch) = (scx_brep::op::Settings::new(), scx_brep::op::Scratch::new());
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let mut budget = Budget::new(grant);
        let step = |cx: &mut Cx<'_>| {
            cx.scratch.note_charged(3);
            cx.scratch.note_unreported(2);
            if fails { Err(()) } else { Ok(()) }
        };
        let made = on_balance(&mut budget, &mut cx, step, |r| r.map_or(0, |()| 10));
        assert_eq!(cx.scratch.charged(), budget.used());
        assert_eq!(budget.uncounted(), 0);
        assert_eq!(cx.scratch.unreported(), 0);
        (made, budget.used())
    };
    assert_eq!(run(12, false), (Ok(Ok(())), 12));
    assert_eq!(run(5, true), (Ok(Err(())), 5));
    for (grant, fails, used) in [(11, false, 12), (4, true, 5)] {
        let (made, spent) = run(grant, fails);
        assert!(made.is_err() && spent == used, "{grant}: {spent}");
    }
}

/// What the round says on the body with the wide floor is said of the body given: its picks by the
/// edges asked, a raised accuracy where its edge went, and no Sampled entry, which the result's
/// records give.
#[test]
fn what_the_round_says_is_kept() {
    let (body, _) = plate(5);
    let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let (asked, wide, was) = (edges[0], EdgeId::from_raw(900), edges[1]);
    let on = |e: EdgeId, kind: WarningKind| Warning {
        entity: e.into(),
        kind,
    };
    let fell = WarningKind::PickNotHonoured {
        why: scx_brep::op::NotHonoured::DistanceStopsAtEdge { edge: wide },
    };
    let told = WarningKind::PickNotHonoured {
        why: scx_brep::op::NotHonoured::DistanceStopsAtEdge { edge: asked },
    };
    let owed = scx_num::cert::Owed::PinRetry;
    let mut cut = Changes::default();
    cut.edges.removed.push(edges[2]);
    let raised = WarningKind::AccuracyRaised;
    let said = [
        on(was, raised),
        on(edges[2], raised),
        on(was, WarningKind::Sampled { owed }),
    ];
    let noted = vec![on(wide, fell), on(wide, fell)];
    let picks = BTreeMap::from([(wide, asked)]);
    let before = Changes::default();
    let (mut budget, stop) = free();
    let (before, after) = ((&before, &picks), (&cut, &body));
    let got = warnings((&said, noted), &body, before, after, &mut budget, &stop).unwrap();
    let mut want = vec![on(was, raised), on(asked, told)];
    want.sort();
    assert_eq!(got, want);
}

/// `walk` on what it costs, one unit less, and stopped: the cost.
fn cost_of<T>(what: &str, walk: impl Fn(&mut Budget, &Stop) -> Result<T, InsertError>) -> u64 {
    let (mut budget, stop) = free();
    assert!(walk(&mut budget, &stop).is_ok(), "{what}");
    let cost = budget.used();
    assert!(walk(&mut Budget::new(cost), &stop).is_ok(), "{what}");
    for grant in [cost / 2, cost - 1] {
        let short = walk(&mut Budget::new(grant), &stop);
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{what}");
    }
    stop.set();
    let halted = walk(&mut Budget::unlimited(), &stop);
    assert!(matches!(halted, Err(InsertError::Stopped)), "{what}");
    cost
}

/// A face that stands beside the piece cut from it is put in order by its own outline, which no edit
/// names: the more sides it has, the more the composition costs, and a grant one short ends it.
#[test]
fn composing_pays_for_the_outline_of_a_face_that_stays() {
    let cost = |n: usize| {
        let (body, top) = plate(n);
        let mut faces = body.faces().map(scx_brep::Face::id);
        let four = |f: &FaceId| body.face(*f).unwrap().uses().count() == 4;
        let side = faces.find(four).unwrap();
        let mut next = Changes::default();
        let from = scx_brep::Origins::new(vec![Origin::Face(top)]);
        next.faces.created.push((side, from));
        let run = |budget: &mut Budget, stop: &Stop| {
            then(Changes::default(), next.clone(), &body, budget, stop)
        };
        let (mut budget, stop) = free();
        let both = run(&mut budget, &stop).unwrap();
        assert_eq!(both, Changes::default().then(next.clone(), &body, |o| o));
        let split = &both.faces.split[0];
        assert!(split.pieces.contains(&top) && split.pieces.contains(&side));
        cost_of("a face that stays", run)
    };
    let [few, some, many] = [8, 64, 256].map(cost);
    assert!(
        some - few >= 2 * 56 && many - some >= 2 * 192,
        "{few} {some} {many}"
    );
}

/// The cut's history is read once however many accuracies were raised, and the history before the round
/// is paid for as often as a name may be searched for in it.
#[test]
fn a_warning_pays_for_the_histories_it_is_read_in() {
    let (body, _) = plate(64);
    let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let cost = |entries: usize, raised: usize, fell: usize| {
        let far = |k: usize| EdgeId::from_raw(10_000 + k as u32);
        let mut cut = Changes::default();
        cut.edges.removed = (0..entries).map(far).collect();
        let mut wide = Changes::default();
        wide.edges.split.push(scx_brep::Split {
            from: edges[0],
            pieces: (0..entries).map(far).collect(),
        });
        let of = |e: EdgeId, kind: WarningKind| Warning {
            entity: e.into(),
            kind,
        };
        // the last piece of the split, the longest search
        let last = WarningKind::PickNotHonoured {
            why: scx_brep::op::NotHonoured::DistanceStopsAtEdge {
                edge: far(entries - 1),
            },
        };
        let said: Vec<Warning> = (edges.iter().take(raised))
            .map(|e| of(*e, WarningKind::AccuracyRaised))
            .chain((0..fell).map(|_| of(far(entries - 1), last)))
            .collect();
        let none = BTreeMap::new();
        cost_of("warnings", |budget, stop| {
            let (before, after) = ((&wide, &none), (&cut, &body));
            let got = warnings((&said, Vec::new()), &body, before, after, budget, stop)?;
            assert_eq!(got.len(), raised + usize::from(fell > 0));
            assert!(
                got.iter()
                    .all(|w| body.edges().any(|e| w.entity == e.id().into()))
            );
            Ok(())
        })
    };
    // a raise: the warning, its lookup and what it became
    let raises = [1, 2, 50].map(|k| cost(1000, k, 0));
    assert!(raises[0] >= 1000);
    assert_eq!(raises[1] - raises[0], 3);
    assert_eq!(raises[2] - raises[0], 3 * 49);
    let falls = [1, 2, 50].map(|k| cost(1000, 0, k));
    assert!(falls[0] >= 3 * 1000, "{falls:?}");
    let each = falls[1] - falls[0];
    assert!(each > 2 * 1000, "{each}");
    assert_eq!(falls[2] - falls[0], 49 * each);
}
