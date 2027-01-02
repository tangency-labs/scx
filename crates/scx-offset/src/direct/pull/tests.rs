// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use super::*;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{PlainCx, Settings};
use scx_num::budget::Stop;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

/// A prism over a regular polygon and all its faces but the lower end: no side is square to the
/// next, and each is square to the upper end, picked last.
fn prism(n: u32) -> (Brep, Vec<(FaceId, Length)>) {
    let doc = Document::default();
    let corner = |i: u32| {
        let (s, c) =
            scx_num::fmath::sin_cos(core::f64::consts::TAU * f64::from(i % n) / f64::from(n));
        Point2::new(50. * c, 50. * s)
    };
    let sides = (0..n).map(|i| Segment::line(corner(i), corner(i + 1)));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::ZERO, Length::from_mm(10.));
    let mut plain = PlainCx::new();
    let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc));
    let b = made.unwrap().body.clone();
    let high = |f: &Face<'_>| f.uses().all(|u| u.start().point().z > 9.);
    let side = |f: &Face<'_>| {
        f.uses()
            .any(|u| (u.start().point().z - u.end().point().z).abs() > 9.)
    };
    let mut picks: Vec<_> = b.faces().filter(side).collect();
    picks.extend(b.faces().filter(high));
    let asks = picks
        .iter()
        .map(|f| (f.id(), Length::from_mm(-1.)))
        .collect();
    (b, asks)
}

/// What [`flush`] reads of the picks before it follows any: how many slanted picks meet an end.
fn read_picks(b: &Brep, asks: &[(FaceId, Length)], tick: &mut Tick<'_>) -> Option<usize> {
    let mut beside = Beside::default();
    let levels = levels_of(b, asks, &mut beside, tick)?;
    let of = |low: bool| {
        let picked = asks.iter().zip(&levels);
        picked
            .filter(move |(_, l)| l.is_some() == low)
            .map(|(a, _)| *a)
    };
    let met = meetings(
        b,
        &of(false).collect(),
        &of(true).collect(),
        &mut beside,
        tick,
    )?;
    Some(met.values().map(Vec::len).sum())
}

/// Slanted picks are read off the faces beside them, never pair by pair: each side more costs what
/// the first did, with the one end they all meet last among the picks and without it. A grant may
/// run out and a stop may come at any unit.
#[test]
fn many_slanted_picks_are_read_at_one_cost_each() {
    let count = |n: u32, end: bool| {
        let (b, mut asks) = prism(n);
        if !end {
            asks.pop();
        }
        let mut asked = 0_u32;
        let met = read_picks(&b, &asks, &mut || {
            asked += 1;
            Some(())
        });
        assert_eq!(met, Some(if end { asks.len() - 1 } else { 0 }));
        asked
    };
    for end in [true, false] {
        let [a, b, c] = [16, 32, 64].map(|n| count(n, end));
        assert!(c - b <= 2 * (b - a) + 8, "{a} {b} {c}, with the end {end}");
    }
    let (b, asks) = prism(8);
    let all = count(8, true);
    for last in 0..all {
        let (mut plain, mut budget) = (PlainCx::new(), Budget::new(last.into()));
        let doc = Document::default();
        let got = super::super::end::scan(&mut plain.cx(&doc), &mut budget, |tick| {
            read_picks(&b, &asks, tick)
        });
        assert!(matches!(got, Err(OffsetError::Exhausted)), "{last}");
        assert_eq!(budget.used(), plain.charged());
    }
    for last in 1..=all {
        let (mut plain, mut budget) = (PlainCx::new(), Budget::unlimited());
        let doc = Document::default();
        let cx = &mut plain.cx(&doc);
        let stop = cx.stop;
        let mut asked = 0;
        let got = super::super::end::scan(cx, &mut budget, |tick| {
            read_picks(&b, &asks, &mut || {
                asked += 1;
                if asked == last {
                    stop.set();
                }
                tick()
            })
        });
        assert!(matches!(got, Err(OffsetError::Stopped)), "{last}");
        assert_eq!(budget.used(), u64::from(last) - 1);
    }
}

/// The picks are looked over once, at a unit each, before anything is done with them: up to a face
/// listed again last, with any grant short of that and with a stop at any unit. The first of them
/// that is wrong is named.
#[test]
fn a_face_listed_again_last_costs_a_unit_a_pick() {
    let twice = |n: u32| {
        let (b, mut asks) = prism(n);
        asks.push(asks[0]);
        (b, asks)
    };
    let doc = Document::default();
    let run = |(b, asks): &(Brep, Vec<(FaceId, Length)>), limit: u64| {
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
        let trace = &scx_brep::op::NoTrace;
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, trace);
        let made = offset_past_flush(b, asks, &mut cx).map(|m| m.is_some());
        (made, scratch.charged(), scratch.unreported())
    };
    for n in [16, 32, 64] {
        let ask = twice(n);
        let picks = u64::from(n) + 2;
        assert_eq!(u64::try_from(ask.1.len()).unwrap(), picks);
        let (made, charged, unreported) = run(&ask, u64::MAX);
        let again = ask.1[0].0;
        assert!(
            matches!(made, Err(OffsetError::Faces(OffsetFacesError::Repeated { face })) if face == again),
            "{made:?}"
        );
        assert_eq!((charged, unreported), (picks, picks));
        for limit in [0, 1, picks / 2, picks - 1] {
            let (made, charged, unreported) = run(&ask, limit);
            assert!(
                matches!(made, Err(OffsetError::Exhausted)),
                "{limit}: {made:?}"
            );
            assert_eq!((charged, unreported), (limit + 1, limit + 1));
        }
        for last in [1, picks / 2, picks] {
            let (mut plain, mut budget) = (PlainCx::new(), Budget::unlimited());
            let cx = &mut plain.cx(&doc);
            let stop = cx.stop;
            let mut asked = 0;
            let got = super::super::end::scan(cx, &mut budget, |tick| {
                asked_once(&ask.0, &ask.1, &mut || {
                    asked += 1;
                    if asked == last {
                        stop.set();
                    }
                    tick()
                })
            });
            assert!(matches!(got, Err(OffsetError::Stopped)), "{last}: {got:?}");
            assert_eq!(budget.used(), last - 1);
        }
    }
    let (b, asks) = prism(4);
    let more = prism(16).1;
    let none = *more.iter().find(|a| b.face(a.0).is_none()).unwrap();
    let one = asks[0];
    let first = |asks: &[_]| asked_once(&b, asks, &mut || Some(())).unwrap();
    let missing = OffsetFacesError::NoFace { face: none.0 };
    let again = OffsetFacesError::Repeated { face: one.0 };
    assert_eq!(
        format!("{:?}", first(&[one, none, one])),
        format!("{:?}", Err::<(), _>(missing))
    );
    assert_eq!(
        format!("{:?}", first(&[one, one, none])),
        format!("{:?}", Err::<(), _>(again))
    );
}

/// Every face of the body is paid for on the way back from the first step, a picked one too.
#[test]
fn the_look_for_what_a_top_came_from_pays_for_every_face() {
    let count = |n: u32| {
        let (b, asks) = prism(n);
        let first: Done<Moved> =
            Done::new(b.clone(), scx_brep::Changes::default(), Report::empty(0));
        let mut asked = 0;
        let left = still_to_go(&b, &first, &asks.iter().copied().collect(), &mut || {
            asked += 1;
            Some(())
        });
        assert_eq!(left.unwrap().unwrap().len(), asks.len());
        // Each pick, each face, and what each face that was not picked is now: itself.
        let faces = b.faces().count();
        assert_eq!(asked, asks.len() + faces + (faces - asks.len()));
    };
    count(16);
    count(32);
}

/// The whole rule on picks that come to nothing: the miss is charged, and a grant one unit short
/// of it is told as spent.
#[test]
fn a_miss_is_paid_for() {
    let (b, asks) = prism(24);
    let doc = Document::default();
    let run = |limit: Option<u64>| {
        let settings = limit.map_or_else(Settings::new, |l| Settings::new().with_budget(l));
        let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
        let trace = &scx_brep::op::NoTrace;
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, trace);
        let made = past_flush(&b, &asks, &mut cx).map(|m| m.is_some());
        (made, scratch.charged())
    };
    let (made, whole) = run(None);
    assert!(matches!(made, Ok(false)), "{made:?}");
    assert!(whole > 100, "{whole}");
    let (made, _) = run(Some(whole - 1));
    assert!(matches!(made, Err(OffsetError::Exhausted)), "{made:?}");
}

/// A block's underside in past the rib along its side, and the rib cut in 21 at once: its pieces hang on
/// nothing. Each piece is paid for as it is taken, so a grant of any size ends the read at the unit after it.
#[test]
fn the_pieces_of_a_split_are_paid_for_one_by_one() {
    let doc = Document::default();
    let mut own = PlainCx::new();
    let mut block = |at: [f64; 3], size: [f64; 3]| {
        let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&f, size.map(Length::from_mm), &mut own.cx(&doc))
            .unwrap()
            .body
    };
    let stock = block([0.0; 3], [42.0, 18.0, 12.0]);
    let rib = block([0.0, 18.0, 5.0], [42.0, 6.0, 4.0]);
    let mut cut = block([-1.0, -1.0, -1.0], [44.0, 19.0, 11.0]);
    let slots: Vec<Brep> = (1..21)
        .map(|i| block([2.0 * f64::from(i) - 0.5, 17.0, 4.0], [0.5, 8.0, 6.0]))
        .collect();
    let mut run = |a: &Brep, b: &Brep, op| boolean(a, b, op, &mut own.cx(&doc)).unwrap();
    for slot in &slots {
        cut = run(&cut, slot, BooleanOp::Union).body;
    }
    let body = run(&stock, &rib, BooleanOp::Union).body;
    let under = |f: &Face<'_>| f.uses().all(|u| u.start().point().z < 1e-9);
    let under = body.faces().find(under).unwrap().id();
    let split = run(&body, &cut, BooleanOp::Subtract);
    assert_eq!(split.body.lumps().count(), 22);
    let made: Done<Moved> = Done::new(split.body, split.changes, split.report.kind());
    let asks = [(under, Length::from_mm(-10.0))];
    let read = |grant: u64, stop: &Stop| {
        let mut budget = Budget::new(grant);
        let loose = hung(&body, &asks, &made, &mut Meter::new(&mut budget, stop));
        (budget.used(), loose)
    };
    let stop = Stop::new();
    let (all, loose) = read(u64::MAX, &stop);
    assert_eq!(loose.unwrap(), BTreeSet::from([under]));
    assert!(all > 21, "{all}");
    for grant in 0..all {
        let (used, loose) = read(grant, &stop);
        assert!(loose.is_err_and(|e| e.kind() == ErrorKind::Exhausted));
        assert_eq!(used, grant + 1);
    }
    stop.set();
    let (used, loose) = read(u64::MAX, &stop);
    assert!(used == 0 && loose.is_err_and(|e| e.kind() == ErrorKind::Cancelled));
}

/// A plate with `n` pockets in its top and the walls of the pockets that face +x, with no net anywhere.
fn pocketed(n: u32) -> (Brep, Vec<(FaceId, Length)>) {
    let doc = Document::default();
    let mut own = PlainCx::new();
    let mut block = |at: [f64; 3], size: [f64; 3]| {
        let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&f, size.map(Length::from_mm), &mut own.cx(&doc))
            .unwrap()
            .body
    };
    let mut b = block([0.0; 3], [200.0, 10.0, 6.0]);
    let tools: Vec<Brep> = (0..n)
        .map(|i| block([1.0 + 4.0 * f64::from(i), 3.0, 3.0], [2.0, 4.0, 5.0]))
        .collect();
    for t in &tools {
        b = boolean(&b, t, BooleanOp::Subtract, &mut own.cx(&doc))
            .unwrap()
            .body;
    }
    let wall = |f: &Face<'_>| {
        let far = f.uses().map(|u| u.start().point());
        let (lo, hi) = far.fold((f64::MAX, f64::MIN), |(lo, hi), p| {
            (lo.min(p.x), hi.max(p.x))
        });
        hi - lo < 1e-9 && lo > 0.5 && lo < 199.0 && (lo - 1.0).rem_euclid(4.0) < 1e-9
    };
    let asks = b
        .faces()
        .filter(wall)
        .map(|f| (f.id(), Length::from_mm(0.5)));
    let asks: Vec<_> = asks.collect();
    assert_eq!(asks.len(), n as usize);
    (b, asks)
}

/// The look for a net reads the plate that every pocket opens on once, not once for each wall asked, and pays for
/// it before: with no net anywhere the work grows by the same for each pocket more, a grant one unit
/// short ends it, and a stop does.
#[test]
fn the_look_for_nets_walks_each_outline_once() {
    let look = |n: u32| {
        let (b, asks) = pocketed(n);
        let mut all = Budget::unlimited();
        assert!(!nets_near(&b, &asks, &mut all, &Stop::new()).unwrap());
        let all = all.used();
        assert!(nets_near(&b, &asks, &mut Budget::new(all), &Stop::new()).is_ok());
        for grant in 0..all {
            let mut budget = Budget::new(grant);
            let short = nets_near(&b, &asks, &mut budget, &Stop::new());
            assert!(short.is_err_and(|e| e.kind() == ErrorKind::Exhausted));
            assert_eq!(budget.used(), grant + 1);
        }
        let stop = Stop::new();
        stop.set();
        let stopped = nets_near(&b, &asks, &mut Budget::unlimited(), &stop);
        assert!(stopped.is_err_and(|e| e.kind() == ErrorKind::Cancelled));
        all
    };
    let [few, more, most] = [10, 20, 30].map(look);
    assert_eq!(most - more, more - few, "{few} {more} {most}");
}

/// The look is on the caller's budget with recognition off too, and is told where it finds nothing.
#[test]
fn the_look_for_nets_is_paid_for_with_promotion_off() {
    let (b, asks) = pocketed(4);
    let doc = Document::default();
    let settings = Settings::new().with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
    let mut look = Budget::unlimited();
    nets_near(&b, &asks, &mut look, &Stop::new()).unwrap();
    let mut left = None;
    let mut budget = Budget::new(look.used() + 7);
    let none = cx.metered(&mut budget, |cx| {
        on_planes(&b, &asks, Look::Caller, cx, |_, cx| {
            left = Some(cx.budget().remaining());
            Ok(None)
        })
    });
    assert!(none.unwrap().is_none());
    assert_eq!(left, Some(7), "what the look took is not given again");
    let mut budget = Budget::new(look.used() - 1);
    let short = cx.metered(&mut budget, |cx| {
        on_planes(&b, &asks, Look::Caller, cx, |_, _| Ok(None))
    });
    assert!(short.is_err_and(|e| e.kind() == ErrorKind::Exhausted));
}

/// An offset that comes to nothing tells what it read once, the look for nets with it.
#[test]
fn an_offset_that_misses_tells_its_look_for_nets_once() {
    let (b, asks) = prism(24);
    let doc = Document::default();
    let mut look = Budget::unlimited();
    nets_near(&b, &asks, &mut look, &Stop::new()).unwrap();
    let (settings, stop) = (Settings::new(), Stop::new());
    let (mut scratch, trace) = (scx_brep::op::Scratch::new(), scx_brep::op::NoTrace);
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
    assert!(offset_past_flush(&b, &asks, cx).unwrap().is_none());
    let (charged, told) = (scratch.charged(), scratch.unreported());
    assert!(told > look.used(), "{told}");
    assert_eq!(told, charged);
}

/// A tapered top between walls that are nets, moved past where they meet: the report says all that was
/// charged, the reading of the nets, the search of what closes and the putting back with it.
#[test]
fn a_top_closed_between_nets_tells_the_work_of_the_nets() {
    let ring = |a: f64, z: f64| {
        [(a, a), (10. - a, a), (10. - a, 10. - a), (a, 10. - a)].map(|(x, y)| Point3::new(x, y, z))
    };
    let points = [ring(0., 0.), ring(3., 6.)].concat();
    let faces = [
        vec![3, 2, 1, 0],
        vec![4, 5, 6, 7],
        vec![0, 1, 5, 4],
        vec![1, 2, 6, 5],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
    ];
    let doc = Document::default();
    let mut own = PlainCx::new();
    let flat = scx_make::polyhedron(&points, &faces, &mut own.cx(&doc))
        .unwrap()
        .body;
    let nets = scx_bodyq::nurbs_twin(&flat, &[]).unwrap().body;
    let top = |f: &Face<'_>| f.uses().all(|u| u.start().point().z > 5.);
    let top = nets.faces().find(top).unwrap().id();
    let request = Request::Motion(Motion::Offset(Length::from_mm(5.)));
    let mut edit = PlainCx::new();
    let made = closed(&nets, &[top], request, &mut edit.cx(&doc))
        .unwrap()
        .unwrap();
    let said = &made.report;
    assert_eq!(said.work, edit.charged());
    let mut edit = PlainCx::new();
    let made = super::super::bare(&nets, &[top], request, &mut edit.cx(&doc)).unwrap();
    let said = &made.report;
    assert_eq!(said.work, edit.charged());
    // A grant that runs out in the reading, or in the edit after it, is exhausted as such.
    for grant in [1, said.work / 2] {
        let mut edit = PlainCx::with_budget(grant);
        let short = super::super::bare(&nets, &[top], request, &mut edit.cx(&doc)).unwrap_err();
        let kind = ErrorKind::Exhausted;
        assert_eq!(short.kind(), kind, "{grant}: {short:?}");
    }
    let stop = Stop::new();
    stop.set();
    let (settings, mut scratch) = (Settings::new(), scx_brep::op::Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
    let stopped = super::super::bare(&nets, &[top], request, &mut cx);
    assert!(matches!(stopped, Err(OffsetError::Stopped)));
}

/// A ring on one net, and a ring cut beside its axis into nets of their own, are rings in pieces, and a lone
/// patch is none. All that is read is paid for: with less the look runs out, and a stop ends it.
#[test]
fn the_look_for_a_ring_on_nets_is_paid_for() {
    let doc = Document::default();
    let mut own = PlainCx::new();
    let [r, tube] = [10.0, 3.0].map(Length::from_mm);
    let ring = scx_make::torus(&Frame::WORLD, r, tube, &mut own.cx(&doc));
    let ring = ring.unwrap().body;
    let all = |b: &Brep| -> Vec<FaceId> { b.faces().map(Face::id).collect() };
    let beside = Frame::new(Point3::new(2.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let beside = Surface::Plane(scx_surface::Plane::new(beside));
    let tool = [scx_boolean::Tool::Surface(&beside)];
    let cut = scx_boolean::split_faces(&ring, &all(&ring), &tool, &mut own.cx(&doc));
    let cut = cut.unwrap().body;
    assert!(cut.faces().len() > 1);
    for b in [&ring, &cut] {
        let b = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        let asks: Vec<_> = (all(&b).into_iter())
            .map(|f| (f, Length::from_mm(0.5)))
            .collect();
        let look = |grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let is = in_pieces(&b, &asks, &mut Meter::new(&mut budget, stop));
            (budget.used(), is)
        };
        let (used, is) = look(u64::MAX, &Stop::new());
        assert!(is.unwrap() && used > 0);
        for part in 0..16 {
            let (_, short) = look(used * part / 16, &Stop::new());
            assert!(short.is_err_and(|e| e.kind() == ErrorKind::Exhausted));
        }
        let stop = Stop::new();
        stop.set();
        let (_, stopped) = look(u64::MAX, &stop);
        assert!(stopped.is_err_and(|e| e.kind() == ErrorKind::Cancelled));
    }
    let corners = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]].map(|[x, y]| Point2::new(x, y));
    let sides = corners.iter().zip(corners.iter().cycle().skip(1));
    let sides = sides.map(|(&start, &end)| Segment::Line { start, end });
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let patch = scx_make::sheet(&[region], &Frame::WORLD, &mut own.cx(&doc));
    let patch = scx_bodyq::nurbs_twin(&patch.unwrap().body, &[])
        .unwrap()
        .body;
    let asks = [(all(&patch)[0], Length::from_mm(0.5))];
    let mut budget = Budget::unlimited();
    let lone = in_pieces(&patch, &asks, &mut Meter::new(&mut budget, &Stop::new()));
    assert!(!lone.unwrap());
}

/// An underside that would end a step of the resolution beside a rib's: the refusal is told on the grant it takes,
/// one unit less is told as spent, and a stop as a stop.
#[test]
fn a_step_that_would_go_is_paid_for() {
    let doc = Document::default();
    let mut own = PlainCx::new();
    let mut block = |at: [f64; 3], size: [f64; 3]| {
        let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&at, size.map(Length::from_mm), &mut own.cx(&doc))
            .unwrap()
            .body
    };
    let mut b = block([0.; 3], [40., 20., 10.]);
    let ribs = [
        block([0., 20., 0.5], [40., 10., 5.]),
        block([0., -10., 1.99999], [40., 10., 5.]),
    ];
    for rib in ribs {
        b = boolean(&b, &rib, BooleanOp::Union, &mut own.cx(&doc))
            .unwrap()
            .body;
    }
    let low = |f: &Face<'_>| f.uses().all(|u| u.start().point().z == 0.);
    let under = b.faces().find(low).unwrap().id();
    let asks = [(under, Length::from_mm(-2.))];
    let run = |limit: u64, stopped: bool| {
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let trace = &scx_brep::op::NoTrace;
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, trace);
        let made = past_flush(&b, &asks, &mut cx).map(|m| m.is_some());
        (made.unwrap_err(), scratch.charged())
    };
    let lost = |e: &OffsetError| {
        matches!(
            e,
            OffsetError::Local(LocalError::Refused(scx_local::LocalRefusal::Move(
                scx_local::MoveRefusal::StepLost { face, .. }
            ))) if *face == under
        )
    };
    let (e, whole) = run(u64::MAX, false);
    assert!(lost(&e), "{e:?}");
    let (e, _) = run(whole, false);
    assert!(lost(&e), "{e:?}");
    for limit in [0, 1, whole / 4, whole / 2, whole - 1] {
        let (e, _) = run(limit, false);
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {whole}: {e:?}");
    }
    let (e, _) = run(u64::MAX, true);
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
}

/// What is a step is told alike on both sides of the resolution's rounding. Where the rounding is as large as the
/// resolution, what is nearer to it than to nothing is one.
#[test]
fn a_step_is_told_by_the_rounding_of_its_places() {
    let b = prism(4).0;
    let zone = b.resolution().zone().mm();
    let told = |far: f64, off: f64| {
        let p = Point3::new(0., 0., far);
        a_step(&b, (p, p + Vec3::Z * off), Vec3::Z, off)
    };
    for side in [1., -1.] {
        for off in [zone, 2. - 1.99999, 12. - 11.99999, 1.1 * zone] {
            assert!(told(12., side * off), "{off}");
            assert!(told(1e8, side * off) && told(1e12, side * off), "{off}");
        }
        assert!(!told(12., side * 0.999 * zone));
        assert!(!told(1e8, side * 0.9 * zone) && !told(1e12, side * 0.49 * zone));
        assert!(!told(1e12, 0.));
    }
}
