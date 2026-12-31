// Written for solidcorex. Apache-2.0.
//! A full round must consume every patch of the selected middle (issue 669).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendedFull, FullAsk, FullError, blend_full};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector3d::Vec3;
use scx_surface::{Plane, Surface};

use crate::sc::b3::{block, cut, cylinder, edge_at, frame, full_clean, p3, vol, with_cx};

fn shape(groove: bool) -> (Brep, FullAsk) {
    let (b, z) = if groove {
        let stock = block([-20.0, -25.0, -10.0], [20.0, 25.0, 20.0]);
        let tool = block([-21.0, -5.0, 0.0], [21.0, 5.0, 21.0]);
        (cut(&stock, &tool), 0.0)
    } else {
        (block([-20.0, -5.0, 0.0], [20.0, 5.0, 20.0]), 20.0)
    };
    let ask = between(&b, z);
    (b, ask)
}

fn between(b: &Brep, z: f64) -> FullAsk {
    let rims = [-5.0, 5.0].map(|y| b.edge(edge_at(b, p3(0.0, y, z))).unwrap());
    let on = |i: usize| rims[i].fins().map(|fin| fin.face);
    let mid = on(0).find(|f| on(1).any(|g| g == *f)).unwrap();
    let sides = [0, 1].map(|i| vec![on(i).find(|f| *f != mid).unwrap()]);
    FullAsk {
        sides,
        middle: vec![mid],
    }
}

fn across(x: f64) -> Surface {
    Surface::Plane(Plane::new(frame(p3(x, 0.0, 0.0), Vec3::X, Vec3::Y)))
}

fn along(y: f64) -> Surface {
    Surface::Plane(Plane::new(frame(p3(0.0, y, 0.0), Vec3::Y, Vec3::Z)))
}

fn split(b: &Brep, ask: &FullAsk, cuts: &[Surface]) -> (Brep, FullAsk) {
    let tools: Vec<_> = cuts.iter().map(Tool::Surface).collect();
    let out = with_cx(|cx| split_faces(b, &ask.middle, &tools, cx)).unwrap();
    let kept = |f: &FaceId| out.changes.faces.kept(*f);
    let sides = ask
        .sides
        .each_ref()
        .map(|side| side.iter().flat_map(kept).collect());
    let middle: Vec<_> = ask.middle.iter().flat_map(kept).collect();
    assert!(middle.len() > ask.middle.len());
    (out.body, FullAsk { sides, middle })
}

fn run(b: &Brep, ask: &FullAsk) -> Result<BlendedFull, FullError> {
    with_cx(|cx| blend_full(b, std::slice::from_ref(ask), cx))
}

/// The history starts at the split body. A patch in the middle of the
/// width can have no wall edge and still has to be recorded as removed.
fn history(b: &Brep, ask: &FullAsk, out: &BlendedFull) {
    let done = &out.done;
    for &face in &ask.middle {
        assert!(b.face(face).is_some());
        assert!(done.body.face(face).is_none());
        assert!(done.changes.faces.removed.contains(&face));
        for kept in done.changes.faces.kept(face) {
            assert!(out.made.iter().any(|m| m.face() == kept));
        }
    }
    for edge in b
        .edges()
        .filter(|e| e.fins().all(|f| ask.middle.contains(&f.face)))
    {
        assert!(done.body.edge(edge.id()).is_none());
        assert!(done.changes.edges.removed.contains(&edge.id()));
    }
    assert_eq!(out.made.len(), 2);
    for (m, side) in out.made.iter().zip(&ask.sides) {
        let [wall, patch] = m.between();
        assert_eq!(m.ask(), 0);
        assert!(done.body.face(m.face()).is_some());
        assert_eq!(side, &[wall]);
        assert!(ask.middle.contains(&patch));
        assert!(
            b.face(wall)
                .unwrap()
                .uses()
                .any(|u| u.edge().fins().any(|fin| fin.face == patch))
        );
    }
}

/// A section loses (or gains) a rectangle of 10 by 5 less a half disc of
/// radius 5. Moving a split across the line of contact changes none of it.
#[test]
fn the_whole_middle_goes_in_either_order_on_a_rib_and_in_a_groove() {
    for groove in [false, true] {
        let (b, plain) = shape(groove);
        let reference = run(&b, &plain).unwrap();
        let delta = 40.0 * 25.0 * (2.0 - FRAC_PI_2);
        let want = vol(&b) + if groove { delta } else { -delta };
        for cuts in [
            vec![across(-13.0)],
            vec![across(-4.0), across(7.5)],
            vec![across(2.0), across(2.001)],
            vec![along(0.0)],
            vec![along(-3.5), along(1.0)],
            vec![along(2.0), across(3.0)],
        ] {
            let (s, mut ask) = split(&b, &plain, &cuts);
            for flip in [false, true, false, true] {
                if flip {
                    ask.middle.reverse();
                } else {
                    ask.sides.swap(0, 1);
                }
                let out = run(&s, &ask).unwrap();
                let result = &out.done.body;
                full_clean(result, "split middle");
                assert_eq!(
                    result
                        .regions()
                        .filter(|r| r.is_solid())
                        .flat_map(scx_brep::Region::shells)
                        .count(),
                    1
                );
                assert!(result.edges().all(|e| e.fins().len() == 2));
                assert!((vol(result) - want).abs() < 1e-6);
                assert!((vol(result) - vol(&reference.done.body)).abs() < 1e-6);
                assert_eq!(out.radii, reference.radii);
                assert_eq!(out.construction_radii, reference.construction_radii);
                history(&s, &ask, &out);
            }
        }
    }
}

/// The pieces need not come from one cut: here one of three has the same plane with another frame, before or behind
/// the others', as a part put together from blocks has.
#[test]
fn a_piece_on_the_same_plane_with_another_frame_is_part_of_the_middle() {
    let (b, plain) = shape(false);
    let want = vol(&run(&b, &plain).unwrap().done.body);
    let (s, ask) = split(&b, &plain, &[across(-4.0), across(7.5)]);
    for piece in 0..3 {
        for x in [-100.0, 100.0] {
            let mut d = s.edit();
            let at = Frame::new(p3(x, 0.0, 20.0), Vec3::Z, Vec3::X).unwrap();
            d.edit_face(ask.middle[piece], |rec| {
                rec.surface = Surface::Plane(Plane::new(at));
            });
            let doc = Document::default();
            d.write_pcurves(ask.middle[piece], &doc).unwrap();
            let mixed = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
            let out = run(&mixed, &ask).unwrap_or_else(|e| panic!("piece {piece}, {x}: {e}"));
            full_clean(&out.done.body, "a middle with two frames");
            assert!((vol(&out.done.body) - want).abs() < 1e-6);
            history(&mixed, &ask, &out);
        }
    }
}

/// The top widens at x = 7. Only the patch beyond the cut runs
/// outside the walls, even when its id disappears in the temporary merge.
#[test]
fn a_patch_that_runs_past_a_wall_is_named() {
    let stock = block([-20.0, -5.0, 0.0], [20.0, 12.0, 20.0]);
    let b = cut(&stock, &block([-21.0, 5.0, -1.0], [7.0, 13.0, 21.0]));
    let plain = between(&b, 20.0);
    for x in [-9.0, 4.0] {
        let (s, mut ask) = split(&b, &plain, &[across(x)]);
        let edge = s.edge(edge_at(&s, p3(12.0, 12.0, 20.0))).unwrap();
        let face = edge
            .fins()
            .map(|f| f.face)
            .find(|f| ask.middle.contains(f))
            .unwrap();
        for _ in 0..2 {
            assert_eq!(run(&s, &ask).unwrap_err(), FullError::MiddleStays { face });
            ask.middle.reverse();
            ask.sides.swap(0, 1);
        }
        full_clean(&s, "the input after refusal");
    }
}

/// A different flat face of the solid must not disappear into the history
/// of the real middle, even when the caller puts it first.
#[test]
fn an_extra_face_is_refused_by_its_original_name() {
    let (b, plain) = shape(false);
    let (s, mut ask) = split(&b, &plain, &[across(2.0)]);
    let bottom = s
        .edges()
        .find(|e| {
            e.start().point().z == 0.0
                && e.end().point().z == 0.0
                && e.fins().any(|f| ask.sides[0].contains(&f.face))
        })
        .unwrap();
    let face = bottom
        .fins()
        .map(|f| f.face)
        .find(|f| !ask.sides[0].contains(f))
        .unwrap();
    ask.middle.push(face);
    for _ in 0..2 {
        assert_eq!(run(&s, &ask).unwrap_err(), FullError::MiddleStays { face });
        ask.middle.reverse();
    }
}

/// Two runs with a patch missing between them are not a single strip.
/// The isolated end is the only selection outside the connected pair.
#[test]
fn the_join_does_not_cross_a_patch_the_caller_left_out() {
    let (b, plain) = shape(false);
    let (s, mut ask) = split(&b, &plain, &[across(-10.0), across(0.0), across(10.0)]);
    let at = |x| {
        let edge = s.edge(edge_at(&s, p3(x, -5.0, 20.0))).unwrap();
        edge.fins()
            .map(|f| f.face)
            .find(|f| ask.middle.contains(f))
            .unwrap()
    };
    let (gap, face) = (at(5.0), at(15.0));
    ask.middle.retain(|&f| f != gap);
    assert_eq!(ask.middle.len(), 3);
    for _ in 0..2 {
        assert_eq!(run(&s, &ask).unwrap_err(), FullError::MiddleStays { face });
        ask.middle.reverse();
    }
}

#[test]
fn the_join_and_the_round_share_the_budget_and_stop() {
    let (b, plain) = shape(false);
    let (s, ask) = split(&b, &plain, &[across(2.0), across(-7.0)]);
    let within = |limit, stop: &Stop| {
        let settings = Settings::new().with_budget(limit);
        let doc = Document::default();
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        blend_full(&s, std::slice::from_ref(&ask), &mut cx)
    };
    let free = Stop::new();
    assert!(matches!(within(24, &free), Err(FullError::Exhausted(_))));
    let stopped = Stop::new();
    stopped.set();
    assert_eq!(within(u64::MAX, &stopped).unwrap_err(), FullError::Stopped);
}

/// A disc in the middle of the top, cut in two with it. The round would take the half that was
/// not named along with the rest: it is no opening, so it is told. A hole beside it is one.
#[test]
fn a_patch_left_out_inside_the_strip_is_not_taken_unasked() {
    let b = cut(
        &block([0.0, -5.0, 0.0], [60.0, 5.0, 20.0]),
        &cylinder([20.0, 0.0, -1.0], [0.0, 0.0, 1.0], 2.0, 30.0),
    );
    let rims = [-5.0, 5.0].map(|y| b.edge(edge_at(&b, p3(30.0, y, 20.0))).unwrap());
    let on = |i: usize| rims[i].fins().map(|fin| fin.face);
    let mid = on(0).find(|f| on(1).any(|g| g == *f)).unwrap();
    let plain = FullAsk {
        sides: [0, 1].map(|i| vec![on(i).find(|f| *f != mid).unwrap()]),
        middle: vec![mid],
    };
    let rod = cylinder([40.0, 0.0, -50.0], [0.0, 0.0, 1.0], 1.5, 100.0);
    let round = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
    let disc = rod.faces().find(round).unwrap().surface().clone();
    let (s, ask) = split(&b, &plain, &[disc, across(40.0)]);
    assert_eq!(ask.middle.len(), 4);
    let whole = run(&s, &ask).unwrap();
    let want = vol(&run(&b, &plain).unwrap().done.body);
    full_clean(&whole.done.body, "all four");
    assert!((vol(&whole.done.body) - want).abs() < 1e-6);
    // the halves of the disc are the patches without an edge at a wall
    let inner: Vec<FaceId> = ask
        .middle
        .iter()
        .copied()
        .filter(|&f| {
            let mut across = s
                .face(f)
                .unwrap()
                .uses()
                .flat_map(|u| u.edge().fins().map(|x| x.face));
            !across.any(|g| ask.sides.iter().any(|side| side.contains(&g)))
        })
        .collect();
    assert_eq!(inner.len(), 2);
    // each half alone, and the whole disc
    for out in [vec![inner[0]], vec![inner[1]], inner.clone()] {
        let mut less = ask.clone();
        less.middle.retain(|f| !out.contains(f));
        for _ in 0..2 {
            match run(&s, &less) {
                Err(FullError::MiddleStays { face }) => assert!(out.contains(&face)),
                other => panic!("{out:?}: {:?}", other.map(|o| vol(&o.done.body))),
            }
            less.middle.reverse();
        }
    }
}

/// `ask` on `limit` units, and what the scratch says was charged.
fn granted(b: &Brep, ask: &FullAsk, limit: u64) -> (Result<BlendedFull, FullError>, u64) {
    let settings = Settings::new().with_budget(limit);
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_full(b, std::slice::from_ref(ask), &mut cx);
    (out, scratch.charged())
}

/// Leaves out of the middle its panel at the end `x` of the strip.
fn without_end(b: &Brep, ask: &FullAsk, x: f64) -> (FullAsk, FaceId) {
    let at = |f: &FaceId| {
        let mut uses = b.face(*f).unwrap().uses();
        uses.any(|u| (u.edge().start().point().x - x).abs() < 1e-9)
    };
    let mut less = ask.clone();
    let end = ask.middle.iter().copied().find(at).unwrap();
    less.middle.retain(|&f| f != end);
    (less, end)
}

/// The panel at one end of the strip is not named: the round stops at it and it stays. What is
/// read of it after the round is built is in the report and in the scratch, and every short grant is
/// told.
#[test]
fn a_panel_left_out_at_the_end_stays_and_its_last_look_is_reported() {
    for groove in [false, true] {
        let (b, plain) = shape(groove);
        let (s, ask) = split(&b, &plain, &[across(-12.0), across(0.0)]);
        for (x, long) in [(20.0, 20.0), (-20.0, 32.0)] {
            let (less, end) = without_end(&s, &ask, x);
            let (out, charged) = granted(&s, &less, u64::MAX);
            let out = out.unwrap();
            full_clean(&out.done.body, "an end left out");
            assert!(out.done.body.face(end).is_some());
            // a half disc of 5 for a flat 10 wide
            let taken = (vol(&s) - vol(&out.done.body)).abs();
            let want = (50.0 - 12.5 * core::f64::consts::PI) * long;
            assert!((taken - want).abs() < 1e-6, "{groove} {x}: {taken} {want}");
            // the edge builder charges a few units it does not report, as for one face named
            let (t, ask) = split(&b, &plain, &[across(if x > 0.0 { 0.0 } else { -12.0 })]);
            let (one, once) = granted(&t, &without_end(&t, &ask, x).0, u64::MAX);
            let own = once - one.unwrap().done.report.work;
            assert_eq!(out.done.report.work + own, charged, "{groove} {x}");
            // the edge builder asks for more than it charges in the end
            let kind = |limit| granted(&s, &less, limit).0.err().map(|e| e.kind());
            let (mut short, mut need) = (0, 1 << 20);
            while need - short > 1 {
                let limit = u64::midpoint(short, need);
                *(if kind(limit).is_none() {
                    &mut need
                } else {
                    &mut short
                }) = limit;
            }
            assert!(charged <= need, "{groove} {x}: {charged} {need}");
            for limit in (0..need).step_by(7).chain([need - 1]) {
                let told = Some(ErrorKind::Exhausted);
                assert_eq!(kind(limit), told, "{groove} {x}: {limit} of {need}");
            }
        }
    }
}

/// Twice the dividers are twice the reading, and edges elsewhere on the part are not read again
/// for each.
#[test]
fn many_dividers_are_read_in_proportion() {
    let work = |pits: u32, dividers: u32| {
        let mut b = shape(false).0;
        for i in 0..pits {
            let x = -19.0 + 38.0 * f64::from(i) / f64::from(pits);
            b = cut(&b, &block([x, -1.0, -1.0], [x + 1.0, 1.0, 2.0]));
        }
        let plain = between(&b, 20.0);
        let place = |i: u32| -19.0 + 19.0 * f64::from(i) / f64::from(dividers);
        let cuts: Vec<_> = (0..=dividers).map(|i| across(place(i))).collect();
        let (s, ask) = split(&b, &plain, &cuts);
        let (less, end) = without_end(&s, &ask, 20.0);
        let out = run(&s, &less).unwrap();
        assert!(out.done.body.face(end).is_some());
        out.done.report.work
    };
    let [few, many] = [0, 6].map(|pits| {
        let [a, b, c] = [8, 16, 32].map(|n| work(pits, n));
        assert!(a < b && b < c && 4 * (c - b) <= 9 * (b - a), "{a} {b} {c}");
        c - b
    });
    assert!(many <= few + few / 10, "{many} {few}");
}
