// Written for solidcorex. Apache-2.0.
//! A piece of a foot round that a cut has parted from the flat face it runs into goes along when that face
//! is moved (#4947), by every operation that moves a face: the local move and offset, the direct edit, the face offset.
//!
//! **Truth.** The part drawn with the face at its new place, the same round and the same cuts; for #4947's own
//! part also by hand, the moved face's outline less what stands on it.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::type_complexity,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{Motion, move_faces};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::vector3d::Vec3;
use scx_offset::Join;
use scx_surface::Surface;

use crate::sc_b12::{block, cut, cylinder, face_at, fillet, mm, union, vol, with_cx};

const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// The part of #4947 with its plate `t` thick; the slot beside the upright goes from `slot[0]` to `slot[1]`.
fn plate(t: f64, slot: [f64; 2]) -> Brep {
    let b = block([0.0, -16.942752, -14.913993], [t, 33.885504, 29.827986]);
    let b = union(
        &b,
        &block([1.939801, -9.0, -1.995925], [8.937717, 15.0, 3.99185]),
    );
    let upright = block(
        [1.939801, 2.008149, -1.995925],
        [8.937717, 3.991851, 10.995925],
    );
    let b = union(&b, &upright);
    let at = [
        [t, -5.0, 1.995925],
        [t, 2.008149, 6.0],
        [t, -5.0, -1.995925],
        [t, 6.0, 4.0],
    ];
    let b = fillet(&b, &at, 0.461131);
    let b = cut(
        &b,
        &block([1.512184, -2.0, -2.457057], [20.242852, 3.5, 4.914114]),
    );
    let wide = slot[1] - slot[0];
    cut(
        &b,
        &block([1.512184, slot[0], 2.272604], [20.242852, wide, 27.555383]),
    )
}

/// A floor at `z` with a wall behind it from y = 20, its foot rounded by 2, and a groove 5 above the bottom along
/// that foot from y = 15 to 18.7: the round hangs on the wall alone.
fn groove(z: f64) -> Brep {
    let wall = block([0.0, 20.0, 0.0], [40.0, 10.0, 20.0]);
    let b = union(&block([0.0; 3], [40.0, 30.0, z]), &wall);
    let b = fillet(&b, &[[20.0, 20.0, z]], 2.0);
    cut(&b, &block([-1.0, 15.0, 5.0], [42.0, 3.7, 30.0]))
}

/// [`groove`] with the floor cut in two at x = 18 to 22, and with `through` the round too.
fn two_floors([left, right]: [f64; 2], through: bool) -> Brep {
    let floor = |x: f64, z: f64| block([x, 0.0, 0.0], [20.0, 30.0, z]);
    let round = |x: f64, z: f64| {
        let b = union(&floor(x, z), &block([x, 20.0, 0.0], [20.0, 10.0, 20.0]));
        fillet(&b, &[[x + 10.0, 20.0, z]], 2.0)
    };
    let b = union(&round(0.0, left), &round(20.0, right));
    let b = cut(&b, &block([-1.0, 15.0, 5.0], [42.0, 3.7, 30.0]));
    let far = if through { 21.0 } else { 16.0 };
    cut(&b, &block([18.0, -1.0, 5.0], [4.0, 1.0 + far, 30.0]))
}

/// A boss of radius 9 on a floor at `z`, its foot rounded by 2, and a ring groove round it out to radius 14 that
/// leaves the round 1.3 wide; with `gap` a slot across the round along that way too.
fn ring(z: f64, gap: Option<[f64; 2]>) -> Brep {
    let up = [0.0, 0.0, 1.0];
    let boss = cylinder([0.0; 3], up, 9.0, 25.0);
    let b = union(&block([-25.0, -25.0, 0.0], [50.0, 50.0, z]), &boss);
    let b = fillet(&b, &[[0.0, -9.0, z]], 2.0);
    let core = cylinder([0.0, 0.0, 4.0], up, 10.3, 40.0);
    let b = cut(&b, &cut(&cylinder([0.0, 0.0, 5.0], up, 14.0, 30.0), &core));
    match gap {
        Some([x, y]) => cut(&b, &cylinder([11.0 * x, 11.0 * y, 5.0], up, 1.5, 30.0)),
        None => b,
    }
}

/// Every operation that moves the flat faces `f` by `d` along `way`, their outer normal: each one's answer.
fn by_all(b: &Brep, f: &[FaceId], way: Vec3, d: f64) -> Vec<(&'static str, Result<Brep, String>)> {
    let (t, out) = (Motion::Translate(way * d), Motion::Offset(mm(d)));
    let asks: Vec<_> = f.iter().map(|&f| (f, mm(d))).collect();
    let local = |by| {
        with_cx(|cx| move_faces(b, f, by, cx))
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    };
    let direct = |by| {
        with_cx(|cx| scx_offset::direct::move_faces(b, f, by, cx))
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    };
    let faces = with_cx(|cx| scx_offset::offset_faces(b, &asks, Join::Extend, cx));
    vec![
        ("local move", local(t)),
        ("local offset", local(out)),
        ("direct move", direct(t)),
        ("direct offset", direct(out)),
        (
            "face offset",
            faces.map(|d| d.body).map_err(|e| format!("{e:?}")),
        ),
    ]
}

fn sound(b: &Brep) -> bool {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    report.list.is_empty() && report.class == Class::Solid
}

/// Every operation gives a sound body of the volume and the faces of `want`.
#[track_caller]
fn goes(name: &str, b: &Brep, f: &[FaceId], way: Vec3, d: f64, want: &Brep) {
    for (how, got) in by_all(b, f, way, d) {
        let got = got.unwrap_or_else(|e| panic!("{name} by {d}, {how}: {e}"));
        let (v, w) = (vol(&got), vol(want));
        assert!(
            (v - w).abs() <= 1e-9 * w,
            "{name} by {d}, {how}: {v} not {w}"
        );
        assert_eq!(
            got.faces().len(),
            want.faces().len(),
            "{name} by {d}, {how}"
        );
        assert!(sound(&got), "{name} by {d}, {how}");
    }
}

/// Every operation refuses the move for a round it can't take along.
#[track_caller]
fn refused(name: &str, b: &Brep, f: &[FaceId], way: Vec3, d: f64) {
    for (how, got) in by_all(b, f, way, d) {
        let Err(e) = got else {
            panic!("{name} by {d}, {how}: built");
        };
        assert!(e.contains("TouchesBlend"), "{name} by {d}, {how}: {e}");
    }
}

/// `b` with the surfaces of the faces that `take` picks given as nets.
fn on_nets(b: &Brep, take: fn(&Surface) -> bool) -> Brep {
    let taken = b.faces().filter(|f| take(f.surface()));
    nets_at(b, &taken.map(scx_brep::Face::id).collect::<Vec<_>>())
}

/// `b` with the surfaces of `faces` given as nets.
fn nets_at(b: &Brep, faces: &[FaceId]) -> Brep {
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let mut d = b.edit();
    for &f in faces {
        let face = b.face(f).unwrap();
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    for &f in faces {
        d.write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

#[test]
fn a_piece_of_a_foot_round_cut_loose_goes_with_the_plate() {
    let (t, x) = (3.879601, Vec3::new(1.0, 0.0, 0.0));
    let own = [0.411385, 1.774372];
    // #4947's slot, a wider one that leaves less of the piece, and a narrower one
    for slot in [own, [-0.6, 1.9], [1.0, 1.6]] {
        let was = plate(t, slot);
        let f = face_at(&was, [t, -16.642752, -14.613993]);
        for d in [0.03, -0.03, 0.5, -0.5] {
            goes(
                &format!("slot {slot:?}"),
                &was,
                &[f],
                x,
                d,
                &plate(t + d, slot),
            );
        }
    }
    // by hand: the plate's outline less what stands on it and the notches in its edge
    let was = plate(t, own);
    let f = face_at(&was, [t, -16.642752, -14.613993]);
    for (how, got) in by_all(&was, &[f], x, 0.03) {
        let more = vol(&got.unwrap()) - vol(&was);
        let want = 0.03 * (976.507689 - 73.865499);
        assert!((more - want).abs() < 1e-5, "{how}: {more} not {want}");
    }
}

#[test]
fn a_round_a_groove_parts_from_its_floor_goes_in_and_out_with_it() {
    let was = groove(10.0);
    let f = face_at(&was, [3.0, 3.0, 10.0]);
    for d in [0.03, 1.0, 3.0, -0.03, -1.0, -3.0] {
        goes("groove", &was, &[f], UP, d, &groove(10.0 + d));
    }
    // round a boss, whole, and cut across beside the seam and a quarter round
    for gap in [None, Some([1.0, 0.0]), Some([0.8, 0.6]), Some([0.0, 1.0])] {
        let was = ring(10.0, gap);
        let f = face_at(&was, [-24.0, -24.0, 10.0]);
        for d in [0.03, 1.0, -0.03, -1.0] {
            goes(
                &format!("ring {gap:?}"),
                &was,
                &[f],
                UP,
                d,
                &ring(10.0 + d, gap),
            );
        }
    }
}

/// The same part with its round, its flats or all its faces given as nets has the same answer.
#[test]
fn a_parted_round_on_a_net_goes_along_too() {
    let round = |s: &Surface| matches!(s, Surface::Cylinder(_));
    let flat = |s: &Surface| matches!(s, Surface::Plane(_));
    for take in [round, flat, |_: &Surface| true] {
        let was = on_nets(&groove(10.0), take);
        let f = face_at(&was, [3.0, 3.0, 10.0]);
        for d in [0.5, -0.5] {
            goes("net", &was, &[f], UP, d, &groove(10.0 + d));
        }
    }
}

/// A round slot down to the floor's level, slit along its bottom, is two pieces of one tube that touch the
/// floor's plane where the slit is. It is no round of that floor and stays.
#[test]
fn a_slit_round_slot_as_deep_as_the_floor_stays() {
    let along = [1.0, 0.0, 0.0];
    let b = block([0.0; 3], [40.0, 30.0, 25.0]);
    let b = cut(&b, &block([-1.0, -1.0, 10.0], [42.0, 16.0, 30.0]));
    let b = cut(&b, &cylinder([-1.0, 24.0, 14.0], along, 4.0, 42.0));
    let b = cut(&b, &block([-1.0, 20.0, 14.0], [42.0, 8.0, 30.0]));
    let b = cut(&b, &block([-1.0, 23.0, 5.0], [42.0, 2.0, 30.0]));
    let f = face_at(&b, [3.0, 3.0, 10.0]);
    for d in [1.0, -1.0] {
        for (how, got) in by_all(&b, &[f], UP, d) {
            let (v, want) = (vol(&got.unwrap()), vol(&b) + 600.0 * d);
            assert!(
                (v - want).abs() <= 1e-9 * want,
                "{how} by {d}: {v} not {want}"
            );
        }
    }
}

/// Of two floors at one level each has the piece of round before it. One piece before both is nobody's to
/// take: it goes with the two together, and a move of one is refused.
#[test]
fn a_parted_round_goes_with_the_floor_it_lies_before() {
    let z = 10.0;
    for through in [true, false] {
        let was = two_floors([z, z], through);
        let [l, r] = [3.0, 37.0].map(|x| face_at(&was, [x, 3.0, z]));
        for d in [0.5, -0.5] {
            let both = two_floors([z + d, z + d], through);
            goes("both", &was, &[l, r], UP, d, &both);
            if through {
                goes("left", &was, &[l], UP, d, &two_floors([z + d, z], true));
                goes("right", &was, &[r], UP, d, &two_floors([z, z + d], true));
            } else {
                refused("left alone", &was, &[l], UP, d);
                refused("right alone", &was, &[r], UP, d);
            }
        }
    }
}

/// The same with either floor, both or none given as a net.
#[test]
fn a_floor_on_a_net_has_its_own_round_too() {
    let z = 10.0;
    for through in [true, false] {
        let plain = two_floors([z, z], through);
        for nets in [&[][..], &[3.0], &[37.0], &[3.0, 37.0]] {
            let faces: Vec<FaceId> = nets.iter().map(|&x| face_at(&plain, [x, 3.0, z])).collect();
            let was = nets_at(&plain, &faces);
            for (x, what) in [(3.0, "left"), (37.0, "right")] {
                let f = face_at(&was, [x, 3.0, z]);
                let name = format!("{what}, nets {nets:?}");
                for d in [0.5, -0.5] {
                    if through {
                        let to = if x < 20.0 { [z + d, z] } else { [z, z + d] };
                        goes(&name, &was, &[f], UP, d, &two_floors(to, true));
                    } else {
                        refused(&name, &was, &[f], UP, d);
                    }
                }
            }
        }
    }
}

/// An island in the groove that stays, nearer than the floor to a part of the line the round lost, wherever along
/// it: not told whose the round is. An island lower than the floor changes nothing.
#[test]
fn an_island_beside_the_lost_line_is_seen_wherever_it_stands() {
    let with = |z: f64, x: f64, y: [f64; 2]| {
        let island = block([x, y[0], 0.0], [1.0, y[1] - y[0], 10.0]);
        union(&groove(z), &island)
    };
    for x in [1.0, 4.5, 8.0, 9.7, 13.3, 18.0, 19.5, 23.1, 29.9, 31.0, 36.5] {
        let was = with(10.0, x, [16.0, 17.0]);
        let f = face_at(&was, [3.0, 3.0, 10.0]);
        let island = face_at(&was, [x + 0.5, 16.5, 10.0]);
        for nets in [&[][..], &[f], &[island], &[f, island]] {
            let was = nets_at(&was, nets);
            for d in [0.5, -0.5] {
                refused(&format!("island at {x}, nets {nets:?}"), &was, &[f], UP, d);
            }
        }
    }
    // one whose top is under the floor's level is no rival
    let was = union(&groove(10.0), &block([8.0, 15.2, 0.0], [4.0, 1.8, 9.0]));
    let to = union(&groove(10.5), &block([8.0, 15.2, 0.0], [4.0, 1.8, 9.0]));
    let f = face_at(&was, [3.0, 3.0, 10.0]);
    goes("island below", &was, &[f], UP, 0.5, &to);
}

/// A piece that has lost the strip at its wall too rests on nothing it could slide along: refused by name. So are two
/// flats offset by unlike distances with such a piece beside one.
#[test]
fn a_parted_round_that_can_t_go_along_is_named() {
    let was = cut(&groove(10.0), &block([-1.0, 19.5, 5.0], [42.0, 1.0, 30.0]));
    let f = face_at(&was, [3.0, 3.0, 10.0]);
    for d in [0.5, -0.5] {
        refused("strip", &was, &[f], UP, d);
    }
    let was = groove(10.0);
    let f = face_at(&was, [3.0, 3.0, 10.0]);
    let top = face_at(&was, [3.0, 25.0, 20.0]);
    let asks = [(f, mm(0.5)), (top, mm(1.0))];
    let e = with_cx(|cx| scx_offset::offset_faces(&was, &asks, Join::Extend, cx))
        .map(|d| vol(&d.body))
        .unwrap_err();
    assert!(format!("{e:?}").contains("TouchesBlend"), "{e:?}");
}

/// Another solid's round at the same level has nothing to do with the floor moved.
#[test]
fn another_solid_s_parted_round_stays() {
    let was = union(&groove(10.0), &block([50.0, 0.0, 0.0], [10.0, 10.0, 10.0]));
    let f = face_at(&was, [55.0, 5.0, 10.0]);
    for (how, got) in by_all(&was, &[f], UP, 1.0) {
        let (v, want) = (vol(&got.unwrap()), vol(&was) + 100.0);
        assert!((v - want).abs() <= 1e-9 * want, "{how}: {v} not {want}");
    }
}

/// Looking for the pieces is paid for: the whole grant makes the move, one short of it is exhausted, and a stop
/// is a stop.
#[test]
fn the_look_for_parted_rounds_is_counted() {
    let d = Document::default();
    let was = groove(10.0);
    let f = face_at(&was, [3.0, 3.0, 10.0]);
    let by = Motion::Translate(UP);
    let run = |b: &Brep, f, grant| move_faces(b, &[f], by, &mut PlainCx::with_budget(grant).cx(&d));
    let work = run(&was, f, u64::MAX).unwrap().report.work;
    assert_eq!(run(&was, f, work).unwrap().report.work, work);
    for grant in (0..200).chain([work / 2, work - 1]) {
        let e = run(&was, f, grant).map(|d| d.report.work).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant} of {work}: {e:?}");
    }
    let stop = Stop::new();
    stop.set();
    let (settings, mut scratch) = (Settings::new(), Scratch::new());
    let mut cx = scx_brep::op::Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let e = move_faces(&was, &[f], by, &mut cx)
        .map(|d| d.report.work)
        .unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
}

/// A floor whose foot round hangs on the wall alone, its front edge rounded by 0.8 where `front`, and on the wall a
/// boss with a rounded rim, its top at 26 + `boss`.
fn floor_and_boss(floor: f64, boss: f64, front: bool) -> Brep {
    let b = groove(10.0 + floor);
    let b = if front {
        fillet(&b, &[[20.0, 0.0, 10.0 + floor]], 0.8)
    } else {
        b
    };
    let post = cylinder([20.0, 25.0, 18.0], [0.0, 0.0, 1.0], 3.0, 8.0 + boss);
    fillet(&union(&b, &post), &[[20.0, 28.0, 26.0 + boss]], 0.8)
}

/// Beside a boss moved in the same call, whose rim's round goes with it (#2695), the floor does what it does alone:
/// its parted piece goes along, and the straight round on its own front edge stays.
#[test]
fn a_boss_moved_with_the_floor_has_no_say_in_its_rounds() {
    let was = floor_and_boss(0.0, 0.0, false);
    let picks = [[20.0, 5.0, 10.0], [20.0, 25.0, 26.0]].map(|p| face_at(&was, p));
    for d in [0.5, -0.5] {
        let want = floor_and_boss(d, d, false);
        for p in [picks, [picks[1], picks[0]]] {
            for by in [Motion::Translate(UP * d), Motion::Offset(mm(d))] {
                let got = with_cx(|cx| move_faces(&was, &p, by, cx)).unwrap().body;
                assert!((vol(&got) - vol(&want)).abs() < 1e-6, "{d} {by:?}");
                assert!(sound(&got), "{d} {by:?}");
            }
        }
    }
    let was = floor_and_boss(0.0, 0.0, true);
    let picks = [[20.0, 5.0, 10.0], [20.0, 25.0, 26.0]].map(|p| face_at(&was, p));
    for d in [0.5, -0.5] {
        let go = |p: &[FaceId]| {
            let by = Motion::Translate(UP * d);
            with_cx(|cx| move_faces(&was, p, by, cx)).map(|m| m.body)
        };
        let [floor, boss] = picks.map(|f| vol(&go(&[f]).unwrap()) - vol(&was));
        for p in [picks, [picks[1], picks[0]]] {
            let got = go(&p).unwrap();
            let off = vol(&got) - vol(&was) - floor - boss;
            assert!(off.abs() < 1e-6 && sound(&got), "{d}: {off}");
            // an offset steps off no round, so the front one is torn
            let by = Motion::Offset(mm(d));
            assert!(with_cx(|cx| move_faces(&was, &p, by, cx)).is_err(), "{d}");
        }
    }
}
