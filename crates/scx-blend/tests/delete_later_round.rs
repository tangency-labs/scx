// Written for solidcorex. Apache-2.0.
//! Delete Face of an upright round a later round runs into (row `PF4855`, pin #30837):
//! `scx_blend::delete_faces_past_later_round`. The pin's PR adds no solidcore test; these are
//! its situations, built from the faces up, each against the body made as if the deleted round
//! had never been there (the later round put on the sharp edges), with the pin's volumes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use crate::sc::b4::base::{block, chain, chamfer, cut, faces, round_ask, union, vol, with_cx};
use crate::sc::b4::{blend_turn, pick};
use scx_blend::{TurnChoice, delete_faces_past_later_round};
use scx_bodyq::BodyqError;
use scx_brep::op::{PlainCx, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId, Origin};
use scx_check::Scope;
use scx_local::{
    DeleteRefusal, DeleteUnsupported, LocalCause, LocalDefect, LocalError, LocalRefusal,
    delete_faces,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_testkit::bodies::net_lid;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// `b` with the edges nearest `picks` rounded at `r`, mitred (SolidCraft's `fillet`).
fn fillet(b: &Brep, picks: &[Point3], r: f64) -> Brep {
    let edges: Vec<_> = picks.iter().map(|&q| pick(b, q, 1e-3).unwrap()).collect();
    blend_turn(b, &[round_ask(edges, r)], TurnChoice::Mitre)
        .unwrap()
        .done
        .body
}

fn face_near(b: &Brep, q: Point3) -> FaceId {
    let fs: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let n = scx_bodyq::closest_to_point(b, &fs, &[], q, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    match n.member {
        Entity::Face(f) => f,
        other => panic!("{other:?}"),
    }
}

/// A 40 x 20 x 30 block, or the same pocket in a larger block, its bottom-front edge rounded
/// at 5, its front-left upright at 3, and a later round of 1 along the left bottom edge
/// running round the upright's foot: the upright round, the never-rounded body and the input.
fn later_round_case(pocket: bool) -> (Brep, FaceId, Brep) {
    let base = if pocket {
        let outer = block([-10.0, -10.0, -10.0], [50.0, 30.0, 30.0]);
        cut(&outer, &block([0.0, 0.0, 0.0], [40.0, 20.0, 40.0]))
    } else {
        block([0.0; 3], [40.0, 20.0, 30.0])
    };
    let bottom = fillet(&base, &[p(20.0, 0.0, 0.0)], 5.0);
    let upright = fillet(&bottom, &[p(0.0, 0.0, 15.0)], 3.0);
    let ch = chain(&upright, &[p(0.0, 12.5, 0.0)]);
    let input = blend_turn(&upright, &[round_ask(ch, 1.0)], TurnChoice::Mitre)
        .unwrap()
        .done
        .body;
    let round = face_near(&input, p(0.879, 0.879, 15.0));
    let never = fillet(&bottom, &[p(0.0, 4.0, 0.101), p(0.0, 12.5, 0.0)], 1.0);
    (input, round, never)
}

fn later_round_deletes_to_never(pocket: bool, pin_volume: f64) {
    let (input, round, never) = later_round_case(pocket);
    // the round alone does not come off: it ends in the later round's corner patch
    let refused = with_cx(|cx| delete_faces(&input, &[round], cx)).unwrap_err();
    assert!(matches!(refused, LocalError::Unsupported(_)), "{refused:?}");
    let done = with_cx(|cx| delete_faces_past_later_round(&input, &[round], cx)).unwrap();
    let b = &done.body;
    assert!(
        with_cx(|cx| scx_check::check(b, cx, Scope::Full))
            .unwrap()
            .is_clean()
    );
    assert_eq!(faces(b), faces(&never));
    let (got, want) = (vol(b), vol(&never));
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
    assert!(
        (got - pin_volume).abs() <= 1e-6 * pin_volume,
        "{got} vs pin {pin_volume}"
    );
    // the round put back owes the pin's retry (RD98)
    assert!(
        done.report.warnings.iter().any(|w| w.kind
            == WarningKind::Sampled {
                owed: Owed::PinRetry
            }),
        "{:?}",
        done.report.warnings
    );
}

/// The pin's block case: 11 faces less the upright round leaves the block with the bottom
/// round and the later round on the sharp corner, 10 faces.
#[test]
fn an_upright_round_comes_off_through_a_later_round_on_a_block() {
    later_round_deletes_to_never(false, PIN_BLOCK);
}

/// The same inside a pocket (the rounds concave).
#[test]
fn an_upright_round_comes_off_through_a_later_round_in_a_pocket() {
    later_round_deletes_to_never(true, PIN_POCKET);
}

/// Without the later round the round comes off by its neighbours alone, the first route, as
/// before: nothing is retried.
#[test]
fn an_upright_round_without_a_later_round_comes_off_by_its_neighbours() {
    let outer = block([-10.0, -10.0, -10.0], [50.0, 30.0, 30.0]);
    let pk = cut(&outer, &block([0.0, 0.0, 0.0], [40.0, 20.0, 40.0]));
    let bottom = fillet(&pk, &[p(20.0, 0.0, 0.0)], 5.0);
    let input = fillet(&bottom, &[p(0.0, 0.0, 15.0)], 3.0);
    let round = face_near(&input, p(0.879, 0.879, 15.0));
    let done = with_cx(|cx| delete_faces_past_later_round(&input, &[round], cx)).unwrap();
    assert_eq!(faces(&done.body), faces(&bottom));
    let (got, want) = (vol(&done.body), vol(&bottom));
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
    assert!((got - PIN_POCKET_UPRIGHT).abs() <= 1e-6 * got, "{got}");
    assert!(done.report.warnings.iter().all(|w| w.kind
        != WarningKind::Sampled {
            owed: Owed::PinRetry
        }));
}

/// A notch cut through the upright round's top before the later round: the later round's
/// corner patch is beside it, but with the round gone the selection does not come off either.
/// The pin refuses it by its corner-patch refusal ("ends in face …, the corner of a round made
/// after it"), and so does this.
#[test]
fn a_notched_upright_round_is_refused_by_the_later_round() {
    let blk = block([0.0; 3], [40.0, 20.0, 30.0]);
    let bottom = fillet(&blk, &[p(20.0, 0.0, 0.0)], 5.0);
    let upright = fillet(&bottom, &[p(0.0, 0.0, 15.0)], 3.0);
    let notched = cut(&upright, &block([-1.0, -1.0, 15.0], [2.0, 2.0, 20.0]));
    let ch = chain(&notched, &[p(0.0, 12.5, 0.0)]);
    let input = blend_turn(&notched, &[round_ask(ch, 1.0)], TurnChoice::Mitre)
        .unwrap()
        .done
        .body;
    let round = face_near(&input, p(0.879, 0.879, 10.0));
    let past = with_cx(|cx| delete_faces_past_later_round(&input, &[round], cx)).unwrap_err();
    assert!(
        matches!(
            past,
            LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::LaterRoundCorner { by, .. }))
                if by == round
        ),
        "{past:?}"
    );
}

/// Row PF9764: a deletion that runs out of budget has not refused the faces. Its error is the
/// answer, up to the last budget too small for it, never the later round's refusal; with enough
/// the later round is asked. The upright round alone is refused before any search, so a second
/// face is picked with it, each that makes the deletion search.
#[test]
fn a_first_deletion_that_runs_out_is_not_a_later_rounds_refusal() {
    let (input, round, _) = later_round_case(false);
    let doc = Document::default();
    let mut asked = 0;
    for g in input.faces().map(scx_brep::Face::id) {
        let free = |s: &Surface| matches!(s, Surface::Nurbs(_) | Surface::Procedural(_));
        // the later round's own corner patch stays
        if g == round || free(input.face(g).unwrap().surface()) {
            continue;
        }
        let picks = [round, g];
        let spent = |limit: u64| {
            let cx = &mut PlainCx::with_budget(limit);
            delete_faces(&input, &picks, &mut cx.cx(&doc)).is_err_and(|e| e.spent())
        };
        if !spent(0) {
            continue;
        }
        let past = |limit: u64| {
            let cx = &mut PlainCx::with_budget(limit);
            delete_faces_past_later_round(&input, &picks, &mut cx.cx(&doc))
        };
        // the least budget the first deletion comes to an answer of its own with
        let (mut short, mut enough) = (0, 1_u64 << 40);
        assert!(!spent(enough), "{g:?}");
        while enough - short > 1 {
            let mid = short.midpoint(enough);
            if spent(mid) {
                short = mid;
            } else {
                enough = mid;
            }
        }
        for limit in [0, short / 2, short] {
            let e = past(limit).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{g:?} {limit}: {e:?}");
        }
        asked += u32::from(matches!(
            past(u64::MAX),
            Ok(_)
                | Err(LocalError::Refused(LocalRefusal::Delete(
                    DeleteRefusal::LaterRoundCorner { .. }
                )))
        ));
    }
    assert!(asked > 0);
}

/// The upright round and one more face, asked for together: with four of them a side of the later
/// round's corner patch, a round's net, is continued along its spine to end the gap, and it cannot
/// run on, for its ball stops there. The search for how far it could go, and each net it marches, is
/// on the caller's grant: it ends within a hundred units, and at once where the grant or the stop
/// says so.
#[test]
fn a_round_that_cannot_run_on_is_refused_for_little() {
    let (input, round, _) = later_round_case(false);
    let doc = Document::default();
    let stop = Stop::new();
    stop.set();
    let mut found = 0;
    for g in input
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&g| g != round)
    {
        let ends = |limit: u64| {
            let cx = &mut PlainCx::with_budget(limit);
            delete_faces(&input, &[round, g], &mut cx.cx(&doc)).unwrap_err()
        };
        let unextended = |e: &LocalError| {
            matches!(
                e,
                LocalError::Unsupported(LocalCause::Delete(
                    DeleteUnsupported::BlendSideUnextended { .. }
                ))
            )
        };
        let cx = &mut PlainCx::new();
        match delete_faces(&input, &[round, g], &mut cx.cx(&doc)) {
            Err(e) if unextended(&e) => found += 1,
            _ => continue,
        }
        let e = ends(100);
        assert!(unextended(&e), "{g:?}: {e:?}");
        // the least grant that comes to this answer: a grant that ends before it, wherever, ends the
        // deletion
        let need = (0..=100).find(|&k| unextended(&ends(k))).unwrap();
        assert!(need > 3, "{g:?}: {need}");
        for limit in 0..need {
            let e = ends(limit);
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{g:?} {limit}: {e:?}");
        }
        let cx = &mut PlainCx::new();
        let e = delete_faces(&input, &[round, g], &mut cx.cx_stopping(&doc, &stop)).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Cancelled, "{g:?}: {e:?}");
    }
    assert_eq!(found, 4);
}

/// The later round's chain on the block: its cylinder and torus of radius 1 and its free-form
/// corner patch, the one free-form face with no corner above z = 20.
fn later_chain(b: &Brep) -> Vec<FaceId> {
    let low = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.edge().start().point().z < 20.0);
    let later: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(c) => (c.radius().mm() - 1.0).abs() <= 1e-9,
            Surface::Torus(t) => (t.minor().mm() - 1.0).abs() <= 1e-9,
            Surface::Nurbs(_) | Surface::Procedural(_) => low(f),
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(later.len(), 3, "{later:?}");
    later
}

/// Step 1 alone (row PF4899): the later round's chain (its cylinder and torus of radius 1 and
/// its free-form corner patch) comes off by its neighbours. Extended by the automatic distance
/// the curved neighbours run past the corner and leave the patch open (`TangentNeighbours`); at a
/// sixty-fourth of the block's diagonal they close, the pin's own retry (`shorter_ext_dists`),
/// owing it. The result is the body before the later round, as the pin's (8 faces).
#[test]
fn the_later_round_chain_comes_off_at_the_pins_shorter_distance() {
    let blk = block([0.0; 3], [40.0, 20.0, 30.0]);
    let bottom = fillet(&blk, &[p(20.0, 0.0, 0.0)], 5.0);
    let upright = fillet(&bottom, &[p(0.0, 0.0, 15.0)], 3.0);
    let ch = chain(&upright, &[p(0.0, 12.5, 0.0)]);
    let input = blend_turn(&upright, &[round_ask(ch, 1.0)], TurnChoice::Mitre)
        .unwrap()
        .done
        .body;
    let later = later_chain(&input);
    let done = with_cx(|cx| delete_faces(&input, &later, cx)).unwrap();
    let b = &done.body;
    assert!(
        with_cx(|cx| scx_check::check(b, cx, Scope::Full))
            .unwrap()
            .is_clean()
    );
    assert_eq!(faces(b), faces(&upright));
    let (got, want) = (vol(b), vol(&upright));
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
    assert!(
        (got - PIN_LATER_OFF).abs() <= 1e-6 * PIN_LATER_OFF,
        "{got} vs pin {PIN_LATER_OFF}"
    );
    assert!(
        done.report.warnings.iter().any(|w| w.kind
            == WarningKind::Sampled {
                owed: Owed::PinRetry
            }),
        "{:?}",
        done.report.warnings
    );
}

/// A cushion 20 x 10 on the plane z = 30, its upper side one net with `n` x `n` bumps of one
/// height, 1.0625: the box of the body it stands on has to look at each of them.
fn cushion(n: u32) -> Brep {
    let last = 2 * n + 2;
    let knots = || {
        let mut k = vec![0.0; 2];
        k.extend((0..last).map(f64::from));
        k.extend([f64::from(last - 1); 2]);
        KnotVector::new(2, k).unwrap()
    };
    let mut points = Vec::new();
    for i in 0..=last {
        for j in 0..=last {
            let z = if [i, j].iter().any(|&k| k == 0 || k == last) {
                30.0
            } else if i % 2 == 0 && j % 2 == 0 {
                31.5
            } else {
                30.5
            };
            let along = |at: u32, size: f64| size * f64::from(at) / f64::from(last);
            points.push([10.0 + along(i, 20.0), 5.0 + along(j, 10.0), z]);
        }
    }
    let side = usize::try_from(last + 1).unwrap();
    let net = Net::new(side, side, points).unwrap();
    let net = NurbsSurface::new(knots(), knots(), net, None).unwrap();
    let end = f64::from(last - 1);
    let outline = [[0.0, 0.0], [end, 0.0], [end, end], [0.0, end]];
    let floor = Frame::new(p(10.0, 5.0, 30.0), -Vec3::Z, Vec3::X).unwrap();
    let doc = Document::default();
    let (draft, _) = net_lid(&net, &outline, Some(floor), &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The chain that only a shorter distance takes off, on a budget doubled from one unit until it
/// comes off: each one before ends out of budget, never with the refusal of the first distance.
/// The shorter distances are parts of the body's size. The cushion on the block's top makes the
/// body's box a long step, and some of these budgets have to end there.
#[test]
fn a_budget_too_small_for_the_shorter_distances_is_no_refusal() {
    let input = union(&later_round_case(false).0, &cushion(30));
    let later = later_chain(&input);
    let doc = Document::default();
    let within = |limit: u64| {
        let cx = &mut PlainCx::with_budget(limit);
        delete_faces(&input, &later, &mut cx.cx(&doc))
    };
    let text = |b: &Brep| scx_record::write_text(b).unwrap();
    let whole = within(u64::MAX).unwrap();
    let (mut limit, mut at_the_box) = (1, 0);
    let done = loop {
        match within(limit) {
            Ok(done) => break done,
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
                at_the_box += usize::from(matches!(
                    e,
                    LocalError::Defect(LocalDefect::Query(BodyqError::Exhausted { .. }))
                ));
            }
        }
        limit *= 2;
    };
    assert!(
        text(&done.body) == text(&whole.body),
        "{limit}: another body"
    );
    assert!(at_the_box > 0, "no budget ended at the body's box");
}

/// Where a face was made on its surface (row PF4971, the pin's surface domain): the block's
/// left side keeps its whole 20 x 30 face through the rounds that cut it down, and a move
/// carries it with the face.
#[test]
fn a_rounded_side_keeps_the_face_it_was_made_as() {
    let blk = block([0.0; 3], [40.0, 20.0, 30.0]);
    let left = |b: &Brep| face_near(b, p(0.0, 12.0, 15.0));
    // never written since the block made it: nothing kept
    assert_eq!(blk.face(left(&blk)).unwrap().record().made_box(), None);
    let bottom = fillet(&blk, &[p(20.0, 0.0, 0.0)], 5.0);
    let upright = fillet(&bottom, &[p(0.0, 0.0, 15.0)], 3.0);
    let rec = upright.face(left(&upright)).unwrap().record();
    let made = rec.made_box().unwrap();
    let region = rec.uv_extent().unwrap();
    // the block's face, 20 x 30, around the rounded one's region
    let lengths = [made.x_length(), made.y_length()];
    assert!(
        (lengths[0] * lengths[1] - 600.0).abs() <= 1e-9 && lengths[0].max(lengths[1]) == 30.0,
        "{made:?}"
    );
    assert_eq!(made.union(region), made, "{made:?} {region:?}");
    assert!(
        region.x_length() * region.y_length() < 600.0 - 1.0,
        "{region:?}"
    );
    // moved, the box stays on the moved face's surface
    let doc = Document::default();
    let mut d = upright.edit();
    d.transform(
        &scx_num::math::Affine::translation(Vec3::new(3.0, -7.0, 11.0)),
        &doc,
    )
    .unwrap();
    let moved = d.finish(&doc).unwrap().0;
    let rec = moved
        .face(face_near(&moved, p(3.0, 5.0, 26.0)))
        .unwrap()
        .record();
    let m = rec.made_box().unwrap();
    assert!((m.x_length() * m.y_length() - 600.0).abs() <= 1e-9, "{m:?}");
    assert_eq!(m.union(rec.uv_extent().unwrap()), m);
}

// The pin's volumes (kernel-solidcore at 22d4cd3e4c, `delete_faces`): the block and pocket
// cases' results, and the pocket's upright alone; each the never-rounded body's to 1e-10.
const PIN_BLOCK: f64 = 23_780.568_953_354;
const PIN_POCKET: f64 = 72_219.431_046_646;
// The block case's later round alone off (`solidcore_ops::trim::remove_extending_neighbours_retrying`).
const PIN_LATER_OFF: f64 = 23_732.819_407_683_2;
const PIN_POCKET_UPRIGHT: f64 = 72_214.601_836_602_6;

/// The upright rounds of radius `r` of `b`.
fn uprights(b: &Brep, r: f64) -> Vec<FaceId> {
    let of = |s: &Surface| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9);
    b.faces()
        .filter(|f| of(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

/// `picks` off `b` by way of the later round: the body has `count` faces and the volume `want`, by hand.
fn off(what: &str, b: &Brep, picks: &[FaceId], (count, want): (usize, f64)) {
    let done = with_cx(|cx| delete_faces_past_later_round(b, picks, cx))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let made = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full)).unwrap();
    assert!(made.is_clean(), "{what}: {made:?}");
    assert_eq!(faces(&done.body), count, "{what}");
    let got = vol(&done.body);
    assert!((got - want).abs() < 1e-8 * want, "{what}: {got} for {want}");
}

/// The `some` upright rounds of radius `r` of `b` [`off`].
fn uprights_off(what: &str, b: &Brep, (r, some): (f64, usize), want: (usize, f64)) {
    let picks = uprights(b, r);
    assert_eq!(picks.len(), some, "{what}");
    off(what, b, &picks, want);
}

/// What rounds of `r` along `long` of edge add in a crease, less what they share at `n` corners the crease
/// turns into itself at: over the height `z` a round stands `d = r - sqrt(2 r z - z^2)` off its wall, so
/// `long d - n d^2`, summed over the height.
fn added(r: f64, long: f64, n: f64) -> f64 {
    let pi = core::f64::consts::PI;
    long * (1.0 - pi / 4.0) * r * r - n * (5.0 / 3.0 - pi / 2.0) * r * r * r
}

/// A pocket 60 x 40 x 20 with one to four of its uprights rounded and then its floor all round, and a boss of
/// that size with its top: the later round rolls round each upright's end as a piece of a ring.
#[test]
fn uprights_come_off_under_a_later_round_all_the_way_round() {
    let corners = [
        p(10.0, 10.0, 20.0),
        p(70.0, 50.0, 20.0),
        p(10.0, 50.0, 20.0),
        p(70.0, 10.0, 20.0),
    ];
    for boss in [false, true] {
        for (n, upright, later) in [(1, 6.0, 2.0), (2, 6.0, 3.0), (3, 6.04, 2.32), (4, 6.0, 2.0)] {
            let inner = block([10.0; 3], [70.0, 50.0, 30.0]);
            let (part, level) = if boss {
                let plate = block([0.0; 3], [80.0, 60.0, 10.0]);
                (union(&plate, &inner), 30.0)
            } else {
                (cut(&block([0.0; 3], [80.0, 60.0, 30.0]), &inner), 10.0)
            };
            let one = fillet(&part, &corners[..n], upright);
            let picks = [
                p(40.0, 10.0, level),
                p(40.0, 50.0, level),
                p(10.0, 30.0, level),
                p(70.0, 30.0, level),
            ];
            let input = with_chains(&one, &picks, later);
            let more = added(later, 200.0, 4.0);
            let want = 96_000.0 + if boss { -more } else { more };
            let what = format!("boss {boss}, {n} uprights of {upright}, later {later}");
            uprights_off(&what, &input, (upright, n), (faces(&part) + 4, want));
        }
    }
}

/// `b` with the edges nearest `picks`, and those that run on from them smoothly, rounded at `r`.
fn with_chains(b: &Brep, picks: &[Point3], r: f64) -> Brep {
    let mut edges = Vec::new();
    for q in picks {
        edges.extend(chain(b, &[*q]));
    }
    edges.sort_unstable();
    edges.dedup();
    blend_turn(b, &[round_ask(edges, r)], TurnChoice::Mitre)
        .unwrap()
        .done
        .body
}

/// Two walls in a T on a plate, a round in each corner between them and later rounds along the floor on both
/// sides of the one wall: two later rounds of one radius, off and back on together.
#[test]
fn uprights_on_both_sides_of_a_wall_come_off_in_one_step() {
    for [x, y, t, w, h, upright, floor] in [
        [100.0, 80.0, 3.0, 2.0, 20.0, 6.0, 3.0],
        [120.0, 90.0, 4.0, 3.0, 25.0, 8.0, 2.5],
    ] {
        let half = w / 2.0;
        let plate = block([-x / 2.0, -y / 2.0, -t], [x / 2.0, y / 2.0, 0.0]);
        let long = block([-x / 2.0, -w, 0.0], [x / 2.0, 0.0, h]);
        let part = union(
            &union(&plate, &long),
            &block([-half, 0.0, 0.0], [half, y / 2.0, h]),
        );
        let corners = [p(half, 0.0, h / 2.0), p(-half, 0.0, h / 2.0)];
        let one = fillet(&part, &corners, upright);
        let input = with_chains(
            &one,
            &[p(half, y / 4.0, 0.0), p(-half, y / 4.0, 0.0)],
            floor,
        );
        let want = x * y * t + x * w * h + w * (y / 2.0) * h + added(floor, x - w + y, 2.0);
        let what = format!("uprights {upright}, floor {floor}");
        uprights_off(&what, &input, (upright, 2), (faces(&part) + 4, want));
    }
}

/// A boss whose sharp corner stands 1 from the plate's cut-off corner, its foot rounded by 2: with the upright rounded by
/// 6 the foot's round keeps to the plate, on the sharp corner it runs up to the cut. The volume is the integral over
/// the round's height of `70 d + d^2 - (sqrt(2) d - 1)^2` on the plate and the boss, `d` from [`added`], the last term where
/// the round reaches the cut.
#[test]
fn a_later_round_goes_back_up_to_a_cut_beside_the_sharp_corner() {
    let boss = block([10.0; 3], [50.0, 40.0, 30.0]);
    // the plate's corner at (5, 5) is chamfered, the cut 1 from the boss's corner
    let plate = block([5.0, 5.0, 0.0], [60.0, 50.0, 12.0]);
    let lip = chamfer(&plate, &[p(5.0, 5.0, 6.0)], 10.0 - 2.0_f64.sqrt()).unwrap();
    let part = union(&lip, &boss);
    let sharp = |b: &Brep| {
        let edges = chain(b, &[p(30.0, 10.0, 12.0)]);
        let more = chain(b, &[p(10.0, 25.0, 12.0)]);
        let mut all: Vec<_> = edges.into_iter().chain(more).collect();
        all.sort_unstable();
        all.dedup();
        blend_turn(b, &[round_ask(all, 2.0)], TurnChoice::Mitre).map(|m| m.done.body)
    };
    let input = sharp(&fillet(&part, &[p(10.0, 10.0, 20.0)], 6.0)).unwrap();
    let h = 6.0 * (1.0 - 0.5_f64.sqrt());
    let upright = face_near(&input, p(10.0 + h, 10.0 + h, 20.0));
    let made = with_cx(|cx| delete_faces_past_later_round(&input, &[upright], cx));
    let got = vol(&made.unwrap().body);
    assert!((got - 50_918.317_215_36).abs() < 1e-6, "{got}");
    let never = vol(&sharp(&part).unwrap());
    assert!((got - never).abs() < 1e-6, "{got} for {never}");
}

/// A pocket 60 x 40 x 20 with three uprights rounded by 6 and one by 4, then its floor by 2 all round. The three come
/// off and the one stays, or all four go, and the order of the picks makes no difference.
#[test]
fn uprights_come_off_beside_one_of_another_radius_in_any_order() {
    let block_with = block([0.0; 3], [80.0, 60.0, 30.0]);
    let part = cut(&block_with, &block([10.0; 3], [70.0, 50.0, 30.0]));
    let corners = [
        p(10.0, 10.0, 20.0),
        p(70.0, 50.0, 20.0),
        p(10.0, 50.0, 20.0),
    ];
    let most = fillet(&part, &corners, 6.0);
    let all = fillet(&most, &[p(70.0, 10.0, 20.0)], 4.0);
    let floor = [
        p(40.0, 10.0, 10.0),
        p(40.0, 50.0, 10.0),
        p(10.0, 30.0, 10.0),
        p(70.0, 30.0, 10.0),
    ];
    let input = with_chains(&all, &floor, 2.0);
    let (large, small) = (uprights(&input, 6.0), uprights(&input, 4.0));
    assert_eq!((large.len(), small.len()), (3, 1));

    let sharp = 96_000.0 + added(2.0, 200.0, 4.0);
    // the round that stays fills `(1 - pi/4) (4 - d)^2` of its corner where the floor's round stands `d` off the wall
    let corner = 1.0 - core::f64::consts::PI / 4.0;
    let (once, twice) = (added(2.0, 1.0, 0.0), -added(2.0, 0.0, 1.0));
    let stays = corner * (16.0 * 20.0 - 8.0 * once + twice);
    for turn in 0..3 {
        let mut picks = large.clone();
        picks.rotate_left(turn);
        // (its own face and the floor round's piece of a ring at its foot)
        let want = (faces(&part) + 6, sharp + stays);
        off(&format!("three, from {turn}"), &input, &picks, want);
        picks.reverse();
        off(&format!("three back, from {turn}"), &input, &picks, want);
        picks.insert(turn, small[0]);
        off(
            &format!("four, {turn}"),
            &input,
            &picks,
            (faces(&part) + 4, sharp),
        );
    }
}

/// The same pocket in other sizes, its last upright so small that the floor's round circles the upright's axis nearer
/// than its own radius (1.4 for 1.7, 1.6 for 2): that piece of it stays, and goes back where it was.
#[test]
fn uprights_come_off_beside_one_hardly_larger_than_the_later_round() {
    for (r, small, later) in [(5.3, 3.1, 1.7), (6.0, 3.6, 2.0)] {
        let outer = block([0.0; 3], [77.0, 59.0, 26.0]);
        let part = cut(&outer, &block([10.0, 10.0, 9.0], [63.0, 47.0, 26.0]));
        let corners = [
            p(10.0, 10.0, 17.0),
            p(63.0, 47.0, 17.0),
            p(10.0, 47.0, 17.0),
        ];
        let most = fillet(&part, &corners, r);
        let all = fillet(&most, &[p(63.0, 10.0, 17.0)], small);
        let floor = [
            p(36.0, 10.0, 9.0),
            p(36.0, 47.0, 9.0),
            p(10.0, 28.0, 9.0),
            p(63.0, 28.0, 9.0),
        ];
        let input = with_chains(&all, &floor, later);
        // as in the test above, over a height of 17
        let corner = 1.0 - core::f64::consts::PI / 4.0;
        let (once, twice) = (added(later, 1.0, 0.0), -added(later, 0.0, 1.0));
        let stays = corner * (small * small * 17.0 - 2.0 * small * once + twice);
        let want = 84_781.0 + added(later, 180.0, 4.0) + stays;
        let what = format!("{small} beside {r}, later {later}");
        uprights_off(&what, &input, (r, 3), (faces(&part) + 6, want));
    }
}

/// A boss 60 x 40 x 20 on a plate 100 x 80 x 10 with its foot rounded all the way round, over uprights larger, as
/// large as and smaller than the foot round's radius: the ring's circle on a thin upright is smaller than its tube. Round
/// the sharp corners the foot turns outwards, so it adds the corners' share. (With a
/// corner of the boss left sharp the foot is mitred there, and the part of it beside the picks doesn't come off alone.)
#[test]
fn uprights_come_off_over_a_foot_round_larger_than_they_are() {
    let plate = block([0.0; 3], [100.0, 80.0, 10.0]);
    let part = union(&plate, &block([20.0, 20.0, 10.0], [80.0, 60.0, 30.0]));
    let corners = [(20.0, 20.0), (80.0, 20.0), (80.0, 60.0), (20.0, 60.0)];
    let sides = [
        p(50.0, 20.0, 10.0),
        p(80.0, 40.0, 10.0),
        p(50.0, 60.0, 10.0),
        p(20.0, 40.0, 10.0),
    ];
    for (upright, foot) in [(6.0, 2.0), (3.5, 3.0), (2.0, 3.0), (1.1, 4.0)] {
        let one = fillet(&part, &corners.map(|(x, y)| p(x, y, 20.0)), upright);
        let input = with_chains(&one, &sides, foot);
        let want = 128_000.0 + added(foot, 200.0, -4.0);
        let what = format!("uprights of {upright}, foot {foot}");
        uprights_off(&what, &input, (upright, 4), (faces(&part) + 4, want));
    }
}

/// A pocket's uprights hardly larger than its floor round: the floor round circles each nearer than its own radius, or just as near.
/// One of them or all four go.
#[test]
fn an_upright_hardly_larger_than_the_later_round_comes_off() {
    let outer = block([0.0; 3], [77.0, 59.0, 26.0]);
    let part = cut(&outer, &block([10.0, 10.0, 9.0], [63.0, 47.0, 26.0]));
    for (upright, later) in [(3.1, 1.7), (3.6, 2.0), (4.0, 2.0)] {
        for n in [1, 4] {
            let corners = [(10.0, 10.0), (63.0, 10.0), (63.0, 47.0), (10.0, 47.0)];
            let at: Vec<Point3> = corners[..n].iter().map(|&(x, y)| p(x, y, 17.0)).collect();
            let sides = [
                p(36.0, 10.0, 9.0),
                p(63.0, 28.0, 9.0),
                p(36.0, 47.0, 9.0),
                p(10.0, 28.0, 9.0),
            ];
            let input = with_chains(&fillet(&part, &at, upright), &sides, later);
            let want = 84_781.0 + added(later, 180.0, 4.0);
            let what = format!("{n} uprights of {upright}, later {later}");
            uprights_off(&what, &input, (upright, n), (faces(&part) + 4, want));
        }
    }
}

/// The faces of the pocket after its four uprights went: the flats are the input's own, and each of the floor round's four
/// straight pieces is named for the one it replaces, each once; the picks and the ring's pieces are no face's origin.
#[test]
fn a_later_round_put_back_keeps_its_faces_names() {
    let outer = block([0.0; 3], [80.0, 60.0, 30.0]);
    let part = cut(&outer, &block([10.0; 3], [70.0, 50.0, 30.0]));
    let corners = [(10.0, 10.0), (70.0, 10.0), (70.0, 50.0), (10.0, 50.0)];
    let one = fillet(&part, &corners.map(|(x, y)| p(x, y, 20.0)), 6.0);
    let input = with_chains(&one, &[p(40.0, 10.0, 10.0)], 2.0);
    let done =
        with_cx(|cx| delete_faces_past_later_round(&input, &uprights(&input, 6.0), cx)).unwrap();
    let mut named = Vec::new();
    for f in done.body.faces() {
        if matches!(f.surface(), Surface::Plane(_)) {
            assert!(input.face(f.id()).is_some(), "{:?}", f.id());
            continue;
        }
        let from: Vec<Origin> = (done.changes.faces.origins(f.id()).unwrap().iter())
            .copied()
            .collect();
        let [Origin::Face(was)] = from[..] else {
            panic!("{from:?}")
        };
        let (Surface::Cylinder(now), Surface::Cylinder(old)) =
            (f.surface(), input.face(was).unwrap().surface())
        else {
            panic!("{was:?}")
        };
        assert!((now.radius().mm() - old.radius().mm()).abs() < 1e-9);
        let off = (now.frame().origin() - old.frame().origin()).cross(*old.frame().z());
        assert!(off.length() < 1e-9, "{was:?}");
        named.push(was);
    }
    named.sort_unstable();
    named.dedup();
    assert_eq!(named, uprights(&input, 2.0));
}

fn is_later_corner(e: &LocalError) -> bool {
    matches!(
        e,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::LaterRoundCorner { .. }))
    )
}

/// The T of two walls with a floor round of 3 on one side and of 2 on the other: both uprights in one step are refused
/// by name, one after the other they come off. So is a pocket's upright with a floor round of 2 at its foot and a round
/// of 1 along the pocket's rim at its top.
#[test]
fn uprights_under_later_rounds_of_two_radii_are_refused_in_one_step() {
    let plate = block([-50.0, -40.0, -3.0], [50.0, 40.0, 0.0]);
    let long = block([-50.0, -2.0, 0.0], [50.0, 0.0, 20.0]);
    let part = union(
        &union(&plate, &long),
        &block([-1.0, 0.0, 0.0], [1.0, 40.0, 20.0]),
    );
    let one = fillet(&part, &[p(1.0, 0.0, 10.0), p(-1.0, 0.0, 10.0)], 6.0);
    let input = with_chains(&one, &[p(1.0, 20.0, 0.0)], 3.0);
    let input = with_chains(&input, &[p(-1.0, 20.0, 0.0)], 2.0);
    let picks = uprights(&input, 6.0);
    assert_eq!(picks.len(), 2);
    let e = with_cx(|cx| delete_faces_past_later_round(&input, &picks, cx)).unwrap_err();
    assert!(is_later_corner(&e), "{e:?}");
    let first = with_cx(|cx| delete_faces_past_later_round(&input, &picks[..1], cx)).unwrap();
    let want = 24_000.0 + 4_000.0 + 1_600.0 + added(3.0, 89.0, 1.0) + added(2.0, 89.0, 1.0);
    let all = (faces(&part) + 4, want);
    uprights_off("the second of the T", &first.body, (6.0, 1), all);

    let outer = block([0.0; 3], [80.0, 60.0, 30.0]);
    let pocket = cut(&outer, &block([10.0; 3], [70.0, 50.0, 30.0]));
    let one = fillet(&pocket, &[p(10.0, 10.0, 20.0)], 6.0);
    let input = with_chains(&one, &[p(40.0, 10.0, 10.0), p(40.0, 50.0, 10.0)], 2.0);
    let input = with_chains(&input, &[p(40.0, 10.0, 30.0)], 1.0);
    let picks = uprights(&input, 6.0);
    assert_eq!(picks.len(), 1);
    let e = with_cx(|cx| delete_faces_past_later_round(&input, &picks, cx)).unwrap_err();
    assert!(is_later_corner(&e), "{e:?}");
}

/// The block's upright of [`later_round_case`], in the free-form patch of a round of 1 at its foot, with a round of 0.5
/// along the block's top rolled round its other end: the patch decides, and it is refused as without the ring being seen.
#[test]
fn a_free_form_patch_decides_before_a_ring() {
    let (input, _, _) = later_round_case(false);
    let input = with_chains(&input, &[p(0.0, 12.0, 30.0)], 0.5);
    let round = face_near(&input, p(0.879, 0.879, 15.0));
    let e = with_cx(|cx| delete_faces_past_later_round(&input, &[round], cx)).unwrap_err();
    assert!(is_later_corner(&e), "{e:?}");
}

/// The upright of [`later_round_case`], in the free-form patch of a round of 1 at its foot, with another later round of 1 at
/// its top: both come off with it and go back on the sharp edges, on a block, in a pocket, and with a patch at the top too.
///
/// By hand, `a = 1 - pi / 4`: [`PIN_BLOCK`] is `24000 - 1000 a - f`, its foot round `f = 15 a + pi / 2 (5 - c) a` along 15 of
/// edge and a quarter turn of radius 5, `c` the distance of what a round takes from its edge. A ring at the top takes
/// `60 a` less the corner it shares from the block, and `60 a` and that corner from the pocket's rim. With the top's front
/// edge rounded by 5 like the bottom's, the top loses what the bottom does.
#[test]
fn a_free_form_patch_and_a_later_round_of_its_radius_come_off_together() {
    let corner = added(1.0, 0.0, -1.0);
    for (pocket, want) in [
        (false, PIN_BLOCK - added(1.0, 60.0, 0.0) + corner),
        (true, PIN_POCKET - added(1.0, 60.0, 0.0) - corner),
    ] {
        let (input, _, never) = later_round_case(pocket);
        let input = with_chains(&input, &[p(0.0, 12.0, 30.0)], 1.0);
        let never = with_chains(&never, &[p(0.0, 12.0, 30.0), p(20.0, 0.0, 30.0)], 1.0);
        let round = face_near(&input, p(0.879, 0.879, 15.0));
        let what = format!("a ring at the top, pocket {pocket}");
        off(&what, &input, &[round], (faces(&never), want));
    }
    let both = [p(20.0, 0.0, 0.0), p(20.0, 0.0, 30.0)];
    let sharp = fillet(&block([0.0; 3], [40.0, 20.0, 30.0]), &both, 5.0);
    let feet = [p(0.0, 12.5, 0.0), p(0.0, 12.5, 30.0)];
    let input = with_chains(&fillet(&sharp, &[p(0.0, 0.0, 15.0)], 3.0), &feet, 1.0);
    let round = face_near(&input, p(0.879, 0.879, 15.0));
    let want = 2.0 * PIN_BLOCK - 24_000.0;
    off("a patch at the top too", &input, &[round], (14, want));
}

/// A round end of a long boss, and a flat side of a boss with rounded uprights, each over a rounded foot, are walls and no
/// rounds under a later one: what [`delete_faces`] says of them stays.
#[test]
fn a_wall_over_a_rounded_foot_is_answered_as_before() {
    let plate = block([0.0; 3], [80.0, 60.0, 10.0]);
    let uprights_of = |r: f64, y: f64| {
        let boss = block([10.0, 30.0 - y, 10.0], [70.0, 30.0 + y, 30.0]);
        let part = union(&plate, &boss);
        let at = [
            (10.0, 30.0 - y),
            (70.0, 30.0 - y),
            (10.0, 30.0 + y),
            (70.0, 30.0 + y),
        ];
        fillet(&part, &at.map(|(x, y)| p(x, y, 20.0)), r)
    };
    let side = with_chains(&uprights_of(6.0, 20.0), &[p(40.0, 10.0, 10.0)], 2.0);
    let flat = face_near(&side, p(40.0, 10.0, 20.0));
    // two quarters of 8 make a half turn
    let long = with_chains(&uprights_of(8.0 - 1e-3, 8.0), &[p(40.0, 22.0, 10.0)], 2.0);
    let end = face_near(&long, p(10.0, 30.0, 20.0));
    for (what, b, pick) in [("side", &side, flat), ("end", &long, end)] {
        let own = with_cx(|cx| delete_faces(b, &[pick], cx));
        let past = with_cx(|cx| delete_faces_past_later_round(b, &[pick], cx));
        match (own, past) {
            (Ok(a), Ok(b)) => assert!((vol(&a.body) - vol(&b.body)).abs() < 1e-6, "{what}"),
            (Err(_), Err(e)) => assert!(!is_later_corner(&e), "{what}: {e:?}"),
            (a, b) => panic!("{what}: {:?}, {:?}", a.map(|_| ()), b.map(|_| ())),
        }
    }
}
