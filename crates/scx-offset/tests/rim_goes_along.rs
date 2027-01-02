// Written for solidcorex. Apache-2.0.
//! A flat top moved straight takes the round on its rim along (#2695): the boss gets lower or higher and keeps
//! its round, by `scx_local::move_faces` as by `scx_offset::offset_faces`.
//!
//! **Truth.** The part drawn at the size it is moved to and then rounded; the plain boss by hand.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use std::sync::{Arc, Barrier};
use std::time::Duration;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{LocalError, Motion, move_faces};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::fmath::{asin, cos, sin};
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;

use crate::sc_b12::{
    at, block, cut, cylinder, extrude_xy, face_at, fillet, frame, mm, p2, sphere, union, vol,
    with_cx,
};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

fn plate() -> Brep {
    block([-15.0, -15.0, -10.0], [30.0, 30.0, 10.0])
}

/// A boss of radius 3 on the plate, its top at 6 + `d`, its rim rounded by 0.8.
fn boss(d: f64) -> Brep {
    let b = union(&plate(), &cylinder([0.0, 0.0, -2.0], UP, 3.0, 8.0 + d));
    fillet(&b, &[[0.0, 3.0, 6.0 + d]], 0.8)
}

/// As [`boss`], its foot rounded by 1 too.
fn footed(d: f64) -> Brep {
    fillet(&boss(d), &[[0.0, 3.0, 0.0]], 1.0)
}

/// As [`boss`], a bore of radius 1 down its middle.
fn tube(d: f64) -> Brep {
    cut(&boss(d), &cylinder([0.0, 0.0, -12.0], UP, 1.0, 30.0))
}

/// The same, the bore's mouth rounded by 0.5 as well.
fn lipped(d: f64) -> Brep {
    let b = union(&plate(), &cylinder([0.0, 0.0, -2.0], UP, 3.0, 8.0 + d));
    let b = cut(&b, &cylinder([0.0, 0.0, -12.0], UP, 1.0, 30.0));
    let z = 6.0 + d;
    fillet(&fillet(&b, &[[0.0, 3.0, z]], 0.8), &[[0.0, 1.0, z]], 0.5)
}

/// The mouth of a bore of radius 4 through a plate, rounded by 1.5, the plate's top at `d`.
fn mouth(d: f64) -> Brep {
    let b = block([-15.0, -15.0, -10.0], [30.0, 30.0, 10.0 + d]);
    let b = cut(&b, &cylinder([0.0, 0.0, -12.0], UP, 4.0, 30.0));
    fillet(&b, &[[0.0, 4.0, d]], 1.5)
}

/// A post 10 x 8 with uprights rounded by 2, its rim of straight edges and arcs rounded by 0.8.
fn post(d: f64) -> Brep {
    let z = 6.0 + d;
    let b = union(&plate(), &block([-5.0, -4.0, -2.0], [10.0, 8.0, 8.0 + d]));
    let ups = [[5.0, 4.0], [-5.0, 4.0], [5.0, -4.0], [-5.0, -4.0]].map(|[x, y]| [x, y, z / 2.0]);
    let b = fillet(&b, &ups, 2.0);
    let s = 2.0 - 2.0 * 0.5_f64.sqrt();
    let arcs = [[1.0, 1.0], [-1.0, 1.0], [1.0, -1.0], [-1.0, -1.0]];
    let mut rim: Vec<[f64; 3]> = arcs
        .iter()
        .map(|[x, y]| [x * (5.0 - s), y * (4.0 - s), z])
        .collect();
    rim.extend([[5.0, 0.0, z], [-5.0, 0.0, z], [0.0, 4.0, z], [0.0, -4.0, z]]);
    fillet(&b, &rim, 0.8)
}

/// Half a boss of radius 5, a flat side at y = 0: the arc of its rim alone rounded.
fn half(d: f64) -> Brep {
    let z = 6.0 + d;
    let arc = Segment::arc(p2(0.0, 0.0), p2(5.0, 0.0), p2(-5.0, 0.0), Sense::Forward);
    let side = Segment::line(p2(-5.0, 0.0), p2(5.0, 0.0));
    let b = union(&plate(), &extrude_xy(vec![arc, side], -2.0, z));
    fillet(&b, &[[0.0, 5.0, z]], 0.8)
}

/// A boss of radius 5 at its foot, its wall leaning in by 1 in 6.
fn cone(d: f64) -> Brep {
    let z = 6.0 + d;
    let r = 5.0 - z / 6.0;
    let side = turned_cone(z, r);
    fillet(&union(&plate(), &side), &[[0.0, r, z]], 0.8)
}

fn turned_cone(z: f64, r: f64) -> Brep {
    with_cx(|cx| {
        scx_make::cone(
            &at([0.0, 0.0, -2.0]),
            [mm(5.0 + 2.0 / 6.0), mm(r)],
            mm(z + 2.0),
            cx,
        )
    })
    .unwrap()
    .body
}

/// The cone's foot rounded by 1, the plate's top moved.
fn cone_foot(d: f64) -> Brep {
    let b = union(
        &block([-15.0, -15.0, -10.0], [30.0, 30.0, 10.0 + d]),
        &turned_cone(6.0, 4.0),
    );
    fillet(&b, &[[0.0, 5.0 - d / 6.0, d]], 1.0)
}

/// Half the cone, the arc of its rim alone rounded.
fn half_cone(d: f64) -> Brep {
    cut(&cone(d), &block([-15.0, -15.0, 0.0], [30.0, 15.0, 30.0]))
}

/// A bore that widens upwards, its floor's corner rounded by 1.
fn funnel(d: f64) -> Brep {
    let r = 4.0 + d / 6.0;
    let tool = with_cx(|cx| {
        scx_make::cone(
            &at([0.0, 0.0, -6.0 + d]),
            [mm(r), mm(5.0 + 2.0 / 6.0)],
            mm(8.0 - d),
            cx,
        )
    });
    fillet(
        &cut(&plate(), &tool.unwrap().body),
        &[[0.0, r, -6.0 + d]],
        1.0,
    )
}

/// Two bosses, both tops moved.
fn two(d: f64) -> Brep {
    let z = 6.0 + d;
    let b = [-7.0, 7.0].iter().fold(plate(), |b, &x| {
        union(&b, &cylinder([x, 0.0, -2.0], UP, 3.0, 8.0 + d))
    });
    fillet(&b, &[[-7.0, 3.0, z], [7.0, 3.0, z]], 0.8)
}

/// As [`boss`], a beam over it that the top's disc would miss and its wall not: 2.5 from the axis, at 8.
fn beam(d: f64) -> Brep {
    let b = union(&boss(d), &block([2.5, -15.0, 8.0], [12.5, 30.0, 3.0]));
    union(&b, &block([10.0, -15.0, -1.0], [5.0, 30.0, 10.0]))
}

/// As [`boss`], drilled across by a hole of radius 0.9 at half its height, 2.5 from the axis.
fn drilled(d: f64) -> Brep {
    cut(
        &boss(d),
        &cylinder([2.5, -15.0, 3.0], [0.0, 1.0, 0.0], 0.9, 30.0),
    )
}

/// As [`boss`], the rim cut by a slot 1 wide and 2.5 deep along y.
fn slotted(d: f64) -> Brep {
    cut(&boss(d), &block([-0.5, -5.0, 3.5], [1.0, 10.0, 20.0]))
}

type Part = (&'static str, fn(f64) -> Brep, &'static [[f64; 3]]);

const TOP: &[[f64; 3]] = &[[0.0, 0.0, 6.0]];

fn parts() -> Vec<Part> {
    vec![
        ("boss", boss, TOP),
        ("footed", footed, TOP),
        ("tube", tube, &[[1.5, 0.0, 6.0]]),
        ("lipped", lipped, &[[1.8, 0.0, 6.0]]),
        ("mouth", mouth, &[[10.0, 0.0, 0.0]]),
        ("post", post, TOP),
        ("half", half, &[[0.0, 2.0, 6.0]]),
        ("cone", cone, TOP),
        ("cone_foot", cone_foot, &[[10.0, 0.0, 0.0]]),
        ("half_cone", half_cone, &[[0.0, 2.0, 6.0]]),
        ("funnel", funnel, &[[0.0, 0.0, -6.0]]),
        ("two", two, &[[-7.0, 0.0, 6.0], [7.0, 0.0, 6.0]]),
        ("beam", beam, TOP),
        ("drilled", drilled, TOP),
        ("slotted", slotted, &[[1.0, 0.0, 6.0], [-1.0, 0.0, 6.0]]),
    ]
}

/// `b` with every face on a net.
fn on_nets(b: &Brep) -> Option<Brep> {
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let mut d = b.edit();
    for &f in &faces {
        let face = b.face(f)?;
        let net = face.surface().to_nurbs(&face.uv_box()?).ok()?;
        d.face_mut(f)?.surface = Surface::Nurbs(Arc::new(net));
    }
    for &f in &faces {
        d.write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
            .ok()?;
    }
    Some(d.finish(&doc).ok()?.0)
}

fn in_mode<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The tops moved by `d`, by each of the three ways.
fn ways(was: &Brep, at: &[[f64; 3]], d: f64, proofs: Proofs) -> [Option<Brep>; 3] {
    let faces: Vec<FaceId> = at.iter().map(|&p| face_at(was, p)).collect();
    let asks: Vec<_> = faces.iter().map(|&f| (f, mm(d))).collect();
    let (t, by) = (
        Motion::Translate(Vec3::new(0.0, 0.0, d)),
        Motion::Offset(mm(d)),
    );
    [
        in_mode(proofs, |cx| move_faces(was, &faces, t, cx))
            .map(|d| d.body)
            .ok(),
        in_mode(proofs, |cx| move_faces(was, &faces, by, cx))
            .map(|d| d.body)
            .ok(),
        in_mode(proofs, |cx| {
            scx_offset::offset_faces(was, &asks, scx_offset::Join::Extend, cx)
        })
        .map(|d| d.body)
        .ok(),
    ]
}

fn sound(b: &Brep, want: f64) -> bool {
    let report = in_mode(Proofs::Prove, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    report.list.is_empty() && report.class == Class::Solid && (vol(b) - want).abs() <= 1e-7 * want
}

/// The issue's own part, by hand: what the round takes off is the ring between the boss's wall and the
/// quarter circle of radius r about R - r.
#[test]
fn a_boss_gets_lower_and_higher_with_its_round() {
    let (big, r) = (3.0_f64, 0.8_f64);
    let inner = big - r;
    let under = inner * inner * r + 0.5 * inner * PI * r * r + 2.0 * r * r * r / 3.0;
    for d in [-5.0, -2.0, -0.3, 0.3, 2.0, 9.0] {
        let want = 9000.0 + PI * (big * big * (6.0 + d - r) + under);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (way, made) in ways(&boss(0.0), TOP, d, proofs).iter().enumerate() {
                let made = made
                    .as_ref()
                    .unwrap_or_else(|| panic!("{d} {way} {proofs:?}"));
                assert!(sound(made, want), "{d} {way} {proofs:?}: {}", vol(made));
                assert_eq!(made.faces().len(), boss(0.0).faces().len());
            }
        }
    }
}

/// Every part, on its own surfaces and with every face on a net, in both modes: a move straight and an
/// offset by `scx_local` build the part drawn at that size. `scx_offset` refuses some of them on nets.
fn all_right(names: &[&str]) {
    let mut bad = Vec::new();
    for (name, made, at) in parts().into_iter().filter(|p| names.contains(&p.0)) {
        let plain = made(0.0);
        let nets = on_nets(&plain);
        for (kind, was) in [("plain", Some(plain)), ("nets", nets)] {
            let Some(was) = was else { continue };
            for d in [-2.0, -0.5, 1.0] {
                // The round would reach the hole across: refused by name.
                let reached = d == -2.0 && ["drilled", "slotted"].contains(&name);
                let want = vol(&made(d));
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    for (way, got) in ways(&was, at, d, proofs).iter().enumerate() {
                        match got {
                            Some(b) if sound(b, want) => {}
                            Some(b) => bad.push(format!("{name} {kind} {d} {way}: {}", vol(b))),
                            None if reached || way == 2 && kind == "nets" => {}
                            None => bad.push(format!("{name} {kind} {d} {way}: refused")),
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn a_rim_keeps_its_round_on_a_boss() {
    all_right(&["boss", "footed", "two", "beam"]);
}

#[test]
fn a_rim_keeps_its_round_beside_a_hole() {
    all_right(&["tube", "lipped", "mouth", "drilled", "slotted"]);
}

#[test]
fn a_rim_of_arcs_and_straight_edges_keeps_its_round() {
    all_right(&["post", "half"]);
}

#[test]
fn a_rim_on_a_cone_keeps_its_round() {
    all_right(&["cone", "cone_foot", "half_cone", "funnel"]);
}

/// With nets that are to stay nets (promotion off) the boss's round goes along too, and the boss's nets are nets
/// after it. On a cone the round would have to be made a torus: refused by name.
#[test]
fn a_rim_on_nets_that_stay_nets() {
    for (made, goes) in [(boss as fn(f64) -> Brep, true), (cone, false)] {
        let was = on_nets(&made(0.0)).unwrap();
        let top = face_at(&was, TOP[0]);
        let settings = Settings::new().with_geometry_promotion_disabled(true);
        for d in [-2.0, 1.0] {
            let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let by = Motion::Translate(Vec3::new(0.0, 0.0, d));
            match move_faces(&was, &[top], by, &mut cx) {
                Ok(done) => {
                    assert!(goes && sound(&done.body, vol(&made(d))), "{d}");
                    let net = |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
                    assert!(done.body.faces().all(net), "{d}");
                }
                Err(e) => assert!(!goes && matches!(e, LocalError::Refused(_)), "{d}: {e}"),
            }
        }
    }
}

/// A hollow closed in under the rim, outside the circle the flat itself sweeps: where the round passes it,
/// wholly or in part, the move is refused or right, and no shell is left hanging in the air.
#[test]
fn a_hollow_under_the_rim_is_not_left_behind() {
    for (z, r) in [(5.0, 0.2), (4.0, 0.2), (3.6, 0.2), (2.0, 0.2)] {
        let hollow = |d: f64| cut(&boss(d), &sphere([2.6, 0.0, z], r));
        let was = hollow(0.0);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (way, made) in ways(&was, TOP, -2.0, proofs).iter().enumerate() {
                let want = vol(&hollow(-2.0));
                match made {
                    Some(b) => assert!(sound(b, want), "{z} {way}: {} not {want}", vol(b)),
                    None => assert!(z > 3.0, "{z} {way}: refused"),
                }
            }
        }
    }
}

/// The round uses up the wall of the boss: at 0.8 high and below there is no room for it, and it is refused.
/// A hundredth above that it is built.
#[test]
fn a_rim_round_as_high_as_the_wall_is_refused() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let [by, off, _] = ways(&boss(0.0), TOP, -5.19, proofs);
        for b in [by, off] {
            assert!(sound(&b.unwrap(), vol(&boss(-5.19))));
        }
        for d in [-5.2, -5.3, -6.0, -7.0] {
            let [by, off, _] = ways(&boss(0.0), TOP, d, proofs);
            assert!(by.is_none() && off.is_none(), "{d}");
        }
    }
}

/// The seam of the boss turned, and the picks in the other order.
#[test]
fn a_rim_round_goes_whatever_its_seam_and_the_picks() {
    for turn in [0.3_f64, 0.6131, PI / 2.0, 2.2, PI] {
        let x = [cos(turn), sin(turn), 0.0];
        let f = frame([0.0, 0.0, -2.0], UP, x);
        let post = |d: f64| {
            let side = with_cx(|cx| scx_make::cylinder(&f, mm(3.0), mm(8.0 + d), cx)).unwrap();
            fillet(&union(&plate(), &side.body), &[[0.0, 3.0, 6.0 + d]], 0.8)
        };
        let [by, off, _] = ways(&post(0.0), TOP, -2.0, Proofs::Prove);
        for b in [by, off] {
            assert!(sound(&b.unwrap(), vol(&boss(-2.0))), "{turn}");
        }
    }
    let at = [[7.0, 0.0, 6.0], [-7.0, 0.0, 6.0]];
    let [by, off, _] = ways(&two(0.0), &at, -2.0, Proofs::Prove);
    for b in [by, off] {
        assert!(sound(&b.unwrap(), vol(&two(-2.0))));
    }
}

/// Where the two tops of [`apart`] are.
const APART: [[f64; 3]; 2] = [[-7.0, 0.0, 6.0], [7.0, 0.0, 6.0]];

/// A round boss of radius 3 about x = -7 and a block 6 x 6 about x = 7, both 6 high, the boss's rim and the
/// block's edge at y = 3 rounded by 0.8.
fn apart() -> Brep {
    let b = union(&plate(), &cylinder([-7.0, 0.0, -2.0], UP, 3.0, 8.0));
    let b = union(&b, &block([4.0, -3.0, -2.0], [6.0, 6.0, 8.0]));
    fillet(&b, &[[-7.0, 3.0, 6.0], [7.0, 3.0, 6.0]], 0.8)
}

/// `b` turned about a leaning axis through the origin.
fn leaning(b: &Brep) -> (Brep, Affine) {
    let doc = Document::default();
    let map = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let mut draft = b.edit();
    draft.transform(&map, &doc).unwrap();
    (draft.finish(&doc).unwrap().0, map)
}

/// Two tops that have nothing to do with each other, moved in one call: each does what it does alone,
/// whichever comes first. The round boss keeps its round; the block's straight round stays where it is, so that
/// up it has a step and down it is cut, and past the round it is refused.
#[test]
fn a_top_elsewhere_has_no_say_in_a_rim() {
    let plain = apart();
    let (turned, map) = leaning(&plain);
    let id = Affine::IDENTITY;
    let nets = on_nets(&plain).unwrap();
    let (r, was) = (0.8_f64, vol(&plain));
    // What the block alone gains: under the flat cut at `d`, or the step beside the round. By hand.
    let block = |d: f64| {
        if d > 0.0 {
            return 6.0 * (6.0 - r) * d;
        }
        // (the strip between the flat and the round over the height d)
        let h = r + d;
        let quarter = 0.5 * (h * (r * r - h * h).sqrt() + r * r * asin(h / r));
        let over = PI * r * r / 4.0 - quarter;
        -6.0 * (-d * (6.0 - r) + over)
    };
    for (kind, b, map) in [
        ("plain", &plain, id),
        ("turned", &turned, map),
        ("nets", &nets, id),
    ] {
        let [boss, post] = APART.map(|[x, y, z]| {
            let p = map.apply(Point3::new(x, y, z));
            face_at(b, [p.x, p.y, p.z])
        });
        for d in [0.5, -0.5, -1.0] {
            let t = map.apply_vec(Vec3::new(0.0, 0.0, d));
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let go = |picks: &[FaceId], by| in_mode(proofs, |cx| move_faces(b, picks, by, cx));
                let by = Motion::Translate(t);
                let case = format!("{kind} {d} {proofs:?}");
                let rim = 9.0 * PI * d;
                let alone = go(&[boss], by).unwrap().body;
                assert!(sound(&alone, was + rim), "{case}: {}", vol(&alone));
                let other = go(&[post], by);
                let both = [[boss, post], [post, boss]].map(|p| go(&p, by));
                if d < -r {
                    assert!(other.is_err(), "{case}");
                    for made in &both {
                        assert!(
                            matches!(made, Err(LocalError::Refused(_))),
                            "{case}: {:?}",
                            made.as_ref().map(|m| vol(&m.body))
                        );
                    }
                } else {
                    // (the block alone may be refused on nets, never built otherwise)
                    match other {
                        Ok(m) => assert!(sound(&m.body, was + block(d)), "{case}"),
                        Err(e) => assert!(kind == "nets", "{case}: {e:?}"),
                    }
                    for made in both {
                        let made = made.unwrap_or_else(|e| panic!("{case}: {e:?}")).body;
                        let want = was + rim + block(d);
                        assert!(sound(&made, want), "{case}: {} for {want}", vol(&made));
                    }
                }
                // An offset never steps off a round: the boss alone goes, the two together don't.
                let off = Motion::Offset(mm(d));
                assert!(sound(&go(&[boss], off).unwrap().body, was + rim), "{case}");
                for picks in [vec![post], vec![boss, post], vec![post, boss]] {
                    let made = go(&picks, off);
                    assert!(
                        matches!(made, Err(LocalError::Refused(_))),
                        "{case} {picks:?}"
                    );
                }
            }
        }
    }
}

/// A cone's top, whose round rolls on along the wall, beside a block's: no body but the right one.
#[test]
fn a_cone_beside_a_block_is_right_or_refused() {
    let b = union(&cone(0.0), &block([8.0, -3.0, -2.0], [6.0, 6.0, 8.0]));
    let b = fillet(&b, &[[11.0, 3.0, 6.0]], 0.8);
    let picks = [face_at(&b, TOP[0]), face_at(&b, [11.0, 0.0, 6.0])];
    let was = vol(&b);
    for d in [0.5, -0.5, -1.0] {
        let by = Motion::Translate(Vec3::new(0.0, 0.0, d));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let go = |picks: &[FaceId]| in_mode(proofs, |cx| move_faces(&b, picks, by, cx));
            let alone = picks.map(|f| go(&[f]).map(|m| vol(&m.body) - was));
            for both in [picks, [picks[1], picks[0]]] {
                match (go(&both), &alone) {
                    (Ok(m), [Ok(x), Ok(y)]) => assert!(sound(&m.body, was + x + y), "{d}"),
                    (Ok(m), _) => panic!("{d}: {}", vol(&m.body)),
                    (Err(e), _) => assert!(matches!(e, LocalError::Refused(_)), "{d}: {e:?}"),
                }
            }
        }
    }
}

/// A top 7 long and 6 wide with a round end, rounded by 0.8 along both sides and the end, and cut in two by a
/// slot that ends inside the round at y = 3.
fn shared(d: f64) -> Brep {
    let z = 6.0 + d;
    let outline = vec![
        Segment::line(p2(-4.0, -3.0), p2(3.0, -3.0)),
        Segment::arc(p2(3.0, 0.0), p2(3.0, -3.0), p2(3.0, 3.0), Sense::Forward),
        Segment::line(p2(3.0, 3.0), p2(-4.0, 3.0)),
        Segment::line(p2(-4.0, 3.0), p2(-4.0, -3.0)),
    ];
    let b = union(&plate(), &extrude_xy(outline, -2.0, z));
    let b = fillet(&b, &[[0.0, 3.0, z], [6.0, 0.0, z], [0.0, -3.0, z]], 0.8);
    cut(&b, &block([-2.0, -5.0, 4.0], [1.0, 7.6, 10.0]))
}

/// Two tops with one round beside both are one patch: the left one has straight rounds alone, and they go with the
/// round end beside the right one. One of the two alone would tear the round, and is refused.
#[test]
fn two_tops_with_one_round_between_them_go_together() {
    for turn in [false, true] {
        let plain = shared(0.0);
        let id = Affine::IDENTITY;
        let (b, map) = if turn { leaning(&plain) } else { (plain, id) };
        let tops = [[-3.0, 0.0, 6.0], [2.0, 0.0, 6.0]].map(|[x, y, z]: [f64; 3]| {
            let p = map.apply(Point3::new(x, y, z));
            face_at(&b, [p.x, p.y, p.z])
        });
        for d in [0.5, -0.5, -1.0] {
            let want = vol(&shared(d));
            let by = Motion::Translate(map.apply_vec(Vec3::new(0.0, 0.0, d)));
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for by in [by, Motion::Offset(mm(d))] {
                    for picks in [tops, [tops[1], tops[0]]] {
                        let made = in_mode(proofs, |cx| move_faces(&b, &picks, by, cx));
                        let made = made.unwrap_or_else(|e| panic!("{turn} {by:?}: {e:?}")).body;
                        assert!(
                            sound(&made, want),
                            "{turn} {by:?}: {} for {want}",
                            vol(&made)
                        );
                    }
                }
                let alone = in_mode(proofs, |cx| move_faces(&b, &tops[1..], by, cx));
                assert!(matches!(alone, Err(LocalError::Refused(_))), "{turn} {d}");
            }
        }
    }
}

/// Two bosses, in either order and each alone.
#[test]
fn two_bosses_go_as_each_does_alone() {
    let b = two(0.0);
    let [x, y] = APART.map(|p| face_at(&b, p));
    for d in [0.5, -0.5, -1.0] {
        let by = Motion::Translate(Vec3::new(0.0, 0.0, d));
        for picks in [vec![x], vec![y], vec![x, y], vec![y, x]] {
            let want = vol(&b) + 9.0 * PI * d * if picks.len() == 2 { 2.0 } else { 1.0 };
            let made = with_cx(|cx| move_faces(&b, &picks, by, cx)).unwrap().body;
            assert!(
                sound(&made, want),
                "{d} {picks:?}: {} for {want}",
                vol(&made)
            );
        }
    }
}

/// Under a grant too small the move ends as a spent budget, never as another refusal. The one part that may go
/// short is the last, the search whether the moved faces cross others: the body is then right and owes
/// that by name ([`Owed::EditPairs`]), and it owes nothing where the grant is ample. A stop set at the start
/// is told as one, and so is one set from outside while the move runs, unless the right body is done by then.
#[test]
fn a_stop_and_a_short_grant_are_told_as_such() {
    for (name, was) in [
        ("boss", boss(0.0)),
        ("post", post(0.0)),
        ("cone", cone(0.0)),
    ] {
        let faces = [face_at(&was, TOP[0])];
        let by = Motion::Translate(Vec3::new(0.0, 0.0, -2.0));
        let run = |grant: u64, stop: &Stop| {
            let settings = Settings::new().with_budget(grant);
            let (doc, mut scratch) = (Document::default(), Scratch::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            move_faces(&was, &faces, by, &mut cx)
        };
        let go = Stop::new();
        let owes = |d: &scx_brep::op::Done<scx_local::Moved>| {
            let marked = format!("{:?}", d.report.warnings);
            marked.contains(&format!("{:?}", Owed::EditPairs))
        };
        let full = run(u64::MAX, &go).unwrap();
        assert!(!owes(&full), "{name}");
        let (work, want) = (full.report.work, vol(&full.body));
        let mut spent = 0;
        for grant in (0..40).map(|i| work * i / 40).chain([work - 1, work]) {
            match run(grant, &go) {
                Ok(d) => assert!(
                    owes(&d) && sound(&d.body, want) || grant == work,
                    "{name} {grant}"
                ),
                Err(e) => {
                    assert_eq!(
                        e.kind(),
                        ErrorKind::Exhausted,
                        "{name} {grant} of {work}: {e:?}"
                    );
                    spent += 1;
                }
            }
        }
        assert!(spent >= 30, "{name}: {spent}");
        let stop = Stop::new();
        stop.set();
        let told = run(u64::MAX, &stop);
        assert!(matches!(told, Err(LocalError::Stopped)), "{name}");
        let mut heard = 0;
        // (a loaded machine may run the move to its end before the other thread gets to the stop: then again)
        for part in (0..16).cycle().take(1600) {
            let stop = Stop::new();
            let both = Barrier::new(2);
            let made = std::thread::scope(|threads| {
                threads.spawn(|| {
                    both.wait();
                    std::thread::sleep(Duration::from_micros(10 << part));
                    stop.set();
                });
                both.wait();
                run(u64::MAX, &stop)
            });
            match made {
                Ok(d) => assert!(sound(&d.body, want), "{name} {part}"),
                Err(e) => {
                    assert!(matches!(e, LocalError::Stopped), "{name} {part}: {e:?}");
                    heard += 1;
                }
            }
            if heard > 0 && part == 15 {
                break;
            }
        }
        assert!(heard > 0, "{name}");
    }
}
