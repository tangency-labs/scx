// Written for solidcorex. Apache-2.0.
//! A blend as wide as the whole rail it is cut from, and wider (scx#4985, row `PF14278`): the rail's foot
//! stays and the top's far edge is rolled past, so the body follows the size without a jump. Every volume
//! is a closed form of the section, never a kernel's answer.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::print_stdout,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeOverflow, InsertError, Size, WallFoot, blend_with,
};
use scx_brep::op::{Cx, NoTrace, NotHonoured, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{block, cut, cylinder, edge_at, extrude_in, frame, mm, polygon, sound, union, vol};

/// The plate, 50 x 50 x 15, without its rail.
const PLATE: f64 = 37500.0;
/// The rail's length, width and height; its picked edge stands at y 24.
const LONG: f64 = 50.0;
const WIDE: f64 = 6.0;
const HIGH: f64 = 1.0;

fn rail() -> Brep {
    union(
        &block([0.0; 3], [50.0, 50.0, 15.0]),
        &block([0.0, 18.0, 15.0], [LONG, WIDE, HIGH]),
    )
}

fn made(
    b: &Brep,
    e: EdgeId,
    size: Size,
    opts: &BlendOptions,
    proofs: Proofs,
) -> Result<(Brep, Vec<NotHonoured>), InsertError> {
    made_on(b, vec![e], size, opts, proofs)
}

fn made_on(
    b: &Brep,
    edges: Vec<EdgeId>,
    size: Size,
    opts: &BlendOptions,
    proofs: Proofs,
) -> Result<(Brep, Vec<NotHonoured>), InsertError> {
    let section = match size {
        Size::Radius(_) => Section::Circle,
        _ => Section::Chord,
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], opts, &mut cx).map(|d| {
        let said = (d.done.report.warnings.iter())
            .filter_map(|w| match w.kind {
                WarningKind::PickNotHonoured { why } => Some(why),
                _ => None,
            })
            .collect();
        (d.done.body, said)
    })
}

fn chamfer(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(mm(d)))
}

/// What a chamfer `d` along the top leaves of the rail's section: a line from the foot up to `d` in on
/// the top's plane.
fn under_chamfer(d: f64) -> f64 {
    if d <= WIDE {
        HIGH * (WIDE - 0.5 * d)
    } else {
        0.5 * WIDE * WIDE * HIGH / d
    }
}

/// What a round `r` leaves of it: the ball touches the top's plane `to` in from the foot and goes through
/// the foot.
fn under_round(r: f64) -> f64 {
    let to = (2.0 * r * HIGH - HIGH * HIGH).sqrt();
    let from = (to - WIDE).max(0.0);
    let under = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r));
    HIGH * (WIDE - to).max(0.0) + (HIGH - r) * (to - from) + under(to) - under(from)
}

fn holds(what: &str, out: &Result<(Brep, Vec<NotHonoured>), InsertError>, volume: f64) {
    let (b, _) = out.as_ref().unwrap_or_else(|e| panic!("{what}: {e}"));
    let got = vol(b);
    println!("{what}: {got}");
    assert!(
        (got - volume).abs() < 1e-7 * volume,
        "{what}: {got}, not {volume}"
    );
    sound(what, b);
}

#[test]
fn a_chamfer_wider_than_the_rail_keeps_its_foot_without_a_jump() {
    let exact = rail();
    let nets = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
    for (on, b) in [("exact", &exact), ("nets", &nets)] {
        let foot = edge_at(b, [25.0, 24.0, 15.0]);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for d in [5.0, 5.999, 6.0, 6.001, 6.1, 6.5, 7.0, 7.1, 8.0, 12.0, 40.0] {
                let what = format!("{on}, {proofs:?}, chamfer {d}");
                let e = edge_at(b, [25.0, 24.0, 16.0]);
                let out = made(b, e, chamfer(d), &BlendOptions::default(), proofs);
                holds(&what, &out, PLATE + LONG * under_chamfer(d));
                let (body, said) = out.unwrap();
                let stops = NotHonoured::DistanceStopsAtEdge { edge: foot };
                assert!(said.contains(&stops), "{what}: {said:?}");
                let past = said.contains(&NotHonoured::EdgeRolledPast);
                assert_eq!(past, d > 6.0, "{what}: {said:?}");
                let faces = if d < 6.0 { 10 } else { 9 };
                assert_eq!(body.faces().count(), faces, "{what}");
            }
        }
    }
}

#[test]
fn a_round_wider_than_the_rail_keeps_its_foot_without_a_jump() {
    // the ball through the foot touches the top just at its far edge at radius 18.5
    let exact = rail();
    let nets = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
    for (on, b) in [("exact", &exact), ("nets", &nets)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for r in [10.0, 18.4, 18.5, 18.6, 19.0, 25.0, 40.0] {
                let what = format!("{on}, {proofs:?}, round {r}");
                let e = edge_at(b, [25.0, 24.0, 16.0]);
                let size = Size::Radius(mm(r));
                let out = made(b, e, size, &BlendOptions::default(), proofs);
                holds(&what, &out, PLATE + LONG * under_round(r));
                let past = out.unwrap().1.contains(&NotHonoured::EdgeRolledPast);
                assert_eq!(past, r > 18.5, "{what}");
            }
        }
    }
}

/// Near the rail's width: the strip left of the top goes only where it is thinner than the resolution, and
/// what is left of the far wall too. Every body is clean. (A strip of exactly 1e-5 is left out
/// here: the Boolean takes its two edges for one, whatever the blend.)
#[test]
fn a_hair_about_the_rail_s_width_leaves_no_face_thinner_than_the_resolution() {
    let b = union(
        &block([0.0, -10.0, 0.0], [50.0, 50.0, 15.0]),
        &block([0.0, 0.0, 15.0], [LONG, WIDE, HIGH]),
    );
    let e = edge_at(&b, [25.0, WIDE, 16.0]);
    for off in [
        -3e-5, -1.01e-5, -9e-6, -1e-6, 1e-6, 9e-6, 1.01e-5, 2.5e-5, 5.9e-5, 6.1e-5, 1e-4,
    ] {
        // how far in the blend comes on the top
        let to = WIDE + off;
        let r = 0.5 * (to * to + HIGH * HIGH) / HIGH;
        for (kind, size, left) in [
            ("chamfer", chamfer(to), under_chamfer(to)),
            ("round", Size::Radius(mm(r)), under_round(r)),
        ] {
            let what = format!("{kind} to 6 {off:+e}");
            let out = made(&b, e, size, &BlendOptions::default(), Proofs::Prove);
            // (the strip that goes is worth up to 1e-5 x 50 x 1)
            holds(&what, &out, PLATE + LONG * left);
            let faces = if off < -1e-5 { 10 } else { 9 };
            assert_eq!(out.unwrap().0.faces().count(), faces, "{what}");
        }
    }
}

/// Either top edge, a rail that stops short of the plate's sides, one turned and scaled, and one whose far
/// wall leans.
#[test]
fn a_rail_is_cut_alike_wherever_it_stands() {
    let opts = BlendOptions::default();
    let b = rail();
    let far = made(
        &b,
        edge_at(&b, [25.0, 18.0, 16.0]),
        chamfer(8.0),
        &opts,
        Proofs::Prove,
    );
    holds("the far edge", &far, PLATE + LONG * under_chamfer(8.0));

    let short = union(
        &block([0.0; 3], [50.0, 50.0, 15.0]),
        &block([10.0, 18.0, 15.0], [30.0, WIDE, HIGH]),
    );
    for (size, left) in [
        (chamfer(8.0), under_chamfer(8.0)),
        (Size::Radius(mm(25.0)), under_round(25.0)),
    ] {
        let e = edge_at(&short, [25.0, 24.0, 16.0]);
        let out = made(&short, e, size, &opts, Proofs::Prove);
        holds("short", &out, PLATE + 30.0 * left);
    }

    // drawn in a turned frame, `k` times the size: the section's y and z are the frame's x and y
    let (sin, cos) = fmath::sin_cos(0.7);
    for k in [0.1, 20.0] {
        let f = frame(
            [3.0, -2.0, 5.0],
            [0.6, 0.8, 0.0],
            [-0.8 * cos, 0.6 * cos, sin],
        );
        let at = |pts: &[[f64; 2]]| -> Vec<[f64; 2]> {
            pts.iter().map(|p| [p[0] * k, p[1] * k]).collect()
        };
        for lean in [0.0, 0.5] {
            let outline = [
                [0.0, 0.0],
                [50.0, 0.0],
                [50.0, 15.0],
                [24.0, 15.0],
                [24.0, 16.0],
                [18.0, 16.0],
                [18.0 - lean, 15.0],
                [0.0, 15.0],
            ];
            let b = extrude_in(&f, polygon(&at(&outline)), Vec::new(), 0.0, 50.0 * k);
            let (x, y, z): (scx_num::vector3d::Vec3, scx_num::vector3d::Vec3, _) = (
                f.x().into(),
                f.y().into(),
                scx_num::vector3d::Vec3::from(f.z()),
            );
            let p = f.origin() + x * (24.0 * k) + y * (16.0 * k) + z * (25.0 * k);
            let out = made(
                &b,
                edge_at(&b, [p.x, p.y, p.z]),
                chamfer(8.0 * k),
                &opts,
                Proofs::Prove,
            );
            // the cut, (24 - y) / 8 high, meets the wall, at 18 - lean (1 - high)
            let high = (WIDE + lean) / (8.0 + lean);
            let volume = (PLATE + LONG * 0.5 * high * (WIDE + lean)) * k * k * k;
            holds(&format!("turned, {k} times, lean {lean}"), &out, volume);
        }
    }
}

/// What stands beyond the rail's far wall is no part of it: a second rail half a millimetre off, which the
/// chamfer's own width reaches, and a floor higher than where the cut leaves the rail stay whole.
#[test]
fn nothing_past_the_rail_is_cut() {
    let opts = BlendOptions::default();
    let second = union(&rail(), &block([0.0, 10.0, 15.0], [LONG, 7.5, HIGH]));
    let higher = union(&rail(), &block([0.0, 0.0, 15.0], [LONG, 18.0, 0.5]));
    for (what, b, beside) in [
        ("a second rail", &second, 375.0),
        ("a higher floor", &higher, 450.0),
    ] {
        for d in [5.0, 6.0, 6.5, 8.0, 12.0, 20.0] {
            let e = edge_at(b, [25.0, 24.0, 16.0]);
            let out = made(b, e, chamfer(d), &opts, Proofs::Prove);
            holds(
                &format!("{what}, {d}"),
                &out,
                PLATE + beside + LONG * under_chamfer(d),
            );
        }
    }
}

/// A floor 5 deep before a wall, on a front 10 high, with two posts and two openings to the front, each 10
/// long between posts: the floor ends at the wall's foot and the front at its lower edge, so a chamfer deeper
/// than the front keeps the foot and passes the lower edge, over one opening or both in one call.
#[test]
fn a_floor_before_a_wall_keeps_its_foot_where_the_chamfer_passes_the_front() {
    let mut b = block([0.0, -5.0, 0.0], [6.0, 42.0, 20.0]);
    b = cut(&b, &block([1.0, 2.5, 10.0], [4.0, 27.0, 11.0]));
    for y in [4.0, 18.0] {
        b = cut(&b, &block([-1.0, y, 10.0], [2.0, 10.0, 11.0]));
    }
    b = union(&b, &block([1.0, 15.5, 10.0], [2.0, 1.0, 10.0]));
    let all = [9.0, 23.0].map(|y| edge_at(&b, [0.0, y, 10.0]));
    for picks in [&all[..1], &all] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for d in [9.0, 10.0, 10.1, 11.0, 50.0] {
                // the section taken: a triangle on the floor's 5, and less its tip below the front
                let taken = 2.5 * d
                    - if d > 10.0 {
                        2.5 * (d - 10.0) * (d - 10.0) / d
                    } else {
                        0.0
                    };
                let opts = BlendOptions::default();
                let out = made_on(&b, picks.to_vec(), chamfer(d), &opts, proofs);
                let n = [0.0, 1.0, 2.0][picks.len()];
                let what = format!("{n} picks, {proofs:?}, chamfer {d}");
                holds(&what, &out, 3780.0 - n * 10.0 * taken);
            }
        }
    }
}

/// A ring 6 wide and 1 high on the plate, its outer top edge chamfered.
#[test]
fn a_ring_s_chamfer_wider_than_the_ring_keeps_its_foot() {
    let up = [0.0, 0.0, 1.0];
    let ring = cut(
        &cylinder([25.0, 25.0, 10.0], up, 20.0, 6.0),
        &cylinder([25.0, 25.0, 0.0], up, 14.0, 20.0),
    );
    let b = union(&block([0.0; 3], [50.0, 50.0, 15.0]), &ring);
    for d in [6.0, 6.5, 8.0, 12.0] {
        // the cut stands (20 - rho) / d high at rho
        let over = |rho: f64| 10.0 * rho * rho - rho * rho * rho / 3.0;
        let e = edge_at(&b, [25.0, 45.0, 16.0]);
        let out = made(&b, e, chamfer(d), &BlendOptions::default(), Proofs::Prove);
        let left = 2.0 * PI * (over(20.0) - over(14.0)) / d;
        holds(&format!("ring, {d}"), &out, PLATE + left);
    }
}

/// The settings that don't keep the foot do as before: cut under it, the whole triangle goes, floor and all.
/// Rolled past it, the cut stops at the floor; where nothing of the rail would be left, the refusal names a
/// size that fits and no wall.
#[test]
fn the_other_settings_stay() {
    let b = rail();
    let e = edge_at(&b, [25.0, 24.0, 16.0]);
    let under = BlendOptions {
        wall_foot: WallFoot::CutUnder,
        ..BlendOptions::default()
    };
    for (d, volume) in [(6.5, 36750.0), (7.0, 36600.0)] {
        let out = made(&b, e, chamfer(d), &under, Proofs::Prove);
        holds(&format!("under, {d}"), &out, volume);
    }
    let past = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    // a triangle (7 - d) high and wide is left
    let out = made(&b, e, chamfer(6.5), &past, Proofs::Prove);
    holds("past, 6.5", &out, 37506.25);
    for d in [7.0, 8.0, 12.0] {
        match made(&b, e, chamfer(d), &past, Proofs::Prove) {
            Err(InsertError::TooLarge { fits, .. }) => {
                assert!(fits > 6.9 && fits < 7.0, "past, {d}: fits {fits}");
                let out = made(&b, e, chamfer(fits), &past, Proofs::Prove);
                holds(
                    "past, as named",
                    &out,
                    PLATE + 25.0 * (7.0 - fits) * (7.0 - fits),
                );
            }
            other => panic!("past, {d}: {:?}", other.map(|x| x.1)),
        }
    }
}

/// Two typed distances: the one along the top is as asked, past the top too; the one down the side stops at
/// the foot. Named the other way round they are the same chamfer.
#[test]
fn a_chamfer_of_two_distances_keeps_the_foot_past_the_rail_s_width() {
    let b = rail();
    let e = edge_at(&b, [25.0, 24.0, 16.0]);
    let level = |f: &scx_brep::Face<'_>| {
        f.uses()
            .all(|u| (u.edge().start().point().z - 16.0).abs() < 1e-9)
    };
    let top = b.faces().find(level).unwrap().id();
    let side = (b.edge(e).unwrap().fins())
        .map(|f| f.face)
        .find(|f| *f != top)
        .unwrap();
    for (first, second, along) in [(8.0, 2.0, top), (2.0, 8.0, side)] {
        let size = Size::Chamfer(Chamfer::Distances {
            first: mm(first),
            second: mm(second),
            along,
        });
        let out = made(&b, e, size, &BlendOptions::default(), Proofs::Prove);
        holds(
            &format!("{first} by {second}"),
            &out,
            PLATE + LONG * under_chamfer(8.0),
        );
    }
}

/// However little of it there is, a budget gives the kept body or says it is spent, and a stop is a stop:
/// neither comes out as another body or another refusal.
#[test]
fn a_spent_budget_is_no_other_answer() {
    let b = rail();
    let opts = BlendOptions::default();
    for size in [chamfer(8.0), Size::Radius(mm(25.0))] {
        let round = matches!(size, Size::Radius(_));
        let ask = [BlendAsk {
            edges: vec![edge_at(&b, [25.0, 24.0, 16.0])],
            section: if round {
                Section::Circle
            } else {
                Section::Chord
            },
            size,
        }];
        let volume = PLATE
            + LONG
                * if round {
                    under_round(25.0)
                } else {
                    under_chamfer(8.0)
                };
        let doc = Document::default();
        let mut whole = PlainCx::new();
        blend_with(&b, &ask, &opts, &mut whole.cx(&doc)).unwrap();
        let all = whole.charged();
        for limit in (0..all).step_by(7).chain([all - 1, all]) {
            let mut cx = PlainCx::with_budget(limit);
            match blend_with(&b, &ask, &opts, &mut cx.cx(&doc)) {
                Ok(d) => assert!((vol(&d.done.body) - volume).abs() < 1e-3, "{limit}"),
                Err(e) if e.kind() == ErrorKind::Exhausted => {
                    assert!(limit < all, "{limit} of {all}");
                }
                Err(e) => panic!("{limit} of {all}: {e:?}"),
            }
        }
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        stop.set();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = blend_with(&b, &ask, &opts, &mut cx).map_or_else(|e| Some(e.kind()), |_| None);
        assert_eq!(out, Some(ErrorKind::Cancelled));
    }
}
