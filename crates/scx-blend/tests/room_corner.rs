// Written for solidcorex. Apache-2.0.
//! A window low in a room's wall beside the room's upright corner, the corner and both walls' feet
//! blended in one call. The room is 40 x 40 inside with its floor at z 5, and the corner is at x 20,
//! y 20.
//!
//! The cut of the window takes the blends that stand before it: the foot's of its own wall, and the
//! corner's as far as that reaches. The next wall's foot blend runs on past them and stays. Right is
//! the room blended first and the window cut to that depth after it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc::b5::{chamfer_ask, moved, round_ask};
use crate::sc::{block, cut, sound, vol};

/// The room as a pocket in a block, as a hollow with walls 1 thick, and as two walls on a plate, open
/// on the other sides.
fn rooms() -> [(&'static str, Brep); 3] {
    [
        (
            "pocket",
            cut(
                &block([-25.0, -25.0, 0.0], [50.0, 50.0, 25.0]),
                &block([-20.0, -20.0, 5.0], [40.0, 40.0, 25.0]),
            ),
        ),
        (
            "hollow",
            cut(
                &block([-21.0, -21.0, 4.0], [42.0, 42.0, 22.0]),
                &block([-20.0, -20.0, 5.0], [40.0, 40.0, 20.0]),
            ),
        ),
        (
            "two walls",
            cut(
                &block([-20.0, -20.0, 0.0], [45.0, 45.0, 25.0]),
                &block([-30.0, -30.0, 5.0], [50.0, 50.0, 25.0]),
            ),
        ),
    ]
}

/// A window 3 wide and `high`, flush with the floor, `from_corner` from the corner, through the wall at
/// x 20 or the one at y 20 and `deep` into the room.
fn window(at_x: bool, from_corner: f64, high: f64, deep: f64) -> Brep {
    let (along, into) = (17.0 - from_corner, 20.0 - deep);
    if at_x {
        block([into, along, 5.0], [10.0 + deep, 3.0, high])
    } else {
        block([along, into, 5.0], [3.0, 10.0 + deep, high])
    }
}

/// The edges of `b` all of whose points, turned back by `turn`, are `at`.
fn edges(b: &Brep, turn: &Affine, at: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    let back = turn.inverse().unwrap();
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.3, 0.7, 1.0]
                .iter()
                .all(|t| at(back.apply(curve.point(interval.evaluate(*t))))),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The upright corner blended by `upright` and the feet of both walls by `foot`.
fn asks(b: &Brep, turn: &Affine, round: bool, [upright, foot]: [f64; 2]) -> Vec<BlendAsk> {
    let near = |a: f64, b: f64| (a - b).abs() < 1e-5;
    let ask = |e, size| {
        if round {
            round_ask(e, size)
        } else {
            chamfer_ask(e, size)
        }
    };
    vec![
        ask(
            edges(b, turn, |p| near(p.x, 20.0) && near(p.y, 20.0)),
            upright,
        ),
        ask(
            edges(b, turn, |p| {
                near(p.z, 5.0) && (near(p.x, 20.0) || near(p.y, 20.0))
            }),
            foot,
        ),
    ]
}

fn blended(case: &str, b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Brep {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(b, asks, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(case, &done.done.body);
    done.done.body
}

/// One shape: a room, how it is turned, the walls with a window (is it the one at x 20?), whether the
/// blends are rounds, their sizes at the corner and at the feet, the window's distance from the corner
/// and its height, and how deep its cut goes.
struct Case<'a> {
    room: (&'a str, &'a Brep),
    turn: &'a Affine,
    walls: &'a [bool],
    round: bool,
    sizes: [f64; 2],
    window: [f64; 2],
    deep: f64,
    splines: bool,
}

/// Windows first and blends after, in both proof modes and with the asks in either order, against the
/// blends first and the windows cut `deep` after. What is off, if anything.
fn off(c: &Case<'_>) -> Vec<String> {
    let [from_corner, high] = c.window;
    let case = format!(
        "{} {:?}, windows at x {:?}, round {}, {:?}, {:?}, splines {}",
        c.room.0, c.turn, c.walls, c.round, c.sizes, c.window, c.splines
    );
    let whole = moved(c.room.1, c.turn);
    let of = |b: &Brep| asks(b, c.turn, c.round, c.sizes);
    let mut right = blended(&case, &whole, &of(&whole), Proofs::Prove);
    let mut body = whole;
    for &at_x in c.walls {
        let cut_to = |deep| moved(&window(at_x, from_corner, high, deep), c.turn);
        right = cut(&right, &cut_to(c.deep));
        body = cut(&body, &cut_to(1.0));
    }
    if c.splines {
        body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    }
    // the cut is as deep as the box of what stands there, which is up to the resolution larger
    let slack = 1e-5 * 3.0 * high * c.walls.len() as f64 + 1e-6;
    let mut out = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let mut asks = of(&body);
        if proofs == Proofs::Sample {
            asks.reverse();
        }
        let done = blended(&case, &body, &asks, proofs);
        let off = vol(&done) - vol(&right);
        if off.abs() > slack {
            out.push(format!("{case} {proofs:?}: off by {off}"));
        }
    }
    out
}

fn turned(deg: f64) -> Affine {
    let up = Vec3::new(0.0, 0.0, 1.0);
    Affine::rotation(Point3::new(1.0, 2.0, 3.0), up, deg.to_radians()).unwrap()
}

/// The three rounds meet in one face at the corner, which reaches as far along the next wall's foot as
/// the corner's round is wide. It stands before the window that far, so the cut goes as deep.
#[test]
fn a_window_beside_a_rooms_rounded_corner_is_open_past_the_corners_round() {
    let rooms = rooms();
    let mut out = Vec::new();
    let (straight, aslant) = (turned(0.0), turned(37.0));
    let [pocket, hollow, two_walls] = &rooms;
    let (one, other, both) = (&[true][..], &[false][..], &[true, false][..]);
    for ((name, room), turn, splines, walls, from_corner) in [
        (pocket, &straight, false, one, 1.0),
        (pocket, &straight, false, other, 1.0),
        (pocket, &straight, false, both, 3.0),
        (pocket, &aslant, false, one, 3.0),
        (pocket, &aslant, false, both, 1.0),
        (pocket, &straight, true, one, 1.0),
        (pocket, &aslant, true, other, 3.0),
        (hollow, &straight, false, one, 1.0),
        (hollow, &aslant, false, other, 3.0),
        (two_walls, &straight, false, one, 3.0),
        (two_walls, &aslant, false, other, 1.0),
    ] {
        out.extend(off(&Case {
            room: (name, room),
            turn,
            walls,
            round: true,
            sizes: [8.0, 5.0],
            window: [from_corner, 1.0],
            deep: 8.0,
            splines,
        }));
    }
    // other sizes; a corner's round no wider than the feet's leaves the cut at the foot's own end
    for (sizes, window, deep) in [
        ([6.0, 5.0], [1.0, 1.0], 6.0),
        ([12.0, 5.0], [1.0, 1.0], 12.0),
        ([12.0, 5.0], [1.0, 3.0], 12.0),
        ([8.0, 3.0], [1.0, 1.0], 8.0),
        ([8.0, 5.0], [0.5, 4.0], 8.0),
        ([4.0, 5.0], [1.0, 1.0], 5.0),
    ] {
        out.extend(off(&Case {
            room: (pocket.0, &pocket.1),
            turn: &straight,
            walls: &[true],
            round: true,
            sizes,
            window,
            deep,
            splines: false,
        }));
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// Past the depth the test above cuts to, the next wall's own round is all that is left before the
/// window: as much as in the same room with that foot alone rounded. A little less deep there is more.
#[test]
fn past_the_corners_round_the_next_walls_round_stands_alone() {
    let [(_, room), ..] = rooms();
    let turn = turned(0.0);
    let all = asks(&room, &turn, true, [8.0, 5.0]);
    let foot = edges(&room, &turn, |p| {
        (p.z - 5.0).abs() < 1e-5 && (p.y - 20.0).abs() < 1e-5
    });
    let whole = blended("all three", &room, &all, Proofs::Prove);
    let alone = blended("one foot", &room, &[round_ask(foot, 5.0)], Proofs::Prove);
    for from_corner in [1.0, 3.0] {
        let more_past = |deep: f64| {
            let past = block([0.0, 17.0 - from_corner, 5.0], [20.0 - deep, 3.0, 1.0]);
            let left = |b: &Brep| vol(b) - vol(&cut(b, &past));
            left(&whole) - left(&alone)
        };
        assert!(more_past(8.0).abs() < 1e-6, "{}", more_past(8.0));
        assert!(more_past(7.0) > 0.01, "{}", more_past(7.0));
        assert!(more_past(5.0) > 0.5, "{}", more_past(5.0));
    }
}

/// Chamfers meet at the corner in a point and leave no face between them. In a window lower than that
/// point the next wall's chamfer covers the corner's, and the cut ends with its own wall's chamfer; in
/// a higher one the corner's chamfer shows, up to 6 deep.
#[test]
fn a_window_beside_a_rooms_chamfered_corner_leaves_the_next_walls_chamfer() {
    let rooms = rooms();
    let mut out = Vec::new();
    for (sizes, window, deep) in [
        ([8.0, 5.0], [1.0, 1.0], 5.0),
        ([8.0, 5.0], [3.0, 1.0], 5.0),
        ([8.0, 5.0], [1.0, 3.0], 6.0),
        ([6.0, 5.0], [1.0, 1.0], 5.0),
    ] {
        for turn in [turned(0.0), turned(37.0)] {
            for splines in [false, true] {
                out.extend(off(&Case {
                    room: ("pocket", &rooms[0].1),
                    turn: &turn,
                    walls: &[true],
                    round: false,
                    sizes,
                    window,
                    deep,
                    splines,
                }));
            }
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}
