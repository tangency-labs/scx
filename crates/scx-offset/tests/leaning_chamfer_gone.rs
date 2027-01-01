// Written for solidcorex. Apache-2.0.
//! The bar of [`crate::leaning_chamfered_end`] hollowed by a wall that leaves nothing of its chamfer
//! inside, or nothing of a part of it (#3630).
//!
//! A chamfer of leg `c` between planes at the angle `θ` has nothing left inside from the wall
//! `c cos(θ/2) / (1/sin(θ/2) - 1)` on. Along the top `θ` is a right angle. Down the upright corner it
//! is that of the end with the side, and along the round it runs from the one to the other. So a lean
//! has two limits, and between them the chamfer's part along the round ends in a tip.
//!
//! What the chamfer takes from the cavity between the limits ([`TAKEN`]) is worked out from the sizes
//! alone, outside the kernel: the area it takes from the section across y, integrated over y by Gauss'
//! rule, for two numbers of stations. A point of its inset stands the wall off the line between the
//! chamfer's two feet, along the normal of the surface of those lines; each foot is 0.6 straight from
//! the edge's point in the plane square to the edge there.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::FRAC_PI_2;
use std::collections::BTreeSet;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::{Brep, EdgeId, Entity, Face, FaceId, Origin, Vertex};
use scx_num::fmath::{atan, cos, hypot, sin};
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, draft_faces, offset_faces, shell};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

use crate::issue_walls::issue_kit::{
    BOTH, Kit, Wrong, face_at, frame, mm, polygon, short, volume, world,
};
use crate::leaning_chamfered_end::{
    Bar, CHAMFER, HALF, HIGH, LEFT_OUT, LONG, ROUND, chamfer_side, hollow, off_the_wall, over,
};

/// The bodies' volumes by their lean, worked out as [`TAKEN`] is.
const BODIES: [(f64, f64); 4] = [
    (2.0, 9_544.956_697),
    (1.0, 9_544.984_118),
    (-1.0, 9_544.807_117),
    (-2.0, 9_544.602_687),
];

/// Between the limits: a lean, a wall, and what the chamfer still takes from the cavity.
const TAKEN: [(f64, f64, f64); 7] = [
    (2.0, 1.05, 0.007_839),
    (2.0, 1.1, 0.001_112),
    (1.0, 1.03, 0.002_893),
    (1.0, 1.05, 0.000_909),
    (-1.0, 1.0, 0.003_717),
    (-2.0, 0.95, 0.035_511),
    (-2.0, 1.0, 0.003_748),
];

/// How far a volume may be from its number: the bodies' are given to 1e-6, and the chamfer along the
/// round is held as a net that is as near.
const NEAR: f64 = 5e-6;

/// How much longer the end is than the bar is wide.
fn slant(lean: f64) -> f64 {
    hypot(1.0, lean / (2.0 * HALF))
}

/// What the wall `w` leaves inside the bar without its chamfer, above the bottom's `from`: a prism over
/// a trapezium, less the corner of the round while the wall is thinner than that.
fn inside(lean: f64, w: f64, from: f64) -> f64 {
    let (wide, s) = (2.0 * (HALF - w), slant(lean));
    let round = (ROUND - w).max(0.0);
    wide * (LONG - w * s - w) * (HIGH - w - from) - LEFT_OUT * round * round * wide * s
}

/// A point of the round halfway across the bar, its end `s` times as long as the bar is wide.
fn on_the_round(s: f64) -> [f64; 3] {
    let (out, up) = (ROUND * sin(0.7), ROUND * cos(0.7));
    [LONG + (out - ROUND) * s, 0.0, HIGH - ROUND + up]
}

fn body_volume(lean: f64) -> f64 {
    let row = BODIES.iter().find(|b| (b.0 - lean).abs() < 1e-9);
    row.unwrap().1
}

/// The two walls that close the chamfer, along the top and down the upright.
fn limits(lean: f64) -> [f64; 2] {
    [0.0, atan(lean / (2.0 * HALF))].map(|more| {
        let half = (FRAC_PI_2 + more) / 2.0;
        CHAMFER * cos(half) / (1.0 / sin(half) - 1.0)
    })
}

/// The body's faces but its bottom, and the rim. The chamfer is in three parts, or in four where the end
/// leans back.
fn outer_faces(lean: f64) -> usize {
    if lean < 0.0 { 11 } else { 10 }
}

/// Hollows the bars `leans` to the walls `walls`, which are all past both limits.
fn past_both_limits(leans: [f64; 2], walls: &[f64]) {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for lean in leans {
            let body = Bar::leaning(lean).chamfered(k);
            for &wall in walls {
                let what = format!("lean {lean}, wall {wall}");
                let want = body_volume(lean) - inside(lean, wall, 0.0);
                // the cavity is the bar's without the chamfer, and without the round from its radius on
                let (within, edges) = if wall < ROUND { (6, 15) } else { (5, 12) };
                let faces = outer_faces(lean) + within;
                let made = hollow(k, &body, wall);
                let Some(made) = wrong.solid((&what, k), made, (want, NEAR), Some(faces)) else {
                    continue;
                };
                let off = off_the_wall(&body, &made, wall, edges);
                if off > 1e-9 {
                    wrong.say(&what, k, format!("the wall is off by {off:e}"));
                }
            }
        }
    }
    wrong.done();
}

/// The volumes of the issue, 2951.559860 and 3790.372799 for a lean of 2.
#[test]
fn a_wall_past_both_limits_leaves_nothing_of_the_chamfer() {
    past_both_limits([2.0, 1.0], &[1.5, 2.0, 2.9]);
}

#[test]
fn a_wall_past_both_limits_builds_where_the_end_leans_the_other_way() {
    past_both_limits([-1.0, -2.0], &[1.5, 2.0, 2.9]);
}

/// The round goes with the chamfer from its radius on.
#[test]
fn a_wall_past_the_round_leaves_a_sharp_cavity() {
    past_both_limits([2.0, -2.0], &[3.0, 3.5]);
}

/// Hollows the bars of [`TAKEN`] that lean by `lean`.
fn between_the_limits(lean: f64, kits: &[Kit]) {
    let mut wrong = Wrong::default();
    for &k in kits {
        let body = Bar::leaning(lean).chamfered(k);
        for &(_, wall, taken) in TAKEN.iter().filter(|t| (t.0 - lean).abs() < 1e-9) {
            let [top, upright] = limits(lean);
            assert!(wall > top.min(upright) && wall < top.max(upright));
            let what = format!("lean {lean}, wall {wall}");
            let want = body_volume(lean) - inside(lean, wall, 0.0) + taken;
            // the cavity's six, and the chamfer's part that is open, the one with the tip and, where
            // the end leans back, the one between those
            let faces = outer_faces(lean) + if lean < 0.0 { 9 } else { 8 };
            let made = hollow(k, &body, wall);
            let Some(made) = wrong.solid((&what, k), made, (want, NEAR), Some(faces)) else {
                continue;
            };
            let off = off_the_wall(&body, &made, wall, 18);
            if off > 2e-5 {
                wrong.say(&what, k, format!("the wall is off by {off:e}"));
            }
        }
    }
    wrong.done();
}

#[test]
fn between_the_limits_the_chamfer_ends_in_a_tip() {
    between_the_limits(2.0, &BOTH.map(Kit));
}

#[test]
fn between_the_limits_of_a_smaller_lean() {
    between_the_limits(1.0, &[Kit(BOTH[0])]);
    between_the_limits(-1.0, &BOTH.map(Kit));
}

/// The chamfer's part along the top is the one left, not the upright's.
#[test]
fn between_the_limits_of_a_lean_the_other_way() {
    between_the_limits(-2.0, &BOTH.map(Kit));
}

/// Whether `e` refuses a chamfer that closes, naming the part of `body` along the round.
fn names_the_chamfer(body: &Brep, e: &OffsetError) -> bool {
    let nets = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)));
    let nets: BTreeSet<FaceId> = nets.map(Face::id).collect();
    let OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces, cause }) = e else {
        return false;
    };
    cause.is_some() && nets.iter().all(|n| faces.contains(n))
}

/// Hollows the bar that leans by `lean` to walls close by both limits. At the first the chamfer takes
/// `taken`, and nothing from the second on.
fn at_the_limits(lean: f64, taken: f64) {
    let mut wrong = Wrong::default();
    let k = Kit(BOTH[0]);
    let body = Bar::leaning(lean).chamfered(k);
    let bottom = face_at(&body, [10.0, 0.0, 0.0]);
    let [a, b] = limits(lean);
    for (limit, taken) in [(a.min(b), taken), (a.max(b), 0.0)] {
        for off in [-1e-4, -1e-6, 1e-6, 1e-5, 1e-4_f64] {
            let wall = limit + off;
            let what = format!("lean {lean}, {off} past {limit}");
            let made =
                k.cx(|cx| shell(&body, &[bottom], mm(-wall), Join::Extend, cx).map(|d| d.body));
            let made = match made {
                Err(e) if off.abs() < 5e-5 && names_the_chamfer(&body, &e) => continue,
                made => made.map_err(|e| short(&e)),
            };
            // what it takes changes by less than 1.5 for each unit of the wall
            let want = body_volume(lean) - inside(lean, wall, 0.0) + taken;
            wrong.solid((&what, k), made, (want, NEAR + 1.5 * off.abs()), None);
        }
    }
    wrong.done();
}

/// Within some hundredths of a micron of a limit an edge of the cavity is as short as the resolution:
/// it builds, or the refusal names the chamfer.
#[test]
fn at_a_limit_it_builds_or_names_the_chamfer() {
    at_the_limits(2.0, 0.013_936);
}

#[test]
fn at_a_limit_of_a_lean_the_other_way_it_builds_or_names_the_chamfer() {
    at_the_limits(-2.0, 0.062_708);
}

/// The chamfer runs the other way along the round, and the outline's first corner is another.
#[test]
fn the_mirror_image_and_any_first_corner_give_the_same() {
    let mut wrong = Wrong::default();
    let k = Kit(BOTH[0]);
    for (lean, mirrored, start) in [
        (2.0, true, 0),
        (2.0, false, 1),
        (2.0, true, 2),
        (-2.0, true, 3),
        (-2.0, false, 2),
    ] {
        let body = Bar {
            lean,
            mirrored,
            start,
        }
        .chamfered(k);
        let (between, taken) = if lean > 0.0 {
            (1.05, 0.007_839)
        } else {
            (1.0, 0.003_748)
        };
        for (wall, taken) in [(between, taken), (1.5, 0.0)] {
            let what =
                format!("lean {lean}, mirrored {mirrored}, from corner {start}, wall {wall}");
            let want = body_volume(lean) - inside(lean, wall, 0.0) + taken;
            wrong.solid((&what, k), hollow(k, &body, wall), (want, NEAR), None);
        }
    }
    wrong.done();
}

/// The bar with its round made by a rod whose seam lies `turn` round its axis from straight up, over
/// towards the end, and the side at y = -12 chamfered.
fn seam_at(k: Kit, lean: f64, turn: f64) -> Brep {
    let (near, far) = (LONG - lean / 2.0, LONG + lean / 2.0);
    let outline = polygon(&[[0.0, -HALF], [near, -HALF], [far, HALF], [0.0, HALF]]);
    let bar = k.prism(&world(), outline, HIGH);
    let s = slant(lean);
    let sway = lean / (2.0 * HALF) / s;
    // along the end, and out of it
    let (along, out) = ([sway, 1.0 / s, 0.0], [1.0 / s, -sway, 0.0]);
    let from = |back: f64| {
        let [x, y, _] = along.map(|a| -back * a);
        [LONG - ROUND * s + x, y, HIGH - ROUND]
    };
    let seam = [sin(turn) * out[0], sin(turn) * out[1], cos(turn)];
    let rod = k.rod(&frame(from(20.0), along, seam), ROUND, 40.0);
    // the corner over the rod's axis; the frame's y points down
    let corner = polygon(&[[0.0, 0.0], [0.0, -5.0], [5.0, -5.0], [5.0, 0.0]]);
    let corner = k.prism(&frame(from(15.0), along, out), corner, 30.0);
    let bar = k.cut(&bar, &k.cut(&corner, &rod));
    let round = face_at(&bar, on_the_round(s));
    let Surface::Cylinder(c) = bar.face(round).unwrap().surface() else {
        panic!("the round is no cylinder");
    };
    // the cylinder is the rod's, its seam where it was
    let at = c.frame().x().as_vec();
    assert!(
        (at - Vec3::from(seam)).length() < 1e-9,
        "{at:?}, not {seam:?}"
    );
    chamfer_side(k, &bar, -HALF)
}

/// The seam of the round's cylinder in the middle of the round, near either end and away from it.
#[test]
fn the_seam_of_the_round_may_lie_anywhere() {
    let mut wrong = Wrong::default();
    let k = Kit(BOTH[0]);
    for (lean, between, taken) in [(2.0, 1.05, 0.007_839), (-2.0, 1.0, 0.003_748)] {
        for degrees in [20.0_f64, 45.0, 70.0, 200.0] {
            let body = seam_at(k, lean, degrees.to_radians());
            for (wall, taken) in [(between, taken), (1.5, 0.0)] {
                let what = format!("lean {lean}, the seam at {degrees}, wall {wall}");
                let want = body_volume(lean) - inside(lean, wall, 0.0) + taken;
                wrong.solid((&what, k), hollow(k, &body, wall), (want, NEAR), None);
            }
        }
    }
    wrong.done();
}

/// A square end has one limit for every part, and closes by the parts' closed forms as it did.
#[test]
fn a_square_end_keeps_its_bodies() {
    let area = |depth: f64| {
        let r = ROUND - depth;
        (LONG - depth) * (HIGH - depth) - LEFT_OUT * r * r
    };
    let body_is = over(0.0, CHAMFER, |t| area(CHAMFER - t)) + (2.0 * HALF - CHAMFER) * area(0.0);
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let body = Bar::leaning(0.0).chamfered(k);
        for wall in [1.03, 1.5, 2.0] {
            let want = body_is - inside(0.0, wall, 0.0);
            let what = format!("square end, wall {wall}");
            wrong.solid((&what, k), hollow(k, &body, wall), (want, 1e-6), Some(16));
        }
    }
    wrong.done();
}

/// Chamfered on both sides: the end leans towards one and away from the other, so the two chamfers
/// have limits of their own, and at 1.05 one still takes what it does alone.
#[test]
fn two_chamfers_close_each_for_itself() {
    let mut wrong = Wrong::default();
    let k = Kit(BOTH[0]);
    let body = chamfer_side(k, &Bar::leaning(2.0).chamfered(k), HALF);
    let is = body_volume(2.0) + body_volume(-2.0) - inside(2.0, 0.0, 0.0);
    for (wall, taken) in [(1.0, 0.024_999 + 0.003_748), (1.05, 0.007_839), (1.5, 0.0)] {
        let want = is - inside(2.0, wall, 0.0) + taken;
        let what = format!("both sides, wall {wall}");
        wrong.solid((&what, k), hollow(k, &body, wall), (want, 2.0 * NEAR), None);
    }
    wrong.done();
}

/// What is left of `b` over a slanting plane under its top corner at y = -12, and before x = 38, which
/// cuts the round.
fn corner_piece(k: Kit, b: &Brep) -> Brep {
    let over = [[-14.0, 11.0 / 6.0], [2.0, 67.0 / 6.0], [-14.0, 67.0 / 6.0]];
    let along = frame([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let over = k.prism(&along, polygon(&over), 39.0);
    k.join(b, &over, scx_boolean::BooleanOp::Intersect).unwrap()
}

/// The chamfer ends halfway over the round, on a plane that has four edges as a part of the chamfer
/// has, two of them on the same walls. It stands across the chamfer and stays.
#[test]
fn a_chamfer_ends_on_a_face_across_it() {
    let mut wrong = Wrong::default();
    let k = Kit(BOTH[0]);
    let bar = Bar::leaning(2.0);
    let (plain, body) = (
        corner_piece(k, &bar.rounded(k)),
        corner_piece(k, &bar.chamfered(k)),
    );
    let across = face_at(&body, [38.0, -10.0, 8.0]);
    assert_eq!(body.face(across).unwrap().uses().count(), 4);
    let opened = |b: &Brep, wall: f64| {
        let open = face_at(b, [0.0, -10.0, 8.0]);
        k.cx(|cx| {
            shell(b, &[open], mm(-wall), Join::Extend, cx)
                .map(|d| d.body)
                .map_err(|e| short(&e))
        })
    };
    for (wall, most) in [(1.05, 0.007_839), (1.5, 0.0)] {
        let cavity = volume(&plain) - volume(&opened(&plain, wall).unwrap());
        let is = volume(&body) - cavity;
        let what = format!("a piece of the bar, wall {wall}");
        wrong.solid(
            (&what, k),
            opened(&body, wall),
            (is + most / 2.0, most / 2.0 + 1e-6),
            None,
        );
    }
    wrong.done();
}

/// The same faces moved in as a body of their own, its bottom too, which cuts the upright's part short.
#[test]
fn the_whole_body_moves_in() {
    let mut wrong = Wrong::default();
    let k = Kit(BOTH[0]);
    let body = Bar::leaning(2.0).chamfered(k);
    for (wall, taken, faces) in [(1.05, 0.006_852, 9), (1.5, 0.0, 7), (2.0, 0.0, 7)] {
        let asks: Vec<_> = body.faces().map(|f| (f.id(), mm(-wall))).collect();
        let made = k.cx(|cx| {
            offset_faces(&body, &asks, Join::Extend, cx)
                .map(|d| d.body)
                .map_err(|e| short(&e))
        });
        let want = inside(2.0, wall, wall) - taken;
        let what = format!("moved in by {wall}");
        wrong.solid((&what, k), made, (want, NEAR), Some(faces));
    }
    wrong.done();
}

/// Each face of the cavity names the face it is the offset of, the chamfer's parts that are left too.
#[test]
fn the_cavity_names_the_faces_it_came_from() {
    let k = Kit(BOTH[0]);
    let body = Bar::leaning(2.0).chamfered(k);
    let bottom = face_at(&body, [10.0, 0.0, 0.0]);
    let s = slant(2.0);
    let plain: BTreeSet<FaceId> = [
        [10.0, 0.0, HIGH],
        [10.0, HALF, 5.0],
        [0.0, 0.0, 5.0],
        [10.0, -HALF, 5.0],
        [LONG, 0.0, 5.0],
        on_the_round(s),
    ]
    .map(|q| face_at(&body, q))
    .into();
    assert_eq!(plain.len(), 6);
    // the upright's part, still open at 1.05, and the one along the round beside it
    let half = CHAMFER / 2.0;
    let corner = LONG - 1.0;
    let upright = face_at(
        &body,
        [
            corner - half + half * 2.0 / (2.0 * HALF) / s,
            -HALF + half / s,
            3.0,
        ],
    );
    let round: Vec<FaceId> = body
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Procedural(_))
                && f.uses().any(|u| u.edge().fins().any(|g| g.face == upright))
        })
        .map(Face::id)
        .collect();
    assert_eq!(round.len(), 1);
    for (wall, left) in [(1.05, vec![upright, round[0]]), (1.5, vec![])] {
        let made = k.cx(|cx| shell(&body, &[bottom], mm(-wall), Join::Extend, cx).unwrap());
        let faces = &made.changes.faces;
        let mut from: Vec<FaceId> = (made.body.faces().map(Face::id))
            .filter(|&f| body.face(f).is_none())
            .map(
                |f| match faces.origins(f).map(scx_brep::Origins::as_slice) {
                    Some([Origin::Offset(Entity::Face(g))]) => *g,
                    o => panic!("wall {wall}: {f:?} came from {o:?}"),
                },
            )
            .collect();
        from.sort_unstable();
        let mut want: Vec<FaceId> = plain.iter().copied().chain(left).collect();
        want.sort_unstable();
        assert_eq!(from, want, "wall {wall}");
    }
}

/// A block 30 x 20 x 10 whose four sides lean in by `degrees` over its bottom, its uprights rounded.
fn drafted(k: Kit, degrees: f64) -> Brep {
    let block = k.block([-15.0, -10.0, 0.0], [30.0, 20.0, HIGH]);
    let sides = [
        [15.0, 0.0, 5.0],
        [-15.0, 0.0, 5.0],
        [0.0, 10.0, 5.0],
        [0.0, -10.0, 5.0],
    ]
    .map(|q| face_at(&block, q));
    let angle = scx_local::DraftAngle::FromPull(degrees.to_radians());
    let floor = Plane::new(world());
    let body = k.cx(|cx| {
        draft_faces(&block, &sides, &floor, UnitVec3::Z, angle, cx)
            .unwrap()
            .body
    });
    let edges: Vec<EdgeId> = body
        .edges()
        .filter(|e| (e.start().point().z - e.end().point().z).abs() > 1.0)
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 4);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(ROUND)),
        section: Section::Circle,
    };
    k.cx(|cx| blend(&body, &[ask], cx).unwrap().done.body)
}

/// Chamfers the whole rim of [`drafted`], over its four rounds, and hollows it to the walls `some_left`,
/// which close it in part or nowhere, and to the walls `none_left`, which leave nothing of it. The
/// cavity is the unchamfered block's less what the chamfer takes, which falls as the wall grows.
fn a_rim(degrees: f64, some_left: &[f64], none_left: &[f64]) {
    let mut wrong = Wrong::default();
    let k = Kit(BOTH[0]);
    let plain = drafted(k, degrees);
    let edges: Vec<EdgeId> = plain
        .edges()
        .filter(|e| {
            [e.start(), e.end()]
                .map(Vertex::point)
                .iter()
                .all(|p| p.z > HIGH - 1e-6)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 8);
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(CHAMFER))),
        section: Section::Chord,
    };
    let body = k.cx(|cx| blend(&plain, &[ask], cx).unwrap().done.body);
    let (sharp, less) = (volume(&plain), volume(&body));
    let cavity = |wall: f64| sharp - volume(&hollow(k, &plain, wall).unwrap());
    let mut last = f64::INFINITY;
    for &wall in some_left {
        let what = format!("sides at {degrees}, wall {wall}");
        let is = less - cavity(wall);
        let made = hollow(k, &body, wall);
        let Some(made) = wrong.solid((&what, k), made, (is, 0.05), None) else {
            continue;
        };
        // it takes something, and less the thicker the wall
        let taken = volume(&made) - is;
        if taken <= 0.0 || taken >= last {
            wrong.say(&what, k, format!("the chamfer takes {taken}, after {last}"));
        }
        last = taken;
    }
    for &wall in none_left {
        let what = format!("sides at {degrees}, wall {wall}");
        let made = hollow(k, &body, wall);
        wrong.solid((&what, k), made, (less - cavity(wall), 1e-8), None);
    }
    wrong.done();
}

#[test]
fn a_rim_closes_over_the_rounds_of_a_drafted_block() {
    a_rim(5.0, &[1.1, 1.14], &[1.5, 2.0]);
}

#[test]
fn a_rim_closes_over_the_rounds_of_a_block_that_widens() {
    a_rim(-5.0, &[0.9], &[0.96, 1.5]);
}
