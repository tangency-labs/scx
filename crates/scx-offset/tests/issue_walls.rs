// Written for solidcorex. Apache-2.0.
//! Shells, offsets and deleted faces reported against another kernel, on shapes built here from
//! their sizes. Every volume is worked out by hand.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

#[path = "../../scx-make/tests/issue_kit/mod.rs"]
pub(crate) mod issue_kit;

use core::f64::consts::PI;

use issue_kit::{
    BOTH, Kit, Wrong, X, Y, Z, edge_at, face_at, frame, misses, mm, p, polygon, short, world,
};
use scx_blend::{BlendAsk, Size, blend};
use scx_brep::Brep;
use scx_brep::op::Proofs;
use scx_num::fmath::{acos, cos, hypot, sin};
use scx_num::frame::Sense;
use scx_offset::{Join, direct::delete_faces, offset_faces, shell};
use scx_planar::Segment;
use scx_surface::Surface;

/// `b` with the edges through `at` rounded by `r`.
fn round(k: Kit, b: &Brep, at: &[[f64; 3]], r: f64) -> Brep {
    let ask = BlendAsk {
        edges: at.iter().map(|&q| edge_at(b, q)).collect(),
        size: Size::Radius(mm(r)),
        section: scx_surface::blend::Section::Circle,
    };
    k.cx(|cx| blend(b, &[ask], cx).unwrap().done.body)
}

/// `b` hollowed to a wall of `wall` (outwards below 0), open at the face through `open`.
fn hollow(k: Kit, b: &Brep, open: [f64; 3], wall: f64) -> Result<Brep, String> {
    let f = face_at(b, open);
    k.cx(|cx| {
        shell(b, &[f], mm(-wall), Join::Extend, cx)
            .map(|d| d.body)
            .map_err(|e| short(&e))
    })
}

/// `b` with the face through `at` taken off and healed.
fn healed(k: Kit, b: &Brep, at: [f64; 3]) -> Result<Brep, String> {
    let f = face_at(b, at);
    k.cx(|cx| {
        delete_faces(b, &[f], cx)
            .map(|d| d.body)
            .map_err(|e| short(&e))
    })
}

/// `b` with the faces through `at` moved out by `d` together.
fn pushed(k: Kit, b: &Brep, at: &[[f64; 3]], d: f64) -> Result<Brep, String> {
    let f: Vec<_> = at.iter().map(|&q| (face_at(b, q), mm(d))).collect();
    k.cx(|cx| {
        offset_faces(b, &f, Join::Extend, cx)
            .map(|d| d.body)
            .map_err(|e| short(&e))
    })
}

/// The part two discs of radii `a` and `b` have in common, their centres `d` apart.
fn lens(a: f64, b: f64, d: f64) -> f64 {
    let x = (d * d + a * a - b * b) / (2.0 * d);
    let part = |r: f64, x: f64| r * r * acos(x / r) - x * (r * r - x * x).sqrt();
    part(a, x) + part(b, d - x)
}

/// What rounds of radius `r` along two edges that meet at a corner of a box take, the edges
/// `long` in all: under the corner the larger of the two drops counts, not both.
fn two_rounds_take(r: f64, long: f64) -> f64 {
    // at u and v from the two sides the smaller drop is the one at m, the larger of u and v:
    // 2 times the integral of (r - sqrt(r^2 - (r - m)^2)) m for m from 0 to r
    (1.0 - 0.25 * PI) * r * r * long - (5.0 / 3.0 - 0.5 * PI) * r * r * r
}

/// A box with two neighbouring top edges rounded, its bottom open, hollowed outwards (#30): the
/// outer body is the larger box with the rounds 2 larger. And inwards, where the rounds are 2
/// smaller.
#[test]
fn a_box_with_two_rounds_is_shelled_to_either_side() {
    let body = |l: f64, w: f64, h: f64, r: f64| l * w * h - two_rounds_take(r, l + w);
    let start = body(80.0, 50.0, 30.0, 6.0);
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let b = round(
            k,
            &k.block([0.0; 3], [80.0, 50.0, 30.0]),
            &[[40.0, 0.0, 30.0], [0.0, 25.0, 30.0]],
            6.0,
        );
        wrong.solid(("start", k), Ok(b.clone()), (start, 1e-6), None);
        let open = [40.0, 25.0, 0.0];
        let out = body(84.0, 54.0, 32.0, 8.0) - start;
        wrong.solid(
            ("outwards", k),
            hollow(k, &b, open, -2.0),
            (out, 1e-5),
            None,
        );
        let within = start - body(76.0, 46.0, 28.0, 4.0);
        wrong.solid(
            ("inwards", k),
            hollow(k, &b, open, 2.0),
            (within, 1e-5),
            None,
        );
    }
    wrong.done();
}

/// A crescent's hollow wall taken off: the other wall closes to the whole cylinder (#44).
#[test]
fn a_crescent_without_its_hollow_wall_heals_to_the_cylinder() {
    let y = 29f64.sqrt();
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let b = k.prism(
            &world(),
            vec![
                Segment::arc(p(-14.0, 0.0), p(0.0, y), p(0.0, -y), Sense::Forward),
                Segment::arc(p(14.0, 0.0), p(0.0, -y), p(0.0, y), Sense::Reversed),
            ],
            10.0,
        );
        let r = healed(k, &b, [-1.0, 0.0, 5.0]);
        wrong.solid(("healed", k), r, (2250.0 * PI, 1e-7), Some(3));
    }
    wrong.done();
}

/// Four walls in a tangent chain, a line, two arcs that turn against each other and a line,
/// moved together (#45): the prism of the parallel outline.
#[test]
fn a_tangent_chain_of_walls_moves_out_and_in_together() {
    let (h, d) = (10.0, 60.0 - 15.0 * 3f64.sqrt() - 5.0 * 3f64.sqrt());
    let c = 60.0 - 15.0 * 3f64.sqrt();
    let f = Sense::Forward;
    let ln = |a: [f64; 2], b: [f64; 2]| Segment::line(p(a[0], a[1]), p(b[0], b[1]));
    // counter-clockwise from the origin
    let outline = vec![
        ln([0.0, 0.0], [50.0, 0.0]),
        ln([50.0, 0.0], [50.0, d]),
        Segment::arc(p(40.0, d), p(50.0, d), p(35.0, c), f),
        Segment::arc(p(20.0, 60.0), p(35.0, c), p(20.0, 30.0), Sense::Reversed),
        ln([20.0, 30.0], [0.0, 30.0]),
        ln([0.0, 30.0], [0.0, 0.0]),
    ];
    let long = 20.0 + 5.0 * PI + 20.0 * PI / 3.0 + d;
    let on = |x: f64, y: f64, r: f64, a: f64| {
        let a = a.to_radians();
        [x + r * cos(a), y + r * sin(a), 5.0]
    };
    let walls = [
        [10.0, 30.0, 5.0],
        on(20.0, 60.0, 30.0, -75.0),
        on(40.0, d, 10.0, 45.0),
        [50.0, 10.0, 5.0],
    ];
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let b = k.prism(&world(), outline.clone(), h);
        let start = issue_kit::volume(&b);
        if misses(start, 15762.80, 0.005) {
            wrong.say("start", k, start);
        }
        for d in [2.0, -2.0] {
            let want = start + h * (d * long + d * d * PI / 4.0);
            let what = format!("by {d}");
            wrong.solid((&what, k), pushed(k, &b, &walls, d), (want, 1e-6), None);
        }
    }
    wrong.done();
}

/// A hole across the line where a round runs into the flat face, taken off (#55), and one on
/// either side of that line.
#[test]
fn a_hole_across_a_rounds_tangent_line_heals() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let b = round(
            k,
            &k.block([0.0; 3], [40.0, 30.0, 10.0]),
            &[[0.0, 15.0, 10.0]],
            8.0,
        );
        for x in [4.0, 8.0, 20.0] {
            let bored = k.cut(&b, &k.rod(&frame([x, 15.0, -5.0], Z, X), 3.0, 30.0));
            let want = 12000.0 - (1.0 - 0.25 * PI) * 64.0 * 30.0;
            let r = healed(k, &bored, [x + 3.0, 15.0, 3.0]);
            let what = format!("hole at {x}");
            wrong.solid((&what, k), r, (want, 1e-7), Some(7));
        }
    }
    wrong.done();
}

/// A plate with a blind hole and a through hole that overlap, shelled: the walls round them
/// divide the hollow into pockets, and every one is cut (#58).
#[test]
fn a_shell_cuts_every_pocket_two_overlapping_holes_leave() {
    let apart = 298f64.sqrt();
    let holes = |a: f64, b: f64| PI * (a * a + b * b) - lens(a, b, apart);
    // the blind hole is 15 deep, the through one 20
    let start = 60.0 * 32.0 * 20.0 - 15.0 * holes(8.0, 10.0) - 5.0 * PI * 100.0;
    let want = start - 16.0 * (52.0 * 24.0 - holes_within(apart));
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let mut b = k.block([-30.0, -16.0, 0.0], [60.0, 32.0, 20.0]);
        b = k.cut(&b, &k.rod(&frame([-12.0, -3.0, 5.0], Z, X), 8.0, 30.0));
        b = k.cut(&b, &k.rod(&frame([5.0, 0.0, -5.0], Z, X), 10.0, 40.0));
        let r = hollow(k, &b, [-28.0, 14.0, 20.0], 4.0);
        wrong.solid(("shell", k), r, (want, 1e-4), None);
    }
    wrong.done();
}

/// The part of the 52 by 24 hollow the holes' walls take: the discs of 12 about (-12, -3) and of
/// 14 about (5, 0) less what of them lies past y = 12 and y = -12.
fn holes_within(apart: f64) -> f64 {
    let past = |r: f64, y: f64| r * r * acos(y / r) - y * (r * r - y * y).sqrt();
    let union = PI * (144.0 + 196.0) - lens(12.0, 14.0, apart);
    union - 2.0 * past(14.0, 12.0) - past(12.0, 9.0)
}

/// A frustum with a round notch that opens through its top, shelled: past a wall of about
/// 0.5734 the notch's own wall reaches out through the cone's (#72). The volumes are the
/// issue's, integrated over the height.
#[test]
fn a_notch_whose_wall_leaves_the_cone_is_shelled() {
    let mut wrong = Wrong::default();
    let k = Kit(Proofs::Sample);
    let f = k.turned(
        &frame([0.0; 3], [0.0, -1.0, 0.0], X),
        polygon(&[[0.0, 0.0], [25.0, 0.0], [10.0, 50.0], [0.0, 50.0]]),
    );
    let b = k.cut(&f, &k.rod(&frame([0.0, 10.0, 40.0], Z, X), 2.0, 20.0));
    wrong.solid(("start", k), Ok(b.clone()), (50944.025749, 1e-5), None);
    for (wall, want) in [(0.574, 4351.919818), (1.0, 7427.360872)] {
        let what = format!("wall {wall}");
        let r = hollow(k, &b, [0.0, -3.0, 50.0], wall);
        wrong.solid((&what, k), r, (want, 1e-5), None);
    }
    wrong.done();
}

/// A stud thinner than the wall, in a pocket of the side: its offset vanishes and the hollow is
/// the one without the stud (#84).
#[test]
fn a_stud_thinner_than_the_wall_leaves_the_hollow_as_it_is() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let b = k.cut(
            &k.block([0.0; 3], [40.0, 30.0, 20.0]),
            &k.block([10.0, 28.0, 4.0], [20.0, 5.0, 12.0]),
        );
        let stud = k.rod(&frame([20.0, 27.0, 10.0], Y, X), 1.0, 3.0);
        for (what, b, stud) in [("bare", b.clone(), 0.0), ("stud", k.union(&b, &stud), 2.0)] {
            let r = hollow(k, &b, [20.0, 15.0, 0.0], 1.5);
            wrong.solid((what, k), r, (5728.5 + stud * PI, 1e-6), None);
        }
    }
    wrong.done();
}

/// A rod bent square at a mitred corner, shelled with its start open (#85): a tube along both
/// legs and a cap of 1.
#[test]
fn a_rod_bent_square_is_shelled_past_its_mitre() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let side = frame([-20.0, 0.0, 0.0], X, Y);
        // the legs are cut on the plane y + z = 50
        let past = k.prism(
            &side,
            polygon(&[[-20.0, 70.0], [20.0, 30.0], [20.0, 90.0], [-20.0, 90.0]]),
            40.0,
        );
        let before = k.prism(
            &side,
            polygon(&[[-30.0, 80.0], [-30.0, 20.0], [30.0, 20.0]]),
            40.0,
        );
        let up = k.cut(&k.rod(&world(), 5.0, 70.0), &past);
        let along = k.cut(&k.rod(&frame([0.0, -20.0, 50.0], Y, X), 5.0, 70.0), &before);
        let b = k.union(&up, &along);
        wrong.solid(("rod", k), Ok(b.clone()), (2500.0 * PI, 1e-6), None);
        for wall in [0.5, 1.0, 2.0] {
            let r = 5.0 - wall;
            let want = PI * ((25.0 - r * r) * 100.0 + r * r * wall);
            let what = format!("wall {wall}");
            wrong.solid(
                (&what, k),
                hollow(k, &b, [0.0; 3], wall),
                (want, 1e-6),
                None,
            );
        }
    }
    wrong.done();
}

/// A drum's hollow waist, a part of a ring torus, moved out and in (#104): the solid turned
/// from the same profile with the arc's radius changed. The volumes are integrals over the
/// height. The wall stays on a torus of the same axis, middle and major radius; moved by 2 its
/// tube is 276, and the solid is larger: the wall faces the axis from outside the material.
#[test]
fn a_waist_on_a_torus_moves_out_and_in() {
    let (cx0, cy) = (328.6406162234571, -25.637499072667165);
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let b = k.turned(
            &world(),
            vec![
                Segment::line(p(0.0, 132.5), p(0.0, -132.5)),
                Segment::line(p(0.0, -132.5), p(72.0, -132.5)),
                Segment::arc(
                    p(cx0, cy),
                    p(72.0, -132.5),
                    p(100.0, 132.5),
                    Sense::Reversed,
                ),
                Segment::line(p(100.0, 132.5), p(0.0, 132.5)),
            ],
        );
        wrong.solid(("start", k), Ok(b.clone()), (3427941.8644, 1e-3), None);
        for (d, want) in [
            (2.0, 3653646.8107),
            (12.0, 4896392.3894),
            (-2.0, 3209792.3677),
        ] {
            let r = pushed(k, &b, &[[278.0 - cx0, cy, 0.0]], d);
            let what = format!("by {d}");
            let Some(o) = wrong.solid((&what, k), r, (want, 1e-3), None) else {
                continue;
            };
            let tube = 278.0 - d;
            let wall = face_at(&o, [tube - cx0, cy, 0.0]);
            let Surface::Torus(t) = o.face(wall).unwrap().surface() else {
                wrong.say(&what, k, "the wall is no torus");
                continue;
            };
            let (o, z) = (t.frame().origin(), t.frame().z().as_vec());
            if misses(t.minor().mm(), tube, 1e-9)
                || misses(t.major().mm(), cx0, 1e-9)
                || misses(hypot(o.x, o.z), 0.0, 1e-9)
                || misses(o.y, cy, 1e-9)
                || misses(z.y.abs(), 1.0, 1e-12)
            {
                wrong.say(&what, k, format!("{t:?}"));
            }
        }
    }
    wrong.done();
}
