// Written for solidcorex. Apache-2.0.
//! Shells and moved faces of the pin's repin-c48 range (9cfd7e8b9f), held to volumes worked out
//! here: a wall beside a folded top, moved and moved back; two holes grown into one beside a
//! rounded edge; a shell whose hole takes the corner of a pocket. This kernel built them before
//! the pin moved: tests alone.

#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::BooleanOp::{Intersect, Subtract, Union};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_make::block;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::repin_c34::{frame, holds, mm, on_edge, op, rod, slab, up};

/// Simpson's rule, `n` steps (even).
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    h / 3.0 * (f(a) + inner + f(b))
}

/// The flat face of `b` that looks along `n` and holds `at`.
fn flat(b: &Brep, n: Vec3, at: Point3) -> FaceId {
    b.faces()
        .find(|f| {
            let Surface::Plane(s) = f.surface() else {
                return false;
            };
            let s = s.frame();
            s.z().as_vec().dot(n).abs() > 1.0 - 1e-12 && (s.origin() - at).dot(n).abs() < 1e-9
        })
        .unwrap()
        .id()
}

/// All within 400 of `at` on the side `n` points to.
fn beyond(at: [f64; 3], n: [f64; 3]) -> Brep {
    let n = Vec3::new(n[0], n[1], n[2]);
    let n = n * (1.0 / n.dot(n).sqrt());
    let x = n.cross(Vec3::new(0.0, 1.0, 0.0));
    let x = x * (1.0 / x.dot(x).sqrt());
    let y = n.cross(x);
    let o = Vec3::new(at[0], at[1], at[2]) - x * 200.0 - y * 200.0;
    block(
        &frame([o.x, o.y, o.z], [n.x, n.y, n.z], [x.x, x.y, x.z]),
        [mm(400.0); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// A block 20 by 16 and 30 high whose top is two planes. They meet in a fold that starts at the
/// corner (20, 0) and runs inwards, so the fold ends on the moved wall when it goes in and beside
/// it when it goes out. Moved by as much the other way, the wall is where it was. Not held here:
/// the wall beside a valley moved in, which by the default stops at the end of the face beside it.
#[test]
fn a_wall_beside_a_folded_top_moves_and_moves_back() {
    let (long, wide, tall, along) = (20.0, 16.0, 30.0, 0.1);
    for (first, second, slant, moves) in [
        (0.4, -0.2, 0.5, &[2.0, 6.0][..]),
        (-0.3, 0.35, 0.4, &[2.0, 6.0, -2.0][..]),
    ] {
        let plane = |s: f64| beyond([long, 0.0, tall], [-along - s * slant, -s, 1.0]);
        // the higher of the two planes counts where they make a valley, the lower one at a ridge
        let way = if first > second { Intersect } else { Union };
        let above = op(&plane(first), &plane(second), way);
        let body = op(&slab([0.0; 3], [long, wide, 60.0]), &above, Subtract);
        // the height is tall + along * (x - long) + second * f, and (first - second) * f more
        // where f = slant * (x - long) + y is above 0; both parts are quadratic in x, in pieces
        let want = |to: f64| {
            let strip = |x: f64| {
                let w = slant * (x - long);
                let low = (-w).max(0.0);
                let over = ((wide + w) * (wide + w) - (low + w) * (low + w)) / 2.0;
                wide * (tall + along * (x - long) + second * (w + wide / 2.0))
                    + (first - second) * over
            };
            let bend = to.min(long);
            simpson(strip, 0.0, bend, 2) + simpson(strip, bend, to, 2)
        };
        let moved = |b: &Brep, at: f64, by: f64| {
            let wall = flat(b, Vec3::new(1.0, 0.0, 0.0), Point3::new(at, 0.0, 0.0));
            offset_faces(
                b,
                &[(wall, mm(by))],
                Join::Extend,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap()
            .body
        };
        holds("as drawn", &body, 7, want(long), 1e-7);
        for &by in moves {
            let what = format!("slopes {first} and {second}, by {by}");
            let there = moved(&body, long, by);
            holds(&what, &there, 7, want(long + by), 1e-7);
            let back = moved(&there, long + by, -by);
            holds(&format!("{what} and back"), &back, 7, want(long), 1e-7);
        }
    }
}

/// Two upright holes 10 apart in a plate with one rounded edge. Grown past each other they are
/// one opening, and the round stays as it was.
#[test]
fn two_holes_beside_a_rounded_edge_grow_into_one() {
    let doc = Document::default();
    let (bore, apart, round) = (4.0, 10.0, 2.0);
    let plate = slab([0.0; 3], [40.0, 30.0, 10.0]);
    let edge = plate
        .edges()
        .map(scx_brep::Edge::id)
        .find(|&e| on_edge(&plate, e, |p| p.y.abs() < 1e-9 && (p.z - 10.0).abs() < 1e-9))
        .unwrap();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(round)),
        section: Section::Circle,
    };
    let cx = &mut PlainCx::new();
    let mut body = blend_with(&plate, &[ask], &BlendOptions::default(), &mut cx.cx(&doc))
        .unwrap()
        .done
        .body;
    for x in [14.0, 14.0 + apart] {
        body = op(&body, &rod(&up([x, 15.0, -1.0]), bore, 20.0), Subtract);
    }
    let walls: Vec<FaceId> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - bore).abs() < 1e-9))
        .map(scx_brep::Face::id)
        .collect();
    for by in [1.5, 2.5, 3.5] {
        let asks: Vec<_> = walls.iter().map(|&w| (w, mm(-by))).collect();
        let made = offset_faces(&body, &asks, Join::Extend, &mut cx.cx(&doc))
            .unwrap()
            .body;
        let r = bore + by;
        let half = apart / 2.0;
        let both = 2.0 * (r * r * fmath::acos(half / r) - half * (r * r - half * half).sqrt());
        let left = 40.0 * 30.0 - (2.0 * PI * r * r - both);
        let want = left * 10.0 - (1.0 - PI / 4.0) * round * round * 40.0;
        holds(&format!("grown by {by}"), &made, 10, want, 1e-6);
    }
}

/// The area that boxes `[x0, x1, y0, y1]`, apart from each other, and a disc cover together.
fn covered(boxes: &[[f64; 4]], middle: [f64; 2], r: f64) -> f64 {
    let mut area = PI * r * r;
    for &[x0, x1, y0, y1] in boxes {
        let angle = |y: f64| fmath::asin(((y - middle[1]) / r).clamp(-1.0, 1.0));
        let shared = simpson(
            |t| {
                let half = r * fmath::cos(t);
                let (lo, hi) = ((middle[0] - half).max(x0), (middle[0] + half).min(x1));
                (hi - lo).max(0.0) * half
            },
            angle(y0),
            angle(y1),
            20_000,
        );
        area += (x1 - x0) * (y1 - y0) - shared;
    }
    area
}

/// A block with a square pocket cut through it and a round hole that takes one corner of the
/// pocket away. Shelled open at the top, the wall follows the pocket's sides and the hole's wall:
/// there is none round the corner that is gone.
#[test]
fn a_shell_has_no_wall_round_a_pocket_corner_that_a_hole_took() {
    let (long, wide, tall) = (40.0, 30.0, 8.0);
    let (x0, x1, y0, y1) = (12.0, 24.0, 11.0, 19.0);
    for (r, off, wall) in [(3.0, 2.0, 1.0), (3.0, 2.0, 1.8), (4.0, 2.7, 2.5)] {
        let middle = [x1 - off, y1 - off];
        let body = op(
            &op(
                &slab([0.0; 3], [long, wide, tall]),
                &slab([x0, y0, -1.0], [x1 - x0, y1 - y0, tall + 2.0]),
                Subtract,
            ),
            &rod(&up([middle[0], middle[1], -1.0]), r, tall + 2.0),
            Subtract,
        );
        let top = flat(&body, Vec3::new(0.0, 0.0, 1.0), Point3::new(0.0, 0.0, tall));
        let made = shell(
            &body,
            &[top],
            mm(-wall),
            Join::Extend,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let open = covered(&[[x0, x1, y0, y1]], middle, r);
        // the pocket with its walls, less the square past the corner that is gone
        let walled = covered(
            &[
                [x0 - wall, x1 + wall, y0 - wall, y1],
                [x0 - wall, x1, y1, y1 + wall],
            ],
            middle,
            r + wall,
        );
        let hollow = (long - 2.0 * wall) * (wide - 2.0 * wall) - walled;
        let want = (long * wide - open) * tall - hollow * (tall - wall);
        holds(&format!("hole {r}, wall {wall}"), &made, 22, want, 1e-4);
    }
}
