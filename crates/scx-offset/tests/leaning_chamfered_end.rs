// Written for solidcorex. Apache-2.0.
//! A bar whose leaning end is rounded along its top, one side's edges then chamfered over the end of
//! the round, hollowed from below (#2996).
//!
//! At the corner where the top, the round and the chamfer's two parts meet, both pairs run into each
//! other smoothly. Moved in, the two smooth edges miss each other by a few hundredths of the wall, so
//! the corner comes apart into two, each within the tolerance of the face it is not on.
//!
//! The bar's outline is `(0, -12), (40 - l/2, -12), (40 + l/2, 12), (0, 12)` for a lean `l`, 10 high.

#![allow(clippy::unwrap_used)]

use core::f64::consts::{PI, SQRT_2};

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::hypot;
use scx_offset::{Join, shell};
use scx_surface::blend::Section;

use crate::issue_walls::issue_kit::{
    BOTH, Kit, Wrong, edge_at, face_at, mm, polygon, short, volume, world,
};

pub(crate) const HIGH: f64 = 10.0;
/// The bar's half width, and its length halfway across.
pub(crate) const HALF: f64 = 12.0;
pub(crate) const LONG: f64 = 40.0;
pub(crate) const ROUND: f64 = 3.0;
pub(crate) const CHAMFER: f64 = 0.6;
/// What a round of radius 1 leaves out of its corner.
pub(crate) const LEFT_OUT: f64 = 1.0 - PI / 4.0;

/// Which bar: its lean, whether it is the mirror image (chamfered at y = 12, the end leaning as far
/// away from it), and the corner its outline starts at.
#[derive(Clone, Copy)]
pub(crate) struct Bar {
    pub(crate) lean: f64,
    pub(crate) mirrored: bool,
    pub(crate) start: usize,
}

impl Bar {
    pub(crate) const fn leaning(lean: f64) -> Self {
        Self {
            lean,
            mirrored: false,
            start: 0,
        }
    }

    pub(crate) const fn mirror(lean: f64) -> Self {
        Self {
            lean,
            mirrored: true,
            start: 0,
        }
    }

    /// The bar, its end's top edge rounded.
    pub(crate) fn rounded(self, k: Kit) -> Brep {
        let (near, far) = (LONG - self.lean / 2.0, LONG + self.lean / 2.0);
        let mut outline = vec![[0.0, -HALF], [near, -HALF], [far, HALF], [0.0, HALF]];
        if self.mirrored {
            outline = outline.iter().rev().map(|&[x, y]| [x, -y]).collect();
        }
        outline.rotate_left(self.start);
        let bar = k.prism(&world(), polygon(&outline), HIGH);
        let ask = BlendAsk {
            edges: vec![edge_at(&bar, [LONG, 0.0, HIGH])],
            size: Size::Radius(mm(ROUND)),
            section: Section::Circle,
        };
        k.cx(|cx| blend(&bar, &[ask], cx).unwrap().done.body)
    }

    /// And the edges of one side chamfered: along the top, over the round's end and down the upright.
    pub(crate) fn chamfered(self, k: Kit) -> Brep {
        chamfer_side(
            k,
            &self.rounded(k),
            if self.mirrored { HALF } else { -HALF },
        )
    }
}

/// `bar` with the edges of its side at `y` chamfered, but the bottom's and the square end's.
pub(crate) fn chamfer_side(k: Kit, bar: &Brep, y: f64) -> Brep {
    let side = face_at(bar, [10.0, y, 5.0]);
    let edges: Vec<EdgeId> = bar
        .edges()
        .filter(|e| {
            let ends = [e.start(), e.end()].map(scx_brep::Vertex::point);
            e.fins().any(|f| f.face == side)
                && ends.iter().any(|p| p.z > 1e-6)
                && ends.iter().any(|p| p.x > 1e-6)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 3);
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(CHAMFER))),
        section: Section::Chord,
    };
    k.cx(|cx| blend(bar, &[ask], cx).unwrap().done.body)
}

/// `b` hollowed to a wall of `wall`, open at its bottom.
pub(crate) fn hollow(k: Kit, b: &Brep, wall: f64) -> Result<Brep, String> {
    let bottom = face_at(b, [10.0, 0.0, 0.0]);
    k.cx(|cx| {
        shell(b, &[bottom], mm(-wall), Join::Extend, cx)
            .map(|d| d.body)
            .map_err(|e| short(&e))
    })
}

/// How far the farthest of the cavity's edges, at least `edges` of them, at both ends and in between,
/// stands from `wall` inside the faces of `b` but its bottom.
pub(crate) fn off_the_wall(b: &Brep, shell: &Brep, wall: f64, edges: usize) -> f64 {
    let bottom = face_at(b, [10.0, 0.0, 0.0]);
    let faces: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| f != bottom)
        .collect();
    let inside = |p| {
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let near = scx_bodyq::closest_to_point(b, &faces, &[], p, budget, &stop);
        near.unwrap().unwrap().distance.mm()
    };
    let mut worst: f64 = 0.0;
    let mut seen = 0;
    for e in shell.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let at = |s: f64| curve.point(interval.min() + s * (interval.max() - interval.min()));
        if inside(at(0.5)) < wall / 2.0 {
            continue;
        }
        seen += 1;
        for s in [0.0, 0.1, 0.35, 0.5, 0.8, 1.0] {
            worst = worst.max((inside(at(s)) - wall).abs());
        }
    }
    assert!(seen >= edges, "{seen} edges");
    worst
}

/// The rows of the issue: a lean, a wall and the shell's volume; and the same with the end leaning the
/// other way. The volumes are the body's less the cavity's, each an integral over y of the
/// section's area worked out from the sizes alone, outside the kernel (Gauss' rule on every smooth
/// piece): the planes and the round's cylinder moved in by the wall, and the chamfer's part along the
/// round moved in along the normals of the lines between its feet, each foot 0.6 straight from the
/// edge's point in the plane square to the edge there.
const ROWS: [(f64, f64, f64); 8] = [
    (2.0, 0.2, 431.797_115_3),
    (1.0, 0.2, 431.635_234_0),
    (2.0, 0.5, 1_057.057_349_6),
    (1.0, 0.5, 1_056.702_924_2),
    (2.0, 1.0, 2_040.618_426_7),
    (1.0, 1.0, 2_040.069_067_5),
    (-2.0, 0.2, 431.560_850_6),
    (-2.0, 0.5, 1_056.625_016_4),
];

/// Makes the rows of wall `wall` for each of `bars`, a bar for each lean.
fn rows(wall: f64, bars: &[fn(f64) -> Bar]) {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for &(lean, _, want) in ROWS.iter().filter(|r| (r.1 - wall).abs() < 1e-9) {
            for bar in bars.iter().map(|bar| bar(lean)) {
                let what = format!(
                    "lean {lean}, wall {wall}, mirrored {}, from corner {}",
                    bar.mirrored, bar.start
                );
                let body = bar.chamfered(k);
                let made = hollow(k, &body, wall);
                // each of the body's but its bottom twice, and the rim; leaning back, the chamfer has
                // a part more
                let faces = if lean < 0.0 { 21 } else { 19 };
                let Some(made) = wrong.solid((&what, k), made, (want, 2e-5), Some(faces)) else {
                    continue;
                };
                // the cavity's faces are the body's but the bottom: nine, with the corner come apart
                let off = off_the_wall(&body, &made, wall, 21);
                if off > 2e-5 {
                    wrong.say(&what, k, format!("the wall is off by {off:e}"));
                }
            }
        }
    }
    wrong.done();
}

#[test]
fn a_wall_of_a_fifth_builds() {
    rows(0.2, &[Bar::leaning, Bar::mirror]);
}

#[test]
fn a_wall_of_a_half_builds() {
    rows(0.5, &[Bar::leaning, Bar::mirror]);
}

#[test]
fn a_wall_of_one_builds() {
    rows(1.0, &[Bar::leaning]);
}

/// The mirror image runs the chamfer the other way along the round.
#[test]
fn a_wall_of_one_builds_in_the_mirror_image() {
    rows(1.0, &[Bar::mirror]);
}

/// Wherever the outline starts.
#[test]
fn the_outline_may_start_at_any_corner() {
    rows(
        0.2,
        &[
            |lean| Bar {
                start: 1,
                ..Bar::leaning(lean)
            },
            |lean| Bar {
                start: 2,
                ..Bar::mirror(lean)
            },
            |lean| Bar {
                start: 3,
                ..Bar::leaning(lean)
            },
        ],
    );
}

/// From a wall a hundredth thick to a lean of nearly nothing: the two corners stand from 4e-4 to 0.17
/// apart, and as near as the tolerance where they are one.
#[test]
fn the_corner_comes_apart_by_little_or_much() {
    let mut wrong = Wrong::default();
    let k = Kit(BOTH[0]);
    for (lean, walls) in [
        (4.0, [0.01, 0.2, 1.0]),
        (2.0, [0.01, 0.05, 0.4]),
        (0.3, [0.01, 0.2, 0.8]),
        (0.05, [0.01, 0.05, 0.2]),
        (-0.05, [0.05, 0.2, 1.0]),
        (-0.3, [0.01, 0.2, 1.0]),
        (-4.0, [0.01, 0.05, 0.2]),
    ] {
        let body = Bar::leaning(lean).chamfered(k);
        for wall in walls {
            let what = format!("lean {lean}, wall {wall}");
            let made = match hollow(k, &body, wall) {
                Ok(made) => made,
                Err(e) => {
                    wrong.say(&what, k, e);
                    continue;
                }
            };
            if let Some(e) = k.unsound(&made, scx_check::Class::Solid) {
                wrong.say(&what, k, e);
            }
            let off = off_the_wall(&body, &made, wall, 21);
            if off > 2e-5 {
                wrong.say(&what, k, format!("the wall is off by {off:e}"));
            }
        }
    }
    wrong.done();
}

/// `f` over `[lo, hi]`, exactly for a cubic.
pub(crate) fn over(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    (hi - lo) / 6.0 * (f(lo) + 4.0 * f(f64::midpoint(lo, hi)) + f(hi))
}

/// The end square to the side, by hand: in the section at `y` the chamfer takes the top, the end and
/// the round in by the same depth, so what is left is a rectangle less the corner of a round.
#[test]
fn a_square_end_builds_as_it_did() {
    let mut wrong = Wrong::default();
    let within = |wall: f64| {
        let area = |depth: f64| {
            let r = ROUND - depth;
            (LONG - depth - wall) * (HIGH - depth) - LEFT_OUT * r * r
        };
        // the chamfer's depth at `t` from the side, to where it meets the wall's
        let last = CHAMFER + wall * (SQRT_2 - 1.0);
        over(wall, last, |t| area(CHAMFER + wall * SQRT_2 - t))
            + (2.0 * HALF - wall - last) * area(wall)
    };
    for k in BOTH.map(Kit) {
        let body = Bar::leaning(0.0).chamfered(k);
        for wall in [0.2, 1.0] {
            let want = within(0.0) - within(wall);
            let what = format!("square end, wall {wall}");
            let made = hollow(k, &body, wall);
            wrong.solid((&what, k), made, (want, 1e-6), Some(19));
        }
    }
    wrong.done();
}

/// Without the chamfer, by hand: every section along the bar's side is a rectangle less the corner of an
/// ellipse, the round cut askew.
#[test]
fn a_leaning_end_without_the_chamfer_builds_as_it_did() {
    let mut wrong = Wrong::default();
    for lean in [2.0, 1.0] {
        // along x, the wall of the end is this many times as thick
        let askew = hypot(lean, 2.0 * HALF) / (2.0 * HALF);
        let within = |wall: f64| {
            let r = ROUND - wall;
            let area = (LONG - wall - wall * askew) * (HIGH - wall) - LEFT_OUT * r * r * askew;
            2.0 * (HALF - wall) * area
        };
        // the walls at the sides cut the cavity's sections the same way, and its middle is the bar's
        for k in BOTH.map(Kit) {
            let body = Bar::leaning(lean).rounded(k);
            let start = 2.0 * HALF * (LONG * HIGH - LEFT_OUT * ROUND * ROUND * askew);
            assert!((volume(&body) - start).abs() < 1e-6);
            let what = format!("lean {lean}, no chamfer");
            let made = hollow(k, &body, 0.2);
            wrong.solid((&what, k), made, (start - within(0.2), 1e-6), None);
        }
    }
    wrong.done();
}
