// Written for solidcorex. Apache-2.0.
//! A pocket's floor edge blended between end walls that bend below the blend's top (row `PF12871`): the blend
//! ends on each wall's lower part and, past the bend, on its upper part. Ended on the lower part's plane
//! carried on it stands off the wall, or runs into it, and the body still passes its check.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::{
    arc, block, cut, edge_at, extrude_in, frame, line, mm, p3, polygon, sound, vol, with_cx,
};

/// Half the pocket's width at its floor, and its depth.
const HALF: f64 = 8.0;
const DEEP: f64 = 9.0;

/// A wall that leans out at the first angle for `short`, measured along the wall itself, not up, then at the second.
#[derive(Clone, Copy)]
struct Wall {
    angles: [f64; 2],
    short: f64,
}

impl Wall {
    const UPRIGHT: Self = Self {
        angles: [90.0; 2],
        short: 1.5,
    };

    fn per_height(self) -> [f64; 2] {
        self.angles.map(|a| {
            let (s, c) = fmath::sin_cos(a.to_radians());
            c / s
        })
    }

    /// Where it bends: out from its foot, and up.
    fn bend(self) -> [f64; 2] {
        let (s, c) = fmath::sin_cos(self.angles[0].to_radians());
        [self.short * c, self.short * s]
    }

    /// How far out it stands at the height `z`.
    fn out(self, z: f64) -> f64 {
        let ([x, up], [low, high]) = (self.bend(), self.per_height());
        if z < up { z * low } else { x + (z - up) * high }
    }

    /// The channel between two such walls, seen along it.
    fn channel(self) -> Vec<[f64; 2]> {
        let mut heights = vec![0.0, DEEP];
        if (self.angles[0] - self.angles[1]).abs() > 0.0 {
            heights.insert(1, self.bend()[1]);
        }
        let right: Vec<_> = heights.iter().map(|&z| [HALF + self.out(z), z]).collect();
        let left = right.iter().rev().map(|&[x, z]| [-x, z]);
        right.iter().copied().chain(left).collect()
    }
}

/// The block 80 x 80 with the pocket between two walls `side` across x and two walls `end` across y.
fn pocket(side: Wall, end: Wall) -> Brep {
    let run = |z, x, wall: Wall| {
        let on = frame([0.0; 3], z, x);
        extrude_in(&on, polygon(&wall.channel()), Vec::new(), -40.0, 40.0)
    };
    let along_y = run([0.0, -1.0, 0.0], [1.0, 0.0, 0.0], side);
    let along_x = run([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], end);
    let both = with_cx(|cx| {
        boolean(&along_y, &along_x, BooleanOp::Intersect, cx)
            .unwrap()
            .body
    });
    cut(
        &block([-40.0, -40.0, -5.0], [80.0, 80.0, DEEP + 5.0]),
        &both,
    )
}

/// The size of the blend, a chamfer's or a round's.
#[derive(Debug, Clone, Copy)]
enum Blend {
    Flat(f64),
    Round(f64),
}

/// Simpson's rule in `n` steps.
pub(crate) fn simpson(f: &dyn Fn(f64) -> f64, [a, b]: [f64; 2], n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    (0..n)
        .map(|i| {
            let l = a + h * f64::from(i);
            h / 6.0 * (f(l) + 4.0 * f(l + 0.5 * h) + f(l + h))
        })
        .sum()
}

/// What the blend of one floor edge along y adds: at each height the way from its face to the side wall,
/// times the pocket's length there. A quadratic between the heights where a wall bends for a flat; a round,
/// asked only between square faces, is summed over its angle by Simpson's rule.
fn adds(side: Wall, end: Wall, blend: Blend) -> f64 {
    let long = |z: f64| 2.0 * (HALF + end.out(z));
    match blend {
        Blend::Flat(size) => {
            let (s, c) = fmath::sin_cos(side.angles[0].to_radians());
            let top = size * s;
            let at = |z: f64| (side.out(z) + size - (size * c + size) * z / top) * long(z);
            let bend = end.bend()[1].min(top);
            simpson(&at, [0.0, bend], 1) + simpson(&at, [bend, top], 1)
        }
        Blend::Round(r) => {
            // at the angle `t` from the foot on the floor: `r (1 - cos t)` up, `r (1 - sin t)` off the wall
            let at = |t: f64| {
                let (s, c) = fmath::sin_cos(t);
                r * (1.0 - s) * long(r * (1.0 - c)) * r * s
            };
            let bend = fmath::acos((1.0 - end.bend()[1] / r).max(0.0));
            simpson(&at, [0.0, bend], 400) + simpson(&at, [bend, core::f64::consts::FRAC_PI_2], 400)
        }
    }
}

fn blended(body: &Brep, on: [f64; 3], by: Blend, proofs: Proofs) -> Result<Brep, InsertError> {
    let (size, section) = match by {
        Blend::Flat(d) => (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord),
        Blend::Round(r) => (Size::Radius(mm(r)), Section::Circle),
    };
    let ask = BlendAsk {
        edges: vec![edge_at(body, on)],
        size,
        section,
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, &[ask], &mut cx).map(|b| b.done.body)
}

/// The end walls bend above the blend's top, where it is built, or below it: right, or refused. `builds` says
/// for each pair of end angles whether a refusal is a failure.
#[test]
fn a_blend_past_the_bend_of_its_end_walls_is_right_or_refused() {
    let leaning = Wall {
        angles: [80.0, 72.0],
        short: 1.5,
    };
    let upright = Wall::UPRIGHT;
    for (what, side, short, by, builds) in [
        ("above it", upright, 3.0, Blend::Flat(2.5), [true; 3]),
        ("above it", upright, 3.0, Blend::Round(2.5), [true; 3]),
        ("below its top", upright, 1.5, Blend::Flat(2.5), [false; 3]),
        ("below its top", upright, 1.5, Blend::Round(2.5), [false; 3]),
        (
            "far below its top",
            upright,
            1.0,
            Blend::Flat(4.0),
            [false; 3],
        ),
        (
            "far below its top",
            upright,
            1.0,
            Blend::Round(4.0),
            [false; 3],
        ),
        (
            "beside a side that bends higher",
            leaning,
            1.0,
            Blend::Flat(1.4),
            [true, false, true],
        ),
    ] {
        for (angles, builds) in [[80.0, 72.0], [90.0, 60.0], [80.0, 90.0]]
            .into_iter()
            .zip(builds)
        {
            let end = Wall { angles, short };
            let part = pocket(side, end);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let case = format!("{by:?}, bend {what}, {angles:?}, {proofs:?}");
                match blended(&part, [HALF, 0.0, 0.0], by, proofs) {
                    Ok(made) => {
                        let (got, want) = (vol(&made) - vol(&part), adds(side, end, by));
                        assert!((got - want).abs() < 1e-6, "{case}: {got} for {want}");
                        sound(&case, &made);
                    }
                    Err(e) => assert!(!builds, "{case}: {e:?}"),
                }
            }
        }
    }
}

/// The profile's wall upright to `joint`, then an arc of the radius `r` out to the pocket's top. It leaves the
/// wall `off` from its own direction, in radians: 0 is tangent.
#[derive(Clone, Copy)]
struct Curved {
    joint: f64,
    r: f64,
    off: f64,
}

impl Curved {
    /// The arc's centre, out from the pocket's middle and up.
    fn centre(self) -> [f64; 2] {
        let (s, c) = fmath::sin_cos(self.off);
        [HALF + self.r * c, self.joint - self.r * s]
    }

    fn out(self, z: f64) -> f64 {
        let [x, up] = self.centre();
        if z <= self.joint {
            HALF
        } else {
            x - (self.r * self.r - (z - up) * (z - up)).sqrt()
        }
    }

    /// The pocket's outline at both ends, seen along the picked edge's side.
    fn channel(self) -> Vec<Segment> {
        let ([x, up], top) = (self.centre(), self.out(DEEP));
        let turn = fmath::asin((DEEP - up) / self.r) - self.off;
        let pi = core::f64::consts::PI;
        vec![
            line([-HALF, 0.0], [HALF, 0.0]),
            line([HALF, 0.0], [HALF, self.joint]),
            arc([x, up], self.r, pi - self.off, -turn),
            line([top, DEEP], [-top, DEEP]),
            arc([-x, up], self.r, self.off + turn, -turn),
            line([-HALF, self.joint], [-HALF, 0.0]),
        ]
    }
}

/// The block 80 x 80 with a pocket upright beside the picked edge, whose end walls stand on the outline
/// `ends`, all turned by `degrees` about z; and a point on the picked edge.
fn turned_pocket(ends: Vec<Segment>, degrees: f64) -> (Brep, [f64; 3]) {
    let (s, c) = fmath::sin_cos(degrees.to_radians());
    let run = |z: [f64; 3], x: [f64; 3], outline| {
        let on = |[x, y, z]: [f64; 3]| [x * c - y * s, x * s + y * c, z];
        let to = frame([0.0; 3], on(z), on(x));
        extrude_in(&to, outline, Vec::new(), -40.0, 40.0)
    };
    let sides = polygon(&Wall::UPRIGHT.channel());
    let along_y = run([0.0, -1.0, 0.0], [1.0, 0.0, 0.0], sides);
    let along_x = run([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], ends);
    let both = with_cx(|cx| {
        boolean(&along_y, &along_x, BooleanOp::Intersect, cx)
            .unwrap()
            .body
    });
    let stock = block([-40.0, -40.0, -5.0], [80.0, 80.0, DEEP + 5.0]);
    (cut(&stock, &both), [HALF * c, HALF * s, 0.0])
}

/// What a blend beside an upright wall adds: its section at each height, `long` there. `joint` is where
/// `long` bends.
fn beside_upright(by: Blend, joint: f64, long: impl Fn(f64) -> f64) -> f64 {
    let (Blend::Flat(d) | Blend::Round(d)) = by;
    // over the angle `t` from the foot on the floor
    let at = |t: f64| {
        let (s, c) = fmath::sin_cos(t);
        let z = d * (1.0 - c);
        let wide = match by {
            Blend::Flat(_) => d - z,
            Blend::Round(_) => d * (1.0 - s),
        };
        wide * long(z) * d * s
    };
    let bend = fmath::acos((1.0 - joint / d).max(0.0));
    simpson(&at, [0.0, bend], 2000) + simpson(&at, [bend, core::f64::consts::FRAC_PI_2], 2000)
}

/// The blend `by` of the edge at `on` under both kinds of proof: it adds `want`, or is refused where
/// it need not build.
fn right_or_refused(case: &str, part: &Brep, on: [f64; 3], (by, want): (Blend, f64), builds: bool) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        match blended(part, on, by, proofs) {
            Ok(made) => {
                let got = vol(&made) - vol(part);
                let off = (got - want).abs();
                assert!(off < 1e-6, "{case}, {by:?}, {proofs:?}: {got} for {want}");
                sound(case, &made);
            }
            Err(e) => assert!(!builds, "{case}, {by:?}, {proofs:?}: {e:?}"),
        }
    }
}

const SIZES: [Blend; 4] = [
    Blend::Flat(2.5),
    Blend::Round(2.5),
    Blend::Flat(4.0),
    Blend::Round(4.0),
];

/// The end walls go over into an arc below the blend's top, tangent or nearly: at the joint the arc's
/// normal is the wall's, and further up it stands off the wall's plane. Right, or refused; below the
/// joint it is built.
#[test]
fn a_blend_past_a_tangent_arc_of_its_end_walls_is_right_or_refused() {
    for off in [0.0, 0.01] {
        for joint in [1.5, 3.0] {
            let r = 12.0;
            let end = Curved { joint, r, off };
            for degrees in [0.0, 33.7] {
                let case = format!("arc {off} off from {joint}, turned {degrees}");
                let (part, on) = turned_pocket(end.channel(), degrees);
                for by in [Blend::Flat(1.2)].into_iter().chain(SIZES) {
                    let (Blend::Flat(d) | Blend::Round(d)) = by;
                    let want = beside_upright(by, joint, |z| 2.0 * end.out(z));
                    right_or_refused(&case, &part, on, (by, want), d <= joint);
                }
            }
        }
    }
}

/// The end walls step out by a ledge below the blend's top, and an arc tangent to the ledge goes up from
/// it: the blend stops on the wall's plane, as at any step, or is refused.
#[test]
fn a_blend_past_a_ledge_with_a_tangent_arc_stops_on_the_wall_or_is_refused() {
    let quarter = core::f64::consts::FRAC_PI_2;
    let (ledge, up) = (HALF + 1.0, DEEP - 1.5);
    let ends = vec![
        line([-HALF, 0.0], [HALF, 0.0]),
        line([HALF, 0.0], [HALF, 1.5]),
        line([HALF, 1.5], [ledge, 1.5]),
        arc([ledge, DEEP], up, -quarter, quarter),
        line([ledge + up, DEEP], [-ledge - up, DEEP]),
        arc([-ledge, DEEP], up, 2.0 * quarter, quarter),
        line([-ledge, 1.5], [-HALF, 1.5]),
        line([-HALF, 1.5], [-HALF, 0.0]),
    ];
    for degrees in [0.0, 33.7] {
        let (part, on) = turned_pocket(ends.clone(), degrees);
        for by in SIZES {
            let want = beside_upright(by, 1.5, |_| 2.0 * HALF);
            let case = format!("ledge, turned {degrees}");
            right_or_refused(&case, &part, on, (by, want), false);
        }
    }
}

/// The flat part of the end wall is two faces on one plane, and the wall bends above them: the further
/// face is more of the end, and no sign that the pocket goes on past it.
#[test]
fn a_blend_past_a_split_end_wall_that_bends_is_right_or_refused() {
    let (split, bend, lean) = ([0.4, 0.9], 1.5, 0.3);
    let top = HALF + (DEEP - bend) * lean;
    let (l, r) = (-20.0, 20.0);
    // the notch below x = HALF and before the end wall, open to the block's sides at x = l and y = l
    let points = [
        [l, l, -5.0],
        [r, l, -5.0],
        [r, r, -5.0],
        [l, r, -5.0],
        [l, l, 0.0],
        [HALF, l, 0.0],
        [HALF, HALF, 0.0],
        [l, HALF, 0.0],
        [HALF, HALF, split[0]],
        [l, HALF, split[1]],
        [HALF, HALF, bend],
        [l, HALF, bend],
        [HALF, top, DEEP],
        [l, top, DEEP],
        [HALF, l, DEEP],
        [r, l, DEEP],
        [r, r, DEEP],
        [l, r, DEEP],
    ]
    .map(p3);
    let faces = [
        vec![0, 3, 2, 1],
        vec![4, 5, 6, 7],
        vec![7, 6, 8, 9],
        vec![9, 8, 10, 11],
        vec![11, 10, 12, 13],
        vec![5, 14, 12, 10, 8, 6],
        vec![14, 15, 16, 17, 13, 12],
        vec![1, 2, 16, 15],
        vec![2, 3, 17, 16],
        vec![0, 1, 15, 14, 5, 4],
        vec![0, 4, 7, 9, 11, 13, 17, 3],
    ];
    let part = with_cx(|cx| scx_make::polyhedron(&points, &faces, cx).unwrap().body);
    assert_eq!(part.faces().len(), faces.len(), "the flat faces stay two");
    for by in SIZES {
        let want = beside_upright(by, bend, |z| HALF - l + (z - bend).max(0.0) * lean);
        let on = [HALF, -6.0, 0.0];
        right_or_refused("split end wall", &part, on, (by, want), false);
    }
}
