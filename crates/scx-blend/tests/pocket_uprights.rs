// Written for solidcorex. Apache-2.0.
//! The upright corners of a pocket, rounded after its rim and its floor were (row `PF13349`,
//! issue 4081).
//!
//! The rim's rounds were made one call each, so they meet along seams that go on smoothly from
//! the uprights. Nobody picks those seams. The walls go over into the rim's rounds where the
//! uprights end, and those bend away from the ball: nothing past the end cuts the upright's
//! round, and it stops there on a flat of its own, square to the upright. The floor's rounds
//! bend in towards the ball, so there the round is cut by them. A block's own uprights are cut by
//! the rounds of its top edges in the same way.
//!
//! The volumes, with `k = 1 - pi / 4`: `k R^2` over a unit of an upright's height, and beside a
//! round of `r` that bends in, where the walls stand in by `d` at a height, what lies between the
//! corner of the two walls there and the upright's circle ([`beyond`]), over that height. No
//! figure is taken from a build.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_bodyq::nurbs_twin;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{cut, edges_at, face_area, frame, mm, sound, vol, with_cx};

/// The rounds of the rim, and the walls' height above the floor.
const RIM: f64 = 2.0;
const WALL: f64 = 10.0;

/// Where the part stands: its own axes, turned or not, from `at`.
#[derive(Debug, Clone, Copy)]
struct Stand {
    at: [f64; 3],
    x: Vec3,
    y: Vec3,
    z: Vec3,
}

const PLAIN: Stand = Stand {
    at: [0.0; 3],
    x: Vec3::new(1.0, 0.0, 0.0),
    y: Vec3::new(0.0, 1.0, 0.0),
    z: Vec3::new(0.0, 0.0, 1.0),
};

/// Turned about two axes and moved.
fn turned() -> Stand {
    let (s, c) = fmath::sin_cos(0.7);
    let (t, d) = fmath::sin_cos(0.4);
    Stand {
        at: [31.0, -17.0, 8.0],
        x: Vec3::new(c, s * d, s * t),
        y: Vec3::new(-s, c * d, c * t),
        z: Vec3::new(0.0, -t, d),
    }
}

impl Stand {
    fn point(self, p: [f64; 3]) -> [f64; 3] {
        let at = Point3::new(self.at[0], self.at[1], self.at[2]);
        let q = at + self.x * p[0] + self.y * p[1] + self.z * p[2];
        [q.x, q.y, q.z]
    }

    fn block(self, corner: [f64; 3], size: [f64; 3]) -> Brep {
        let [x, z] = [self.x, self.z].map(|v| [v.x, v.y, v.z]);
        let f = frame(self.point(corner), z, x);
        with_cx(|cx| scx_make::block(&f, size.map(mm), cx).unwrap().body)
    }

    /// One call: the edges through `on` rounded by `r`.
    fn round(self, b: &Brep, on: &[[f64; 3]], r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
        let on: Vec<[f64; 3]> = on.iter().map(|&p| self.point(p)).collect();
        let ask = BlendAsk {
            edges: edges_at(b, &on),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend(b, &[ask], &mut cx).map(|d| d.done.body)
    }
}

/// The part of the corner of two square walls that lies beyond a circle of `r` touching both,
/// where the walls stand in by `d`.
fn beyond(r: f64, d: f64) -> f64 {
    let a = r - d;
    let b = (r * r - a * a).sqrt();
    if a <= b {
        return 0.0;
    }
    // under the circle from its centre's line
    let under = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r));
    a * (a - b) - (under(a) - under(b))
}

/// [`beyond`] over the height of a round of `small` that bends in, by the midpoint rule.
fn beside(r: f64, small: f64) -> f64 {
    let n = 40_000;
    let step = FRAC_PI_2 / f64::from(n);
    (0..n)
        .map(|i| {
            let (_, c) = fmath::sin_cos((f64::from(i) + 0.5) * step);
            beyond(r, small * (1.0 - c)) * small * c * step
        })
        .sum()
}

/// The pocket 25 x 15 x 10 in a block's top, its floor and its rim rounded one call an edge.
fn pocket(stand: Stand, floor: Option<f64>, rim_at_once: bool, proofs: Proofs) -> Brep {
    let tool = stand.block([10.0, 10.0, 10.0], [25.0, 15.0, 20.0]);
    let mut b = cut(&stand.block([0.0; 3], [45.0, 35.0, 20.0]), &tool);
    let mids = [[22.5, 10.0], [35.0, 17.5], [22.5, 25.0], [10.0, 17.5]];
    if let Some(r) = floor {
        for [x, y] in mids {
            b = stand.round(&b, &[[x, y, 10.0]], r, proofs).unwrap();
        }
    }
    let rim = mids.map(|[x, y]| [x, y, 20.0]);
    if rim_at_once {
        return stand.round(&b, &rim, RIM, proofs).unwrap();
    }
    for p in rim {
        b = stand.round(&b, &[p], RIM, proofs).unwrap();
    }
    b
}

const UPRIGHTS: [[f64; 3]; 4] = [
    [10.0, 10.0, 14.0],
    [35.0, 25.0, 14.0],
    [35.0, 10.0, 14.0],
    [10.0, 25.0, 14.0],
];

/// The first `n` uprights rounded by `r`: what they fill, and the flat each stops on.
fn uprights_fill(
    case: &str,
    stand: Stand,
    b: &Brep,
    (n, r): (usize, f64),
    floor: f64,
    proofs: Proofs,
) {
    let case = format!("{case}, {n} uprights by {r}, {proofs:?}");
    let out = stand
        .round(b, &UPRIGHTS[..n], r, proofs)
        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(&case, &out);
    let k = 1.0 - FRAC_PI_4;
    let foot = if floor > 0.0 { beside(r, floor) } else { 0.0 };
    #[allow(clippy::cast_precision_loss)]
    let want = n as f64 * (k * r * r * (WALL - RIM - floor) + foot);
    let got = vol(&out) - vol(b);
    assert!((got - want).abs() < 1e-6, "{case}: {got}, not {want}");
    let flats = out
        .faces()
        .filter(|&f| (face_area(f) - k * r * r).abs() < 1e-7)
        .count();
    assert_eq!(flats, n, "{case}");
    assert_eq!(out.faces().count(), b.faces().count() + 2 * n, "{case}");
}

/// Uprights smaller than the rim's rounds, as large and larger; one, two across and all four.
#[test]
fn a_pockets_uprights_round_after_its_rim() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let b = pocket(PLAIN, None, false, proofs);
        for r in [1.0, 2.0, 3.0] {
            for n in [1, 2, 4] {
                uprights_fill("plain", PLAIN, &b, (n, r), 0.0, proofs);
            }
        }
    }
}

/// The floor rounded too: there the walls bend in and cut the upright's round.
#[test]
fn a_pockets_uprights_round_after_its_rim_and_floor() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let b = pocket(PLAIN, Some(1.0), false, proofs);
        for r in [1.0, 2.0, 3.0] {
            for n in [1, 4] {
                uprights_fill("floor", PLAIN, &b, (n, r), 1.0, proofs);
            }
        }
    }
}

/// The part turned and moved, and stored as spline faces.
#[test]
fn a_pockets_uprights_round_however_it_stands_and_is_stored() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let b = pocket(turned(), None, false, proofs);
        uprights_fill("turned", turned(), &b, (1, 2.0), 0.0, proofs);
        uprights_fill("turned", turned(), &b, (4, 3.0), 0.0, proofs);
        let nets = nurbs_twin(&pocket(PLAIN, None, false, proofs), &[])
            .unwrap()
            .body;
        uprights_fill("nets", PLAIN, &nets, (1, 1.0), 0.0, proofs);
        uprights_fill("nets", PLAIN, &nets, (4, 2.0), 0.0, proofs);
    }
}

/// A rim rounded in one call turns round the uprights' tops; the uprights stop at the same height.
#[test]
fn a_pockets_uprights_stop_alike_below_a_rim_rounded_in_one_call() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let b = pocket(PLAIN, None, true, proofs);
        uprights_fill("one call", PLAIN, &b, (4, 2.0), 0.0, proofs);
    }
}

/// A block's own uprights: the rounds of its top edges bend in and cut each one's round.
#[test]
fn a_blocks_uprights_are_cut_by_the_rounds_of_its_top() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let mut b = PLAIN.block([0.0; 3], [45.0, 35.0, 20.0]);
        for p in [[22.5, 0.0], [45.0, 17.5], [22.5, 35.0], [0.0, 17.5]] {
            b = PLAIN.round(&b, &[[p[0], p[1], 20.0]], RIM, proofs).unwrap();
        }
        for r in [1.0, 2.0, 3.0] {
            for (n, on) in [
                (1.0, &[[0.0, 0.0, 9.0]][..]),
                (2.0, &[[0.0, 0.0, 9.0], [45.0, 35.0, 9.0]]),
            ] {
                let case = format!("block, {n} by {r}, {proofs:?}");
                let out = PLAIN
                    .round(&b, on, r, proofs)
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &out);
                let want = n * ((1.0 - FRAC_PI_4) * r * r * (20.0 - RIM) + beside(r, RIM));
                let got = vol(&b) - vol(&out);
                assert!((got - want).abs() < 1e-6, "{case}: {got}, not {want}");
            }
        }
    }
}
