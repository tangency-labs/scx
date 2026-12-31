// Written for solidcorex. Apache-2.0.
//! A box's edge that enters a round wall a hair beside the wall's seam (PF12710, #3428): the body is the
//! one the same box gives with the seam anywhere else.
//!
//! The seam passes the edge's place on the wall by `d`, from `1e-6` to `2e-5` on both sides. Under the
//! resolution the seam goes through that place too, and crosses one of the two curves that end there a
//! little on: a ball of radius 10, its seam `8e-6` beside the edge of a box 14 x 8, crosses the box's side
//! `2.5e-5` from the corner. The seam's piece between and the curve's are one edge.
//!
//! Volumes: the common part is an integral over the heights along the wall's axis, each slice a polygon's
//! part in a circle or between two (closed form), which reads no seam; the three others follow from it and
//! the two bodies' own.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder, sphere, torus};

/// How far beside the edge the seam passes, on either side.
const BESIDE: [f64; 13] = [
    0.0, 1e-6, -1e-6, 5e-6, -5e-6, 8e-6, -8e-6, 1e-5, -1e-5, 1.2e-5, -1.2e-5, 2e-5, -2e-5,
];

/// The bodies turned about the wall's axis until the edge stands at this angle, none as they are: along
/// the axes, and where a cylinder's seam is put by an application.
const TURNED: [Option<f64>; 4] = [None, Some(0.0), Some(0.6131), Some(FRAC_PI_2)];

#[derive(Debug, Clone, Copy)]
enum Round {
    /// Radius 10 about the origin.
    Ball,
    /// Radius 10 about z, from -10 to 10.
    Post,
    /// Radius 10 at -10 to 4 at 10, about z.
    Cone,
    /// Radii 10 and 4 about z.
    Ring,
}

struct Part {
    name: &'static str,
    round: Round,
    /// Where the edge enters the wall: its angle about z and its distance from it.
    hit: [f64; 2],
    /// The box: its corner, its z and x, its size.
    at: [f64; 3],
    z: [f64; 3],
    x: [f64; 3],
    size: [f64; 3],
    /// The volume of the common part.
    common: f64,
}

const PARTS: [Part; 11] = [
    // a box on a ball, its upright edge (the issue)
    Part {
        name: "ball",
        round: Round::Ball,
        hit: [0.519_146_114_246_522_9, 8.062_257_748_298_55],
        at: [-7.0, -4.0, 4.916],
        z: [0.0, 0.0, 1.0],
        x: [1.0, 0.0, 0.0],
        size: [14.0, 8.0, 5.584],
        common: 435.473_495_555_965_3,
    },
    // the box leaning
    Part {
        name: "ballslant",
        round: Round::Ball,
        hit: [0.518_371_923_991_192_4, 8.061_389_316_307_416],
        at: [
            -7.175_485_770_462_185,
            -3.561_285_573_844_536,
            4.211_562_958_770_863,
        ],
        z: [
            0.127_349_048_631_219_3,
            -0.318_372_621_578_048_24,
            0.939_372_712_847_378_9,
        ],
        x: [
            0.991_637_615_565_155_7,
            0.020_905_961_087_110_722,
            -0.127_349_048_631_219_3,
        ],
        size: [14.0, 8.0, 5.584],
        common: 488.666_025_277_728_75,
    },
    // a bar into the ball's side
    Part {
        name: "ballside",
        round: Round::Ball,
        hit: [0.131_150_110_685_552_02, 9.133_825_111_682_388],
        at: [3.0, -1.275_739_585_176_542_5, -1.836_433_639_098_778_8],
        z: [0.0, -0.479_425_538_604_203, 0.877_582_561_890_372_8],
        x: [1.0, 0.0, 0.0],
        size: [12.0, 5.0, 4.0],
        common: 135.244_010_219_486_82,
    },
    // a bar into a cylinder's wall, one side along the seam
    Part {
        name: "cyl",
        round: Round::Post,
        hit: [core::f64::consts::FRAC_PI_3, 10.000_000_001_866_816],
        at: [-7.0, 0.0, 1.0],
        z: [0.0, 0.0, 1.0],
        x: [1.0, 0.0, 0.0],
        size: [12.0, 15.0, 5.0],
        common: 557.977_241_024_817_7,
    },
    // turned about its own edge
    Part {
        name: "cylturn",
        round: Round::Post,
        hit: [core::f64::consts::FRAC_PI_3, 10.000_000_001_866_816],
        at: [-5.530_990_742_684_473, 0.0, 6.753_106_463_250_436],
        z: [0.479_425_538_604_203, 0.0, 0.877_582_561_890_372_8],
        x: [0.877_582_561_890_372_8, 0.0, -0.479_425_538_604_203],
        size: [12.0, 15.0, 5.0],
        common: 551.270_166_688_357_7,
    },
    // and leaning
    Part {
        name: "cylslant",
        round: Round::Post,
        hit: [1.077_368_744_532_936_3, 10.000_000_000_374_59],
        at: [
            -2.427_123_346_071_702_8,
            -3.627_036_862_473_989_5,
            5.201_172_764_944_052,
        ],
        z: [
            0.477_454_702_758_341_56,
            0.012_462_409_907_981_437,
            0.878_567_979_813_303_5,
        ],
        x: [
            0.823_391_693_987_581_5,
            0.342_671_263_307_913_25,
            -0.452_330_104_652_807_43,
        ],
        size: [12.0, 15.0, 5.0],
        common: 686.461_570_907_488_6,
    },
    // the same three on a cone
    Part {
        name: "cone",
        round: Round::Cone,
        hit: [0.728_357_610_184_274_7, 6.699_999_997_207_253],
        at: [-7.0, 0.0, 1.0],
        z: [0.0, 0.0, 1.0],
        x: [1.0, 0.0, 0.0],
        size: [12.0, 15.0, 5.0],
        common: 268.121_053_699_887_57,
    },
    Part {
        name: "coneturn",
        round: Round::Cone,
        hit: [0.728_357_610_184_274_7, 6.699_999_997_207_253],
        at: [-5.530_990_742_684_473, 0.0, 6.753_106_463_250_436],
        z: [0.479_425_538_604_203, 0.0, 0.877_582_561_890_372_8],
        x: [0.877_582_561_890_372_8, 0.0, -0.479_425_538_604_203],
        size: [12.0, 15.0, 5.0],
        common: 226.365_024_161_382_8,
    },
    Part {
        name: "coneslant",
        round: Round::Cone,
        hit: [0.769_118_380_948_791_8, 6.668_748_492_512_491],
        at: [
            -3.653_911_836_961_34,
            -3.869_546_011_084_474_4,
            5.814_567_010_388_870_5,
        ],
        z: [
            0.477_454_702_758_341_56,
            0.012_462_409_907_981_437,
            0.878_567_979_813_303_5,
        ],
        x: [
            0.823_391_693_987_581_5,
            0.342_671_263_307_913_25,
            -0.452_330_104_652_807_43,
        ],
        size: [12.0, 15.0, 5.0],
        common: 339.957_614_566_514_74,
    },
    // a box over a ring, its upright edge
    Part {
        name: "ring",
        round: Round::Ring,
        hit: [0.531_724_067_258_805_6, 9.861_541_461_658_01],
        at: [-8.5, -5.0, 0.0],
        z: [0.0, 0.0, 1.0],
        x: [1.0, 0.0, 0.0],
        size: [17.0, 10.0, 8.0],
        common: 187.567_498_752_301_56,
    },
    // the box leaning
    Part {
        name: "ringslant",
        round: Round::Ring,
        hit: [0.531_796_911_388_018_2, 9.861_717_484_141_79],
        at: [
            -8.899_902_702_238_418,
            -3.666_990_992_538_604_4,
            -1.208_325_363_098_091_5,
        ],
        z: [
            0.084_917_106_526_265_33,
            -0.283_057_021_754_217_8,
            0.955_336_489_125_606,
        ],
        x: [
            0.996_312_187_175_508_7,
            0.012_292_709_414_970_83,
            -0.084_917_106_526_265_33,
        ],
        size: [17.0, 10.0, 8.0],
        common: 227.793_928_423_846_64,
    },
];

/// A bar into a ring's side, a long edge of it on the outer equator, flat and turned about itself.
const EQUATOR: [Part; 2] = [
    Part {
        name: "ringeq",
        round: Round::Ring,
        hit: [0.215_960_498_702_976_82, 14.0],
        at: [8.0, -3.0, 0.0],
        z: [0.0, 0.0, 1.0],
        x: [1.0, 0.0, 0.0],
        size: [12.0, 6.0, 6.0],
        common: 119.009_139_954_320_64,
    },
    Part {
        name: "ringeqturn",
        round: Round::Ring,
        hit: [0.220_274_789_544_692_8, 14.0],
        at: [
            8.172_591_096_837_246,
            -2.433_801_326_386_096_7,
            -2.795_869_986_537_366,
        ],
        z: [
            0.126_841_629_537_146_45,
            -0.547_707_690_307_668_1,
            0.826_999_085_243_871_9,
        ],
        x: [
            0.991_682_648_329_032_3,
            0.088_372_869_781_476_31,
            -0.093_572_222_853_275_64,
        ],
        size: [12.0, 6.0, 6.0],
        common: 167.187_374_510_281_53,
    },
];

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// `v` turned about z by `a`.
fn turned([x, y, z]: [f64; 3], a: f64) -> Vec3 {
    let (s, c) = (sin(a), cos(a));
    Vec3::new(x * c - y * s, x * s + y * c, z)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3], turn: f64) -> Frame {
    let o = turned(o, turn);
    Frame::new(Point3::new(o.x, o.y, o.z), turned(z, turn), turned(x, turn)).unwrap()
}

impl Round {
    /// The body with its seam at the angle `seam`, and its volume.
    fn made(self, seam: f64, doc: Document) -> (Brep, f64) {
        let at = |z: f64| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], seam);
        match self {
            Self::Ball => (
                sphere(&at(0.0), mm(10.0), &doc).unwrap().body,
                PI * 4000.0 / 3.0,
            ),
            Self::Post => (
                cylinder(&at(-10.0), mm(10.0), mm(20.0), &doc).unwrap().body,
                PI * 2000.0,
            ),
            Self::Cone => (
                cone(&at(-10.0), [mm(10.0), mm(4.0)], mm(20.0), &doc)
                    .unwrap()
                    .body,
                PI * 1040.0,
            ),
            Self::Ring => (
                torus(&at(0.0), mm(10.0), mm(4.0), &doc).unwrap().body,
                PI * PI * 320.0,
            ),
        }
    }
}

/// `a op b`: its volume, or what is wrong with it.
fn volume(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<f64, String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).map_err(|e| format!("{e:?}"))?;
    let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full)
        .map_err(|e| format!("check {e:?}"))?;
    if !found.is_clean() {
        return Err(format!("unclean {:?} {:?}", found.list, found.undecided));
    }
    let asked = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let mut budget = Budget::unlimited();
    scx_mass::volume(&done.body, asked, &mut Scratch::new(), &mut budget, &stop)
        .map(|v| v.value)
        .map_err(|e| format!("volume {e:?}"))
}

/// What is wrong with the four Booleans of `a` and `b`, whose common part is `common` to within `off`.
fn wrong(name: &str, a: (&Brep, f64), b: (&Brep, f64), common: f64, off: f64) -> Vec<String> {
    let mut out = Vec::new();
    for (op, [x, y], want) in [
        (BooleanOp::Union, [a.0, b.0], a.1 + b.1 - common),
        (BooleanOp::Subtract, [a.0, b.0], a.1 - common),
        (BooleanOp::Subtract, [b.0, a.0], b.1 - common),
        (BooleanOp::Intersect, [a.0, b.0], common),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            match volume(x, y, op, proofs) {
                Ok(v) if (v - want).abs() <= off => {}
                Ok(v) => out.push(format!("{name} {op:?} {proofs:?}: {v} for {want}")),
                Err(e) => out.push(format!("{name} {op:?} {proofs:?}: {e:.90}")),
            }
        }
    }
    out
}

/// The box of `p` turned by `turn`, `up` higher.
fn boxed(p: &Part, turn: f64, up: f64, doc: Document) -> (Brep, f64) {
    let [x, y, z] = p.at;
    let body = block(&frame([x, y, z + up], p.z, p.x, turn), p.size.map(mm), &doc);
    (body.unwrap().body, p.size.iter().product())
}

fn all(round: fn(Round) -> bool, beside: &[f64]) {
    let doc = Document::default();
    let mut bad = Vec::new();
    for p in PARTS.iter().filter(|p| round(p.round)) {
        for to in TURNED {
            let [angle, radius] = p.hit;
            let turn = to.map_or(0.0, |a| a - angle);
            let (tool, vt) = boxed(p, turn, 0.0, doc);
            for &d in beside {
                // the seams off the drawing's own angle: the narrow places alone
                if to.is_some() && ![8e-6, -8e-6].contains(&d) {
                    continue;
                }
                let (body, vb) = p.round.made(angle + turn + d / radius, doc);
                let name = format!("{} {to:?} {d:e}", p.name);
                bad.extend(wrong(&name, (&body, vb), (&tool, vt), p.common, 1e-6));
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}

#[test]
fn a_box_takes_a_ball_wherever_the_balls_seam_is() {
    all(|r| matches!(r, Round::Ball), &BESIDE);
}

#[test]
fn a_box_takes_a_cylinder_wherever_its_seam_is() {
    all(|r| matches!(r, Round::Post), &BESIDE);
}

#[test]
fn a_box_takes_a_cone_wherever_its_seam_is() {
    all(|r| matches!(r, Round::Cone), &BESIDE);
}

/// A ring's Booleans and checks take seconds each, so the narrow places alone, as the box stands.
#[test]
fn a_box_takes_a_ring_wherever_its_seam_is() {
    let doc = Document::default();
    let mut bad = Vec::new();
    for p in PARTS.iter().filter(|p| matches!(p.round, Round::Ring)) {
        let (tool, vt) = boxed(p, 0.0, 0.0, doc);
        for d in [8e-6, 1e-5] {
            let (body, vb) = p.round.made(p.hit[0] + d / p.hit[1], doc);
            let name = format!("{} {d:e}", p.name);
            bad.extend(wrong(&name, (&body, vb), (&tool, vt), p.common, 1e-6));
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}

/// A ring's second seam, on its outer equator: here the bar goes up and down past it. Its volume in the
/// ring changes by no more than the bar's side times that.
#[test]
fn a_bar_takes_a_ring_beside_its_equator() {
    let doc = Document::default();
    let mut bad = Vec::new();
    for p in &EQUATOR {
        let (body, vb) = p.round.made(p.hit[0] + 1.1, doc);
        for d in [8e-6, -8e-6] {
            let (tool, vt) = boxed(p, 0.0, d, doc);
            let off = 1e-6 + 150.0 * d.abs();
            let name = format!("{} {d:e}", p.name);
            bad.extend(wrong(&name, (&body, vb), (&tool, vt), p.common, off));
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}

/// The same of an edge that is no seam: a block leaning like the ball's meridian, its edge beside the
/// box's. The block's sides move with it, so the volume is held to what they sweep.
#[test]
fn a_box_takes_a_block_whose_edge_passes_its_own_a_hair_beside() {
    let doc = Document::default();
    let p = &PARTS[0];
    let (tool, vt) = boxed(p, 0.0, 0.0, doc);
    let [angle, radius] = p.hit;
    let common = |d: f64| {
        let a = angle + d / radius;
        // out from z, up along the edge, and across
        let (out, side) = (
            Vec3::new(cos(a), sin(a), 0.0),
            Vec3::new(-sin(a), cos(a), 0.0),
        );
        let up = out * -0.6 + Vec3::Z * 0.8;
        let inward = out * -0.8 + Vec3::Z * -0.6;
        let corner = out * radius + Vec3::Z * 5.916 - up * 10.0;
        let at = Point3::new(corner.x, corner.y, corner.z);
        let body = block(
            &Frame::new(at, up, inward - side).unwrap(),
            [mm(20.0); 3],
            &doc,
        );
        body.unwrap().body
    };
    let far = volume(&common(3e-4), &tool, BooleanOp::Intersect, Proofs::Prove).unwrap();
    let mut bad = Vec::new();
    // Not 5e-6 to the other side: there the union leaves two corners 1.12e-5 apart where the two edges
    // cross once, before this change as after it.
    for d in BESIDE.into_iter().filter(|&d| d != -5e-6) {
        let name = format!("block {d:e}");
        let off = 600.0 * (d.abs() + 3e-4);
        bad.extend(wrong(&name, (&common(d), 8000.0), (&tool, vt), far, off));
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}
