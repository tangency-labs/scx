// Written for solidcorex. Apache-2.0.
//! Row `PF9565` (Brett, 12-26): a round runs under a boss, whose walls are carried down to it. Further
//! down the round is steeper than those walls, so carried on they would come out of it a second time.
//! They end where they first meet the round: a piece joined to the boss nowhere is none of it.
//!
//! The block is 30 x 30 x 20 and its top edge at y -15 is rounded. Every volume is against the
//! boss's own section in front of the round, integrated over the depth down to the first depth
//! that leaves none; for these bosses the part of a section in front of the round is in one piece,
//! so what is joined to the boss ends there.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, Size, blend_with};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_make::loft::{Loft, Section as LoftSection, loft};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::{
    arc, block, cut, cylinder, edge_at, ellipse_within, extrude_in, frame, line, mm, p2, polygon,
    revolve_in, sound, union, vol, with_cx,
};

const DEG: f64 = PI / 180.0;

fn base() -> Brep {
    block([-15.0, -15.0, 0.0], [30.0, 30.0, 20.0])
}

/// The user's boss: a cone from r 10 on the block's top to r 4, 15 up.
const CONE: [[f64; 2]; 4] = [[0.0, 0.0], [10.0, 0.0], [4.0, 15.0], [0.0, 15.0]];

fn cone() -> Brep {
    revolve_in(
        &frame([0.0, 0.0, 20.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        polygon(&CONE),
    )
}

/// `b` with its edge at (14.5, -15, 20) rounded by `r`.
fn rounded(what: &str, b: &Brep, r: f64, overflow: EdgeOverflow, settings: Settings) -> Brep {
    let ask = BlendAsk {
        edges: vec![edge_at(b, [14.5, -15.0, 20.0])],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        edge_overflow: overflow,
        ..BlendOptions::default()
    };
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = blend_with(b, &[ask], &opts, &mut cx).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    got.done.body
}

/// What stays under a boss: over the depths `t` down to `depth`, the part `area(t)` of its section
/// in front of the round, from the top to the first depth past it that has none.
fn first_piece(depth: f64, area: impl Fn(f64) -> f64) -> f64 {
    let n = 200_000_u32;
    let h = FRAC_PI_2 / f64::from(n);
    (0..n)
        .map(|i| {
            let (sin, cos) = {
                let s = h * (f64::from(i) + 0.5);
                (fmath::sin(s), fmath::cos(s))
            };
            depth * sin * area(depth * (1.0 - cos))
        })
        .skip_while(|a| *a <= 0.0)
        .take_while(|a| *a > 0.0)
        .sum::<f64>()
        * h
}

/// How far behind the front face the round of `r` is, `t` below the top.
fn round_at(r: f64, t: f64) -> f64 {
    r - (r * r - (r - t) * (r - t)).max(0.0).sqrt()
}

/// The rounds `sizes` of `boss` on the block, in every mode and either way at a far edge, leave
/// under it what `area(t, y)` holds, its section `t` below the top within `y` of the front.
fn leaves(what: &str, boss: &Brep, sizes: &[f64], tol: f64, area: impl Fn(f64, f64) -> f64) {
    let b = union(&base(), boss);
    let of = |p| Settings::new().with_proofs(p);
    for &r in sizes {
        let kept = first_piece(r, |t| area(t, round_at(r, t)));
        let want = vol(&b) - 30.0 * r * r * (1.0 - PI / 4.0) + kept;
        for (mode, settings, overflow) in [
            ("sample", of(Proofs::Sample), EdgeOverflow::KeepEdges),
            ("prove", of(Proofs::Prove), EdgeOverflow::RollPast),
            (
                "nets",
                of(Proofs::Sample).with_geometry_promotion_disabled(true),
                EdgeOverflow::KeepEdges,
            ),
        ] {
            let name = format!("{what}, r {r}, {mode}, {overflow:?}");
            let got = rounded(&name, &b, r, overflow, settings);
            sound(&name, &got);
            let have = vol(&got);
            assert!((have - want).abs() < tol, "{name}: {have}, not {want}");
        }
    }
}

/// A cone's section `t` below the top within `y` of the front.
fn cone_within(t: f64, y: f64) -> f64 {
    let r = 10.0 + 0.4 * t;
    ellipse_within(15.0, [r, r], y)
}

/// The user's part, r 15.4, between sizes with one crossing (12), with two (13 to 15.4) and with
/// the two run into one (15.6): there the piece is joined to the boss and stays.
#[test]
fn a_cone_s_wall_ends_where_it_first_meets_the_round() {
    let sizes = [12.0, 13.0, 14.0, 15.4, 15.6];
    leaves("cone", &cone(), &sizes, 1e-4, cone_within);
}

/// The same of flat walls (a pyramid's frustum), of a cylinder that leans over the edge, and of a wall
/// that flares out (a ring torus's inner side).
#[test]
fn other_walls_end_there_too() {
    let at = |z: f64| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let between = |low: Vec<Segment>, high: Vec<Segment>, top: f64| {
        let sections = [
            LoftSection::new(at(20.0), low),
            LoftSection::new(at(top), high),
        ];
        with_cx(|cx| loft(&sections, &Loft::new(), cx).unwrap().body)
    };
    let square = |a: f64| polygon(&[[-a, -a], [a, -a], [a, a], [-a, a]]);
    let frustum = between(square(10.0), square(4.0), 35.0);
    leaves("frustum", &frustum, &[15.0], 1e-3, |t, y| {
        let a = 10.0 + 0.4 * t;
        2.0 * a.min(15.0) * (y - (15.0 - a)).clamp(0.0, y)
    });
    // the cone again, its sides nets
    let ring = |r: f64| {
        let half = 0.5_f64.sqrt();
        let q = |a: f64, b: f64| p2(r * a, r * b);
        [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]
            .map(|[a, b]| Segment::rational(q(a, b), q(a - b, a + b), q(-b, a), half).unwrap())
            .to_vec()
    };
    let nets = between(ring(10.0), ring(7.0), 27.5);
    leaves("net cone", &nets, &[15.4], 1e-4, cone_within);
    let l = 1.16_f64.sqrt();
    let leaning = cylinder([0.0, -3.2, 12.0], [0.0, 0.4 / l, 1.0 / l], 9.0, 30.0);
    leaves("leaning", &leaning, &[15.4], 1e-4, |t, y| {
        ellipse_within(15.0 - 0.4 * t, [9.0, 9.0 * l], y)
    });
    // the ring's circle, r 30, stands 4 above the block's top
    let far = 10.0 + 884.0_f64.sqrt();
    let flare = revolve_in(
        &frame([0.0, 0.0, 24.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        vec![
            line([0.0, -4.0], [10.0, -4.0]),
            arc(
                [far, 0.0],
                30.0,
                PI + fmath::asin(4.0 / 30.0),
                -fmath::asin(4.0 / 30.0),
            ),
            line([far - 30.0, 0.0], [0.0, 0.0]),
            line([0.0, 0.0], [0.0, -4.0]),
        ],
    );
    leaves("flare", &flare, &[15.4], 1e-4, |t, y| {
        let r = far - (900.0 - (4.0 + t) * (4.0 + t)).sqrt();
        ellipse_within(15.0, [r, r], y)
    });
}

/// Two such bosses on a wider block, their walls apart where the round leaves them: each keeps the
/// piece joined to it.
#[test]
fn each_of_two_bosses_keeps_its_own_piece() {
    let wide = block([-30.0, -15.0, 0.0], [60.0, 30.0, 20.0]);
    let with = |b: &Brep, x: f64| {
        union(
            b,
            &revolve_in(
                &frame([x, 0.0, 20.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
                polygon(&CONE),
            ),
        )
    };
    let b = with(&with(&wide, -14.0), 14.0);
    let r = 15.0;
    let kept = first_piece(r, |t| cone_within(t, round_at(r, t)));
    let want = vol(&b) - 60.0 * r * r * (1.0 - PI / 4.0) + 2.0 * kept;
    let got = rounded("two", &b, r, EdgeOverflow::KeepEdges, Settings::new());
    sound("two", &got);
    assert!((vol(&got) - want).abs() < 1e-4, "{} not {want}", vol(&got));
}

/// An upright boss: where the front leans in by 35 degrees the round turns back under the top, and
/// the boss's wall going straight down comes out of it again.
#[test]
fn an_upright_wall_ends_there_where_the_front_leans_in() {
    let (sin, cos) = (fmath::sin(35.0 * DEG), fmath::cos(35.0 * DEG));
    let lean = sin / cos;
    let front = polygon(&[
        [-15.0 + 20.0 * lean, 0.0],
        [15.0, 0.0],
        [15.0, 20.0],
        [-15.0, 20.0],
    ]);
    let along = frame([-15.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let wedge = extrude_in(&along, front, Vec::new(), 0.0, 30.0);
    let post = cylinder([0.0, 0.0, 20.0], [0.0, 0.0, 1.0], 10.0, 15.0);
    let b = union(&wedge, &post);
    let r = 5.0;
    // half the angle between the top and the front, and how far off the edge the round starts
    let half = 27.5 * DEG;
    let far = r * fmath::cos(half) / fmath::sin(half);
    let kept = first_piece(far * cos, |t| {
        let to = far - (r * r - (r - t) * (r - t)).max(0.0).sqrt();
        let within = |y| ellipse_within(15.0, [10.0, 10.0], y);
        within(to) - within(t * lean)
    });
    let want = vol(&b) - 30.0 * r * (far - r * (PI / 2.0 - half)) + kept;
    for overflow in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        let got = rounded("upright", &b, r, overflow, Settings::new());
        sound("upright", &got);
        assert!((vol(&got) - want).abs() < 1e-4, "{} not {want}", vol(&got));
    }
}

/// A hole in a floor under a wall that leans over it, their corner filled by a round of 6: the hole
/// goes up through the fill beside its mouth and ends there. The thin end of the fill on the wall,
/// over the hole and past the air between, stays.
#[test]
fn a_hole_s_wall_ends_where_it_first_leaves_the_fill() {
    let lean = 3.0_f64.sqrt();
    let corner = polygon(&[
        [-15.0, -20.0],
        [40.0, -20.0],
        [40.0, 0.0],
        [0.0, 0.0],
        [30.0 / lean, 30.0],
        [-15.0, 30.0],
    ]);
    let along = frame([-20.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let whole = extrude_in(&along, corner, Vec::new(), 0.0, 40.0);
    let bored = cut(
        &whole,
        &cylinder([0.0, 5.5, -10.0], [0.0, 0.0, 1.0], 1.0, 12.0),
    );
    let r = 6.0;
    let filled = |b: &Brep| {
        let ask = BlendAsk {
            edges: vec![edge_at(b, [19.0, 0.0, 0.0])],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        with_cx(|cx| {
            let opts = BlendOptions::default();
            blend_with(b, &[ask], &opts, cx).unwrap().done.body
        })
    };
    // over each strip of the mouth, up to the round
    let n = 100_000_u32;
    let over: f64 = (0..n)
        .map(|i| {
            let s = PI * (f64::from(i) + 0.5) / f64::from(n);
            let off = r * lean - (5.5 - fmath::cos(s));
            let up = r - (r * r - off * off).sqrt();
            2.0 * fmath::sin(s) * fmath::sin(s) * up * PI / f64::from(n)
        })
        .sum();
    let got = filled(&bored);
    sound("hole", &got);
    let want = vol(&filled(&whole)) - 10.0 * PI - over;
    assert!((vol(&got) - want).abs() < 1e-6, "{} not {want}", vol(&got));
}
