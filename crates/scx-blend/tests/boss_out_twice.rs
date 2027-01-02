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
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_make::loft::{Loft, LoftRules, Section as LoftSection, loft};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_planar::Segment;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::plan::as_nurbs;
use crate::sc::{
    arc, block, cut, cylinder, edge_at, ellipse_within, extrude_in, frame, kept_to, line, mm, p2,
    polygon, revolve_in, sound, union, vol, with_cx,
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
    rounded_at(what, b, [14.5, -15.0, 20.0], r, overflow, settings)
}

/// `b` with its edge at `at` rounded by `r`.
fn rounded_at(
    what: &str,
    b: &Brep,
    at: [f64; 3],
    r: f64,
    overflow: EdgeOverflow,
    settings: Settings,
) -> Brep {
    let ask = BlendAsk {
        edges: vec![edge_at(b, at)],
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

/// What `make` makes with no net read as the plane or cone it is.
fn as_drawn<T>(make: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new().with_geometry_promotion_disabled(true);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    make(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `boss` on the block, its nets left nets.
fn on_block(boss: &Brep) -> Brep {
    as_drawn(|cx| boolean(&base(), boss, BooleanOp::Union, cx).unwrap().body)
}

/// The solid between two sections, at z 20 and at `top`.
fn between(low: Vec<Segment>, high: Vec<Segment>, top: f64) -> Brep {
    let at = |z: f64| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let sections = [
        LoftSection::new(at(20.0), low),
        LoftSection::new(at(top), high),
    ];
    as_drawn(|cx| {
        loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body
    })
}

fn square(a: f64) -> Vec<Segment> {
    polygon(&[[-a, -a], [a, -a], [a, a], [-a, a]])
}

/// `b` with its flat faces between the corners `lo` and `hi` written as nets.
fn as_nets(b: &Brep, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let inside = |f: &scx_brep::Face<'_>| {
        let e = f.bounding_box().unwrap();
        let [p, q] = [e.min(), e.max()];
        [p.x - lo[0], p.y - lo[1], p.z - lo[2]]
            .into_iter()
            .chain([hi[0] - q.x, hi[1] - q.y, hi[2] - q.z])
            .all(|d| d > -1e-3)
    };
    let sides: Vec<_> = b.faces().filter(inside).map(scx_brep::Face::id).collect();
    let nets = sides.iter().fold(b.clone(), |b, &f| as_nurbs(&b, f));
    assert_eq!((sides.len(), nets_of(&nets)), (5, 5));
    nets
}

/// How many of `b`'s faces are nets.
fn nets_of(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .count()
}

/// The user's cone up to 7.5 above the block, its sides four nets.
fn net_cone() -> Brep {
    let ring = |r: f64| {
        let half = 0.5_f64.sqrt();
        let q = |a: f64, b: f64| p2(r * a, r * b);
        [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]
            .map(|[a, b]| Segment::rational(q(a, b), q(a - b, a + b), q(-b, a), half).unwrap())
            .to_vec()
    };
    between(ring(10.0), ring(7.0), 27.5)
}

/// A block whose front leans in by 35 degrees from (y, z) = (-15, 20) down.
fn leaning_front() -> Brep {
    let lean = fmath::sin(35.0 * DEG) / fmath::cos(35.0 * DEG);
    let front = polygon(&[
        [-15.0 + 20.0 * lean, 0.0],
        [15.0, 0.0],
        [15.0, 20.0],
        [-15.0, 20.0],
    ]);
    let along = frame([-15.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    extrude_in(&along, front, Vec::new(), 0.0, 30.0)
}

/// A floor under a wall that leans over it at 60 degrees, their corner along x at y 0, z 0.
fn leaning_over() -> Brep {
    let corner = polygon(&[
        [-15.0, -20.0],
        [40.0, -20.0],
        [40.0, 0.0],
        [0.0, 0.0],
        [30.0 / 3.0_f64.sqrt(), 30.0],
        [-15.0, 30.0],
    ]);
    let along = frame([-20.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    extrude_in(&along, corner, Vec::new(), 0.0, 40.0)
}

/// How far behind the front face the round of `r` is, `t` below the top.
fn round_at(r: f64, t: f64) -> f64 {
    r - (r * r - (r - t) * (r - t)).max(0.0).sqrt()
}

/// The rounds `sizes` of `boss` on the block, in every mode and either way at a far edge, leave
/// under it what `area(t, y)` holds, its section `t` below the top within `y` of the front.
fn leaves(what: &str, boss: &Brep, sizes: &[f64], tol: f64, area: impl Fn(f64, f64) -> f64) {
    let b = on_block(boss);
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
    let frustum = between(square(10.0), square(4.0), 35.0);
    leaves("frustum", &frustum, &[15.0], 1e-3, |t, y| {
        let a = 10.0 + 0.4 * t;
        2.0 * a.min(15.0) * (y - (15.0 - a)).clamp(0.0, y)
    });
    // the cone again, its sides nets
    leaves("net cone", &net_cone(), &[15.4], 1e-4, cone_within);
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
    let post = cylinder([0.0, 0.0, 20.0], [0.0, 0.0, 1.0], 10.0, 15.0);
    let b = union(&leaning_front(), &post);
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
    let whole = leaning_over();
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

/// `b` rounded by each of `sizes` along its edge at `at`, in every mode, has the volume beside it.
fn holds(what: &str, b: &Brep, at: [f64; 3], sizes: &[(f64, f64, f64)]) {
    let of = |p| Settings::new().with_proofs(p);
    let nets = of(Proofs::Sample).with_geometry_promotion_disabled(true);
    for &(r, want, tol) in sizes {
        for (mode, settings) in [
            ("sample", of(Proofs::Sample)),
            ("prove", of(Proofs::Prove)),
            ("nets", nets),
        ] {
            let name = format!("{what}, r {r}, {mode}");
            let got = rounded_at(&name, b, at, r, EdgeOverflow::KeepEdges, settings);
            sound(&name, &got);
            let have = vol(&got);
            assert!((have - want).abs() < tol, "{name}: {have}, not {want}");
        }
    }
}

/// The volume of `b`, a boss on the block, its edge rounded by `r` and `kept` left under it.
fn less_round(b: &Brep, r: f64, kept: f64) -> f64 {
    vol(b) - 30.0 * r * r * (1.0 - PI / 4.0) + kept
}

/// Where the round only touches a flat wall, along a line inside that wall's face, the two pieces
/// have nothing between them: what is below the line goes. With r 12 the front wall, half width
/// `9 + 3 t / 4` at depth `t`, is touched at 4.8, where the round's slope is its own. A neck
/// thinner than the resolution is none, one of 2e-5 is.
#[test]
fn a_wall_the_round_touches_along_a_line_ends_there() {
    let b = union(&base(), &between(square(9.0), square(3.0), 28.0));
    let within = |t: f64, y: f64| {
        let a = 9.0 + 0.75 * t;
        2.0 * a.min(15.0) * (y - (15.0 - a)).clamp(0.0, y)
    };
    let touching = less_round(&b, 12.0, kept_to(true, 12.0, 4.8, within));
    assert!((touching - 18_422.970_860_817).abs() < 1e-7, "{touching}");
    let sizes = [
        (11.9999, 18_422.979_382_879, 1e-6),
        (12.0, touching, 1e-6),
        (12.000_001, touching, 1e-3),
        (12.0001, 18_472.064_179_146, 1e-6),
    ];
    holds("frustum", &b, [14.5, -15.0, 20.0], &sizes);
    let nets = as_nets(&b, [-9.0, -9.0, 20.0], [9.0, 9.0, 28.0]);
    // as nets left nets, a neck thinner than the resolution is refused by name
    let sizes = [sizes[0], sizes[1], sizes[3]];
    holds("net frustum", &nets, [14.5, -15.0, 20.0], &sizes);
}

/// The user's cone, and the same as nets, touched in one point: the least of the gap on its middle
/// line, `r (1.4 - sqrt(1.16)) - 5`, is none at r 15.4814560089.
#[test]
fn a_cone_the_round_touches_in_a_point_ends_there() {
    let l = 1.16_f64.sqrt();
    let r = 5.0 / (1.4 - l);
    let kept = kept_to(true, r, r * (1.0 - 0.4 / l), cone_within);
    // below the net one's top the two are one cone
    let short = PI * 7.5 / 3.0 * (49.0 + 28.0 + 16.0);
    for (what, boss, less) in [("cone", cone(), 0.0), ("net cone", net_cone(), short)] {
        let b = on_block(&boss);
        assert_eq!(nets_of(&b), if less > 0.0 { 4 } else { 0 }, "{what}");
        let touching = less_round(&b, r, kept);
        let pinned = touching + less - 19_130.753_159_621;
        assert!(pinned.abs() < 1e-6, "{what}: {pinned}");
        let sizes = [
            (r - 1e-4, 19_130.766_362_749 - less, 1e-5),
            (r, touching, 1e-5),
            (r + 1e-4, 19_133.422_337_113 - less, 1e-5),
        ];
        holds(what, &b, [14.5, -15.0, 20.0], &sizes);
    }
}

/// An upright post over the leaning front: the round turns back to `r (cot 27.5 - 1)` from the
/// front's edge, and at r 5.4289870059 that is the post's own 5, a point of a round post and a line
/// of a square one.
#[test]
fn an_upright_wall_the_round_touches_ends_there() {
    let half = 27.5 * DEG;
    let r = 5.0 / (fmath::cos(half) / fmath::sin(half) - 1.0);
    let edge = [14.5, -15.0, 20.0];
    let post = cylinder([0.0, 0.0, 20.0], [0.0, 0.0, 1.0], 10.0, 15.0);
    let sizes = [
        (r - 1e-4, 17_830.894_756_446, 1e-5),
        (r, 17_830.874_011_908, 1e-5),
        (r + 1e-4, 17_831.886_957_434, 1e-5),
    ];
    holds("post", &union(&leaning_front(), &post), edge, &sizes);
    let square = between(square(10.0), square(10.0), 35.0);
    let sizes = [
        (r - 1e-4, 19_191.236_322_482, 1e-5),
        (r, 19_191.223_902_670, 1e-5),
        (r + 1e-4, 19_197.030_778_837, 1e-5),
    ];
    let b = union(&leaning_front(), &square);
    holds("square post", &b, edge, &sizes);
    let nets = as_nets(&b, [-10.0, -10.0, 20.0], [10.0, 10.0, 35.0]);
    holds("net square post", &nets, edge, &sizes);
}

/// A hole and a square slot under the leaning wall, 4.5 from the corner: a fill of
/// `4.5 / (sqrt(3) - 1)` turns back there and touches their near side, in a point and along a line.
/// Up to it the fill's thin end over them stays; past it they go through it to the wall.
#[test]
fn a_hole_s_wall_the_fill_touches_ends_there() {
    let r = 4.5 / (3.0_f64.sqrt() - 1.0);
    let whole = leaning_over();
    let bore = cylinder([0.0, 5.5, -10.0], [0.0, 0.0, 1.0], 1.0, 12.0);
    let slot = block([-1.0, 4.5, -10.0], [2.0, 2.0, 12.0]);
    let bored = cut(&whole, &bore);
    let slotted = cut(&whole, &slot);
    let nets = as_nets(&slotted, [-1.0, 4.5, -10.0], [1.0, 6.5, 0.0]);
    let point = [73_386.759_200_829, 73_386.792_221_071, 73_386.599_841_346];
    let line = [73_375.383_810_198, 73_375.416_540_812, 73_374.984_247_259];
    for (what, b, [under, touching, past]) in [
        ("bore", bored, point),
        ("slot", slotted, line),
        ("net slot", nets, line),
    ] {
        let sizes = [
            (r - 1e-4, under, 1e-5),
            (r, touching, 1e-5),
            (r + 1e-4, past, 1e-5),
        ];
        holds(what, &b, [19.0, 0.0, 0.0], &sizes);
    }
}
