// Written for solidcorex. Apache-2.0.
//! Rounds and chamfers that came out silently wrong in solidcore until its 12-25 state (row
//! `PF8951`, and `PF9074` for what scx then refused), each held to a closed form, or to the same blend made without what stands in its
//! way, in both proof modes. Where solidcore's cure is a refusal, scx may build the body asked
//! for, and is held to its measure.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeLaw, EdgeOverflow, InsertError, Size, SizeError,
    blend_with,
};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity, FaceId};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, LawRound, Measure, Section, SmoothOrder};

use crate::sc::b4::removed_by_balls;
use crate::sc::b5::{face_at, moved};
use crate::sc::{
    Where, area, block, classify, common, cut, cylinder, edge_at, edges_at, extrude_xy, frame, mm,
    p3, polygon, sound, union, vertex_at, vol, with_cx,
};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// Every case of a test that went wrong, said together.
#[derive(Default)]
struct Wrong(Vec<String>);

impl Wrong {
    fn say(&mut self, what: String) {
        println!("WRONG {what}");
        self.0.push(what);
    }

    /// `r` built, sound, `want` its volume, to `by`.
    fn volume(&mut self, what: &str, r: &Result<Brep, InsertError>, want: f64, by: f64) {
        match r {
            Err(e) => self.say(format!("{what}: refused: {e:.300}")),
            Ok(o) => {
                let got = vol(o);
                if (got - want).abs() > by {
                    self.say(format!("{what}: {got}, not {want}"));
                } else {
                    println!("right {what}: {got}");
                }
                let report = with_cx(|cx| scx_check::check(o, cx, scx_check::Scope::Full).unwrap());
                if !report.is_clean() {
                    self.say(format!("{what}: {:.400}", format!("{report:?}")));
                }
            }
        }
    }

    /// As [`Self::volume`], but the Full check may leave a crossing of two faces undecided. It may
    /// find nothing.
    fn volume_undecided(&mut self, what: &str, r: &Result<Brep, InsertError>, want: f64, by: f64) {
        let Ok(o) = r else {
            return self.volume(what, r, want, by);
        };
        let got = vol(o);
        let report = with_cx(|cx| scx_check::check(o, cx, scx_check::Scope::Full).unwrap());
        let crossings =
            (report.undecided.iter()).all(|u| matches!(u, scx_check::Undecided::SsiRefused { .. }));
        if (got - want).abs() > by || !report.list.is_empty() || !crossings {
            self.say(format!(
                "{what}: {got}, not {want}: {:.400}",
                format!("{report:?}")
            ));
        }
    }

    /// `r` refused, or as [`Self::volume`].
    fn volume_or_refused(&mut self, what: &str, r: &Result<Brep, InsertError>, want: f64, by: f64) {
        match r {
            Err(e) => println!("refused {what}: {e:.300}"),
            Ok(_) => self.volume(what, r, want, by),
        }
    }

    fn done(self) {
        assert!(self.0.is_empty(), "{:#?}", self.0);
    }
}

fn asked(
    b: &Brep,
    edges: &[EdgeId],
    size: Size,
    section: Section,
    options: &BlendOptions,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], options, cx).map(|d| d.done.body)
}

/// `edges` rounded `r`.
fn round(b: &Brep, edges: &[EdgeId], r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let size = Size::Radius(mm(r));
    asked(
        b,
        edges,
        size,
        Section::Circle,
        &BlendOptions::default(),
        proofs,
    )
}

/// `edges` chamfered `d` each way.
fn chamfer(b: &Brep, edges: &[EdgeId], d: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let size = Size::Chamfer(Chamfer::Equal(mm(d)));
    asked(
        b,
        edges,
        size,
        Section::Chord,
        &BlendOptions::default(),
        proofs,
    )
}

/// `b` less the faces the points `at` lie nearest to, a sheet.
fn opened(b: &Brep, at: &[[f64; 3]]) -> Brep {
    let faces: Vec<FaceId> = at.iter().map(|&p| face_at(b, p3(p))).collect();
    with_cx(|cx| scx_local::remove_faces(b, &faces, cx).unwrap().done.body)
}

/// The midpoint rule of `f` over `[a, b]`.
fn summed(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    summed_in(200_000, (a, b), f)
}

/// The midpoint rule of `f` over `[a, b]` in `n` steps.
fn summed_in(n: u32, (a, b): (f64, f64), f: impl Fn(f64) -> f64) -> f64 {
    let step = (b - a) / f64::from(n);
    (0..n)
        .map(|i| f(a + (f64::from(i) + 0.5) * step))
        .sum::<f64>()
        * step
}

/// solidcore's `rounds_in_turns_that_overflow_round_every_asked_edge` (#37296): every edge of a
/// plate rounded by half its thickness beside a fin, a ledge and a block, whose uprights go
/// along, one of the fin's running past the fin's thickness.
///
/// The plate is its mid-plane's 70 x 50 rectangle swelled by 5: `35000 + 9500 pi / 3`. The fin,
/// the ledge past it and the block add 1600, 300 and 4096. Each of the block's four uprights, 16
/// long, takes `(1 - pi/4) 25` a unit of length, and so does the ledge's edge over its 5. The
/// fin's edge, 15 long above the ledge, is trimmed at its crease with x = -10: it takes 20 less
/// the integral of `sqrt(25 - t^2)` from 1 to 5, a unit of length. That round is wider than the fin's end,
/// 4, and keeps its far edge beside the other picks as alone (PF7336), where solidcore rolls past it: the ball
/// stands `sqrt(24)` along the other face, not 5, and takes `4 (5 - sqrt(24))` less.
#[test]
fn a_full_round_with_overflowing_uprights_rounds_every_edge() {
    let under = |u: f64| u / 2.0 * (25.0 - u * u).sqrt() + 12.5 * fmath::asin(u / 5.0);
    let square = (1.0 - FRAC_PI_4) * 25.0;
    let whole = 35_000.0 + 9500.0 * PI / 3.0 + 1600.0 + 300.0 + 4096.0;
    let on_block = 4.0 * 16.0 * square;
    let fin = 15.0 * (4.0 * 24.0_f64.sqrt() - (under(5.0) - under(1.0)));
    let posts =
        [[-40.0, -30.0], [40.0, -30.0], [40.0, 30.0], [-40.0, 30.0]].map(|[x, y]| [x, y, 5.0]);
    let mut rims = Vec::new();
    for z in [0.0, 10.0] {
        rims.extend([
            [0.0, -30.0, z],
            [0.0, 30.0, z],
            [-40.0, 0.0, z],
            [40.0, 0.0, z],
        ]);
    }
    let block_posts =
        [[30.0, 8.0], [30.0, -8.0], [14.0, 8.0], [14.0, -8.0]].map(|[x, y]| [x, y, 18.0]);
    let fin_post = [[-6.0, 10.0, 22.0]];
    let ledge_post = [[-3.0, 10.0, 12.5]];
    let mut b = block([-40.0, -30.0, 0.0], [80.0, 60.0, 10.0]);
    for (corner, size) in [
        ([-10.0, -10.0, 10.0], [4.0, 20.0, 20.0]),
        ([-10.0, -10.0, 10.0], [7.0, 20.0, 5.0]),
        ([14.0, -8.0, 10.0], [16.0, 16.0, 16.0]),
    ] {
        b = union(&b, &block(corner, size));
    }
    let cases = [
        (
            "uprights first",
            [&posts[..], &block_posts, &fin_post, &rims].concat(),
            on_block + fin,
        ),
        (
            "uprights last",
            [&block_posts[..], &fin_post, &rims, &posts].concat(),
            on_block + fin,
        ),
        (
            "the ledge's edge",
            [&posts[..], &rims, &ledge_post].concat(),
            5.0 * square,
        ),
    ];
    let mut wrong = Wrong::default();
    for (name, picks, takes) in cases {
        let edges = edges_at(&b, &picks);
        for proofs in MODES {
            let r = round(&b, &edges, 5.0, proofs);
            let what = format!("{name}, {proofs:?}");
            wrong.volume(&what, &r, whole - takes, 1e-4);
        }
    }
    wrong.done();
}

/// A shaft of radius 10 and height 30 whose seam lies at `seam` radians, less the flat `y >= 6`
/// over its top 12.
fn flatted_shaft(seam: f64) -> Brep {
    let f = frame(
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [fmath::cos(seam), fmath::sin(seam), 0.0],
    );
    let shaft = with_cx(|cx| scx_make::cylinder(&f, mm(10.0), mm(30.0), cx).unwrap().body);
    cut(&shaft, &block([-20.0, 6.0, 18.0], [40.0, 10.0, 13.0]))
}

/// solidcore's #36172: the round and the chamfer of a flat's upright edge beside the shaft's
/// seam keep the shaft below the flat, wherever the seam lies. The shaft less its flat is
/// `3000 pi - 12 (100 acos(0.6) - 48)`. The round's ball has its centre at `(sqrt(56), 5)` and
/// touches the flat at `(sqrt(56), 6)` and the wall 10/9 as far out as its centre: it takes
/// 0.0410225 mm^2 off the corner. The chamfer takes the triangle of the edge and its feet, each 1
/// along its face (round the wall by its arc, where solidcore's lies at the chord 1), and the
/// wall's segment between them.
#[test]
fn a_blend_beside_a_seam_keeps_the_rest_of_the_shaft() {
    let edge = fmath::asin(0.6);
    let part = 3000.0 * PI - 12.0 * (100.0 * fmath::acos(0.6) - 48.0);
    let foot = 10.0 * fmath::sin(edge - 0.1);
    let chamfered = part - 12.0 * (0.5 * (6.0 - foot) + 50.0 * (0.1 - fmath::sin(0.1)));
    let mut wrong = Wrong::default();
    for off in [-1.74, 1.74, -0.05, 0.05, -0.5, 0.5, -6.0, 6.0, 40.0, 180.0] {
        let b = flatted_shaft(edge + f64::to_radians(off));
        let e = edge_at(&b, [8.0, 6.0, 24.0]);
        for proofs in MODES {
            let what = |kind| format!("{kind}, seam {off} degrees on, {proofs:?}");
            let r = round(&b, &[e], 1.0, proofs);
            wrong.volume(&what("round"), &r, 8_887.531_428_649_721, 1e-5);
            let r = chamfer(&b, &[e], 1.0, proofs);
            wrong.volume(&what("chamfer"), &r, chamfered, 1e-5);
        }
    }
    wrong.done();
}

/// solidcore's #37689 and #38021: a round of a sheet that runs into a hole beside its edge keeps
/// every other face. solidcore refuses it. The sheet is a block with some faces taken off, and
/// the round of the closed block with the same faces taken off is the truth: the round is clear
/// of them all but at its two ends.
#[test]
fn a_sheet_round_into_a_hole_keeps_the_other_faces() {
    let front_hole = |[x, y, z]: [f64; 3], r: f64| {
        cut(
            &block([0.0; 3], [x, y, z]),
            &cylinder([x / 2.0, 3.0, -1.0], [0.0, 0.0, 1.0], r, z + 2.0),
        )
    };
    let plain = |s: [f64; 3]| block([0.0; 3], s);
    let mut wrong = Wrong::default();
    let cases = [
        (
            "one face off",
            front_hole([24.0, 24.0, 18.0], 1.7),
            vec![[12.0, 24.0, 9.0]],
            2.5,
        ),
        (
            "three faces off",
            front_hole([20.0, 20.0, 20.0], 2.0),
            vec![[1.0, 19.0, 20.0], [0.0, 18.0, 18.0], [20.0, 18.0, 18.0]],
            1.5,
        ),
        (
            "a narrow face used up",
            plain([20.0, 3.0, 20.0]),
            vec![[1.0, 3.0, 18.0]],
            3.0,
        ),
    ];
    for (name, solid, off, r) in cases {
        let sheet = opened(&solid, &off);
        let edge = |b: &Brep| edge_at(b, [1.0, 0.0, 0.0]);
        for proofs in MODES {
            let what = format!("{name}, {proofs:?}");
            let whole = round(&solid, &[edge(&solid)], r, proofs);
            println!(
                "closed {what}: {:?}",
                whole.as_ref().map(area).map_err(|e| format!("{e:.200}"))
            );
            match round(&sheet, &[edge(&sheet)], r, proofs) {
                Err(e) => println!("refused {what}: {e:.300}"),
                Ok(o) => {
                    let (got, faces) = (area(&o), o.faces().count());
                    println!("built {what}: area {got}, {faces} faces");
                    let Ok(whole) = whole else {
                        wrong.say(format!(
                            "{what}: built, area {got}, where the closed block is refused"
                        ));
                        continue;
                    };
                    let want = area(&opened(&whole, &off));
                    if (got - want).abs() > 1e-6 * want {
                        wrong.say(format!("{what}: area {got}, not {want}"));
                    }
                }
            }
        }
    }
    wrong.done();
}

/// solidcore's #37689, the case beside: rounds of 12 on both rims of a bar of radius 12 and
/// height 24 make it a ball, `2304 pi`, and take a small blind hole in its bottom with them (row
/// `PF9074`).
#[test]
fn rounds_that_make_a_bar_a_ball_take_its_blind_hole() {
    let b = cut(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0),
        &cylinder(
            [3.431_672_368_149_989, 5.186_705_272_574_194, -1.0],
            [0.0, 0.0, 1.0],
            0.24,
            2.06,
        ),
    );
    let rims = edges_at(&b, &[[-12.0, 0.0, 0.0], [-12.0, 0.0, 24.0]]);
    let mut wrong = Wrong::default();
    for proofs in MODES {
        let r = round(&b, &rims, 12.0, proofs);
        wrong.volume(&format!("{proofs:?}"), &r, 2304.0 * PI, 1e-4);
    }
    wrong.done();
}

/// solidcore's #38653: an L 7 high with a step 5 deep at x = 20, a boss on its lower ledge flush
/// with the wall y = 10 whose foot ends at x = `foot`, and the step's outer corner rounded 4.
fn stepped_block_with_flush_boss(foot: f64, square: bool, proofs: Proofs) -> Brep {
    let outline = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 15.0],
        [20.0, 15.0],
        [20.0, 10.0],
        [0.0, 10.0],
    ];
    let l = extrude_xy(polygon(&outline), Vec::new(), 0.0, 7.0);
    let boss = if square {
        block([foot - 6.0, 3.0, 5.0], [6.0, 7.0, 4.0])
    } else {
        cylinder(
            [foot - 12.0_f64.sqrt(), 3.0, 5.0],
            [0.0, 1.0, 0.0],
            4.0,
            7.0,
        )
    };
    let b = union(&l, &boss);
    round(&b, &[edge_at(&b, [20.0, 15.0, 3.5])], 4.0, proofs).unwrap()
}

/// solidcore's #38653: the round of 4 of the step's inner corner rolls onto the round of its
/// outer one, whose foot starts at `24 - sqrt(55) = 16.584`. The L is 500 mm^2, the first round
/// takes `16 - 4 pi` off it, and the second fills `2.5 sqrt(55) - 4` less two sectors of `4 pi`
/// together: `480 + 2.5 sqrt(55)`, and the boss above the top. A boss whose foot ends short of the
/// round is not in its way; one a little inside it lies in the flush wall the round leaves, and
/// changes nothing either (row `PF9074`).
#[test]
fn a_round_past_a_flush_boss_runs_onto_the_next_round() {
    let mut wrong = Wrong::default();
    for (square, section) in [
        (false, 16.0 * PI / 3.0 - 2.0 * 12.0_f64.sqrt()),
        (true, 12.0),
    ] {
        let want = 7.0 * (480.0 + 2.5 * 55.0_f64.sqrt() + section);
        for foot in [12.0, 15.96, 16.3, 16.5, 16.57, 16.6, 16.7] {
            for proofs in MODES {
                let b = stepped_block_with_flush_boss(foot, square, proofs);
                let r = round(&b, &[edge_at(&b, [20.0, 10.0, 3.5])], 4.0, proofs);
                let what = format!("square {square}, foot at {foot}, {proofs:?}");
                wrong.volume(&what, &r, want, 1e-6);
            }
        }
    }
    wrong.done();
}

/// A degree out of range is refused before a knot is counted with it, however large.
#[test]
fn a_law_of_a_degree_out_of_range_is_refused() {
    let b = block([0.0; 3], [1.0; 3]);
    let from = vertex_at(&b, [0.0; 3]);
    let rolling = LawRound::RollingBall;
    let (knots, radii) = ([0.0, 1.0], [mm(0.1)]);
    for degree in [0, 4, usize::MAX] {
        for (knots, radii) in [(&knots[..], &radii[..]), (&[], &[])] {
            let law = EdgeLaw::bspline(Measure::Radius, rolling, degree, knots, radii, from);
            let refused = matches!(law, Err(SizeError::LawKnots { degree: d, .. }) if d == degree);
            assert!(refused, "{degree}, {} knots: {law:?}", knots.len());
        }
    }
}

/// solidcore's #38560: a law of degree 2 needs each end knot three times. Given four times, the
/// outermost control radius there has no effect, and the round is the shorter law's.
#[test]
fn a_law_with_an_end_knot_too_many_is_the_law_without_it() {
    let b = union(
        &block([-12.243, -60.0, 0.0], [24.486, 120.0, 10.0]),
        &block([-12.243, 0.0, 10.0], [24.486, 60.0, 30.0]),
    );
    let e = edge_at(&b, [0.0, 0.0, 10.0]);
    let from = vertex_at(&b, [-12.243, 0.0, 10.0]);
    let law = |knots: &[f64], radii: &[f64]| {
        let radii: Vec<_> = radii.iter().map(|&r| mm(r)).collect();
        EdgeLaw::bspline(
            Measure::Radius,
            LawRound::RollingBall,
            2,
            knots,
            &radii,
            from,
        )
    };
    let short = law(
        &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        &[0.6, 2.417, 0.9, 2.081],
    )
    .unwrap();
    let cases: [(&str, &[f64], &[f64]); 4] = [
        (
            "start",
            &[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
            &[2.35, 0.6, 2.417, 0.9, 2.081],
        ),
        (
            "end",
            &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0],
            &[0.6, 2.417, 0.9, 2.081, 2.351],
        ),
        (
            "both",
            &[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0],
            &[2.35, 0.6, 2.417, 0.9, 2.081, 2.351],
        ),
        (
            "two too many at the start",
            &[0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
            &[9.0, 2.35, 0.6, 2.417, 0.9, 2.081],
        ),
    ];
    for (at, knots, radii) in cases {
        assert_eq!(law(knots, radii).unwrap(), short, "{at}");
    }
    let size = Size::Law(std::sync::Arc::new(short));
    for proofs in MODES {
        let r = asked(
            &b,
            &[e],
            size.clone(),
            Section::Circle,
            &BlendOptions::default(),
            proofs,
        );
        let added = vol(&r.unwrap()) - vol(&b);
        assert!((added - 13.05).abs() < 0.1, "{proofs:?}: {added}");
    }
}

/// solidcore's #38561: both long edges of a step 7.728 high rounded 7.307, more than half its
/// height, with a hole of 0.17 down through the step at `hole` from the front. The top edge's
/// round takes the wall away from 0.421 above the floor, and the foot's rolls on over it. The
/// part is its section times its length less the hole's column. solidcore refuses the hole whose
/// mouth lies where the two rounds meet.
#[test]
fn both_rounds_of_a_low_step_are_whole_beside_a_hole() {
    let r = 7.307_f64;
    let (top_y, top_z, foot_z) = (8.114 + r, 17.728 - r, 10.0 + r);
    let foot_y = top_y - (4.0 * r * r - (foot_z - top_z) * (foot_z - top_z)).sqrt();
    let height = |y: f64| {
        if y < foot_y {
            10.0
        } else if y < (foot_y + top_y) / 2.0 {
            foot_z - (r * r - (y - foot_y) * (y - foot_y)).sqrt()
        } else if y < top_y {
            top_z + (r * r - (top_y - y) * (top_y - y)).sqrt()
        } else {
            17.728
        }
    };
    let step = union(
        &block([0.0; 3], [30.0, 20.0, 10.0]),
        &block([0.0, 8.114, 10.0], [30.0, 11.886, 7.728]),
    );
    let whole = 30.0 * summed(0.0, 20.0, height);
    let mut wrong = Wrong::default();
    for hole in [
        None,
        Some(8.728),
        Some(9.6),
        Some(14.0),
        Some(5.0),
        Some(8.3),
    ] {
        let (b, column) = hole.map_or_else(
            || (step.clone(), 0.0),
            |y| {
                let drill = cylinder([17.0, y, -20.0], [0.0, 0.0, 1.0], 0.17, 60.0);
                let across = |a: f64| {
                    height(y + 0.17 * fmath::sin(a)) * 2.0 * fmath::powi(0.17 * fmath::cos(a), 2)
                };
                (cut(&step, &drill), summed(-PI / 2.0, PI / 2.0, across))
            },
        );
        let edges = edges_at(&b, &[[5.0, 8.114, 10.0], [5.0, 8.114, 17.728]]);
        for proofs in MODES {
            let what = format!("hole {hole:?}, {proofs:?}");
            let r = round(&b, &edges, r, proofs);
            // a hole's mouth within 0.08 of the line where the rounds meet, or through the riser
            if matches!(hole, Some(8.728 | 8.3)) {
                wrong.volume_or_refused(&what, &r, whole - column, 1e-3);
            } else {
                wrong.volume(&what, &r, whole - column, 1e-3);
            }
        }
    }
    wrong.done();
}

/// solidcore's #37358: the rounds of two upright edges that share no face, on a block `length` x
/// `width` x 20, each running past its faces. Each leaves, at `y` from the front, the block up to
/// its own circle; past the radius where the two circles meet inside the block, what is left is
/// what both leave. solidcore refuses those. A round wider than the faces `width` wide alone keeps their far
/// edge (PF7336, where solidcore rolls past): its ball stands `sqrt(r^2 - (r - width)^2)` in along `length`. Where
/// that is past the block too, no ball holds an edge and it rolls past both.
#[test]
fn rounds_of_opposite_edges_that_run_into_each_other_are_right_or_refused() {
    let mut wrong = Wrong::default();
    for (length, width, radii) in [
        (
            40.0,
            30.0,
            &[35.0, 38.9, 39.0, 56.0, 58.0, 59.49, 60.0, 70.0, 100.0][..],
        ),
        (60.0, 20.0, &[50.0, 50.1, 70.0]),
        (30.0, 30.0, &[30.0, 30.1, 42.0]),
    ] {
        let b = block([0.0; 3], [length, width, 20.0]);
        let edges = edges_at(&b, &[[length, 0.0, 10.0], [0.0, width, 10.0]]);
        for &r in radii {
            // how far from its own side a corner's circle stands at `t` from the corner's end
            let kept = (r * r - (r - width.min(r)) * (r - width.min(r))).sqrt();
            let deep = if kept <= length { kept } else { r };
            let reach = |t: f64| {
                if t < r {
                    (deep - (r * r - (r - t) * (r - t)).sqrt()).max(0.0)
                } else {
                    0.0
                }
            };
            let left = |y: f64| (length - reach(y) - reach(width - y)).max(0.0);
            let want = 20.0 * summed(0.0, width, left);
            for proofs in MODES {
                let what = format!("{length} x {width}, {r}, {proofs:?}, want {want}");
                wrong.volume_or_refused(&what, &round(&b, &edges, r, proofs), want, 1e-3);
            }
        }
    }
    wrong.done();
}

/// solidcore's `a_round_wider_than_a_low_step_takes_nothing_off_a_peg_on_its_side` (#37427), with
/// scx's answer for the peg: the round of 1 on a step 0.2 high keeps the whole peg and the
/// material behind it (`tests/pin_c28_low_step.rs` says why), one solid. Keeping the foot, the
/// round's section is its arc down to the floor and the wall is taken up to it.
#[test]
fn a_round_wider_than_a_low_step_notches_no_peg_on_its_side() {
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 20.0],
        [10.0, 20.0],
        [10.0, 20.2],
        [0.0, 20.2],
    ];
    let bare = extrude_xy(polygon(&pts), Vec::new(), 0.0, 10.0);
    let pegged = union(&bare, &block([9.9, 20.05, 5.0], [0.6, 0.1, 1.0]));
    let mut wrong = Wrong::default();
    for overflow in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        let options = BlendOptions {
            edge_overflow: overflow,
            ..BlendOptions::default()
        };
        for proofs in MODES {
            let taken = |b: &Brep| {
                let e = edge_at(b, [10.0, 20.2, 2.0]);
                asked(
                    b,
                    &[e],
                    Size::Radius(mm(1.0)),
                    Section::Circle,
                    &options,
                    proofs,
                )
            };
            let what = format!("{overflow:?}, {proofs:?}");
            let plain = taken(&bare).unwrap();
            // the peg past the wall is whole, and nothing else than the bare round's is taken
            match taken(&pegged) {
                Err(e) => wrong.say(format!("{what}: refused {e:.300}")),
                Ok(o) => {
                    sound(&what, &o);
                    let past = block([10.0, 20.0, 4.0], [2.0, 1.0, 3.0]);
                    let peg = vol(&common(&o, &past));
                    let lost = vol(&plain) + 0.05 - vol(&o);
                    println!("{what}: past the wall {peg}, less than bare and peg by {lost}");
                    if (peg - 0.05).abs() > 1e-9 || lost > 1e-9 {
                        wrong.say(format!("{what}: past the wall {peg}, lost {lost}"));
                    }
                }
            }
        }
    }
    wrong.done();
}

/// solidcore's #38102: a block with a wall on it, and a hole of radius 1 whose axis stands `off`
/// from the wall, from z = -3 up to `top`: it nicks the wall by `1 - off`.
fn wall_with_hole_beside(off: f64, top: f64) -> Brep {
    let part = union(
        &block([0.0, -40.0, -12.0], [30.0, 65.0, 12.0]),
        &block([0.0; 3], [30.0, 25.0, 22.0]),
    );
    cut(
        &part,
        &cylinder([10.0, -off, -3.0], [0.0, 0.0, 1.0], 1.0, 3.0 + top),
    )
}

/// The volume of [`wall_with_hole_beside`] with its foot rounded `r` past the open hole: the part
/// is `39900 - 3 pi` less the nick, the round adds its section over 30 less the hole's column.
fn beside_nick(off: f64, top: f64, r: f64) -> f64 {
    let nick = if off < 1.0 {
        fmath::acos(off) - off * (1.0 - off * off).sqrt()
    } else {
        0.0
    };
    let raised = |u: f64| {
        if u < r {
            r - (r * r - (r - u) * (r - u)).sqrt()
        } else {
            0.0
        }
    };
    // over the hole's far side from the wall, u = off - cos t past the wall
    let first = if off < 1.0 { fmath::acos(off) } else { 0.0 };
    let column = summed(first, PI, |t| {
        raised(off - fmath::cos(t)) * 2.0 * fmath::powi(fmath::sin(t), 2)
    });
    39_900.0 - 3.0 * PI - nick * top + (1.0 - FRAC_PI_4) * r * r * 30.0 - column
}

/// solidcore's #38102: the round of a foot a hole parts keeps the hole open, however little the
/// hole nicks the wall. The part is `39900 - 3 pi` less the nick's `(acos a - a sqrt(1 - a^2))`
/// times its height; the round adds `(1 - pi/4) r^2 30` less the hole's column through it, the
/// round's height summed over the hole's width at each distance from the wall. A hole clear of the
/// wall is run over the same way.
#[test]
fn a_round_beside_a_hole_that_nicks_the_wall_keeps_the_hole() {
    let mut wrong = Wrong::default();
    for (off, top, r) in [
        (0.998, 0.4, 3.0),
        (0.998, 0.4, 5.0),
        (0.998, 0.4, 5.776),
        (0.999, 0.4, 5.776),
        (0.998, 2.0, 3.0),
        (0.995, 0.4, 5.0),
        (0.99, 0.4, 3.0),
        (0.9, 0.4, 3.0),
        (0.5, 0.4, 3.0),
        (1.002, 0.4, 3.0),
        (1.2, 0.4, 3.0),
    ] {
        let b = wall_with_hole_beside(off, top);
        let mut foot = edges_at(&b, &[[3.0, 0.0, 0.0], [25.0, 0.0, 0.0]]);
        foot.dedup();
        let want = beside_nick(off, top, r);
        for proofs in MODES {
            let what = format!("off {off}, top {top}, round {r}, {proofs:?}");
            let made = round(&b, &foot, r, proofs);
            if off < 0.99 {
                wrong.volume_or_refused(&what, &made, want, 2e-3);
            } else {
                wrong.volume(&what, &made, want, 2e-3);
            }
            if let Ok(o) = &made {
                for z in [-2.9, -0.2, 0.05] {
                    if classify(o, [10.0, -off, z]) != Where::Outside {
                        wrong.say(format!("{what}: filled at z {z}"));
                    }
                }
            }
        }
    }
    // the same foot, the part turned about an axis square to none of its faces
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let (off, r) = (0.998, 3.0);
    let b = moved(&wall_with_hole_beside(off, 0.4), &turn);
    let foot = [[3.0, 0.0, 0.0], [25.0, 0.0, 0.0]].map(|p| {
        let q = turn.apply(p3(p));
        edge_at(&b, [q.x, q.y, q.z])
    });
    let made = round(&b, &foot, r, Proofs::Sample);
    wrong.volume_or_refused("turned", &made, 39_945.727_623_7, 2e-3);
    // the part 4.5 thick under the foot, where a column four radii long comes out below it: built as
    // it lies and turned alike
    let thin = cut(
        &wall_with_hole_beside(off, 0.4),
        &block([-1.0, -41.0, -13.0], [32.0, 67.0, 8.5]),
    );
    for (what, turn) in [("thin", Affine::IDENTITY), ("thin, turned", turn)] {
        let b = moved(&thin, &turn);
        let foot = [[3.0, 0.0, 0.0], [25.0, 0.0, 0.0]].map(|p| {
            let q = turn.apply(p3(p));
            edge_at(&b, [q.x, q.y, q.z])
        });
        let made = round(&b, &foot, r, Proofs::Sample);
        if made.is_err() {
            wrong.say(format!("{what}: refused"));
        }
        let truth = 39_945.727_623_7 - 30.0 * 65.0 * 7.5;
        wrong.volume_or_refused(what, &made, truth, 2e-3);
    }
    wrong.done();
}

/// The same foot with the hole's nick a little under and over the zone, 1e-5, and over the gap
/// the slab stands behind the wall, 0.003 for a round of 3; the part as it is, moved, and turned.
/// Under the zone refused as unsupported, or right with the hole open; over it always right.
#[test]
fn a_nick_about_the_zone_and_the_slab_s_gap_never_fills_the_hole() {
    let axis = Vec3::new(1.0, 2.0, 3.0);
    let turn = Affine::rotation(Point3::new(7.0, -3.0, 2.0), axis, 0.7).unwrap();
    let places = [
        ("as it is", Affine::IDENTITY),
        ("moved", Affine::translation(Vec3::new(123.4, -56.7, 8.9))),
        ("turned", turn),
    ];
    let mut wrong = Wrong::default();
    for nick in [
        5e-6, 9.9e-6, 1.01e-5, 2e-5, 0.0029, 0.002_995, 0.003_005, 0.003_02, 0.0031,
    ] {
        let off = 1.0 - nick;
        let plain = wall_with_hole_beside(off, 0.4);
        for (place, map) in &places {
            let b = moved(&plain, map);
            let put = |p: [f64; 3]| {
                let q = map.apply(p3(p));
                [q.x, q.y, q.z]
            };
            let foot = [[3.0, 0.0, 0.0], [25.0, 0.0, 0.0]].map(put);
            let mut foot = edges_at(&b, &foot);
            foot.dedup();
            for proofs in MODES {
                let what = format!("nick {nick}, {place}, {proofs:?}");
                let made = round(&b, &foot, 3.0, proofs);
                match &made {
                    // within the zone the hole only touches the wall
                    Err(e) if nick < 1e-5 && e.kind() == ErrorKind::Unsupported => {}
                    _ => wrong.volume(&what, &made, beside_nick(off, 0.4, 3.0), 2e-3),
                }
                if let Ok(o) = &made {
                    for z in [-2.9, -0.2, 0.05] {
                        if classify(o, put([10.0, -off, z])) != Where::Outside {
                            wrong.say(format!("{what}: filled at z {z}"));
                        }
                    }
                }
            }
        }
    }
    wrong.done();
}

/// solidcore's #38102: one piece of that foot rounded alone leaves the other sharp, and a chamfer
/// of both never closes the hole; refused, or with the hole open and the other piece sharp.
#[test]
fn a_blend_beside_a_nicking_hole_leaves_the_hole_and_the_other_piece() {
    let mut wrong = Wrong::default();
    for off in [0.99, 0.998, 0.999] {
        let b = wall_with_hole_beside(off, 0.4);
        let foot = edges_at(&b, &[[3.0, 0.0, 0.0], [25.0, 0.0, 0.0]]);
        let probes = [[3.0, -0.3, 0.3], [25.0, -0.3, 0.3]];
        for proofs in MODES {
            let chamfered = chamfer(&b, &foot, 3.0, proofs);
            let mut made = vec![("chamfer".to_owned(), chamfered, [Where::Inside; 2])];
            for picked in 0..2 {
                let mut at = [Where::Outside; 2];
                at[picked] = Where::Inside;
                let one = round(&b, &foot[picked..=picked], 3.0, proofs);
                made.push((format!("piece {picked}"), one, at));
            }
            for (what, r, at) in made {
                let what = format!("{what}, off {off}, {proofs:?}");
                match r {
                    Err(e) => println!("refused {what}: {e:.300}"),
                    Ok(o) => {
                        println!("built {what}: {}", vol(&o) - vol(&b));
                        sound(&what, &o);
                        let open = [9.6, 10.0, 10.4]
                            .iter()
                            .all(|&x| classify(&o, [x, -off, -0.1]) == Where::Outside);
                        let got = probes.map(|p| classify(&o, p));
                        if !open || got != at {
                            wrong.say(format!("{what}: hole open {open}, pieces {got:?}"));
                        }
                    }
                }
            }
        }
    }
    wrong.done();
}

/// solidcore's #38357: a round of 3 at a step's foot over a boss of radius 0.5 whose axis is
/// `off` from the wall keeps what of the boss stands out of it, down to a sliver at the rim. The
/// round adds `(1 - pi/4) 9 * 40` less the part of the boss under it, the lower of the boss's
/// height and the round's summed over its circle.
#[test]
fn a_round_keeps_the_piece_of_a_short_boss_that_stands_out() {
    let step = union(
        &block([0.0; 3], [40.0, 30.0, 20.0]),
        &block([0.0, 0.0, 20.0], [40.0, 10.0, 10.0]),
    );
    let mut wrong = Wrong::default();
    for (off, height) in [
        (1.0, 0.6),
        (1.0, 0.42),
        (1.0, 0.4),
        (1.0, 0.9),
        (1.0, 1.5),
        (1.3, 0.3),
        (2.0, 0.3),
        (2.8, 0.3),
    ] {
        let b = union(
            &step,
            &cylinder([20.0, 10.0 + off, 20.0], [0.0, 0.0, 1.0], 0.5, height),
        );
        let foot = edge_at(&b, [5.0, 10.0, 20.0]);
        let raised = |u: f64| {
            if u < 3.0 {
                3.0 - (9.0 - (3.0 - u) * (3.0 - u)).sqrt()
            } else {
                0.0
            }
        };
        let under = summed(0.0, PI, |a| {
            height.min(raised(off - 0.5 * fmath::cos(a))) * 0.5 * fmath::powi(fmath::sin(a), 2)
        });
        let want = vol(&b) + (1.0 - FRAC_PI_4) * 360.0 - under;
        for proofs in MODES {
            let what = format!("{off} from the wall, {height} high, {proofs:?}");
            wrong.volume(&what, &round(&b, &[foot], 3.0, proofs), want, 1e-5);
        }
    }
    wrong.done();
}

/// solidcore's #38357: a wide curvature-continuous round over a low pin is the round first and
/// the pin after, or refused.
#[test]
fn a_wide_g2_round_over_a_low_pin_loses_nothing_of_itself() {
    let step = union(
        &block([0.0, -300.0, 0.0], [400.0, 300.0, 120.0]),
        &block([0.0, -100.0, 120.0], [400.0, 100.0, 140.0]),
    );
    let section = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let g2 = |b: &Brep, d: f64, proofs| {
        let e = edge_at(b, [70.0, -100.0, 120.0]);
        asked(
            b,
            &[e],
            Size::Radius(mm(d)),
            section,
            &BlendOptions::default(),
            proofs,
        )
    };
    let mut wrong = Wrong::default();
    for (r, off, height, size) in [
        (14.8153, 39.5536, 0.50655, 57.9),
        (12.3618, 21.9595, 9.59292, 56.5),
        (15.3808, 19.0833, 12.78538, 58.2),
    ] {
        let pin = cylinder(
            [200.0, -100.0 - off, 100.0],
            [0.0, 0.0, 1.0],
            r,
            20.0 + height,
        );
        let b = union(&step, &pin);
        for proofs in MODES {
            let want = vol(&union(&g2(&step, size, proofs).unwrap(), &pin));
            let what = format!("a pin of {r}, {proofs:?}");
            wrong.volume_or_refused(&what, &g2(&b, size, proofs), want, 1e-7 * want);
        }
    }
    wrong.done();
}

/// solidcore's #39480: a ball of radius 17.4 cut flat at 7, a post of radius 3 on the flat 4
/// inside the rim, in the direction `degrees` from x, and the rim rounded 2: the rim is one edge
/// or two, parted at the ball's seam. The round goes round the whole rim, and is the round
/// without the post with the part's material under the post given back.
#[test]
fn a_ball_flat_round_into_a_post_goes_round_the_whole_rim() {
    let (r, flat) = (17.4_f64, 7.0_f64);
    let rho = (r * r - flat * flat).sqrt();
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let ball = with_cx(|cx| scx_make::sphere(&f, mm(r), cx).unwrap().body);
    let start = cut(&ball, &block([-20.0, -20.0, flat], [40.0, 40.0, 20.0]));
    let rim = |b: &Brep| -> Vec<EdgeId> {
        let mut rim: Vec<EdgeId> = (0..24)
            .map(|i| f64::to_radians(f64::from(i) * 15.0 + 7.3))
            .map(|a| edge_at(b, [rho * fmath::cos(a), rho * fmath::sin(a), flat]))
            .collect();
        rim.sort();
        rim.dedup();
        rim
    };
    let mut wrong = Wrong::default();
    for proofs in MODES {
        let alone = round(&start, &rim(&start), 2.0, proofs).unwrap();
        for degrees in [0.0, 45.0, 60.0, 100.0, 150.0, 180.0, 200.0, 240.0, 300.0] {
            let a = f64::to_radians(degrees);
            let at = [(rho - 4.0) * fmath::cos(a), (rho - 4.0) * fmath::sin(a)];
            let post =
                |low: f64| cylinder([at[0], at[1], flat - low], [0.0, 0.0, 1.0], 3.0, 6.0 + low);
            let part = union(&start, &post(0.0));
            let want = vol(&union(&alone, &common(&part, &post(4.0))));
            let what = format!("post at {degrees}, {proofs:?}");
            wrong.volume(&what, &round(&part, &rim(&part), 2.0, proofs), want, 1e-5);
        }
    }
    wrong.done();
}

/// solidcore's #36213: a radius law 1.5, `m`, 3 at 0, 0.5 and 1 along a 40 edge of a 60 x 40 x 25
/// box keeps its corner at 0.5 however slight: `m = 2.25` is the straight line. The box less what
/// the balls leave outside, summed by a separate program (solidcore's), and one face a side of a
/// peak, with the corner ball's zone between them at a dip.
#[test]
fn a_slight_corner_in_a_radius_law_is_kept() {
    let b = block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]);
    let e = edge_at(&b, [-30.0, 0.0, 25.0]);
    let from = vertex_at(&b, [-30.0, -20.0, 25.0]);
    let mut wrong = Wrong::default();
    for ([r0, m, r1], at, want, by, faces) in [
        ([1.5, 2.25, 3.0], 0.5, 59_954.954_91, 2e-3, 7),
        ([1.5, 2.255, 3.0], 0.5, 59_954.858_24, 2e-3, 8),
        ([1.5, 2.26, 3.0], 0.5, 59_954.761_42, 2e-3, 8),
        ([1.5, 2.31, 3.0], 0.5, 59_953.785_39, 2e-3, 8),
        ([1.5, 2.245, 3.0], 0.5, 59_955.051_47, 2e-3, 9),
        ([1.5, 2.24, 3.0], 0.5, 59_955.147_87, 2e-3, 9),
        ([1.5, 2.19, 3.0], 0.5, 59_956.104_11, 2e-3, 9),
        ([1.5, 1.949_16, 3.0], 0.3, 59_954.970_01, 1e-4, 9),
    ] {
        let law = EdgeLaw::bspline(
            Measure::Radius,
            LawRound::RollingBall,
            1,
            &[0.0, 0.0, at, 1.0, 1.0],
            &[mm(r0), mm(m), mm(r1)],
            from,
        )
        .unwrap();
        let size = Size::Law(std::sync::Arc::new(law));
        for proofs in MODES {
            let what = format!("{m} at {at}, {proofs:?}");
            let r = asked(
                &b,
                &[e],
                size.clone(),
                Section::Circle,
                &BlendOptions::default(),
                proofs,
            );
            wrong.volume(&what, &r, want, by);
            let got = r.map_or(0, |o| o.faces().count());
            if got != faces {
                wrong.say(format!("{what}: {got} faces, not {faces}"));
            }
        }
    }
    wrong.done();
}

/// A law's corner within the ball's lean of the edge's end (solidcore's
/// `a_variable_round_whose_split_at_a_slight_law_corner_fails_is_built_as_before`, #36213, which
/// builds the first one smoothly through its corner): the curve the round's two sides meet on
/// would run past the end face. Refused, or what the balls leave, summed by the helper; 1 mm in
/// it is built.
#[test]
fn a_law_corner_at_the_edge_s_end_is_right_or_refused() {
    let b = block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]);
    let e = edge_at(&b, [-30.0, 0.0, 25.0]);
    let from = vertex_at(&b, [-30.0, -20.0, 25.0]);
    let mut wrong = Wrong::default();
    for ([r0, m, r1], at, builds) in [
        ([3.0, 2.998_54, 1.5], 0.001, false),
        ([3.0, 2.99, 1.5], 0.001, false),
        ([3.0, 3.01, 1.5], 0.001, false),
        ([3.0, 2.99, 1.5], 0.003, false),
        ([3.0, 2.9, 1.5], 0.005, false),
        ([3.0, 3.1, 1.5], 0.01, false),
        ([3.0, 2.9, 2.9], 0.005, false),
        ([3.0, 2.95, 1.5], 0.025, true),
        ([3.0, 3.05, 1.5], 0.025, true),
        ([1.5, 2.95, 3.0], 0.975, true),
        ([1.5, 2.99, 3.0], 0.999, false),
    ] {
        let radii = [mm(r0), mm(m), mm(r1)];
        let knots = [0.0, 0.0, at, 1.0, 1.0];
        let law = EdgeLaw::bspline(
            Measure::Radius,
            LawRound::RollingBall,
            1,
            &knots,
            &radii,
            from,
        );
        let size = Size::Law(std::sync::Arc::new(law.unwrap()));
        let radius = |t: f64| {
            if t < at {
                r0 + (m - r0) * t / at
            } else {
                m + (r1 - m) * (t - at) / (1.0 - at)
            }
        };
        let taken = removed_by_balls(40.0, &radius, &|_, _| f64::INFINITY, &[at]);
        // the helper's own accuracy, the one it is used at everywhere: its panels do not break
        // where the round's two sides meet, off the corner's station
        let (want, by) = (60_000.0 - taken, 1e-4 * taken);
        for proofs in MODES {
            let what = format!("{r0}, {m}, {r1} at {at}, {proofs:?}");
            let r = asked(
                &b,
                &[e],
                size.clone(),
                Section::Circle,
                &BlendOptions::default(),
                proofs,
            );
            if builds {
                wrong.volume(&what, &r, want, by);
            } else {
                wrong.volume_or_refused(&what, &r, want, by);
            }
        }
    }
    wrong.done();
}

/// The rib of [`a_blend_beside_a_seam_keeps_the_rest_of_the_shaft`]'s report: a rib 11 wide and
/// 12 high running from a boss of radius 10 and height 20 to x = 35, on a plate, its upright edge
/// at the boss rounded 1.5. The ball's centre is at y = 7, `c = sqrt(11.5^2 - 49)` from the boss's
/// axis: between the boss, the rib's side and its circle it adds one section all the way up.
#[test]
fn a_round_of_a_ribs_root_beside_the_seam_keeps_the_boss() {
    let c = (11.5_f64 * 11.5 - 49.0).sqrt();
    let boss = summed(5.5, 7.0, |y| {
        let ball = c - (2.25 - (7.0 - y) * (7.0 - y)).sqrt();
        let wall = (100.0 - y * y).sqrt();
        // past the ball's foot on the boss, at 10/11.5 of its centre's height, nothing
        if y < 70.0 / 11.5 {
            (ball - wall).max(0.0)
        } else {
            0.0
        }
    });
    let mut wrong = Wrong::default();
    for off in [-1.5_f64, 1.5, 0.2, -0.2, 90.0] {
        let seam = fmath::asin(0.55) + off.to_radians();
        let f = frame(
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [fmath::cos(seam), fmath::sin(seam), 0.0],
        );
        let post = with_cx(|cx| scx_make::cylinder(&f, mm(10.0), mm(20.0), cx).unwrap().body);
        let plate = extrude_xy(
            polygon(&[[-20.0, -20.0], [40.0, -20.0], [40.0, 20.0], [-20.0, 20.0]]),
            Vec::new(),
            -5.0,
            0.0,
        );
        let part = union(
            &union(&plate, &post),
            &block([0.0, -5.5, 0.0], [35.0, 11.0, 12.0]),
        );
        let e = edge_at(&part, [69.75_f64.sqrt(), 5.5, 6.0]);
        for proofs in MODES {
            let r = round(&part, &[e], 1.5, proofs);
            let what = format!("seam {off} on, {proofs:?}");
            wrong.volume(&what, &r, vol(&part) + 12.0 * boss, 1e-3);
        }
    }
    wrong.done();
}

/// The rib 12 wide and 12 high of solidcore's #36240, running from a boss of radius 10 and height
/// 20 to x = 35, one top edge rounded, the boss's seam between that edge's corner on the boss and
/// the end of the round's contact line. solidcore built it from 0b976da3bc and refuses it again
/// since e5dbdcde30 (its #40667), so its corpus no longer holds the case. The round takes
/// `r - sqrt(r^2 - (y - 6 + r)^2)` off the height, over the rib's length outside the boss.
#[test]
fn a_ribs_top_edge_rounds_with_the_boss_seam_beside_it() {
    let long = |y: f64| 35.0 - (100.0 - y * y).sqrt();
    let whole = 2000.0 * PI + 24.0 * summed(0.0, 6.0, long);
    let mut wrong = Wrong::default();
    // 0.6131 is the report's, between the corner (0.6435) and the contact's end for both sizes;
    // the mirror image has the seam and the edge on the other side; at 2.5 nothing lies near it
    for (seam, side) in [(0.6131_f64, 1.0), (-0.6131, -1.0), (2.5, 1.0)] {
        let f = frame(
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [fmath::cos(seam), fmath::sin(seam), 0.0],
        );
        let post = with_cx(|cx| scx_make::cylinder(&f, mm(10.0), mm(20.0), cx).unwrap().body);
        let part = union(&post, &block([0.0, -6.0, 0.0], [35.0, 12.0, 12.0]));
        let e = edge_at(&part, [22.0, 6.0 * side, 12.0]);
        for r in [1.0_f64, 2.0] {
            let taken = summed(6.0 - r, 6.0, |y| {
                let over = y - 6.0 + r;
                long(y) * (r - (r * r - over * over).sqrt())
            });
            for proofs in MODES {
                let what = format!("seam {seam}, r {r}, {proofs:?}");
                let (want, made) = (whole - taken, round(&part, &[e], r, proofs));
                if let Ok(o) = &made {
                    // the shells of each solid: a cavity would be a second one
                    let solids = o.regions().filter(|q| q.is_solid());
                    let shells: Vec<_> = solids.map(|q| q.shells().count()).collect();
                    if shells != [1] {
                        wrong.say(format!("{what}: solids with {shells:?} shells"));
                    }
                }
                wrong.volume(&what, &made, want, 1e-8 * want);
            }
        }
    }
    wrong.done();
}

/// solidcore's #38653, a size table (row `PF9074`): the foot of the flush boss anywhere under the
/// second round, for four radii. With both rounds `r` the second's foot is at
/// `20 + r - sqrt(4 r^2 - (2 r - 5)^2)`: the balls' centres stand `2 r` apart, `2 r - 5` of it
/// across the step. On nets the round past the boss is refused by name.
#[test]
fn a_round_onto_a_round_passes_a_flush_boss_at_every_foot() {
    let mut wrong = Wrong::default();
    for r in [3.0_f64, 3.5, 4.0, 4.5] {
        let up = 2.0 * r - 5.0;
        let along = (4.0 * r * r - up * up).sqrt();
        let foot = 20.0 + r - along;
        // the section over y = 10 between the two centres: the foot's circle, then the top's
        let mid = foot + along / 2.0;
        let height = |x: f64| {
            if x < mid {
                r - (r * r - (x - foot) * (x - foot)).sqrt()
            } else if x < 20.0 + r {
                5.0 - r + (r * r - (20.0 + r - x) * (20.0 + r - x)).max(0.0).sqrt()
            } else {
                5.0
            }
        };
        let section = 400.0 + summed(foot, 40.0, height);
        for inside in [-1.0, 0.0101, 0.016, 0.116, 0.5, 1.5, 3.0] {
            let end = foot + inside;
            let l = extrude_xy(
                polygon(&[
                    [0.0, 0.0],
                    [40.0, 0.0],
                    [40.0, 15.0],
                    [20.0, 15.0],
                    [20.0, 10.0],
                    [0.0, 10.0],
                ]),
                Vec::new(),
                0.0,
                7.0,
            );
            let b = union(&l, &block([end - 6.0, 3.0, 5.0], [6.0, 7.0, 4.0]));
            let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
            for (form, b) in [("as made", &b), ("net", &net)] {
                for proofs in MODES {
                    let what = format!("{r}, {inside} inside, {form}, {proofs:?}");
                    let first = round(b, &[edge_at(b, [20.0, 15.0, 3.5])], r, proofs).unwrap();
                    let got = round(&first, &[edge_at(&first, [20.0, 10.0, 3.5])], r, proofs);
                    let want = 7.0 * section + 6.0 * 7.0 * 2.0;
                    if form == "net" {
                        wrong.volume_or_refused(&what, &got, want, 1e-4);
                    } else {
                        wrong.volume(&what, &got, want, 1e-4);
                    }
                }
            }
        }
    }
    wrong.done();
}

/// How far in from its end face a round of `r` on the rim of a bar of radius 12 stands at `rho` from
/// the axis: naught on what it leaves of the face.
fn round_height(r: f64, rho: f64) -> f64 {
    let t = (rho - (12.0 - r)).max(0.0);
    r - (r * r - t * t).max(0.0).sqrt()
}

/// `f` of the distance from the bar's axis over the disc of radius `r` at `off` from it.
fn over_disc(off: f64, r: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 400_u32;
    let (dr, da) = (r / f64::from(n), PI / f64::from(n));
    let mut sum = 0.0;
    for i in 0..n {
        let s = (f64::from(i) + 0.5) * dr;
        for j in 0..n {
            let a = (f64::from(j) + 0.5) * da;
            sum += f((off * off + s * s + 2.0 * off * s * fmath::cos(a)).sqrt()) * s;
        }
    }
    2.0 * sum * dr * da
}

/// solidcore's #37689, a size table (row `PF9074`): a bar of radius 12 and height 24, a hole in
/// its bottom, rounded on both rims or that one, as wide as the bar and a little less. The ball as
/// wide as the bar stands still on the axis, where the trace has no station of it: scx left the
/// hole in the band and named 5.53, the way to the hole, as the size that fits. The part is the
/// bar's section turned about its axis less the hole's column inside it, as solidcore's is. On a
/// net the ball that stands still is refused by name.
#[test]
fn a_round_as_wide_as_the_bar_takes_the_holes_of_its_end() {
    let mut wrong = Wrong::default();
    let out = 6.219_186_990_827_105;
    let turn =
        Affine::rotation(Point3::new(7.0, -3.0, 2.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    for (off, hole, deep) in [
        (out, 0.24, 1.06),
        (out, 0.24, 25.0),
        (out, 1.0, 3.0),
        (1.6 * out, 0.24, 1.06),
        (0.1, 0.24, 1.06),
        (0.0, 0.24, 1.06),
    ] {
        let bar = cut(
            &cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0),
            &cylinder([off, 0.0, -1.0], [0.0, 0.0, 1.0], hole, deep + 1.0),
        );
        let sizes = [12.0, 11.9];
        for r in sizes {
            for both in [true, false] {
                let low = |rho: f64| round_height(r, rho);
                let high = |rho: f64| 24.0 - if both { low(rho) } else { 0.0 };
                let want = summed(0.0, 12.0, |rho| 2.0 * PI * rho * (high(rho) - low(rho)))
                    - over_disc(off, hole, |rho| (deep.min(high(rho)) - low(rho)).max(0.0));
                let picks: &[[f64; 3]] = &[[-12.0, 0.0, 0.0], [-12.0, 0.0, 24.0]];
                let picks = if both { picks } else { &picks[..1] };
                for proofs in MODES {
                    let what =
                        format!("hole {hole} deep {deep} at {off}, {r}, both {both}, {proofs:?}");
                    let got = round(&bar, &edges_at(&bar, picks), r, proofs);
                    wrong.volume(&what, &got, want, 2e-4);
                    if r < 12.0 || deep > 2.0 {
                        continue;
                    }
                    let turned = moved(&bar, &turn);
                    let there: Vec<[f64; 3]> = picks
                        .iter()
                        .map(|&p| turn.apply(p3(p)))
                        .map(|q| [q.x, q.y, q.z])
                        .collect();
                    let got = round(&turned, &edges_at(&turned, &there), r, proofs);
                    wrong.volume(&format!("{what}, turned"), &got, want, 2e-4);
                    let net = scx_bodyq::nurbs_twin(&bar, &[]).unwrap().body;
                    let got = round(&net, &edges_at(&net, picks), r, proofs);
                    wrong.volume_or_refused(&format!("{what}, net"), &got, want, 2e-4);
                }
            }
        }
    }
    wrong.done();
}

/// The bar of radius 12 and height 24 with a boss `foot` wide and 3 high on its axis, its rim rounded
/// by the bar's own radius: the ball touches the wall and passes through the boss's foot where that is
/// `kept` (the owner's D134, row `PF9277`), or rolls past it, the boss on its walls carried down. With
/// `s^2 = 144 - foot^2` the kept ball stands `12 - s` lower along the bar.
fn as_wide_with_boss(foot: f64, kept: bool) -> f64 {
    let s = (144.0 - foot * foot).sqrt();
    let past = PI * (3456.0 + 3.0 * foot * foot) - (12.0 * PI * s * s - 2.0 * PI / 3.0 * s * s * s);
    past + if kept { (12.0 - s) * PI * s * s } else { 0.0 }
}

/// The same bar with a boss on its end in place of the hole: under the round as wide as the bar the
/// boss stands on its walls carried down to it, but on the axis, where the round ends at its foot.
#[test]
fn a_round_as_wide_as_the_bar_keeps_the_boss_on_its_end() {
    let mut wrong = Wrong::default();
    for off in [0.0, 0.5, 5.0] {
        let b = union(
            &cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0),
            &cylinder([off, 0.0, 22.0], [0.0, 0.0, 1.0], 1.0, 5.0),
        );
        let low = |rho: f64| round_height(12.0, rho);
        let past = summed(0.0, 12.0, |rho| 2.0 * PI * rho * (24.0 - low(rho)))
            + over_disc(off, 1.0, |rho| 3.0 + low(rho));
        let want = if off > 0.0 {
            past
        } else {
            as_wide_with_boss(1.0, true)
        };
        for proofs in MODES {
            let got = round(&b, &[edge_at(&b, [-12.0, 0.0, 24.0])], 12.0, proofs);
            wrong.volume(&format!("boss at {off}, {proofs:?}"), &got, want, 2e-4);
        }
    }
    wrong.done();
}

/// The far edge of the end face is there the boss's foot, where it goes round the axis. On the axis the
/// round ends at it, as by default (the owner's D134, row `PF9277`), with nothing to say, or rolls past
/// it where asked to. Round the axis but beside it no one section ends at the foot: the round rolls
/// past, and asked to keep the edge the answer names the pick. A foot beside the axis is no far edge:
/// the boss stands in the round's band.
#[test]
fn a_round_as_wide_as_the_bar_ends_at_a_boss_s_foot_or_says_that_it_rolls_past() {
    let mut wrong = Wrong::default();
    for (off, foot) in [(0.0, 1.0), (0.0, 3.0), (0.5, 1.0), (5.0, 1.0)] {
        let b = union(
            &cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0),
            &cylinder([off, 0.0, 22.0], [0.0, 0.0, 1.0], foot, 5.0),
        );
        let low = |rho: f64| round_height(12.0, rho);
        let past = summed(0.0, 12.0, |rho| 2.0 * PI * rho * (24.0 - low(rho)))
            + over_disc(off, foot, |rho| 3.0 + low(rho));
        if off == 0.0 {
            assert!(
                (past - as_wide_with_boss(foot, false)).abs() < 1e-3,
                "{past}"
            );
        }
        let rim = edge_at(&b, [-12.0, 0.0, 24.0]);
        for edge_overflow in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
            for proofs in MODES {
                let what = format!("boss {foot} at {off}, {edge_overflow:?}, {proofs:?}");
                let doc = Document::default();
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let ask = BlendAsk {
                    edges: vec![rim],
                    size: Size::Radius(mm(12.0)),
                    section: Section::Circle,
                };
                let options = BlendOptions {
                    edge_overflow,
                    ..BlendOptions::default()
                };
                let got = blend_with(&b, &[ask], &options, cx).map(|d| d.done);
                let said: Vec<Entity> = (got.iter())
                    .flat_map(|d| &d.report.warnings)
                    .filter(|w| {
                        let why = NotHonoured::EdgeRolledPast;
                        matches!(w.kind, WarningKind::PickNotHonoured { why: said } if said == why)
                    })
                    .map(|w| w.entity)
                    .collect();
                let keeps = edge_overflow == EdgeOverflow::KeepEdges;
                let want = if off == 0.0 {
                    as_wide_with_boss(foot, keeps)
                } else {
                    past
                };
                let names = if keeps && off > 0.0 && off < foot {
                    vec![Entity::Edge(rim)]
                } else {
                    vec![]
                };
                if said != names {
                    wrong.say(format!("{what}: names {said:?}"));
                }
                wrong.volume(&what, &got.map(|d| d.body), want, 2e-4);
            }
        }
    }
    wrong.done();
}

/// Row `PF9277`: the round that ends at the boss's foot is one answer up to the bar's own radius and
/// at it: within the resolution of it the ball is the one on the axis. The foot anywhere under the round,
/// the bar turned, half a bar, and a hole in the wall far below.
#[test]
fn a_round_near_the_bar_s_own_radius_ends_at_the_foot_of_its_boss() {
    let mut wrong = Wrong::default();
    let up = [0.0, 0.0, 1.0];
    let turn =
        Affine::rotation(Point3::new(7.0, -3.0, 2.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let rim = [0.0, 12.0, 24.0];
    let bar = cylinder([0.0; 3], up, 12.0, 24.0);
    for foot in [0.24, 3.0, 10.0] {
        let b = union(&bar, &cylinder([0.0, 0.0, 21.0], up, foot, 6.0));
        let half = cut(&b, &block([-20.0, -20.0, -5.0], [40.0, 20.0, 50.0]));
        let low = cut(&b, &cylinder([0.0, -20.0, 5.0], [0.0, 1.0, 0.0], 1.0, 9.0));
        let turned = moved(&b, &turn);
        let there = turn.apply(p3(rim));
        for r in [12.0 - 1e-6, 12.0] {
            let want = as_wide_with_boss(foot, true);
            for proofs in MODES {
                let what = format!("foot {foot}, {r}, {proofs:?}");
                let got = round(&b, &[edge_at(&b, rim)], r, proofs);
                wrong.volume(&what, &got, want, 1e-4);
                let e = edge_at(&turned, [there.x, there.y, there.z]);
                let got = round(&turned, &[e], r, proofs);
                wrong.volume(&format!("{what}, turned"), &got, want, 1e-4);
                let got = round(&half, &[edge_at(&half, rim)], r, proofs);
                wrong.volume(&format!("{what}, half"), &got, 0.5 * want, 1e-4);
                let got = round(&low, &[edge_at(&low, rim)], r, proofs);
                let less = vol(&b) - vol(&low);
                wrong.volume(&format!("{what}, holed"), &got, want - less, 1e-4);
            }
        }
    }
    wrong.done();
}

/// How far an outline is from the axis, by the angle.
type Outline<'a> = &'a dyn Fn(f64) -> f64;

/// Row `PF9278`: the blend of a hole's rim, wider than the face round it reaches, takes the outline
/// for no feature. The outline of a square bar, of two discs and of a disc goes round the axis within
/// the band as a boss's foot would, and was taken for one and refused. The part is what its section
/// turned about the axis leaves of it, by an integral over the end face in polar form.
#[test]
fn the_outline_round_a_hole_is_no_feature_of_its_rim() {
    let mut wrong = Wrong::default();
    let up = [0.0, 0.0, 1.0];
    let square = block([-8.0, -8.0, 0.0], [16.0, 16.0, 24.0]);
    let discs = union(
        &cylinder([-3.0, 0.0, 0.0], up, 10.0, 24.0),
        &cylinder([3.0, 0.0, 0.0], up, 10.0, 24.0),
    );
    let disc = cylinder([0.0; 3], up, 10.0, 24.0);
    // how far the outline is from the axis, at the angle `a`
    let to_side = |a: f64| 8.0 / fmath::cos(a).abs().max(fmath::sin(a).abs());
    let to_disc = |a: f64| {
        let (s, c) = (fmath::sin(a), fmath::cos(a).abs());
        3.0 * c + (100.0 - 9.0 * s * s).sqrt()
    };
    let parts: [(&str, &Brep, Outline<'_>); 3] = [
        ("square", &square, &to_side),
        ("discs", &discs, &to_disc),
        ("disc", &disc, &|_| 10.0),
    ];
    for (name, part, outline) in parts {
        for floor in [-1.0, 4.0] {
            let b = cut(part, &cylinder([0.0, 0.0, floor], up, 3.0, 40.0));
            let edge = [edge_at(&b, [-3.0, 0.0, 24.0])];
            for r in [4.0, 9.0, 10.1, 12.0] {
                for bevel in [false, true] {
                    let down = |rho: f64| {
                        let t = (3.0 + r - rho).max(0.0);
                        if bevel {
                            t
                        } else {
                            r - (r * r - t * t).max(0.0).sqrt()
                        }
                    };
                    // eight like parts of the turn, or of a quarter's
                    let taken = summed_in(200, (0.0, 0.25 * PI), |a| {
                        [a, 0.5 * PI - a]
                            .map(|a| summed_in(2000, (3.0, outline(a)), |rho| rho * down(rho)))
                            .iter()
                            .sum()
                    });
                    let want = vol(&b) - 4.0 * taken;
                    for proofs in MODES {
                        let got = if bevel {
                            chamfer(&b, &edge, r, proofs)
                        } else {
                            round(&b, &edge, r, proofs)
                        };
                        let what = format!("{name}, floor {floor}, {r}, bevel {bevel}, {proofs:?}");
                        wrong.volume(&what, &got, want, 1e-2);
                    }
                }
            }
        }
    }
    wrong.done();
}

/// Half the approximation tolerance to either side of the bar's radius a hole changes nothing (t2's
/// review 1296P): the round is built where the plain bar's is, less the hole, and refused where it
/// is. (A plain bar's round that far under leaves an edge shorter than the resolution, which
/// the check names; one over is refused.)
#[test]
fn a_hole_changes_no_answer_beside_the_bars_own_radius() {
    let bar = cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0);
    let half = 0.5 * Document::default().resolution().approx().mm();
    let rim = [-12.0, 0.0, 24.0];
    for off in [0.0, 5.0] {
        let holed = cut(&bar, &cylinder([off, 0.0, 21.0], [0.0, 0.0, 1.0], 1.0, 6.0));
        for r in [12.0 - half, 12.0 + half] {
            for proofs in MODES {
                let plain = round(&bar, &[edge_at(&bar, rim)], r, proofs);
                match (plain, round(&holed, &[edge_at(&holed, rim)], r, proofs)) {
                    (Ok(_), Ok(got)) => {
                        let (got, want) = (vol(&got), bar_with(off, 1.0, false, r, false));
                        assert!((got - want).abs() < 1e-3, "{off}, {r}: {got}, not {want}");
                    }
                    (Err(_), Err(_)) => {}
                    (plain, got) => panic!("{off}, {r}: {plain:?}, with the hole {got:?}"),
                }
            }
        }
    }
}

/// What stands on or sinks into the end of a bar of radius 12 and height 24 at `off` from its
/// axis, 3 high or deep and `foot` in radius, with the end's rim rounded or chamfered `r`: the
/// bar's section turned about its axis, and over the foot's disc what the boss stands above the
/// end and the blend takes under it, or what is left of the hole.
fn bar_with(off: f64, foot: f64, boss: bool, r: f64, bevel: bool) -> f64 {
    let down = |rho: f64| {
        if bevel {
            (rho - (12.0 - r)).max(0.0)
        } else {
            round_height(r, rho)
        }
    };
    let on = over_disc(off, foot, |rho| {
        if boss {
            3.0 + down(rho)
        } else {
            -(3.0 - down(rho)).max(0.0)
        }
    });
    summed(0.0, 12.0, |rho| 2.0 * PI * rho * (24.0 - down(rho))) + on
}

/// The bar of [`bar_with`] blended at the rim, at every size of `sizes`, as made, and `turned` in
/// space, where a sampled part's Full check does not decide some pairs of a round's faces (as it
/// does not for a plain bar): there its volume alone is held.
fn blended_bars(
    wrong: &mut Wrong,
    (off, foot, boss, turned): (f64, f64, bool, bool),
    sizes: &[f64],
    bevels: &[bool],
) {
    let turn =
        Affine::rotation(Point3::new(7.0, -3.0, 2.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let bar = cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0);
    let post = cylinder([off, 0.0, 21.0], [0.0, 0.0, 1.0], foot, 6.0);
    let made = if boss {
        union(&bar, &post)
    } else {
        cut(&bar, &post)
    };
    let rim = [-12.0, 0.0, 24.0];
    let there = turn.apply(p3(rim));
    let there_too = moved(&made, &turn);
    for (form, b, at) in [
        ("as made", &made, rim),
        ("turned", &there_too, [there.x, there.y, there.z]),
    ] {
        if form == "turned" && !turned {
            continue;
        }
        let edge = [edge_at(b, at)];
        for &r in sizes {
            for &bevel in bevels {
                let want = bar_with(off, foot, boss, r, bevel);
                for proofs in MODES {
                    let got = if bevel {
                        chamfer(b, &edge, r, proofs)
                    } else {
                        round(b, &edge, r, proofs)
                    };
                    let what = format!(
                        "{} {foot} at {off}, {r}, bevel {bevel}, {form}, {proofs:?}",
                        if boss { "boss" } else { "hole" }
                    );
                    match &got {
                        Ok(b) if form == "turned" && proofs == Proofs::Sample => {
                            if (vol(b) - want).abs() > 1e-3 {
                                wrong.say(format!("{what}: {}, not {want}", vol(b)));
                            }
                        }
                        _ => wrong.volume(&what, &got, want, 1e-3),
                    }
                }
            }
        }
    }
}

/// How a mouth is cut in edges changes nothing: a blind hole of radius 1 round the axis, its circle
/// in two and three arcs.
#[test]
fn a_mouth_in_arcs_round_the_axis_is_the_whole_one() {
    let mut wrong = Wrong::default();
    let bar = cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0);
    let post = cylinder([0.0, 0.0, 21.0], [0.0, 0.0, 1.0], 1.0, 6.0);
    let made = cut(&bar, &post);
    for arcs in [2, 3] {
        let e = edge_at(&made, [-1.0, 0.0, 24.0]);
        let scx_brep::EdgeShape::Curve { interval, .. } = made.edge(e).unwrap().shape() else {
            panic!("no curve")
        };
        let mut draft = made.edit();
        for k in (1..arcs).rev() {
            let t = interval.min() + interval.length() * f64::from(k) / f64::from(arcs);
            draft.split_edge(e, t).unwrap();
        }
        let done = draft.finish(&Document::with_resolution(made.resolution()));
        let b = done.map_err(|u| u.cause).unwrap().0;
        for r in [9.0, 11.1, 11.9, 12.0] {
            let want = bar_with(0.0, 1.0, false, r, false);
            for proofs in MODES {
                let got = round(&b, &[edge_at(&b, [-12.0, 0.0, 24.0])], r, proofs);
                let what = format!("in {arcs}, {r}, {proofs:?}");
                wrong.volume(&what, &got, want, 1e-3);
            }
        }
    }
    wrong.done();
}

/// solidcore's `a_round_wider_than_a_counterbore_floor_rolls_on_the_hole_s_sharp_rim`: a concave
/// rim's ball touches the floor only where there is floor. On a floor from 5.5 to 7 the ball of a
/// round of 3 rests on the hole's rim, its centre `sqrt(9 - 1.5^2)` up: the fill by its section's
/// moment about the axis, no kernel in it. The hole's mouth is no feature that stands through
/// the round.
#[test]
fn a_round_on_a_counterbores_floor_rests_on_the_holes_rim() {
    let mut wrong = Wrong::default();
    let (wall, hole, r) = (7.0, 5.5, 3.0_f64);
    let b = cut(
        &cut(
            &cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 20.0),
            &cylinder([0.0, 0.0, 10.0], [0.0, 0.0, 1.0], wall, 20.0),
        ),
        &cylinder([0.0, 0.0, -5.0], [0.0, 0.0, 1.0], hole, 30.0),
    );
    let out = hole - (wall - r);
    let up = (r * r - out * out).sqrt();
    let filled = summed(hole, wall, |rho| {
        let along = rho - (wall - r);
        2.0 * PI * rho * (up - (r * r - along * along).max(0.0).sqrt())
    });
    let want = 10.0 * PI * (144.0 - wall * wall) + 10.0 * PI * (144.0 - hole * hole) + filled;
    for proofs in MODES {
        let got = round(&b, &[edge_at(&b, [-wall, 0.0, 10.0])], r, proofs);
        wrong.volume(&format!("{proofs:?}"), &got, want, 1e-3);
    }
    wrong.done();
}

/// Row `PF9205`: a blind hole that holds the whole of the flat the blend leaves is kept, on the axis
/// and off it (solidcore, 0.24 wide and 1.06 deep under a round of 11.9: 9073.363616 for one rim,
/// 7289.574785 for both).
#[test]
fn a_blind_hole_round_all_of_what_the_blend_leaves_is_kept() {
    let mut wrong = Wrong::default();
    for (off, foot, turned) in [(0.0, 1.0, true), (0.01, 1.0, false), (0.0, 3.0, false)] {
        let hole = (off, foot, false, turned);
        let edge = 12.0 - foot;
        let sizes = [edge - 0.1, edge + 0.1, 11.9];
        blended_bars(&mut wrong, hole, &sizes, &[false, true]);
    }
    blended_bars(
        &mut wrong,
        (0.5, 1.0, false, false),
        &[11.9],
        &[false, true],
    );
    wrong.done();
}

/// A bore on through the body round the axis of a convex rim: its walls trim the rim's round, which
/// is the round of the part without it, as wide as the wall it leaves or a hair to either side, and wider than half the bar
/// (solidcore's cases `5300-fillet-tube-rim-as-wide-as-its-wall` and
/// `29970-cone-rim-bore-d24-41`, `-d24-4001` and `-d24-4`; the last is refused as before).
#[test]
fn a_through_bore_trims_the_round_of_the_rim_about_it() {
    let mut wrong = Wrong::default();
    for (wall, r) in [
        (1.0, 1.0),
        (1.0, 0.9),
        (1.0, 1.1),
        (4.0, 3.0),
        (4.0, 5.0),
        (11.0, 11.9),
        (11.0, 12.0),
    ] {
        let bore = 12.0 - wall;
        let b = cut(
            &cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0),
            &cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], bore, 40.0),
        );
        let want = summed(bore, 12.0, |rho| {
            2.0 * PI * rho * (24.0 - round_height(r, rho))
        });
        for proofs in MODES {
            let got = round(&b, &[edge_at(&b, [-12.0, 0.0, 24.0])], r, proofs);
            let what = format!("wall {wall}, {r}, {proofs:?}");
            wrong.volume(&what, &got, want, 1e-3);
        }
    }
    // a frustum 20 to 14.6 and 24 high on a disc 40 by 8; the round of 3 at its top takes
    // 100.53881526421513 beyond the bore 12.2 it just reaches
    let foot = frame([0.0, 0.0, 8.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let doc = Document::default();
    let top = scx_testkit::bodies::made::cone(&foot, [mm(20.0), mm(14.6)], mm(24.0), &doc)
        .unwrap()
        .body;
    let part = union(&cylinder([0.0; 3], [0.0, 0.0, 1.0], 40.0, 8.0), &top);
    for bore in [12.205, 12.200_05, 12.2] {
        let b = cut(
            &part,
            &cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], bore, 40.0),
        );
        let want = 47_897.970_383_342_05 - 32.0 * PI * (bore * bore - 12.2 * 12.2);
        for proofs in MODES {
            let got = round(&b, &[edge_at(&b, [-14.6, 0.0, 32.0])], 3.0, proofs);
            let what = format!("cone, bore {bore}, {proofs:?}");
            if bore > 12.2 {
                wrong.volume(&what, &got, want, 2e-3);
            } else {
                wrong.volume_or_refused(&what, &got, want, 2e-3);
            }
        }
    }
    wrong.done();
}

/// Row `PF9205`: a hole or a bore across the contact circle of a rim's blend (solidcore: 10339.707926
/// for one 0.24 wide and 3 deep at 6.219, the round 6), at every place round the axis: where the blend
/// takes the point the mouth's circle starts at, only the start of the hole's other circles moves, and
/// its floor and the bar's far end were read as reached. The circle touches the mouth from inside
/// and outside at 5.76 and 6.24. At 6.1 the ball is wider than its centre's circle: its sampled round's
/// crossing with a face beside it is not decided at some angles.
#[test]
fn a_hole_across_the_contact_circle_of_a_rim_is_kept_at_every_angle() {
    let mut wrong = Wrong::default();
    let bar = cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0);
    for (off, foot, sizes) in [
        (5.76, 0.24, &[6.0][..]),
        (6.0, 0.24, &[6.0, 6.1]),
        (6.219, 0.24, &[6.0]),
        (6.24, 0.24, &[6.0]),
        (0.5, 1.0, &[11.0, 11.1]),
        (9.0, 1.5, &[2.0]),
        (10.4, 1.2, &[2.0]),
    ] {
        for (angle, deep) in [(0.0, 3.0), (0.8, 24.0), (PI, 3.0)] {
            let at = [
                off * fmath::cos(angle),
                off * fmath::sin(angle),
                24.0 - deep,
            ];
            let b = cut(&bar, &cylinder(at, [0.0, 0.0, 1.0], foot, 30.0));
            let edge = [edge_at(&b, [-12.0, 0.0, 24.0])];
            for &r in sizes {
                for bevel in [false, true] {
                    let more = PI * foot * foot * (deep - 3.0);
                    let want = bar_with(off, foot, false, r, bevel) - more;
                    for proofs in MODES {
                        let got = if bevel {
                            chamfer(&b, &edge, r, proofs)
                        } else {
                            round(&b, &edge, r, proofs)
                        };
                        let what = format!(
                            "{foot} at {off}, {angle}, deep {deep}, {r}, bevel {bevel}, {proofs:?}"
                        );
                        if proofs == Proofs::Sample && !bevel && r > 12.0 - r {
                            wrong.volume_undecided(&what, &got, want, 1e-3);
                        } else {
                            wrong.volume(&what, &got, want, 1e-3);
                        }
                    }
                }
            }
        }
    }
    wrong.done();
}

/// solidcore's #37358, `rounds_of_opposite_edges_that_just_meet_are_built`, a size table (row
/// `PF9074`): the rounds of two opposite uprights of a square part, as wide as it is, leave the
/// lens two quarter discs share, `r^2 (pi/2 - 1)`, whose end faces are two arcs between two
/// points; just under it the closed form of what both leave, and just over it, where solidcore refuses,
/// that or a refusal. A net may be refused.
#[test]
fn rounds_as_wide_as_a_square_part_leave_the_lens() {
    let mut wrong = Wrong::default();
    for side in [3.0, 20.0, 30.0, 45.0] {
        let b = block([0.0; 3], [side, side, 20.0]);
        let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let half = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
        for corners in [[[side, 0.0], [0.0, side]], [[0.0, 0.0], [side, side]]] {
            for (r, want) in [
                (0.999 * side, None),
                (side, Some(side * side * (PI / 2.0 - 1.0))),
                (1.001 * side, None),
            ] {
                let reach = |t: f64| {
                    if t < r {
                        r - (r * r - (r - t) * (r - t)).sqrt()
                    } else {
                        0.0
                    }
                };
                let want = 20.0
                    * want.unwrap_or_else(|| {
                        summed(0.0, side, |y| (side - reach(y) - reach(side - y)).max(0.0))
                    });
                for (form, b) in [("as made", &b), ("net", &net)] {
                    let edges = edges_at(b, &corners.map(|[x, y]| [x, y, 10.0]));
                    for proofs in MODES {
                        let what = format!("{side}, {corners:?}, {r}, {form}, {proofs:?}");
                        let got = round(b, &edges, r, proofs);
                        // past the side solidcore refuses, and a net may be refused
                        if r > side || form == "net" {
                            wrong.volume_or_refused(&what, &got, want, 2e-4);
                        } else {
                            wrong.volume(&what, &got, want, 2e-4);
                        }
                    }
                }
            }
        }
        let turned = moved(&b, &half);
        let at = |p: [f64; 3]| {
            let q = half.apply(p3(p));
            [q.x, q.y, q.z]
        };
        let edges = edges_at(&turned, &[at([side, 0.0, 10.0]), at([0.0, side, 10.0])]);
        for proofs in MODES {
            let want = 20.0 * side * side * (PI / 2.0 - 1.0);
            wrong.volume(
                &format!("{side}, turned, {proofs:?}"),
                &round(&turned, &edges, side, proofs),
                want,
                1e-6,
            );
        }
    }
    wrong.done();
}

/// solidcore's #37296, a size table (row `PF9074`): a plate `2 r` thick, all its edges and a fin's
/// upright rounded `r`, the fin 4 thick, so that past 4 its round runs over the fin's thickness.
/// The plate is its mid-plane's rectangle swelled by `r`; the fin's round takes 15 times the
/// corner outside its circle, cut off at the fin's far side. Past 4 it keeps that far edge beside the other
/// picks as alone (PF7336), where solidcore rolls past it: the ball's depth is `sqrt(r^2 - (r - 4)^2)`, not `r`.
#[test]
fn a_full_round_beside_a_fin_rounds_it_at_every_size() {
    let mut wrong = Wrong::default();
    for r in [3.0, 3.9, 4.1, 4.5, 5.0, 6.0] {
        let t = 2.0 * r;
        let mut b = block([-40.0, -30.0, 0.0], [80.0, 60.0, t]);
        for (corner, size) in [
            ([-10.0, -10.0, t], [4.0, 20.0, 20.0]),
            ([-10.0, -10.0, t], [7.0, 20.0, 5.0]),
        ] {
            b = union(&b, &block(corner, size));
        }
        let (l, w) = (80.0 - t, 60.0 - t);
        let plate = l * w * t + (l + w) * PI * r * r + 4.0 / 3.0 * PI * r * r * r;
        let wide = r.min(4.0);
        let fin = 15.0
            * summed(0.0, wide, |x| {
                let deep = (r * r - (r - wide) * (r - wide)).sqrt();
                deep - (r * r - (r - x) * (r - x)).sqrt()
            });
        let want = plate + 1600.0 + 300.0 - fin;
        let mut picks = vec![[-6.0, 10.0, t + 12.0]];
        for (x, y) in [(-40.0, -30.0), (40.0, -30.0), (40.0, 30.0), (-40.0, 30.0)] {
            picks.push([x, y, r]);
        }
        for z in [0.0, t] {
            picks.extend([
                [0.0, -30.0, z],
                [0.0, 30.0, z],
                [-40.0, 0.0, z],
                [40.0, 0.0, z],
            ]);
        }
        let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (form, b) in [("as made", &b), ("net", &net)] {
            for proofs in MODES {
                let what = format!("{r}, {form}, {proofs:?}");
                wrong.volume(
                    &what,
                    &round(b, &edges_at(b, &picks), r, proofs),
                    want,
                    1e-4,
                );
            }
        }
    }
    wrong.done();
}

/// Check the actual polyline indices independently of the volume and closure
/// checks. At an offset seam the distance *along* the side can exceed the
/// resolution even though the gap across it is much smaller (#644). The side is
/// one edge, or two that meet: at the contact where the seam is further from it, or at
/// the seam's own vertex, which is then one node of both (PF11009).
fn check_rim_node(mesh: &scx_tess::Mesh, seam: Point3, side: [Point3; 2], zone: f64, what: &str) {
    let point = |i: u32| mesh.positions[i as usize];
    let lies = |p: Point3| (p.x - side[0].x).abs() <= zone && (p.z - side[0].z).abs() <= zone;
    let lines: Vec<_> = mesh
        .edges
        .iter()
        .filter(|e| {
            let ends = [e.points[0], *e.points.last().unwrap()].map(point);
            ends.iter().all(|&p| lies(p))
                && ends
                    .iter()
                    .any(|&p| side.iter().any(|&c| (c - p).length() <= zone))
        })
        .collect();
    assert!((1..=2).contains(&lines.len()), "{what}: plate edge");
    let shared: Vec<_> = lines
        .iter()
        .flat_map(|l| l.points.iter().map(move |&i| (*l, i)))
        .filter(|&(_, i)| (point(i) - seam).length() <= zone)
        .collect();
    if seam.x - side[0].x > zone {
        assert!(shared.is_empty(), "{what}: bridged clearance");
        return;
    }
    assert!(!shared.is_empty(), "{what}: plate edge at {seam:?}");
    let v = shared[0].1;
    let one = shared.iter().all(|&(_, i)| i == v);
    let ended = shared.iter().all(|(l, _)| {
        let ends = [l.points[0], *l.points.last().unwrap()];
        ends.iter().filter(|&&i| i == v).count() == 1
    });
    assert!(
        one && (shared.len() == 1 || shared.len() == lines.len() && ended),
        "{what}: plate edge at {seam:?}: {:?}",
        shared.iter().map(|(l, i)| (l.edge, *i)).collect::<Vec<_>>()
    );
    assert!(
        mesh.edges
            .iter()
            .any(|e| lines.iter().all(|l| l.edge != e.edge) && e.points.contains(&v)),
        "{what}: unshared seam {v}"
    );
    let gap = (point(v).x - side[0].x).abs();
    for (line, _) in shared {
        // a line's chord is charged for a vertex inside it, not for its own end's place
        let charged = line.chord.mm();
        assert!(
            if ended {
                gap <= zone && charged == 0.0
            } else {
                gap <= charged && charged <= zone
            },
            "{what}: gap {gap}, charged {:?}",
            line.chord
        );
    }
}

/// A quarter-round reaches the side exactly. Its annular volume is the
/// revolution of a square less a quarter disc about the post axis (#644).
#[test]
fn the_rounded_foot_or_bore_meshes_at_the_plates_side() {
    use scx_num::budget::Budget;
    use scx_tess::{TessSpec, tessellate};
    let check = |r: f64, hole: bool, degrees: f64, scale: f64, clearance: f64| {
        let (s, c) = match degrees {
            90. => (1., 0.),
            180. => (0., -1.),
            _ => fmath::sin_cos(degrees.to_radians()),
        };
        let plate = block(
            [
                -(5. + r + clearance) * scale,
                -10. * scale,
                if hole { 0. } else { -10. * scale },
            ],
            [20. * scale, 20. * scale, 10. * scale],
        );
        let base = frame(
            [0., 0., if hole { -scale } else { 0. }],
            [0., 0., 1.],
            [c, s, 0.],
        );
        let post = with_cx(|cx| {
            scx_make::cylinder(
                &base,
                mm(5. * scale),
                mm(if hole { 12. * scale } else { 8. * scale }),
                cx,
            )
            .unwrap()
            .body
        });
        let b = if hole {
            cut(&plate, &post)
        } else {
            union(&plate, &post)
        };
        let edge = edge_at(&b, [0., 5. * scale, if hole { 10. * scale } else { 0. }]);
        let ring = 2. * PI * r * r * (5. * (1. - FRAC_PI_4) + r * (5. / 6. - FRAC_PI_4));
        let want = (if hole {
            4000. - 250. * PI - ring
        } else {
            4000. + 200. * PI + ring
        }) * scale
            * scale
            * scale;
        for proofs in MODES {
            let what = format!(
                "r {r}, hole {hole}, seam {degrees}, scale {scale}, clearance {clearance}, {proofs:?}"
            );
            let part =
                round(&b, &[edge], r * scale, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
            sound(&what, &part);
            assert!((vol(&part) - want).abs() < want * 1e-9, "{what}");
            let surface = area(&part);
            for chord in [0.5 * scale, 0.05 * scale, 0.001 * scale] {
                let spec = TessSpec::new(mm(chord), part.resolution()).unwrap();
                let mesh = tessellate(&part, &spec, &mut Budget::unlimited(), &Stop::new())
                    .unwrap_or_else(|e| panic!("{what}, chord {chord}: {e:?}"));
                let radius = (5. + r) * scale;
                let zone = part.resolution().zone().mm();
                if (1. + c) * radius <= zone {
                    let x = -radius - clearance * scale;
                    let z = if hole { 10. * scale } else { 0. };
                    check_rim_node(
                        &mesh,
                        Point3::new(radius * c, radius * s, z),
                        [
                            Point3::new(x, -10. * scale, z),
                            Point3::new(x, 10. * scale, z),
                        ],
                        zone,
                        &format!("{what}, chord {chord}"),
                    );
                }
                let skin = mesh.faceted();
                assert!(skin.is_closed(), "{what}, chord {chord}");
                let got = skin.volume_mm3();
                assert!(
                    got > 0. && (got - want).abs() <= chord * surface,
                    "{what}, chord {chord}: {got} vs {want}"
                );
            }
        }
    };
    for seam in [0., 37., 90., 179., 179.999, 179.99999, 180., 180.001] {
        check(1., false, seam, 1., 0.);
        check(2., false, seam, 1., 0.);
        check(1., true, seam, 1., 0.);
    }
    check(1., false, 180., 10., 0.);
    check(1., false, 180., 1., 1e-4);
}

/// A plate `lo` to `hi`, 10 thick below z 0, with a post of radius 5 on it at each `at`, its
/// seam at so many degrees, and every foot rounded by 1: its body and volume. Each foot adds
/// `2 pi (5 (1 - pi/4) + 5/6 - pi/4)` (Pappus).
fn posts_at_the_side(lo: [f64; 2], hi: [f64; 2], at: &[([f64; 2], f64)]) -> (Brep, f64) {
    let size = [hi[0] - lo[0], hi[1] - lo[1]];
    let mut b = block([lo[0], lo[1], -10.], [size[0], size[1], 10.]);
    let mut want = size[0] * size[1] * 10.;
    for &([x, y], degrees) in at {
        let (s, c) = match degrees {
            180. => (0., -1.),
            _ => fmath::sin_cos(degrees.to_radians()),
        };
        let post = with_cx(|cx| {
            let base = frame([x, y, 0.], [0., 0., 1.], [c, s, 0.]);
            scx_make::cylinder(&base, mm(5.), mm(8.), cx).unwrap().body
        });
        b = union(&b, &post);
        want += 200. * PI + 2. * PI * (5. * (1. - FRAC_PI_4) + 5. / 6. - FRAC_PI_4);
    }
    let edges: Vec<_> = at
        .iter()
        .map(|&([x, y], _)| edge_at(&b, [x + 3., y + 4., 0.]))
        .collect();
    (round(&b, &edges, 1., MODES[0]).unwrap(), want)
}

/// Meshes `b` at three chords: closed, its volume within the chord over its skin, and no
/// triangle of a plane turned over.
fn meshes_soundly(what: &str, b: &Brep, want: f64) {
    use scx_num::budget::Budget;
    use scx_tess::{TessSpec, tessellate};
    let surface = area(b);
    for chord in [0.5, 0.05, 0.001] {
        let spec = TessSpec::new(mm(chord), b.resolution()).unwrap();
        let mesh = tessellate(b, &spec, &mut Budget::unlimited(), &Stop::new())
            .unwrap_or_else(|e| panic!("{what}, chord {chord}: {e:?}"));
        let skin = mesh.faceted();
        assert!(skin.is_closed(), "{what}, chord {chord}");
        let got = skin.volume_mm3();
        assert!(
            (got - want).abs() <= chord * surface,
            "{what}, chord {chord}: {got} vs {want}"
        );
        for (t, n) in mesh.triangles.iter().zip(&mesh.normals) {
            if n[0] == n[1] && n[1] == n[2] {
                let [p, q, r] = t.map(|i| mesh.positions[i as usize]);
                let turned = (q - p).cross(r - p).dot(n[0]);
                assert!(turned > 0., "{what}, chord {chord}: {t:?} turned over");
            }
        }
    }
}

/// A seam far enough from the contact for the blend to split the rail and the side there: rim
/// and side are one loop, and the rail between contact and seam runs along the side with a
/// sample of its own (#644). Near 0.005 degrees only that sample leaves a triangle no height.
/// Then the same with two feet at one side, and with one foot at two sides, whose contacts cut
/// the rim open.
#[test]
fn a_foots_seam_beside_its_contact_with_the_side_meshes() {
    for off in [0.0005, 0.001, 0.003, 0.005, 0.006, 0.01] {
        for seam in [180. - off, 180. + off] {
            let (b, want) = posts_at_the_side([-6., -10.], [14., 10.], &[([0., 0.], seam)]);
            assert!((vol(&b) - want).abs() < want * 1e-9, "seam {seam}");
            meshes_soundly(&format!("seam {seam}"), &b, want);
        }
    }
    for [one, other] in [[180., 180.], [180., 180.001], [179.999, 180.001]] {
        let at = [([0., -8.], one), ([0., 8.], other)];
        let (b, want) = posts_at_the_side([-6., -20.], [14., 20.], &at);
        meshes_soundly(&format!("two feet, seams {one} {other}"), &b, want);
    }
    for seam in [180., 180.001, 179.999] {
        for hi in [[6., 20.], [14., 6.]] {
            let lo = if hi[1] == 6. {
                [-6., -14.]
            } else {
                [-6., -20.]
            };
            let (b, want) = posts_at_the_side(lo, hi, &[([0., 0.], seam)]);
            meshes_soundly(&format!("two sides {hi:?}, seam {seam}"), &b, want);
        }
    }
}
