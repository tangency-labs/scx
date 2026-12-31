// Written for solidcorex. Apache-2.0.
//! A pipe's foot on the side of a disc whose rims are rounded, with the disc's own seam anywhere
//! round it: beside the foot, in it, and where the foot's round is over a rim.
//!
//! The disc is 40 high, of radius 50, both rims rounded 6, so its side is straight from z 6 to 34.
//! The pipe of radius 12 runs along y through (35, 0, 20), out to y 90. The ball of a foot of 2
//! touches each rim in one point, [`TOUCH`] degrees round the disc: its centre is then 14 above or
//! below the pipe's axis and 52 from the disc's. A larger ball rolls off the side there, onto the
//! rim's round and back.
//!
//! The volumes are worked out apart from the kernel ([`VOLUMES`]): the disc by Pappus, the pipe
//! outside it by Gauss-Legendre over the pipe's section, and what the round adds as the integral over
//! its spine, the path of the ball's centre on the walls moved out by the radius: at each centre, the
//! wedge between the two feet from the ball to whichever wall the ray meets first, each area weighed
//! by its distance from the spine's axis of curvature. The spine is cut where it passes a rim.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Scratch, Settings};
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::b5::with_settings;
use crate::sc::mm;

/// Each foot's radius and the volume of the whole body with it.
const VOLUMES: [(f64, f64); 4] = [
    (1.0, 334_514.020_407),
    (2.0, 334_580.706_844),
    (2.1, 334_589.729_499),
    (3.0, 334_687.841_684),
];

/// Where round the disc the ball of 2 touches the rims, in degrees: `acos(35 / 52)`.
const TOUCH: f64 = 47.694_971_508_727_75;

/// The pipe's own seam, in degrees from +z toward +x, clear of the rims.
const ASIDE: f64 = 90.0;

fn volume_with(foot: f64) -> f64 {
    VOLUMES.iter().find(|v| v.0 == foot).unwrap().1
}

fn volume_of(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The cylinder of radius `r` and height `h` from `at` along `z`, its seam toward `x`.
fn cylinder(at: Point3, z: Vec3, x: Vec3, r: f64, h: f64) -> Brep {
    let f = Frame::new(at, z, x).unwrap();
    with_settings(&Settings::new(), |cx| {
        scx_make::cylinder(&f, mm(r), mm(h), cx)
    })
    .unwrap()
    .body
}

fn plane_dir(deg: f64) -> [f64; 2] {
    let a = deg.to_radians();
    [fmath::cos(a), fmath::sin(a)]
}

/// The edge of `b` between two faces that comes nearest to `q`.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    let off = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=2000)
            .map(|k| {
                let s = f64::from(k) / 2000.0;
                curve.point(interval.min() + interval.length() * s)
            })
            .map(|p| p.distance(q))
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .filter(|e| {
            let faces: Vec<_> = e.fins().map(|f| f.face).collect();
            faces.iter().any(|f| Some(f) != faces.first())
        })
        .map(|e| (off(&e), e.id()))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// The disc with its seam at `seam` degrees, and the pipe with its own at `own`.
fn piped_disc(seam: f64, own: f64) -> Brep {
    let [disc, pipe] = disc_and_pipe(seam, own, Point3::new(35.0, 0.0, 20.0));
    united(&disc, &pipe)
}

fn united(a: &Brep, b: &Brep) -> Brep {
    with_settings(&Settings::new(), |cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The two, the pipe's axis through `from`.
fn disc_and_pipe(seam: f64, own: f64, from: Point3) -> [Brep; 2] {
    disc_and_pipe_run((seam, own), from, [false; 2])
}

/// The same two bodies, the disc's cylinder and the pipe's each run the other way where `back` says so,
/// so that the seam and the rims are.
fn disc_and_pipe_run((seam, own): (f64, f64), from: Point3, back: [bool; 2]) -> [Brep; 2] {
    let ([x, y], [z, along]) = (plane_dir(seam), plane_dir(own));
    let (base, up) = if back[0] {
        (Point3::new(0.0, 0.0, 40.0), Vec3::new(0.0, 0.0, -1.0))
    } else {
        (Point3::ORIGIN, Vec3::Z)
    };
    let disc = cylinder(base, up, Vec3::new(x, y, 0.0), 50.0, 40.0);
    let rims = [0.0, 40.0].map(|z| edge_at(&disc, Point3::new(-50.0, 0.0, z)));
    let disc = rounded(&disc, rims.to_vec(), 6.0, &Settings::new());
    let (start, out) = if back[1] {
        (Point3::new(from.x, 90.0, from.z), -1.0)
    } else {
        (from, 1.0)
    };
    let (out, x) = (Vec3::new(0.0, out, 0.0), Vec3::new(along, 0.0, z));
    let pipe = cylinder(start, out, x, 12.0, 90.0);
    [disc, pipe]
}

fn rounded(b: &Brep, edges: Vec<EdgeId>, r: f64, settings: &Settings) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_settings(settings, |cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("round {r}: {e:?}"))
        .done
        .body
}

/// The edges at the pipe's foot, from the one at its side on.
fn foot_of(b: &Brep) -> Vec<EdgeId> {
    let first = edge_at(b, Point3::new(47.0, 291.0_f64.sqrt(), 20.0));
    let angles = ChainAngles {
        join: 2.0_f64.to_radians(),
        smooth: 0.5_f64.to_radians(),
        stop_where_creases_close: true,
    };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    tangent_edge_chain(b, &[first], &[], angles, &mut budget, &stop)
        .unwrap()
        .edges
}

/// How many edges of `b` lie in the half plane `seam` degrees round the disc: on its side, and on
/// the rounds of its rims.
fn seam_edges(b: &Brep, seam: f64) -> [usize; 2] {
    let [x, y] = plane_dir(seam);
    let (mut side, mut rims) = (0, 0);
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let at = |s: f64| curve.point(interval.min() + interval.length() * s);
        let on_it = |p: Point3| (p.y * x - p.x * y).abs() < 1e-6 && p.x * x + p.y * y > 43.0;
        if (0..=8).all(|k| on_it(at(f64::from(k) / 8.0))) {
            if (6.0..=34.0).contains(&at(0.5).z) {
                side += 1;
            } else {
                rims += 1;
            }
        }
    }
    [side, rims]
}

/// The `feet` of the disc with its seam at `seam` and the pipe's at `own`: each is right, clean in
/// full, and has the disc's seam where it was on both rims, and on the side where that still goes
/// round. A foot over a rim parts the side, which goes round no more and is one face without it.
fn feet_are_right((seam, own): (f64, f64), feet: &[f64], proofs: Proofs) {
    let what = format!("seam {seam}, pipe's {own}");
    feet_on_are_right((&piped_disc(seam, own), seam, &what), feet, proofs);
}

/// [`feet_are_right`] of a disc with its pipe, its seam at `seam`.
fn feet_on_are_right((body, seam, body_is): (&Brep, f64, &str), feet: &[f64], proofs: Proofs) {
    let settings = Settings::new().with_proofs(proofs);
    for &foot in feet {
        let what = format!("{body_is}, foot {foot}, {proofs:?}");
        let made = rounded(body, foot_of(body), foot, &settings);
        let found =
            with_settings(&settings, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
        assert!(found.is_clean(), "{what}: {found:?}");
        assert_eq!(found.class, Class::Solid, "{what}");
        let (got, want) = (volume_of(&made), volume_with(foot));
        assert!((got - want).abs() < 1e-4, "{what}: {got} against {want}");
        let [side, rims] = seam_edges(&made, seam);
        assert_eq!(rims, 2, "{what}: the seams of the rims' rounds");
        // the foot of 2 takes all of a seam that runs from one point it touches to the other
        let all_of_it = foot > 1.5 && (seam - TOUCH).abs() < 1e-9;
        assert_eq!(
            side > 0,
            foot < 2.05 && !all_of_it,
            "{what}: the side's seam, {side}"
        );
    }
}

/// The feet of 1, 2 and 2.1 (clear of the rims, touching both, over both), proved and sampled.
fn each_foot(seam: f64) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        feet_are_right((seam, ASIDE), &[1.0, 2.0, 2.1], proofs);
    }
}

#[test]
fn the_seam_is_away_from_the_foot() {
    each_foot(0.0);
}

#[test]
fn the_seam_runs_into_the_foot_before_the_rims_are_reached() {
    each_foot(30.0);
}

/// Just before the stretch where the foot of 2.1 is over a rim.
#[test]
fn the_seam_runs_into_the_foot_beside_the_stretch_over_a_rim() {
    each_foot(45.0);
}

#[test]
fn the_seam_runs_into_the_foot_past_the_stretch_over_a_rim() {
    each_foot(60.0);
}

/// Through the point where the ball of 2 touches the rim: the foot of 2.1 is over the rim there, and
/// takes the seam's end on it.
#[test]
fn the_seam_runs_through_the_touched_point() {
    each_foot(TOUCH);
}

/// At the ends of the stretch over a rim the seam's end on the rim is in the round, and the join of
/// the foot's two links beside it on the side still, or the other way round.
#[test]
fn the_seam_is_at_an_end_of_the_stretch_over_a_rim() {
    for seam in [45.3, 48.0, 50.0] {
        feet_are_right((seam, ASIDE), &[2.1], Proofs::Sample);
    }
}

#[test]
fn a_larger_foot_goes_farther_over_the_rims() {
    for seam in [0.0, 20.0, 45.0, TOUCH, 55.0] {
        feet_are_right((seam, ASIDE), &[3.0], Proofs::Sample);
    }
}

/// The foot's edges end short of the seam (they reach from 19.95 to 62.61 degrees), and its round
/// runs across it: the seam ends there twice. The side is parted only after.
#[test]
fn the_round_crosses_a_seam_beside_the_foot() {
    for (seam, feet) in [
        (19.9, &[2.0][..]),
        (62.62, &[2.1]),
        (62.7, &[2.0, 3.0]),
        (66.0, &[2.0]),
    ] {
        feet_are_right((seam, ASIDE), feet, Proofs::Sample);
    }
}

/// The pipe's seam in the foot's round over the upper rim (at 0 through the point the ball of 2
/// touches), or beside it, where another link of the foot than the disc's seam gives begins.
#[test]
fn the_pipes_seam_is_in_the_round_too() {
    for own in [0.0, 5.0, 45.0] {
        feet_are_right((30.0, own), &[2.0, 2.1], Proofs::Sample);
    }
}

/// Both seams end in one stretch over the rim: the link between them lies over the rim whole.
#[test]
fn both_seams_are_in_the_stretch_over_one_rim() {
    feet_are_right((TOUCH, 0.0), &[2.0, 2.1, 3.0], Proofs::Sample);
    feet_are_right((47.0, 357.0), &[2.1], Proofs::Prove);
}

/// `b` with the disc's seam, at `seam`, cut at each of the `heights`.
fn stepped(b: Brep, seam: f64, heights: &[f64]) -> Brep {
    let [x, y] = plane_dir(seam);
    heights.iter().fold(b, |b, &z| {
        let p = Point3::new(50.0 * x, 50.0 * y, z);
        let found = b.edges().find_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let [a, c] = [interval.min(), interval.max()].map(|t| curve.point(t));
            let on = a.distance(p) + p.distance(c) - a.distance(c) < 1e-9;
            let t = interval.min() + interval.length() * (a.distance(p) / a.distance(c));
            on.then(|| (e.id(), t))
        });
        let (e, t) = found.unwrap_or_else(|| panic!("no seam at height {z}"));
        with_settings(&Settings::new(), |cx| scx_local::split_edge(&b, e, t, cx))
            .unwrap()
            .done
            .body
    })
}

const RUNS: [[bool; 2]; 4] = [[false, false], [true, false], [false, true], [true, true]];

/// Whichever way the disc's cylinder and the pipe's run. The foot is a chain of links where the seam
/// parts it (30, 48), and one closed edge where the seam is clear of it (0) or only of its edge (62.7).
#[test]
fn the_foot_is_right_whichever_way_the_walls_run() {
    let from = Point3::new(35.0, 0.0, 20.0);
    for back in RUNS {
        for seam in [0.0, 30.0, 48.0, 62.7] {
            let [disc, pipe] = disc_and_pipe_run((seam, ASIDE), from, back);
            let what = format!("seam {seam}, run back {back:?}");
            let body = united(&disc, &pipe);
            feet_on_are_right((&body, seam, &what), &[2.1], Proofs::Sample);
        }
    }
}

/// The seam in pieces between the foot and the rims, run either way: at 30 it leaves the round past
/// some of them, and at 48 the round of 2.1 takes them all.
#[test]
fn a_seam_in_pieces_ends_in_the_round_or_goes_with_it() {
    let from = Point3::new(35.0, 0.0, 20.0);
    let cuts: [(f64, &[f64]); 2] = [
        (30.0, &[7.0, 8.5, 10.8, 29.2, 32.0]),
        (48.0, &[6.8, 7.5, 32.9]),
    ];
    for back in RUNS {
        for (seam, heights) in cuts {
            let [disc, pipe] = disc_and_pipe_run((seam, ASIDE), from, back);
            let body = stepped(united(&disc, &pipe), seam, heights);
            let what = format!("seam {seam} in pieces, run back {back:?}");
            feet_on_are_right((&body, seam, &what), &[1.0, 2.1], Proofs::Sample);
        }
    }
}

/// Off the disc's middle plane, through (33, 0, 21.5): both feet reach the upper rim and stay clear of
/// the lower. Which body the union is asked for first does not matter.
#[test]
fn a_pipe_off_the_middle_reaches_one_rim() {
    let from = Point3::new(33.0, 0.0, 21.5);
    for seam in [30.0, 45.0, 60.0] {
        let [disc, pipe] = disc_and_pipe(seam, ASIDE, from);
        for (body, order) in [
            (united(&disc, &pipe), "the disc first"),
            (united(&pipe, &disc), "the pipe first"),
        ] {
            for (foot, want) in [(1.0, 333_590.912_697), (2.5, 333_695.778_254)] {
                let what = format!("seam {seam}, {order}, foot {foot}");
                let settings = Settings::new().with_proofs(Proofs::Sample);
                let made = rounded(&body, foot_of(&body), foot, &settings);
                let found = with_settings(&settings, |cx| scx_check::check(&made, cx, Scope::Full))
                    .unwrap();
                assert!(found.is_clean(), "{what}: {found:?}");
                assert_eq!(found.class, Class::Solid, "{what}");
                let got = volume_of(&made);
                assert!((got - want).abs() < 2e-4, "{what}: {got} against {want}");
                assert_eq!(seam_edges(&made, seam)[1], 2, "{what}");
            }
        }
    }
}

/// The pipe ends in a block with a rounded hole near its top, and one call rounds the foot and the
/// block's edge over the hole: the edge's ball of 1.5 rolls onto the hole's round and back along an open
/// chain, the foot's over the rims round a closed one. Each adds or takes what it does alone.
#[test]
fn a_foot_and_an_open_edge_roll_over_and_back_in_one_call() {
    let ask = |edges: Vec<EdgeId>, r: f64| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let at = Frame::new(Point3::new(5.0, 80.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let block = with_settings(&Settings::new(), |cx| {
        scx_make::block(&at, [60.0, 40.0, 60.0].map(mm), cx)
    })
    .unwrap()
    .body;
    let hole = cylinder(Point3::new(35.0, 100.0, 41.0), Vec3::Y, Vec3::X, 5.0, 40.0);
    let block = with_settings(&Settings::new(), |cx| {
        boolean(&block, &hole, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;
    let mouth = edge_at(&block, Point3::new(40.0, 120.0, 41.0));
    let block = rounded(&block, vec![mouth], 3.0, &Settings::new());
    for seam in [30.0, 47.7] {
        let disc = piped_disc(seam, ASIDE);
        let body = united(&disc, &block);
        let top = vec![edge_at(&body, Point3::new(10.0, 120.0, 50.0))];
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let edge_alone = volume_of(&rounded(&body, top.clone(), 1.5, &settings));
        let want = edge_alone + volume_with(2.1) - volume_of(&disc);
        let asks = [ask(foot_of(&body), 2.1), ask(top, 1.5)];
        let made = with_settings(&settings, |cx| blend(&body, &asks, cx))
            .unwrap_or_else(|e| panic!("seam {seam}: {e:?}"))
            .done
            .body;
        let found =
            with_settings(&settings, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
        assert!(found.is_clean(), "seam {seam}: {found:?}");
        assert_eq!(found.class, Class::Solid, "seam {seam}");
        let got = volume_of(&made);
        assert!(
            (got - want).abs() < 2e-4,
            "seam {seam}: {got} against {want}"
        );
    }
}

/// Every face stored as a spline, the seam on the far side: what is left of the side keeps it. As one
/// face the spline would run on over its own ends there, right in volume and four times the work.
#[test]
fn a_spline_side_keeps_its_seam() {
    let seam = 180.0;
    let body = scx_bodyq::nurbs_twin(&piped_disc(seam, ASIDE), &[])
        .unwrap()
        .body;
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let made = rounded(&body, foot_of(&body), 2.1, &settings);
    let got = volume_of(&made);
    assert!((got - volume_with(2.1)).abs() < 1e-4, "{got}");
    let [side, rims] = seam_edges(&made, seam);
    assert!(side > 0 && rims == 2, "{side} {rims}");
    assert_eq!(made.faces().count(), 13);
}
