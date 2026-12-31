// Written for solidcorex. Apache-2.0.
//! Rims that each roll over the round at a side boss's foot and back, in one blend (#2674): both rims
//! of a post cross the one circle where that round starts on the post, and the post's seam runs from the
//! one round to the other.
//!
//! The post is a cylinder of radius 10 on the z axis from 0 to 20. The boss is a cylinder along -y, its
//! axis at half the height, with a round at its foot. What a rim's round takes off is summed from the
//! section square to the path of the ball's centre: the ball rests on the end plane, and its distance is
//! the radius from the side and from the foot's round, whose own ball ran along a known curve.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{block, cut, cylinder, edge_at, frame, mm, sound, union, vol, with_cx};

pub const TOP: [f64; 3] = [0.0, 10.0, 20.0];
pub const BOTTOM: [f64; 3] = [0.0, 10.0, 0.0];

pub fn rounded(b: &Brep, picks: &[[f64; 3]], r: f64, proofs: Proofs) -> Result<Brep, String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: picks.iter().map(|&p| edge_at(b, p)).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend_with(b, &[ask], &BlendOptions::default(), cx)
        .map(|m| m.done.body)
        .map_err(|e| format!("{e} | {e:?}"))
}

/// The post at `x`, its seam at `seam` degrees from x, with a boss of radius `b` on it whose foot is
/// rounded `f`.
pub fn post(x: f64, seam: f64, [b, f]: [f64; 2]) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let at = frame([x, 0.0, 0.0], [0.0, 0.0, 1.0], [c, s, 0.0]);
    let bare = with_cx(|cx| {
        scx_make::cylinder(&at, mm(10.0), mm(20.0), cx)
            .unwrap()
            .body
    });
    let boss = cylinder([x, -20.0, 10.0], [0.0, 1.0, 0.0], b, 20.0);
    let k = b * 0.5_f64.sqrt();
    let foot = [x + k, -(100.0 - k * k).sqrt(), 10.0 + k];
    rounded(&union(&bare, &boss), &[foot], f, Proofs::Prove).unwrap()
}

/// The boss, the round, and what one rim's round takes off.
pub const CASES: [([f64; 2], f64, f64); 4] = [
    ([5.8, 4.0], 1.7, 36.640_037),
    ([5.8, 4.0], 2.0, 50.087_093),
    ([5.8, 4.0], 2.3, 65.429_684),
    ([4.0, 5.5], 1.7, 37.109_104),
];

/// The seam away from the boss, on either side of it.
#[test]
fn both_rims_of_a_post_roll_over_one_foot_round() {
    for (boss, r, one) in CASES {
        for seam in [90.0, 20.0, 160.0] {
            let bare = post(0.0, seam, boss);
            for picks in [[TOP, BOTTOM], [BOTTOM, TOP]] {
                let what = format!("boss {boss:?} r {r} seam {seam} {:?} first", picks[0]);
                let made = rounded(&bare, &picks, r, Proofs::Sample)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                let took = vol(&bare) - vol(&made);
                // the fitted bands are within 1e-4 of the summed volume each
                assert!((took - 2.0 * one).abs() < 2e-4, "{what}: took {took}");
            }
        }
    }
}

/// Together they give what one after the other gives, face for face.
#[test]
fn both_rims_together_are_one_after_the_other() {
    let count = |b: &Brep| (b.faces().count(), b.edges().count(), b.vertices().count());
    for (boss, r, _) in CASES {
        let bare = post(0.0, 90.0, boss);
        let first = rounded(&bare, &[TOP], r, Proofs::Sample).unwrap();
        let turns = rounded(&first, &[BOTTOM], r, Proofs::Sample).unwrap();
        let once = rounded(&bare, &[TOP, BOTTOM], r, Proofs::Sample).unwrap();
        let what = format!("boss {boss:?} r {r}");
        assert_eq!(count(&once), count(&turns), "{what}");
        let off = vol(&once) - vol(&turns);
        assert!(off.abs() < 1e-6, "{what}: {off}");
    }
}

/// Two posts on one plate, each rim over its own boss's round: the rounds share no edge.
#[test]
fn the_rims_of_two_posts_roll_over_their_own_foot_rounds() {
    let boss = [5.8, 4.0];
    let plate = block([-15.0, -8.0, -5.0], [70.0, 16.0, 5.0]);
    let two = union(&post(0.0, 90.0, boss), &post(40.0, 90.0, boss));
    let bare = union(&two, &plate);
    let made = rounded(&bare, &[TOP, [40.0, 10.0, 20.0]], 2.0, Proofs::Sample).unwrap();
    sound("two posts", &made);
    let took = vol(&bare) - vol(&made);
    assert!((took - 2.0 * 50.087_093).abs() < 2e-4, "{took}");
}

/// A plate 10 thick with a boss of radius 5 on it, its foot rounded 3, and three holes of radius 3 at 12
/// from the boss's axis. The foot's circle on the plate has its vertex where the boss's seam comes down,
/// `first` degrees before the first hole. Gives a point of each hole's rim too.
fn plate_with_three_holes(first: f64) -> (Brep, [[f64; 3]; 3]) {
    let turned = |x: f64, y: f64, z: f64, r: f64| {
        let at = frame([x, y, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(20.0), cx).unwrap().body)
    };
    let mut b = union(
        &block([-30.0, -30.0, 0.0], [60.0, 60.0, 10.0]),
        &turned(0.0, 0.0, 5.0, 5.0),
    );
    let rims = [0.0, 120.0, 240.0].map(|k| {
        let (s, c) = fmath::sin_cos((first + k).to_radians());
        b = cut(&b, &turned(12.0 * c, 12.0 * s, -5.0, 3.0));
        [15.0 * c, 15.0 * s, 10.0]
    });
    let foot = [0.0, 5.0, 10.0];
    (rounded(&b, &[foot], 3.0, Proofs::Prove).unwrap(), rims)
}

/// The rims of three holes round one boss each roll over its foot's round and back: every one cuts its
/// own stretch out of the one circle the round starts in, and the first hole's stretch may hold the
/// circle's vertex. What a rim takes is summed from the height of the ball under the plate, without a
/// kernel. Every order gives it, and as many faces, edges and vertices as one rim after the other.
#[test]
fn the_rims_of_three_holes_roll_over_one_foot_round() {
    let count = |b: &Brep| (b.faces().count(), b.edges().count(), b.vertices().count());
    for first in [0.0, 20.0, 60.0] {
        let (bare, [a, b, c]) = plate_with_three_holes(first);
        for (r, one) in [(1.5, 10.063_797), (2.0, 18.256_891)] {
            let mut turns = bare.clone();
            for rim in [a, b, c] {
                turns = rounded(&turns, &[rim], r, Proofs::Sample).unwrap();
            }
            for picks in [[a, b, c], [c, b, a], [b, a, c]] {
                let what = format!("first hole at {first}, r {r}, {picks:?}");
                let made = rounded(&bare, &picks, r, Proofs::Sample)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                let took = vol(&bare) - vol(&made);
                assert!((took - 3.0 * one).abs() < 5e-5, "{what}: took {took}");
                assert_eq!(count(&made), count(&turns), "{what}");
                sound(&what, &made);
            }
        }
    }
}

/// Every grant short of the least one that builds ends in a spent budget, never in another refusal; a
/// stop that is set comes out as a stop.
#[test]
fn a_short_grant_or_a_stop_comes_out_as_itself() {
    let (bare, rims) = plate_with_three_holes(0.0);
    let run = |limit: u64, stopped: bool| {
        let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
        if stopped {
            stop.set();
        }
        let settings = Settings::new()
            .with_proofs(Proofs::Sample)
            .with_budget(limit);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: rims.iter().map(|&p| edge_at(&bare, p)).collect(),
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        let made = blend_with(&bare, &[ask], &BlendOptions::default(), &mut cx);
        let made = made.map(|_| ()).map_err(|e| format!("{e:?}"));
        (made, scratch.charged())
    };
    let builds = |limit: u64| match run(limit, false).0 {
        Ok(()) => true,
        Err(e) => {
            assert!(e.contains("Exhausted"), "a grant of {limit}: {e}");
            false
        }
    };
    let (made, charged) = run(u64::MAX, false);
    made.unwrap();
    // the least grant that builds lies between these two
    let (mut short, mut least) = (0, charged);
    assert!(charged > 1000 && builds(least), "{charged}");
    while least - short > 1 {
        let mid = short + (least - short) / 2;
        if builds(mid) {
            least = mid;
        } else {
            short = mid;
        }
    }
    for less in [2, 3, 5, 9, 17, 33, 65, 129, 257] {
        assert!(!builds(least - less), "{less} less than {least} builds");
    }
    let stopped = run(u64::MAX, true).0;
    assert!(
        matches!(stopped, Err(ref e) if e.contains("Stopped")),
        "{stopped:?}"
    );
}
