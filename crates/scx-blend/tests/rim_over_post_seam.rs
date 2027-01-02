// Written for solidcorex. Apache-2.0.
//! A post's rim that rolls over the round at a side boss's foot and back, with the post's own seam at
//! any angle (#2674): under the boss the seam ends on the circle where the foot's round starts, and
//! parts it there, so the rim's round leaves the post over one part and comes back over another.
//!
//! The shapes and the volumes are those of `two_rims_over_foot`; a seam takes no part in a volume.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::Cut;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{edge_at, frame, mm, vol, with_cx};
use crate::two_rims_over_foot::{BOTTOM, CASES, TOP, post, rounded};

/// The boss is at 270 degrees. Beside it, at the ends of what the rim's round takes, within that, right
/// under the boss, and a hair off it.
const SEAMS: [f64; 11] = [
    200.0, 235.0, 240.0, 250.0, 262.0, 269.999, 270.0, 285.0, 290.0, 300.0, 330.0,
];

/// All the places for the size `CASES[1]`, three for each other: each blend takes a second or so here.
fn seams(r: f64) -> &'static [f64] {
    if r == CASES[1].1 {
        &SEAMS
    } else {
        &[250.0, 270.0, 300.0]
    }
}

/// One solid in which the full check finds nothing wrong. It may leave a pair of faces undecided, as it
/// does with the seam away from the boss.
fn faultless(case: &str, b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
}

/// The seam leaves no trace: as many faces as with it away from the boss.
#[test]
fn a_rim_rolls_over_the_foot_round_wherever_the_seam_is() {
    for (boss, r, one) in CASES {
        let away = rounded(&post(0.0, 90.0, boss), &[TOP], r, Proofs::Sample).unwrap();
        for &seam in seams(r) {
            let bare = post(0.0, seam, boss);
            for rim in [TOP, BOTTOM] {
                let what = format!("boss {boss:?} r {r} seam {seam} rim {rim:?}");
                let made = rounded(&bare, &[rim], r, Proofs::Sample)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                // the full check is most of the time here: one size has it
                if r == CASES[1].1 && rim == TOP {
                    faultless(&what, &made);
                }
                let took = vol(&bare) - vol(&made);
                assert!((took - one).abs() < 1e-4, "{what}: took {took}");
                assert_eq!(made.faces().count(), away.faces().count(), "{what}");
            }
        }
    }
}

#[test]
fn both_rims_roll_over_the_foot_round_wherever_the_seam_is() {
    for (boss, r, one) in CASES {
        for &seam in seams(r) {
            let bare = post(0.0, seam, boss);
            let what = format!("boss {boss:?} r {r} seam {seam}");
            let made = rounded(&bare, &[TOP, BOTTOM], r, Proofs::Sample)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            if r == CASES[1].1 && (seam - 270.0).abs() < 25.0 {
                faultless(&what, &made);
            }
            let took = vol(&bare) - vol(&made);
            assert!((took - 2.0 * one).abs() < 2e-4, "{what}: took {took}");
        }
    }
}

/// `post` with a patch of its side drawn off between the foot's circle and the rim, `half` degrees to
/// either side of the boss: up to the rim, or closed by an arc at the height `roof`.
///
/// The lines end on the circle at 19.1, over the 18 where the rim's round of 2 rests on the post. So of
/// the two parts of the circle the one between them goes, and the other keeps its middle alone.
fn patched(b: &Brep, half: f64, roof: Option<f64>) -> Brep {
    let (sin, cos) = fmath::sin_cos(half.to_radians());
    // the foot's ball, 4 in radius, on the post of 10 and the boss of 5.8
    let circle = 10.0 + (9.8_f64 * 9.8 - (14.0 * sin) * (14.0 * sin)).sqrt();
    let side = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Cylinder(c) => Vec3::from(c.frame().z()).z.abs() > 0.5,
            _ => false,
        })
        .unwrap()
        .id();
    let top = roof.unwrap_or(20.0);
    let over = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let mut cuts: Vec<Cut> = [-sin, sin]
        .iter()
        .map(|s| {
            let line = Line::new(Point3::new(10.0 * s, -10.0 * cos, 0.0), Vec3::Z).unwrap();
            Cut::over(Curve::Line(line), over(circle, top))
        })
        .collect();
    if roof.is_some() {
        // its start is in the middle of the patch's far side
        let at = frame([0.0, 0.0, top], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
        let (mid, reach) = (core::f64::consts::PI, half.to_radians());
        let ring = Circle::new(at, mm(10.0), Sense::Forward).unwrap();
        cuts.push(Cut::over(
            Curve::Circle(ring),
            over(mid - reach, mid + reach),
        ));
    }
    with_cx(|cx| scx_boolean::imprint_curves(b, side, &cuts, cx))
        .unwrap()
        .done
        .body
}

/// A part of the foot's circle that the rim's round crosses twice, both its ends under the round: its
/// middle is what stays. Such a rim is refused, or right: closed off below the rim it is refused, drawn up
/// to it the round builds with sampled proofs.
#[test]
fn a_part_of_the_foot_circle_that_keeps_its_middle_is_never_wrong() {
    let (boss, r, one) = CASES[1];
    for seam in [90.0, 200.0] {
        for roof in [Some(19.5), None] {
            let bare = patched(&post(0.0, seam, boss), 15.0, roof);
            let what = format!("seam {seam} roof {roof:?}");
            assert!(
                (vol(&bare) - vol(&post(0.0, seam, boss))).abs() < 1e-6,
                "{what}"
            );
            // a rim parted by the lines is asked in all its parts
            let (s, c) = fmath::sin_cos(f64::midpoint(seam, 255.0).to_radians());
            let arcs = [
                [10.0, 0.0, 20.0],
                [0.0, -10.0, 20.0],
                [10.0 * c, 10.0 * s, 20.0],
            ];
            let picks = if roof.is_some() {
                &arcs[..1]
            } else {
                &arcs[..]
            };
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let made = rounded(&bare, picks, r, proofs);
                assert!(
                    made.is_ok() || roof.is_some() || proofs == Proofs::Prove,
                    "{what}"
                );
                if let Ok(made) = made {
                    faultless(&format!("{what} {proofs:?}"), &made);
                    let took = vol(&bare) - vol(&made);
                    assert!((took - one).abs() < 1e-4, "{what} {proofs:?}: took {took}");
                }
            }
        }
    }
}

/// The post's seam where the rim's round crosses the foot's circle, and beside it on either side: below,
/// at and above the resolution. Never a wrong body; from a tenth of a millimetre on it builds.
#[test]
fn a_seam_at_or_beside_the_crossing_is_right_or_refused() {
    let (boss, r, one) = CASES[1];
    // the foot's ball, 4 in radius, is 9.8 from the boss's axis and 14 from the post's; the rim's rail is
    // 8 over the boss's axis
    let across = fmath::asin((9.8_f64 * 9.8 - 8.0 * 8.0).sqrt() / 14.0).to_degrees();
    for side in [-1.0, 1.0] {
        for mm_off in [0.0, 1e-6, -1e-6, 1e-5, -1e-5, 1e-4, -1e-4, 0.1, -0.1] {
            let seam = 270.0 + side * across + f64::to_degrees(mm_off / 10.0);
            let bare = post(0.0, seam, boss);
            let both = if mm_off == 0.0 { 2 } else { 1 };
            for picks in [&[TOP][..], &[TOP, BOTTOM]].into_iter().take(both) {
                let what = format!("side {side} off {mm_off} rims {}", picks.len());
                match rounded(&bare, picks, r, Proofs::Sample) {
                    Ok(made) => {
                        faultless(&what, &made);
                        let took = vol(&bare) - vol(&made);
                        let want = one * picks.len() as f64;
                        assert!((took - want).abs() < 2e-4, "{what}: took {took}");
                    }
                    Err(e) => assert!(mm_off.abs() < 0.1, "{what}: {e}"),
                }
            }
        }
    }
}

/// With the seam under the boss: every grant a little short of the least that builds is a spent budget,
/// and a stop is a stop.
#[test]
fn a_short_grant_with_the_seam_under_the_boss_is_a_spent_budget() {
    let (boss, r, _) = CASES[1];
    let bare = post(0.0, 270.0, boss);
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
            edges: vec![edge_at(&bare, TOP)],
            size: Size::Radius(mm(r)),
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
