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

use scx_boolean::Cut;
use scx_brep::Brep;
use scx_brep::op::Proofs;
use scx_curve::{Circle, Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::sc::{frame, mm, vol, with_cx};
use crate::two_rims_over_foot::{BOTTOM, CASES, TOP, post, rounded};

/// The boss is at 270 degrees. Beside it, at the ends of what the rim's round takes, within that, right
/// under the boss, and a hair off it.
const SEAMS: [f64; 11] = [
    200.0, 235.0, 240.0, 250.0, 262.0, 269.999, 270.0, 285.0, 290.0, 300.0, 330.0,
];

#[test]
fn a_rim_rolls_over_the_foot_round_wherever_the_seam_is() {
    for (boss, r, one) in CASES {
        for seam in SEAMS {
            let bare = post(0.0, seam, boss);
            for rim in [TOP, BOTTOM] {
                let what = format!("boss {boss:?} r {r} seam {seam} rim {rim:?}");
                let made = rounded(&bare, &[rim], r, Proofs::Sample)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                let took = vol(&bare) - vol(&made);
                assert!((took - one).abs() < 1e-4, "{what}: took {took}");
            }
        }
    }
}

#[test]
fn both_rims_roll_over_the_foot_round_wherever_the_seam_is() {
    for (boss, r, one) in CASES {
        for seam in SEAMS {
            let bare = post(0.0, seam, boss);
            let what = format!("boss {boss:?} r {r} seam {seam}");
            let made = rounded(&bare, &[TOP, BOTTOM], r, Proofs::Sample)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let took = vol(&bare) - vol(&made);
            assert!((took - 2.0 * one).abs() < 2e-4, "{what}: took {took}");
        }
    }
}

/// The seam leaves no trace in what is built: as many faces as with the seam away from the boss.
#[test]
fn the_seam_adds_no_face() {
    for (boss, r, _) in CASES {
        let faces = |seam: f64| {
            let bare = post(0.0, seam, boss);
            let made = rounded(&bare, &[TOP], r, Proofs::Sample).unwrap();
            made.faces().count()
        };
        let away = faces(90.0);
        for seam in SEAMS {
            assert_eq!(faces(seam), away, "boss {boss:?} r {r} seam {seam}");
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
                    let took = vol(&bare) - vol(&made);
                    assert!((took - one).abs() < 1e-4, "{what} {proofs:?}: took {took}");
                }
            }
        }
    }
}
