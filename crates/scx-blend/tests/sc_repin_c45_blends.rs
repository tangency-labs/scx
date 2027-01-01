// Written for solidcorex. Apache-2.0.
//! Rounds of the pin's repin-c45 range (f6b321b9ce), as geometry: each result checks clean at
//! Full and has the volume worked out here.
//!
//! - #34413: the edge where a round wall touches a flat one and the air between them closes to
//!   nothing, rounded.
//! - #45260: a round or chamfer of an edge that bends a little at both ends stops square there.
//!
//! scx built every one of these before the pin moved: tests alone.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_num::fmath;
use scx_num::vector3d::Vec3;

use crate::sc::b3::{
    block, chamfer, extrude_on, fillet, frame, mm, p3, plane_xy, polygon, union, with_cx,
};
use crate::sc_repin_c41_blends::holds;

/// The area between a flat line, a circle of radius `big` that touches it and a circle of radius
/// `small` that touches both, on the side where the gap closes: half the trapezium of the two
/// centres and their feet, less the sectors.
fn filled(big: f64, small: f64) -> f64 {
    let at = fmath::acos((big - small) / (big + small));
    let across = (4.0 * big * small).sqrt();
    0.5 * (across * (big + small) - big * big * at - small * small * (core::f64::consts::PI - at))
}

/// A plate with two arms and a round boss as high as the plate between them, which touches both:
/// the air between the boss and each arm narrows to a cusp at the touching line. A round there
/// fills the end of the cusp. The boss's seam stands in several places, on the picked edge too.
#[test]
fn a_round_fills_the_air_cusp_beside_a_boss() {
    let tall = 6.0;
    for big in [9.0_f64, 15.0] {
        let (left, wide, right) = (0.7 * big, big + 7.0, big + 9.0);
        let base = union(
            &block([0.0, -wide, 0.0], [right, wide, tall]),
            &block([-left, big, 0.0], [1.0, wide, tall]),
        );
        let base = union(&base, &block([-left, -wide, 0.0], [1.0, -big, tall]));
        let half_disc = 0.5 * core::f64::consts::PI * big * big;
        let plain = (2.0 * right * wide + 2.0 * left * (wide - big) + half_disc) * tall;
        for seam in [0.0_f64, 0.6131, 2.0, 90.0_f64.to_radians()] {
            let x = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
            let f = frame(p3(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), x);
            let boss = with_cx(|cx| scx_make::cylinder(&f, mm(big), mm(tall), cx))
                .unwrap()
                .body;
            let body = union(&base, &boss);
            holds(&body, plain, &format!("boss {big}, seam {seam}"));
            for r in [0.2, 0.9] {
                let what = format!("boss {big}, seam {seam}, round {r}");
                let fill = filled(big, r) * tall;
                let (up, down) = (p3(0.0, big, 3.0), p3(0.0, -big, 3.0));
                let one = fillet(&body, &[up], r).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                holds(&one, plain + fill, &what);
                let two = fillet(&body, &[down, up], r).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                holds(&two, plain + 2.0 * fill, &what);
            }
        }
    }
}

/// A bar 5 deep and 4 high whose front bends by a few degrees at both ends of a straight middle of
/// 50, forward or back, the middle's top edge rounded or chamfered. The blend stops square at both
/// ends of the picked edge (ruling D166): it takes its corner section over the edge's own length.
#[test]
fn a_blend_that_ends_at_a_slight_bend_stops_square() {
    let (deep, tall, long, wing, size) = (5.0, 4.0, 50.0, 8.0, 2.0);
    for bend in [3.0_f64, 5.0, 8.0, -3.0, -5.0, -8.0] {
        let (c, s) = (
            wing * fmath::cos(bend.to_radians()),
            wing * fmath::sin(bend.to_radians()),
        );
        let outline = polygon(&[
            [-c, -s],
            [0.0, 0.0],
            [long, 0.0],
            [long + c, -s],
            [long + c, deep],
            [-c, deep],
        ]);
        let bar = extrude_on(&plane_xy(), outline, vec![], 0.0, tall);
        let plain = ((long + 2.0 * c) * deep + c * s) * tall;
        holds(&bar, plain, &format!("bend {bend}"));
        let edge = p3(0.5 * long, 0.0, tall);
        let what = format!("bend {bend}");
        let round = fillet(&bar, &[edge], size).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let corner = (1.0 - 0.25 * core::f64::consts::PI) * size * size;
        holds(&round, plain - corner * long, &what);
        let flat = chamfer(&bar, &[edge], size).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        holds(&flat, plain - 0.5 * size * size * long, &what);
    }
}
