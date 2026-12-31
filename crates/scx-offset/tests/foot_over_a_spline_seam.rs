// Written for solidcorex. Apache-2.0.
//! A hole's wall moved, or the part hollowed, beside the round at the hole's mouth where that round
//! runs over the seam of a wall that is one closed spline (issue 2829). Such a round is stored on the
//! wall gone round more than once, so that its rail need not stop at the seam.
//!
//! The outline is the closed spline through 36 points, one every 10 degrees, at `16 + 2 cos 3a` or at
//! 16 all round from the axis, its start toward +x; z 0 to 36. A hole of radius 5 at z 18 goes from the
//! axis out, toward +x or 60 degrees, or one of radius 6 right through along x. The mouth is rounded
//! 1.7.
//!
//! **Volumes.** By quadrature, without the kernel, as at `foot_over_a_seam`'s post: the outline's area
//! by its height, less the hole's section by the outline above it, less the round. A shell is the solid
//! less the one inside it, or the one outside it less the solid: the outline moved along its normal,
//! hole, ends and round changed by the wall.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::Brep;
use scx_brep::op::Proofs;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_offset::{Join, shell};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};

use crate::foot_over_a_seam::{holds, moved, moved_twice, stands, under};
use crate::sc_b11::{cut, face_at, fillet, frame, mm, rel, vol, with_cx};

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// The outline's distance from the axis at the angle `a`.
fn radius(lobes: f64, a: f64) -> f64 {
    16.0 + lobes * scx_num::fmath::cos(3.0 * a)
}

/// The outline's points at `16 + lobes cos 3a`, closed by the first again.
fn points(lobes: f64) -> Vec<Point2> {
    (0..=36)
        .map(|k| {
            let a = f64::from(k % 36 * 10).to_radians();
            let (r, (sin, cos)) = (radius(lobes, a), scx_num::fmath::sin_cos(a));
            Point2::new(r * cos, r * sin)
        })
        .collect()
}

/// The post of one closed spline wall.
fn post(lobes: f64) -> Brep {
    let outline: Vec<Segment> = fit_beziers(&points(lobes), Closure::Closed)
        .unwrap()
        .iter()
        .map(|&[a, b, c, d]| Segment::cubic(a, b, c, d))
        .collect();
    let joins = vec![vec![true; outline.len()]];
    with_cx(|cx| {
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(0.0), mm(36.0));
        scx_make::extrude_joined(&region, &joins, &Frame::WORLD, span, cx)
            .unwrap()
            .body
    })
}

/// What a level hole takes away, its own seam on top.
fn hole(from: [f64; 3], way: [f64; 3], r: f64, long: f64) -> Brep {
    let on = frame(from, way, [0.0, 0.0, 1.0]);
    with_cx(|cx| scx_make::cylinder(&on, mm(r), mm(long), cx).unwrap().body)
}

/// The post with a hole toward `deg` degrees, its mouth rounded 1.7.
fn holed(lobes: f64, deg: f64) -> Brep {
    let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
    let body = cut(
        &post(lobes),
        &hole([0.0, 0.0, 18.0], [c, s, 0.0], 5.0, 32.0),
    );
    let r = radius(lobes, deg.to_radians());
    fillet(&body, &[[r * c, r * s, 23.0]], 1.7)
}

/// The hole's wall moves out by 0.5, the hole then 5.5: over the seam and clear of it.
#[test]
fn a_hole_is_moved_with_its_mouth_over_a_spline_s_seam() {
    for (lobes, deg, want) in [
        (2.0, 60.0, [28_054.092_099, 27_819.435_183]),
        (2.0, 0.0, [27_731.569_212, 27_435.333_018]),
        (0.0, 0.0, [27_675.373_032, 27_413.320_272]),
    ] {
        let body = holed(lobes, deg);
        assert!(rel(vol(&body), want[0]) < 1e-9, "{lobes}, {deg}");
        let (s, c) = scx_num::fmath::sin_cos(f64::to_radians(deg));
        let wall = face_at(&body, [8.0 * c, 8.0 * s, 23.0]);
        for proofs in BOTH {
            let tag = format!("{lobes}, {deg}, {proofs:?}");
            let made = moved(&body, &[wall], -0.5, proofs, &tag);
            stands(&made, want[1], 1e-9, &tag);
        }
    }
}

/// Hollowed to 1.5 with the bottom open, inward and outward, the hole on one side or right through.
#[test]
fn a_spline_post_is_hollowed_with_the_mouth_over_its_seam() {
    for (lobes, deg, wants) in [
        (2.0, 60.0, [7_094.164_625, 7_855.792_412]),
        (2.0, 0.0, [7_197.202_336, 7_939.148_763]),
        (0.0, 0.0, [6_962.226_592, 7_694.855_557]),
    ] {
        hollows(&holed(lobes, deg), wants, &format!("{lobes}, {deg}"));
    }
}

/// The hole of 6 right through, both its mouths rounded: over the seam, and clear of it.
#[test]
fn a_spline_post_is_hollowed_with_a_hole_through_it() {
    let body = cut(
        &post(2.0),
        &hole([-32.0, 0.0, 18.0], [1.0, 0.0, 0.0], 6.0, 64.0),
    );
    let body = fillet(&body, &[[18.0, 0.0, 24.0], [-14.0, 0.0, 24.0]], 1.7);
    assert!(rel(vol(&body), 25_496.907_825) < 1e-9);
    hollows(&body, [7_626.980_379, 8_498.733_592], "through");
}

/// `body` hollowed to 1.5, inward under `Prove` and outward under `Sample`, its bottom open, holds
/// `wants`. The wall moved along its normal is fitted within the resolution.
fn hollows(body: &Brep, wants: [f64; 2], tag: &str) {
    let bottom = face_at(body, [0.0, 0.0, 0.0]);
    for ((wall, proofs), want) in [(-1.5, Proofs::Prove), (1.5, Proofs::Sample)]
        .into_iter()
        .zip(wants)
    {
        let tag = format!("{tag}, {wall}, {proofs:?}");
        let made = under(proofs, |cx| {
            shell(body, &[bottom], mm(wall), Join::Extend, cx)
        })
        .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
        .body;
        stands(&made, want, 1e-7, &tag);
    }
}

/// A part moved twice has its wall rounded twice and the wall its round rolls on placed once: the
/// two are one wall still.
#[test]
fn a_part_moved_twice_is_moved_beside_its_mouth() {
    let body = holed(2.0, 0.0);
    let wall = face_at(&body, [8.0, 0.0, 23.0]);
    let placed = moved_twice(&body);
    let made = moved(&placed, &[wall], -0.5, Proofs::Sample, "twice");
    stands(&made, 27_435.333_018, 1e-9, "twice");
}

/// Clear of the seam nothing is left undecided either.
#[test]
fn a_hole_clear_of_a_spline_s_seam_is_moved_as_before() {
    let body = holed(2.0, 60.0);
    let half = 3.0_f64.sqrt() / 2.0;
    let wall = face_at(&body, [4.0, 8.0 * half, 23.0]);
    let made = moved(&body, &[wall], -0.5, Proofs::Prove, "clear");
    holds(&made, 27_819.435_183, "clear");
}
