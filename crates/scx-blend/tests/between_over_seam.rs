// Written for solidcorex. Apache-2.0.
//! A filling between two posts whose contact with one of them leans across that post's seam (PF12252).
//!
//! The filling's round touches the post along the contact, so the seam, which crosses the contact, touches
//! the round there. The body is the same wherever the seam stands: every seam gives the filling's volume
//! that a seam on the post's far side gives, and one face more where the seam parts the post's wall.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BetweenAsk, Size, blend_between};
use scx_brep::op::{Cx, NoTrace, Outcome, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::b3::{block, close, full_clean, mm, p3, shells, union, vol, with_cx};

/// A post on `z = 7` with its axis at `x`, `radii` at its foot and top, its seam at `seam` degrees.
fn post(x: f64, radii: [f64; 2], height: f64, seam: f64) -> Brep {
    let turn = seam.to_radians();
    let frame = Frame::new(
        p3(x, 0.0, 7.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
    )
    .unwrap();
    let [foot, top] = radii.map(mm);
    with_cx(|cx| {
        if radii[0].to_bits() == radii[1].to_bits() {
            scx_make::cylinder(&frame, foot, mm(height), cx)
                .unwrap()
                .body
        } else {
            scx_make::cone(&frame, [foot, top], mm(height), cx)
                .unwrap()
                .body
        }
    })
}

/// The wall of the post whose axis is at `x`.
fn wall(body: &Brep, x: f64) -> Vec<FaceId> {
    let of = |s: &Surface| match s {
        Surface::Cylinder(c) => Some(c.frame().origin().x),
        Surface::Cone(c) => Some(c.frame().origin().x),
        _ => None,
    };
    body.faces()
        .filter(|f| of(f.surface()).is_some_and(|at| (at - x).abs() < 1e-9))
        .map(scx_brep::Face::id)
        .collect()
}

/// Two posts 40 apart on a plate, 30 and 36 high, the first one of `radii` at foot and top and the
/// second straight of 15, their seams at `seams` degrees; a ball of 8 rolled between them.
/// The volume the filling adds, and the body.
fn filled(radii: [f64; 2], seams: [f64; 2], proofs: Proofs) -> (f64, Brep) {
    let plate = block([-60.0, -60.0, -3.0], [100.0, 60.0, 7.0]);
    let one = union(&plate, &post(0.0, radii, 30.0, seams[0]));
    let body = union(&one, &post(40.0, [15.0; 2], 36.0, seams[1]));
    let ask = BetweenAsk {
        sides: [wall(&body, 0.0), wall(&body, 40.0)],
        size: Size::Radius(mm(8.0)),
        section: Section::Circle,
        near: None,
    };
    let (doc, set) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
    let out = blend_between(&body, &[ask], &mut cx)
        .unwrap_or_else(|e| panic!("seams at {seams:?}: {e:?}"))
        .body()
        .clone();
    (vol(&out) - vol(&body), out)
}

/// The filling with the seams of both posts turned to their far sides, and with the first post's seam at
/// each of `seams`: one solid, clean under the Full check, with the same volume.
fn the_same_with_its_seam_at(radii: [f64; 2], seams: &[f64], proofs: Proofs) {
    let (want, _) = filled(radii, [180.0, 0.0], Proofs::Prove);
    assert!(want > 1000.0, "{want}");
    for &seam in seams {
        let (added, body) = filled(radii, [seam, 162.0], proofs);
        let what = format!("seam at {seam}");
        full_clean(&body, &what);
        assert_eq!(shells(&body), 1, "{what}");
        close(added, want, 1e-6, &what);
    }
}

#[test]
fn a_posts_seam_under_the_fillings_rim_leaves_the_same_body() {
    // The contact runs from 29.53 degrees at the foot to 23.04 at the top.
    the_same_with_its_seam_at([15.0, 12.0], &[24.0, 26.5, 29.0, -26.5], Proofs::Prove);
}

#[test]
fn a_posts_seam_under_the_fillings_rim_leaves_the_same_body_under_samples() {
    the_same_with_its_seam_at([15.0, 12.0], &[24.0, 26.5, 29.0], Proofs::Sample);
}
