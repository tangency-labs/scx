// Written for solidcorex. Apache-2.0.
//! A torus less a box through its tube (row `PF5935`, case lab `torus_box_corner`): the box's
//! upright edges and the curves its faces cut on the torus, rounded.

#![allow(clippy::unwrap_used)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;

use crate::sc::{block, cut, edges_at, frame, mm, vol, with_cx};

fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The torus (major 20, minor 5, about z) less the 32 x 32 box about its axis.
fn body() -> Brep {
    let torus = with_cx(|cx| {
        scx_make::torus(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(20.0),
            mm(5.0),
            cx,
        )
        .unwrap()
        .body
    });
    cut(&torus, &block([-16.0, -16.0, -10.0], [32.0, 32.0, 20.0]))
}

/// A point on each of the four cut curves meeting at the box's upright edge at `(-16, 16)`
/// (`x` or `y` at 16, the other at 13.5, on the tube), and on that edge (`z` 0).
fn picks() -> Vec<[f64; 3]> {
    let (a, z) = (13.508_954_444_559_343, 4.910_748_522_530_022);
    vec![
        [-16.0, 16.0, 0.0],
        [-16.0, a, -z],
        [-a, 16.0, -z],
        [-16.0, a, z],
        [-a, 16.0, z],
    ]
}

/// The rounded corner at `(-16, 16)`, Sample, against the pin's (040be9a512's repro of one
/// corner, SolidCraft's): the concave N x N fill there takes the net rounds' sections, each
/// two rational arcs with a weight-derivative jump at the join, and before row `PF5935` its
/// homogeneous blend carried that jump into the patch as a crease (`Flaw::Crease` across
/// `v = 0.5`). Now Full-check clean, a solid of 12 faces, the volume the pin's within 1e-4.
fn corner(r: f64, pin: f64) {
    let b = body();
    let edges = edges_at(&b, &picks());
    let done = with_proofs(Proofs::Sample, |cx| {
        scx_blend::blend_with(
            &b,
            &[scx_blend::BlendAsk {
                edges: edges.clone(),
                size: scx_blend::Size::Radius(mm(r)),
                section: scx_surface::blend::Section::Circle,
            }],
            &scx_blend::BlendOptions::default(),
            cx,
        )
    })
    .unwrap();
    let body = done.done.body;
    let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{report:?}");
    assert_eq!(report.class, Class::Solid);
    assert_eq!(body.faces().count(), 12);
    // rounding a concave corner takes material away: below the unrounded body's volume
    let v = vol(&body);
    assert!(v < vol(&b), "{v}");
    assert!((v - pin).abs() < 1e-4 * pin, "{v} against the pin's {pin}");
}

#[test]
fn a_torus_box_corner_rounded_half_has_no_crease() {
    corner(0.5, 7_583.869_055);
}

#[test]
fn a_torus_box_corner_rounded_one_has_no_crease() {
    corner(1.0, 7_566.045_733);
}

/// All sixteen cut curves rounded 0.5, Sample (case lab `torus_box_corner` point `curves`):
/// before row `PF5935` the mitre at `(-16, 16, -3.37)` was refused as untraced, its rib's end
/// on the shared row `2.3e-15` short of it where the mirror-image corners' reach it. Now
/// Full-check clean, a solid of 15 faces, the volume the pin's (7578.000837) within 1e-6 and
/// the rolling ball's (7578.02, integrated) within 1e-5.
#[test]
fn a_torus_box_with_all_cut_curves_rounded_builds() {
    let b = body();
    let (a, z) = (13.508_954_444_559_343, 4.910_748_522_530_022);
    let mut pts = Vec::new();
    for s in [-1.0, 1.0] {
        for sz in [-1.0, 1.0] {
            for t in [-a, a] {
                pts.push([16.0 * s, t, z * sz]);
                pts.push([t, 16.0 * s, z * sz]);
            }
        }
    }
    let edges = edges_at(&b, &pts);
    assert_eq!(edges.len(), 16);
    let done = with_proofs(Proofs::Sample, |cx| {
        scx_blend::blend_with(
            &b,
            &[scx_blend::BlendAsk {
                edges,
                size: scx_blend::Size::Radius(mm(0.5)),
                section: scx_surface::blend::Section::Circle,
            }],
            &scx_blend::BlendOptions::default(),
            cx,
        )
    })
    .unwrap();
    let body = done.done.body;
    let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{report:?}");
    assert_eq!(report.class, Class::Solid);
    assert_eq!(body.faces().count(), 15);
    let (v, pin) = (vol(&body), 7_578.000_837);
    assert!((v - pin).abs() < 1e-6 * pin, "{v} against the pin's {pin}");
}
