// Written for solidcorex. Apache-2.0.
//! Row PF4956 (unclear-probe-2, slice 2): the pin's own case of #32044 (solidcraft#31821), the
//! overhang report's round on a cylinder's top rim. The round is a whole turn of a ring torus
//! over a quarter of its minor circle whose ball reaches the axis, so its normals all point
//! level or up (for the top rim) and level or down (for the bottom rim). The pin's bound on a
//! face's normal angles proved nothing for it (`face_normal_angle_interval`: `None`), and the
//! overhang report left the top round unmeasured; its `..._on_rounds` entry bounds a whole turn
//! of a torus by its points' heights over the major circle. A face is overhang-free to the
//! report when the upper end of its interval from the cut direction is at most a quarter turn
//! plus the limit (0.05 degrees here) and a roundoff.
//!
//! The app's test measures the bottom round's overhang area (85.208) in the fabrication
//! feature: not a kernel call, so only the kernel's proved intervals are held here.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_bodyq::face_normal_angle;
use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::sc::{cylinder, edge_at, round};

/// The torus faces of `b`.
fn rounds(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
        .map(scx_brep::Face::id)
        .collect()
}

/// Pin `a_round_on_a_cylinders_top_rim_is_checked_and_the_bottom_rims_is_measured` (#32044): the
/// cylinder of radius 10 and height 10, its top rim rounded 2: the round's normals are all up
/// or level, so the upper end of their angle to +z is at most a quarter turn plus 0.05
/// degrees (proved clear). The same round on the bottom rim: normals level or down, the upper
/// end past it (measured).
#[test]
fn a_round_on_a_cylinders_top_rim_is_proved_clear_and_the_bottom_rims_is_not() {
    let limit = FRAC_PI_2 + 0.05_f64.to_radians();
    let disc = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 10.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let interval = |b: &Brep, f: FaceId| {
        face_normal_angle(b, f, z, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap_or_else(|| panic!("no interval for the round"))
    };

    let top = round(&disc, &[edge_at(&disc, [10.0, 0.0, 10.0])], 2.0).unwrap();
    let faces = rounds(&top);
    assert_eq!(faces.len(), 1, "one round on the top rim");
    let [lo, hi] = interval(&top, faces[0]);
    let mut misses = Vec::new();
    if !(lo >= -1e-9 && hi <= limit) {
        misses.push(format!("top round: [{lo}, {hi}] past {limit}"));
    }

    let bottom = round(&disc, &[edge_at(&disc, [10.0, 0.0, 0.0])], 2.0).unwrap();
    let faces = rounds(&bottom);
    assert_eq!(faces.len(), 1, "one round on the bottom rim");
    let [lo, hi] = interval(&bottom, faces[0]);
    if !(hi > limit && lo >= FRAC_PI_2 - 1e-9 - 0.02) {
        misses.push(format!("bottom round: [{lo}, {hi}]"));
    }
    assert!(misses.is_empty(), "{misses:#?}");
}
