// Written for solidcorex. Apache-2.0.
//! PF3018 B27: SolidCraft's `similar_spheres_meet` (`crates/kernel-solidcore/src/tests.rs`),
//! restated on [`contact`]: two balls of radius 10 meet exactly when their centres are at
//! most 20 apart (closed form). SolidCraft's bug (bherbruck/solidcraft#232) was a mesh-pair
//! contact test that gave up past its work limit on two fine sphere meshes; scx's contact
//! reads the exact spheres, so the same pairs are decided by the gap's bracket.

#![allow(clippy::unwrap_used, clippy::disallowed_methods)]

use scx_bodyq::{Interiors, contact};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Aim;
use scx_testkit::bodies::made::sphere;

fn ball(x: f64) -> Brep {
    let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    sphere(&at, Length::from_mm(10.0), &Document::default())
        .unwrap()
        .body
}

/// SolidCraft `similar_spheres_meet` (`crates/kernel-solidcore/src/tests.rs`): centres 12,
/// 4 and 20 apart meet (two overlapping, one touching at a point), 20.5 apart do not (the
/// gap is 0.5).
#[test]
fn similar_spheres_meet() {
    let a = ball(0.0);
    for (x, meet, interiors) in [
        (12.0, true, Interiors::Overlap),
        (4.0, true, Interiors::Overlap),
        (20.0, true, Interiors::Disjoint),
        (20.5, false, Interiors::Disjoint),
    ] {
        let b = ball(x);
        let tol = 1e-9;
        let c = contact(
            &a,
            &b,
            Aim::Against(tol),
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(c.meets(tol), Some(meet), "centres {x} mm apart: {c:?}");
        if !(meet && interiors == Interiors::Disjoint) {
            assert_eq!(c.interiors, interiors, "centres {x} mm apart: {c:?}");
        }
        let exact = (x - 20.0).max(0.0);
        let g = c.closest.gap;
        if exact > 0.0 {
            assert!(g.lower() <= exact && exact <= g.upper(), "{x}: {c:?}");
        }
    }
}
