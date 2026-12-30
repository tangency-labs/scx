// Written for solidcorex. Apache-2.0.
//! A mesh with a bump far below the tolerance asked for, reported against another kernel (#34).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_mesh::{Fit, Proof, TriMesh, faceted};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

/// The octahedron of radius 50, the middle of one face replaced by a pyramid whose base has its
/// corners `size` from the face's middle and whose tip stands 0.6 of that above it.
fn bumped(size: f64) -> Vec<[Point3; 3]> {
    let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let [a, b, c] = [p(50.0, 0.0, 0.0), p(0.0, 50.0, 0.0), p(0.0, 0.0, 50.0)];
    let [d, e, f] = [p(-50.0, 0.0, 0.0), p(0.0, -50.0, 0.0), p(0.0, 0.0, -50.0)];
    let mid = p(50.0 / 3.0, 50.0 / 3.0, 50.0 / 3.0);
    let near = |v: Point3| mid + (v - mid) * (size / (v - mid).length());
    let tip = mid + Vec3::new(1.0, 1.0, 1.0) * (0.6 * size / 3f64.sqrt());
    let mut all = vec![
        [b, d, c],
        [d, e, c],
        [e, a, c],
        [b, a, f],
        [d, b, f],
        [e, d, f],
        [a, e, f],
    ];
    for (u, v) in [(a, b), (b, c), (c, a)] {
        all.extend([
            [u, v, near(v)],
            [u, near(v), near(u)],
            [near(u), near(v), tip],
        ]);
    }
    all
}

/// The body is closed and within the tolerance at every size of the bump, which it keeps. (A bump of
/// 1e-5, the resolution itself, is refused as a folded face.)
#[test]
fn a_mesh_with_a_bump_far_below_the_tolerance_becomes_a_solid() {
    let doc = Document::default();
    let modes = [Proofs::Prove, Proofs::Sample];
    let sizes = [2e-5, 5e-5, 3.0, 5.0];
    for (proofs, size) in modes.into_iter().flat_map(|m| sizes.map(|s| (m, s))) {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mesh = TriMesh::weld_closed_exact(&bumped(size), &mut budget, &stop).unwrap();
        let fit = Fit {
            deviation: Length::from_mm(0.05),
        };
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = faceted(&mesh, fit, &mut cx).unwrap();
        assert!(
            matches!(made.proof, Proof::Proven { .. }),
            "{size}: {:?}",
            made.proof
        );
        let b = &made.made.body;
        let r = scx_check::check(b, &mut cx, Scope::Full).unwrap();
        assert!(r.is_clean() && r.class == Class::Solid, "{size}: {r:?}");
        let accuracy = RelAccuracy::new(1e-12).unwrap();
        let got = volume(b, accuracy, &mut Scratch::new(), &mut budget, &stop)
            .unwrap()
            .value;
        // an equilateral base with its corners `size` from its middle, a third of it by 0.6 size
        let bump = 0.25 * 3f64.sqrt() * 0.6 * size * size * size;
        let want = 4.0 / 3.0 * 125000.0 + bump;
        assert!((got - want).abs() < 1e-7, "{size}: {got}, not {want}");
    }
}
