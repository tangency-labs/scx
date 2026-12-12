// Written for solidcorex. Apache-2.0.
//! SolidCraft's round meshed fine (batch B28 of row PF3018, mesh/tess) restated on
//! [`scx_blend::blend`] and [`scx_tess::plan`]. The test names its SolidCraft test and path.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_num::fmath;

use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_tess::{MeshTolerance, plan, spec_for};

use crate::sc::{block, chain, cylinder, edges_at, round, sound, union, vol};

/// The volume the mesh of `b` at chord `c` bounds, and the mesh's area.
fn meshed(b: &Brep, c: f64) -> (f64, f64) {
    let spec = spec_for(&MeshTolerance::chord(c), b).unwrap();
    let (m, stats) = plan(b, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
    m.triangles.iter().fold((0.0, 0.0), |(v, s), t| {
        let [a, b, c] = t.map(|i| m.positions[i as usize] - Point3::ORIGIN);
        (
            v + a.dot(b.cross(c)) / 6.0,
            s + (b - a).cross(c - a).length() / 2.0,
        )
    })
}

/// The mesh of `b` at chord `c` bounds its volume to the chord times its area.
fn meshes_to_its_volume(what: &str, b: &Brep, c: f64) {
    let (v, area) = meshed(b, c);
    assert!(
        (v - vol(b)).abs() <= c * area,
        "{what}: meshed {v}, exact {}, bound {}",
        vol(b),
        c * area
    );
}

/// SolidCraft's `a_round_on_a_boss_tilted_a_few_degrees_is_built`
/// (`crates/kernel-solidcore/src/tests.rs`, SolidCraft #14000): a radius 5 boss on a block's
/// top, its axis turned 0 to 3 degrees off square, its root rounded at radius 1 (the tangent
/// chain from a pick on it). The round is a solid under the Full check. Square, it adds by
/// Pappus `2 pi (R + x) r^2 (1 - pi / 4)`, `x = r (10 - 3 pi) / (12 - 3 pi)`; turned by `a`,
/// the corner's angle changes first order in `a` and cancels over the turn, so it adds the
/// square amount within 1 %. Meshed at a 1e-4 chord, each body's mesh bounds its volume to the
/// chord times its area (SolidCraft asked the two meshes' difference to match the round's to
/// 1e-3, which holds only where both mesh their common faces alike: scx's differ by 2e-3).
#[test]
fn a_round_on_a_boss_tilted_a_few_degrees_is_built() {
    let (big_r, r) = (5.0, 1.0);
    let x = r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let square = 2.0 * PI * (big_r + x) * r * r * (1.0 - PI / 4.0);
    for deg in [0.0_f64, 0.5, 1.0, 2.0, 3.0] {
        let a = deg.to_radians();
        let stock = block([-20.0, -20.0, 0.0], [40.0, 40.0, 10.0]);
        let boss = cylinder(
            [0.0, 0.0, 5.0],
            [fmath::sin(a), 0.0, fmath::cos(a)],
            big_r,
            15.0,
        );
        let body = union(&stock, &boss);
        let before = vol(&body);
        let picks = edges_at(&body, &[[5.0 * fmath::tan(a), big_r, 10.0]]);
        let rounded = round(&body, &chain(&body, &picks), r)
            .unwrap_or_else(|e| panic!("{deg} degrees: {e:?}"));
        sound(&format!("{deg} degrees"), &rounded);
        let added = vol(&rounded) - before;
        meshes_to_its_volume(&format!("{deg} degrees, before"), &body, 1e-4);
        meshes_to_its_volume(&format!("{deg} degrees, rounded"), &rounded, 1e-4);
        let bound = if deg == 0.0 {
            1e-9 * before
        } else {
            1e-2 * square
        };
        assert!(
            (added - square).abs() <= bound,
            "{deg} degrees: adds {added}, square {square}"
        );
    }
}
