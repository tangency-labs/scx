// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel adapter blend tests (`crates/kernel-solidcore/src/blend.rs`, row
//! PF3018) as scx library tests. Each test names its SolidCraft test. (The app's planned
//! display mesh in the first is the app's.)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_brep::Brep;

use crate::sc::{
    block, chamfer, chamfer_chain, cut, cylinder, edge_at, round, round_chain, sound, union, vol,
};

/// A 40 x 40 x 20 box with a boss of radius 12 and height 40 standing on its x = 40 side,
/// half outside it (SolidCraft's `box_and_boss`).
fn box_and_boss() -> Brep {
    let b = block([0.0; 3], [40.0, 40.0, 20.0]);
    union(
        &b,
        &cylinder([40.0, 20.0, 0.0], [0.0, 0.0, 1.0], 12.0, 40.0),
    )
}

/// `blend.rs::a_blend_along_a_boss_ends_on_the_box_side_beside_it`: the boss's bottom edge
/// outside the box (a half circle) ends square on the box's side, which takes the end
/// section. Pappus: the section turned half round the axis at its centroid's radius.
#[test]
fn a_blend_along_a_boss_ends_on_the_box_side_beside_it() {
    let body = box_and_boss();
    let v0 = vol(&body);
    let c_round = 0.8 * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    for (is_round, area, c) in [
        (true, (1.0 - PI / 4.0) * 0.64, c_round),
        (false, 0.32, 0.8 / 3.0),
    ] {
        let pick = [[52.0, 20.0, 0.0]];
        let out = if is_round {
            round_chain(&body, &pick, 0.8)
        } else {
            chamfer_chain(&body, &pick, 0.8)
        }
        .unwrap_or_else(|e| panic!("round {is_round}: {e:?}"));
        sound("blended", &out);
        let want = area * PI * (12.0 - c);
        let removed = v0 - vol(&out);
        assert!(
            (removed - want).abs() < want * 2e-3,
            "round {is_round}: {removed} vs {want}"
        );
    }
}

/// `blend.rs::a_blend_ends_on_a_face_running_along_its_seam_twice` (#691): a pocket's floor
/// edge along its straight wall ends on a boss's cylinder, a face whose loop runs along its
/// seam edge twice. (SolidCraft reads the body back from STEP to get that face; scx's
/// cylinders are made so.) A concave edge: the blend adds `area * len`.
#[test]
fn a_blend_ends_on_a_face_running_along_its_seam_twice() {
    let z = [0.0, 0.0, 1.0];
    let b = union(
        &block([-55.0, -20.0, -30.0], [110.0, 70.0, 30.0]),
        &cylinder([55.0, 15.0, -50.0], z, 25.0, 50.0),
    );
    let pocket = cut(
        &block([-45.0, -21.0, -15.0], [100.0, 31.0, 16.0]),
        &cylinder([55.0, 15.0, -20.0], z, 25.0, 30.0),
    );
    let body = cut(&b, &pocket);
    let seam_twice = body.faces().any(|f| {
        f.loops().any(|l| {
            let es: Vec<_> = l.uses().map(|u| u.record().edge).collect();
            es.iter()
                .enumerate()
                .any(|(k, x)| es.iter().skip(k + 1).any(|y| y == x))
        })
    });
    assert!(seam_twice);
    let v0 = vol(&body);
    let len = 45.0 + 55.0 - 600f64.sqrt();
    let edge = [edge_at(&body, [0.0, 10.0, -15.0])];
    for (is_round, area) in [(true, 1.0 - PI / 4.0), (false, 0.5)] {
        let out = if is_round {
            round(&body, &edge, 1.0)
        } else {
            chamfer(&body, &edge, 1.0)
        }
        .unwrap_or_else(|e| panic!("round {is_round}: {e:?}"));
        sound("blended", &out);
        let added = vol(&out) - v0;
        assert!(
            (added - area * len).abs() < area * len * 0.01,
            "round {is_round}: {added} vs {}",
            area * len
        );
    }
}
