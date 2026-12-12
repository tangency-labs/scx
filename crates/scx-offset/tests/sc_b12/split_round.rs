// Written for solidcorex. Apache-2.0.
//! SolidCraft's `kernel-solidcore/src/splitface.rs`
//! `a_tube_splits_by_a_round_on_a_cylinder_rim_and_by_the_round_of_its_shell` (batch B12).

use core::f64::consts::PI;
use scx_num::fmath;

use scx_boolean::Tool;
use scx_brep::{Brep, RegionId};
use scx_num::budget::{Budget, Stop};

use super::{copy_faces, cut, cylinder, fillet, near, shelled, with_cx};

/// A region's volume: the middle of its shells' enclosures, each at most 1e-4 wide.
fn region_volume(b: &Brep, r: RegionId) -> f64 {
    b.region(r)
        .unwrap()
        .shells()
        .map(|s| {
            let e =
                scx_mass::enclose_shell(b, s.id(), 1e-4, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
            0.5 * (e.lo + e.hi)
        })
        .sum()
}

/// A cylinder r 20, 20 tall, its bottom rim rounded r 5: the round is the torus of major radius
/// 15 and tube radius 5 about (0, 0, 5). Shelled 2 in from the top, the cavity's round is that
/// torus with tube radius 3. A tube r 16 to 17, 20 tall, split by either round (copied out as a
/// sheet): below the torus of tube radius r it holds 2 pi times the integral of
/// (5 - sqrt(r^2 - u^2)) (15 + u) over u = rho - 15 in [1, 2].
#[test]
fn a_tube_splits_by_a_round_on_a_cylinder_rim_and_by_the_round_of_its_shell() {
    let disc = cylinder([0.0; 3], [0.0, 0.0, 1.0], 20.0, 20.0);
    let rounded = fillet(&disc, &[[20.0, 0.0, 0.0]], 5.0);
    let shell = shelled(&rounded, &[[0.0, 0.0, 20.0]], 2.0).unwrap();
    let tube = cut(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 17.0, 20.0),
        &cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 16.0, 22.0),
    );
    let whole = PI * (289.0 - 256.0) * 20.0;
    let f = |r: f64, u: f64| u / 2.0 * (r * r - u * u).sqrt() + r * r / 2.0 * fmath::asin(u / r);
    let g = |r: f64, u: f64| -fmath::powf(r * r - u * u, 1.5) / 3.0;
    let below =
        |r: f64| 2.0 * PI * (5.0 * 16.5 - (g(r, 2.0) - g(r, 1.0)) - 15.0 * (f(r, 2.0) - f(r, 1.0)));
    for (b, r) in [(&rounded, 5.0), (&shell, 3.0)] {
        let z = 5.0 - (r * r - 2.5f64 * 2.5).sqrt();
        let round = copy_faces(b, &[[17.5, 0.0, z]]);
        let facing = round.faces().next().unwrap().id();
        let sides = with_cx(|cx| {
            scx_boolean::split(
                &tube,
                &Tool::Sheet {
                    sheet: &round,
                    facing,
                },
                cx,
            )
        })
        .unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        let body = &sides.done.body;
        let mut v: Vec<f64> = [&sides.front, &sides.back]
            .iter()
            .map(|rs| rs.iter().map(|&id| region_volume(body, id)).sum())
            .collect();
        v.sort_by(f64::total_cmp);
        let low = below(r);
        near(&format!("r {r} low"), v[0], low.min(whole - low), 1e-6);
        near(&format!("r {r} high"), v[1], low.max(whole - low), 1e-6);
    }
}
