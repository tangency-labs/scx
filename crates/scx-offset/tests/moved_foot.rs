// Written for solidcorex. Apache-2.0.
//! Row `PF8697`: a wall with a round (radius 2) or a chamfer (2) at its foot, moved out over a pin
//! or a hole of radius 0.4 that stands 2.45 in front of it (solidcore's
//! `engine/src/tests/offset_over_features.rs`, #37081).
//!
//! **Truth.** The wall is 20 long and 9 high, so a move by `d` adds `180 d`. The round moves with
//! it, less what it has over the circle: a pin already fills the round's column up to its own
//! height, and a hole stays open up through the round (PF7800, PF7469). That is
//! `∫ 2 r² sin²a min(h(t), cap) da` over the half angle `a`, `t = off - r cos a` from the moved
//! wall and `h` the round's height there, 9 behind the wall ([`under`]). No kernel result is in it.
//!
//! A chamfer is a plane that nobody asked to move: it stays, and the wall comes down to it, until
//! the wall has passed it (as solidcore).

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use crate::in_plane::offset_faces;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_offset::Join;
use scx_surface::Surface;

use crate::sc_b12::{block, chamfer, cut, cylinder, face_at, fillet, union, vol};

/// The radius of the pins and holes.
const PIN: f64 = 0.4;
/// How far their middles stand from the wall before it moves.
const OFF: f64 = 2.45;
/// The radius of the round, and the chamfer's distance.
const SIZE: f64 = 2.0;
/// The wall's height.
const WALL: f64 = 9.0;

fn cx_in<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// What stands on the plate, or is cut in it: a pin this tall, a hole this deep, a hole right
/// through.
#[derive(Clone, Copy, Debug)]
enum Feature {
    Pin(f64),
    Hole(f64),
    Through,
}

const FEATURES: [Feature; 4] = [
    Feature::Pin(6.0),
    Feature::Pin(0.3),
    Feature::Hole(4.0),
    Feature::Through,
];

/// A plate 20 x 30 x 12 with a wall 10 thick along its back and `feature` in front of it.
fn sharp(feature: Feature) -> Brep {
    let b = union(
        &block([0.0, -30.0, 0.0], [20.0, 30.0, 12.0]),
        &block([0.0, -10.0, 12.0], [20.0, 10.0, WALL]),
    );
    let tool = |z: f64, h: f64| cylinder([10.0, -10.0 - OFF, z], [0.0, 0.0, 1.0], PIN, h);
    match feature {
        Feature::Pin(h) => union(&b, &tool(10.0, h + 2.0)),
        Feature::Hole(h) => cut(&b, &tool(12.0 - h, h + 1.0)),
        Feature::Through => cut(&b, &tool(-1.0, 14.0)),
    }
}

/// [`sharp`] with the wall's foot rounded.
fn rounded(feature: Feature) -> Brep {
    fillet(&sharp(feature), &[[1.0, -10.0, 12.0]], SIZE)
}

/// What the wall and its round have over the circle, its middle `off` in front of the wall, up to
/// the pin's height (module docs).
fn under(off: f64, feature: Feature) -> f64 {
    let cap = match feature {
        Feature::Pin(h) => h,
        Feature::Hole(_) | Feature::Through => f64::MAX,
    };
    // the angles at which the circle crosses the wall's face and the round's edge: the height
    // jumps at the one and has a corner at the other, so each piece is summed by itself
    let at = |t: f64| fmath::acos(((off - t) / PIN).clamp(-1.0, 1.0));
    let (wall, edge) = (at(0.0), at(SIZE));
    let n = 100_000;
    [[0.0, wall], [wall, edge], [edge, PI]]
        .into_iter()
        .map(|[from, to]| {
            let step = (to - from) / f64::from(n);
            (0..n)
                .map(|i| {
                    let a = from + (f64::from(i) + 0.5) * step;
                    let (sin, cos) = (fmath::sin(a), fmath::cos(a));
                    let t = off - PIN * cos;
                    let h = if t < 0.0 {
                        WALL
                    } else if t < SIZE {
                        SIZE - (SIZE * SIZE - (SIZE - t) * (SIZE - t)).sqrt()
                    } else {
                        0.0
                    };
                    2.0 * PIN * PIN * sin * sin * h.min(cap) * step
                })
                .sum::<f64>()
        })
        .sum()
}

/// What a move of the wall of `b` by `d` adds, against `want`, in both modes: what is wrong.
fn moved(b: &Brep, d: f64, want: f64) -> Vec<String> {
    let wall = face_at(b, [1.0, -10.0, 18.0]);
    let before = vol(b);
    [Proofs::Prove, Proofs::Sample]
        .into_iter()
        .filter_map(|proofs| {
            let asks = [(wall, Length::from_mm(d))];
            let got = match cx_in(proofs, |cx| offset_faces(b, &asks, Join::Extend, cx)) {
                Ok(done) => done.body,
                Err(e) => return Some(format!("{proofs:?} by {d}: {e:?}")),
            };
            let report =
                cx_in(Proofs::Prove, |cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
            if !(report.is_clean() && report.class == Class::Solid) {
                return Some(format!("{proofs:?} by {d}: {report:?}"));
            }
            let added = vol(&got) - before;
            ((added - want).abs() > 1e-6).then(|| format!("{proofs:?} by {d}: {added}, not {want}"))
        })
        .collect()
}

/// The row's moves and those between them: the round's edge clear of the feature, touching it
/// (0.05, 0.85), across it, past it, and the wall itself nearly at it. Solidcore refuses 0.85.
#[test]
fn a_round_at_a_wall_s_foot_moves_over_a_pin_or_a_hole() {
    let mut wrong = Vec::new();
    for feature in FEATURES {
        let b = rounded(feature);
        for d in [0.05, 0.1, 0.3, 0.6, 0.85, 1.0, 1.4, 1.8, 2.0] {
            let want = 20.0 * WALL * d - under(OFF - d, feature);
            wrong.extend(
                moved(&b, d, want)
                    .iter()
                    .map(|e| format!("{feature:?} {e}")),
            );
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A pin the wall itself comes over: part of it, half, and all of it inside the wall. Solidcore
/// refuses these.
#[test]
fn a_pin_the_wall_comes_over_is_joined_into_it() {
    let b = rounded(Feature::Pin(6.0));
    let mut wrong = Vec::new();
    for d in [2.1, 2.4, 2.45, 2.6, 2.85, 3.0] {
        let want = 20.0 * WALL * d - under(OFF - d, Feature::Pin(6.0));
        wrong.extend(moved(&b, d, want));
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A chamfer at the foot stays where it is, so what stands in front of it does not matter: the
/// move adds the strip `9 d` less the part of the chamfer's triangle it covers.
#[test]
fn a_chamfer_at_a_wall_s_foot_stays_where_it_is() {
    let mut wrong = Vec::new();
    for feature in FEATURES {
        let b = chamfer(&sharp(feature), &[[1.0, -10.0, 12.0]], SIZE);
        for d in [0.1, 0.6, 1.0, 1.8, 2.0] {
            let want = 20.0 * (WALL * d - (SIZE * SIZE - (SIZE - d) * (SIZE - d)) / 2.0);
            wrong.extend(
                moved(&b, d, want)
                    .iter()
                    .map(|e| format!("{feature:?} {e}")),
            );
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// `b` with each face `take` names on the NURBS image of its surface.
fn on_nets(b: &Brep, take: fn(&Surface) -> bool) -> Brep {
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let faces: Vec<FaceId> = b
        .faces()
        .filter(|f| take(f.surface()))
        .map(scx_brep::Face::id)
        .collect();
    let mut d = b.edit();
    for &f in &faces {
        let face = b.face(f).unwrap();
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    for &f in &faces {
        d.write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The same part with every plane, or every face, written as a net. The moved wall's foot is then
/// a fitted curve between two nets, and what keeps a feature in a band reads planes
/// (`flat_corner::nets`): the round was refused as soon as it touched the pin or the hole.
#[test]
fn the_same_part_on_nets_moves_as_well() {
    let mut wrong = Vec::new();
    for feature in [Feature::Pin(6.0), Feature::Hole(4.0)] {
        for (what, take) in [
            (
                "planes",
                (|s| matches!(s, Surface::Plane(_))) as fn(&Surface) -> bool,
            ),
            ("all", |_| true),
        ] {
            let b = on_nets(&rounded(feature), take);
            for d in [0.05, 0.6, 1.0, 1.4] {
                let want = 20.0 * WALL * d - under(OFF - d, feature);
                let of = moved(&b, d, want);
                wrong.extend(of.iter().map(|e| format!("{what} {feature:?} {e}")));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
