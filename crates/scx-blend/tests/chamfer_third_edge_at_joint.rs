// Written for solidcorex. Apache-2.0.
//! A third blended edge at the joint a curved end face is carried on past (#3241).
//!
//! The plate of `chamfer_split_edge_end`, its lower edge turning at a joint, and the upright edge at that
//! joint blended in the same call. The end face carried on ends the first lower piece. Past the joint
//! it stands in the next one too, across the corner of the three blends. That piece was left whole
//! without a word, so it took what lies behind the end face as well.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, GeomError, InsertError, Size, SurfaceExtension, SwallowedWhy,
    blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::chamfer_split_edge_end::{BOTH, Plate, mm, outline, taken_under};

/// The plate that turns up by 45 degrees at `joint`, and the upright edge there.
fn turning_at(joint: f64) -> (Plate, EdgeId) {
    let plate = Plate::new(outline(&[joint], 1.0), 0.0, false);
    let post = plate
        .body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                fmath::hypot(m.x - joint, m.y) < 1e-6 && m.z > 1.0
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    (plate, post)
}

/// The lower corner at `joint`, and the arc's face.
fn named(b: &Brep, joint: f64) -> (VertexId, FaceId) {
    let at = Point3::new(joint, 0.0, 0.0);
    let corner = b.vertices().find(|v| v.point().distance(at) < 1e-6);
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
    (corner.unwrap().id(), wall.unwrap().id())
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn sized((d, round): (f64, bool)) -> (Size, Section) {
    if round {
        (Size::Radius(mm(d)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
    }
}

/// What a blend `low` of the lower edges and one `up` of the upright one take, each a round or a
/// chamfer, a clean solid left.
fn blended(
    (plate, post): &(Plate, EdgeId),
    low: (f64, bool),
    up: (f64, bool),
    proofs: Proofs,
) -> Result<f64, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = |edges, blend| {
        let (size, section) = sized(blend);
        BlendAsk {
            edges,
            size,
            section,
        }
    };
    let asks = [ask(plate.edges.clone(), low), ask(vec![*post], up)];
    let opts = BlendOptions {
        surface_extension: if low.1 {
            SurfaceExtension::Follow
        } else {
            SurfaceExtension::default()
        },
        ..BlendOptions::default()
    };
    let out = blend_with(&plate.body, &asks, &opts, &mut cx)?.done.body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    assert!(report.undecided.is_empty(), "{report:?}");
    Ok(vol(&plate.body) - vol(&out))
}

/// How deep the lower blend is at `t` from the side.
fn depth((d, round): (f64, bool), t: f64) -> f64 {
    if round {
        d - (2.0 * d * t - t * t).max(0.0).sqrt()
    } else {
        d - t
    }
}

/// What the upright chamfer of `up` takes above the lower blend. Its triangle falls into two halves
/// alike, each on its own side of the turn, `up` long there and at its highest in the middle of the
/// cut.
fn above(up: f64, low: (f64, bool)) -> f64 {
    const N: u32 = 100_000;
    let top = 0.5 * up * fmath::sin(core::f64::consts::FRAC_PI_4);
    let mean = (0..N)
        .map(|i| {
            let x = (f64::from(i) + 0.5) / f64::from(N);
            2.0 * (1.0 - x) * (30.0 - depth(low, top * x))
        })
        .sum::<f64>()
        / f64::from(N);
    up * top * mean
}

/// What an upright round of `up` takes above the lower blend, in two halves alike: at `s` from the turn
/// it is as wide as the arc leaves, and no wider than the half of the turn.
fn above_round(up: f64, low: (f64, bool)) -> f64 {
    const N: u32 = 1000;
    let half = fmath::tan(3.0 * core::f64::consts::FRAC_PI_8);
    let foot = up / half;
    let sum: f64 = (0..N)
        .map(|i| {
            let s = foot * (f64::from(i) + 0.5) / f64::from(N);
            let arc = up - (up * up - (foot - s) * (foot - s)).sqrt();
            let wide = arc.min(s * half);
            let across: f64 = (0..N)
                .map(|j| 30.0 - depth(low, wide * (f64::from(j) + 0.5) / f64::from(N)))
                .sum();
            across * wide
        })
        .sum();
    2.0 * sum * foot / f64::from(N) / f64::from(N)
}

/// Past the joint with an upright round the lower chamfers are cut in one, each piece on the wall.
#[test]
fn an_end_face_past_an_upright_round_ends_both_chamfers() {
    let part = turning_at(2.0);
    for d in [1.6, 4.0] {
        let low = (d, false);
        let truth = taken_under(&part.0.line, d, |t| depth(low, t)) + above_round(0.5, low);
        for proofs in BOTH {
            let got = blended(&part, low, (0.5, true), proofs).unwrap();
            assert!((got - truth).abs() < 1e-3, "{d}: {got}, not {truth}");
        }
    }
}

/// Short of the joint all three are built.
#[test]
fn three_blends_at_a_joint_the_end_face_does_not_reach_are_built() {
    let part = turning_at(3.0);
    for d in [0.8, 1.2, 1.6] {
        for round in [false, true] {
            let low = (d, round);
            let truth = taken_under(&part.0.line, d, |t| depth(low, t)) + above(0.5, low);
            for proofs in BOTH {
                let got = blended(&part, low, (0.5, false), proofs).unwrap();
                assert!((got - truth).abs() < 1e-4, "{low:?}: {got}, not {truth}");
            }
        }
    }
}

/// Past the joint: a chamfer of 0.8 at 0.5 took 4.8162 where 3.4170 is right, and a round of 4 at 2
/// took 24.1633 where 16.8296 is.
///
/// A chamfer of 4 at 0.5 is refused for its first piece alone. That piece ends on the arc and on the second
/// piece's wall carried on, the line `y = x - 0.5`, 6.364 from the arc's centre. The arc of 6.5 passes over it
/// 0.564 and 2.435 from the side, by 0.136 between the two, so the two ends cross on a chamfer wider than
/// that. On one of 0.8 only the first place lies.
#[test]
fn an_end_face_that_comes_to_three_blends_is_refused() {
    for (joint, low) in [
        (0.5, (0.8, false)),
        (0.5, (4.0, false)),
        (0.5, (0.8, true)),
        (2.0, (2.0, true)),
        (2.0, (4.0, true)),
        (3.0, (4.0, true)),
    ] {
        let part = turning_at(joint);
        let (corner, wall) = named(&part.0.body, joint);
        let first = part.0.edges[0];
        for proofs in BOTH {
            let got = blended(&part, low, (0.5, false), proofs);
            let right = match &got {
                Err(InsertError::BehindEndFace { vertex, face }) => {
                    *vertex == corner && *face == wall
                }
                Err(InsertError::Swallowed { edge, cause }) => {
                    let SwallowedWhy::Alone(alone) = &**cause else {
                        panic!("{joint} {low:?}: {got:?}");
                    };
                    let ends_cross = matches!(
                        alone,
                        InsertError::Geom { cause: GeomError::EndsCross { edge, .. }, .. } if *edge == first
                    );
                    (joint, low) == (0.5, (4.0, false)) && *edge == first && ends_cross
                }
                _ => false,
            };
            assert!(right, "{joint} {low:?}: {got:?}");
        }
    }
}

/// Chamfers of 4 with the turn at 2 are refused whatever the upright one's size.
#[test]
fn wide_chamfers_at_a_small_upright_one_are_refused() {
    let part = turning_at(2.0);
    for up in [0.1, 0.5, 1.0] {
        for proofs in BOTH {
            let got = blended(&part, (4.0, false), (up, false), proofs);
            assert!(
                matches!(
                    got,
                    Err(InsertError::BehindEndFace { .. }
                        | InsertError::Unrolled { .. }
                        | InsertError::CornerSolve { .. })
                ),
                "{up}: {got:?}"
            );
        }
    }
}
