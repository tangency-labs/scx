// Written for solidcorex. Apache-2.0.
//! Row PF13385: a spline wall that leaves a flat face at their shared edge by a few millionths a
//! millimetre. The face is `(0..10, 0..4)` in `z = 0`, the wall `(10 v, 4 u, h(u))` over the whole of
//! it, or widening past its sides by 1 a millimetre. Both are turned, and both have the edge `y = 0`.
//! Within the resolution of the face for a while, the wall then parts: a wedge that opens from its
//! edge, no crossing. One that comes back through the face crosses it and is still told.

#![allow(missing_docs, clippy::unwrap_used)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_check::{Finding, Findings, faces_cross};
use scx_curve::Curve;
use scx_num::budget::Stop;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;

use crate::faces_cross_flat_net::{Leaf, Sewing, along, pieces};

/// The side of a face from `x` on, `wide` a millimetre outwards: the places `(y, z)` as the control points
/// of quadratic pieces.
fn side(x: f64, wide: f64, at: &[[f64; 2]]) -> Vec<[f64; 3]> {
    let out = if x > 0.0 { wide } else { -wide };
    at.iter().map(|&[y, z]| [x + out * y, y, z]).collect()
}

/// A leaf from the shared edge `ab` on, its sides along `y` on `at`.
fn leaf(s: &mut Sewing<'_>, [a, b]: [VertexId; 2], ab: EdgeId, wide: f64, at: &[[f64; 2]]) -> Leaf {
    let sides = [0.0, 10.0].map(|x| side(x, wide, at));
    let [c, d] = sides.each_ref().map(|q| s.vertex(*q.last().unwrap()));
    let cd = s.line([c, d]);
    let [ac, bd] = [(&sides[0], [a, c]), (&sides[1], [b, d])].map(|(q, ends)| {
        let points: Vec<_> = q.iter().map(|&p| s.put(p)).collect();
        let curve = NurbsCurve::new(pieces(2, (points.len() - 1) / 2), points, None).unwrap();
        s.edge(Curve::Nurbs(Arc::new(curve)), ends)
    });
    let uses = vec![
        (ac, Sense::Forward, along([0.0, 0.0], [1.0, 0.0])),
        (cd, Sense::Forward, along([1.0, 0.0], [0.0, 1.0])),
        (bd, Sense::Reversed, along([0.0, 1.0], [1.0, 0.0])),
        (ab, Sense::Reversed, along([0.0, 0.0], [0.0, 1.0])),
    ];
    let [p, q] = sides;
    let points = p.into_iter().zip(q).flat_map(|(p, q)| [p, q]).collect();
    ([2, 1], points, None, uses)
}

/// The flat face and the wall, `heights` its control points' heights at `y` = 0, 0.5 to 4.
fn body(heights: &[f64; 9], wide: f64, turned_round: bool) -> Brep {
    let m = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let at: Vec<[f64; 2]> = (0..9u8)
        .zip(*heights)
        .map(|(k, z)| [0.5 * f64::from(k), z])
        .collect();
    on(&m, &at, wide, turned_round)
}

/// The flat face and the wall on the places `(y, z)` of `at`, both moved by `m`.
fn on(m: &Affine, at: &[[f64; 2]], wide: f64, turned_round: bool) -> Brep {
    let mut s = Sewing::new(m);
    let ends = [0.0, 10.0].map(|x| s.vertex([x, 0.0, 0.0]));
    let ab = s.line(ends);
    let level: Vec<[f64; 2]> = at.iter().map(|&[y, _]| [y, 0.0]).collect();
    let flat = leaf(&mut s, ends, ab, 0.0, &level);
    let wall = leaf(&mut s, ends, ab, wide, at);
    s.body(vec![flat, wall], turned_round)
}

fn check(b: &Brep, proofs: Proofs) -> Findings {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    faces_cross(
        b,
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
    .unwrap()
}

/// What the check says of the wall on `heights`, up and down, in both orders and both modes.
fn each(heights: &[f64; 9], mut told: impl FnMut(&str, &Findings)) {
    for up in [1.0, -1.0] {
        let heights = heights.map(|h| up * h);
        for (wide, turned_round) in [(0.0, false), (0.0, true), (1.0, false), (1.0, true)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let f = check(&body(&heights, wide, turned_round), proofs);
                told(
                    &format!("{heights:?} {proofs:?} {wide} {turned_round}: {f:?}"),
                    &f,
                );
            }
        }
    }
}

/// Within the resolution of the face over the first piece at least, then away.
const PARTS: [[f64; 9]; 3] = [
    [0.0, 3e-6, 6e-6, 9e-6, 1.2e-5, 1.5e-5, 1.8e-5, 2.1e-5, 1e-3],
    [0.0, 0.0, 4e-6, 8e-6, 1.6e-5, 2.4e-5, 4e-5, 5.6e-5, 1.0],
    [0.0, 1e-6, 2e-6, 3e-6, 4e-6, 5e-6, 6e-6, 7e-6, 1.1e-5],
];
/// Off by more than the resolution, and back through the face.
const BACK: [[f64; 9]; 2] = [
    [0.0, 3e-6, 6e-6, 9e-6, 1.2e-5, 1.5e-5, 1.8e-5, 2.1e-5, -1.0],
    [0.0, 0.0, 4e-6, 8e-6, 4e-5, 7.2e-5, -1e-3, -2e-3, -3e-3],
];

#[test]
fn a_wall_that_parts_slowly_from_the_edge_it_shares_crosses_nothing() {
    let mut wrong = Vec::new();
    for heights in PARTS {
        each(&heights, |name, f| {
            if !f.is_clean() {
                wrong.push(name.to_owned());
            }
        });
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn a_wall_that_comes_back_is_still_told() {
    let mut wrong = Vec::new();
    for heights in BACK {
        each(&heights, |name, f| {
            let told = (f.list.iter()).any(|x| matches!(x, Finding::FacesCross { .. }));
            if !told {
                wrong.push(name.to_owned());
            }
        });
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The wall parts by 1.024e-5, comes back to 2e-7 of the face a millimetre from the edge and leaves for good,
/// 8 km out along the edge, where each of the steps back is under the rounding of a place. It is over
/// the face all the way, so the tracer has no curve to give: the shared piece alone keeps the pair open.
#[test]
fn a_wall_that_comes_back_in_steps_under_the_rounding_is_not_told_clean() {
    let mut heights = vec![0.0, 5.12e-6];
    heights.extend((0..=102).map(|j| 1.024e-5 + (2e-7 - 1.024e-5) * f64::from(j) / 102.0));
    heights.extend([4e-5, 8e-5]);
    let at: Vec<[f64; 2]> = (0..107u8)
        .zip(heights)
        .map(|(k, z)| [0.01 * f64::from(k), z])
        .collect();
    let m = Affine::translation(Vec3::new(8e6, 0.0, 0.0));
    let f = check(&on(&m, &at, 0.0, false), Proofs::Prove);
    assert!(!f.is_clean(), "{f:?}");
}
