// Written for solidcorex. Apache-2.0.
//! PF9620: a rounded block far from the origin. The top of a 20 mm block leans, and its edges are
//! rounded so that each round leaves the top on the straight line it had before the lean: 2.25,
//! and at the end that came up or went down the radius that keeps that line. Two rounds of
//! unlike radius that touch the top at one corner meet in a cut that ends there on a tangency,
//! and the cut is marched ([`Owed::RibTangentEnd`]). At a few hundred metres the rounding of the
//! coordinates, magnified by that tangency, stalled the march and the blend was refused.
//!
//! A body moved is the same body: the volumes are solidcore's at the origin, for every place.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

/// The radius, and how far from the middle the rounds leave the top.
const R: f64 = 2.25;
const RAIL: f64 = 10.0 - R;

/// The block with its top through `(y, z) = (-RAIL, 10)` and `(RAIL, 10 + rise)`, and its top
/// edges: the one at `y = 10` first, the one at `y = -10` last.
fn leaning(rise: f64) -> (Brep, [EdgeId; 4]) {
    let z = |y: f64| 10.0 + (y + RAIL) * rise / (2.0 * RAIL);
    let (low, high) = (z(-10.0), z(10.0));
    let c = [
        Point3::new(-10.0, -10.0, -10.0),
        Point3::new(10.0, -10.0, -10.0),
        Point3::new(10.0, 10.0, -10.0),
        Point3::new(-10.0, 10.0, -10.0),
        Point3::new(-10.0, -10.0, low),
        Point3::new(10.0, -10.0, low),
        Point3::new(10.0, 10.0, high),
        Point3::new(-10.0, 10.0, high),
    ];
    let rings: [&[usize]; 6] = [
        &[0, 3, 2, 1],
        &[4, 5, 6, 7],
        &[0, 1, 5, 4],
        &[1, 2, 6, 5],
        &[2, 3, 7, 6],
        &[3, 0, 4, 7],
    ];
    let body = scx_make::polyhedron(&c, &rings, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body;
    let edges = [(6, 7), (5, 6), (7, 4), (4, 5)].map(|(a, b): (usize, usize)| {
        let mid = c[a].midpoint(c[b]);
        body.edges()
            .find(|e| e.start().point().midpoint(e.end().point()).distance(mid) < 1e-9)
            .unwrap()
            .id()
    });
    (body, edges)
}

/// The volume of the block leaning by `rise`, moved by `by`, its first `n` top edges rounded.
fn rounded(rise: f64, by: Affine, n: usize) -> f64 {
    let doc = Document::default();
    let (body, edges) = leaning(rise);
    let mut moved = body.edit();
    moved.transform(&by, &doc).unwrap();
    let body = moved.finish(&doc).unwrap().0;
    // the leaning end's radius: the distance from its edge to its line on the top is kept
    let end = R / (1.0 + rise / fmath::hypot(2.0 * RAIL, rise));
    let asks = [(&edges[..1], end), (&edges[1..n], R)].map(|(edges, r)| BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    });
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let out = blend(&body, &asks, cx).unwrap().done.body;
    let found = scx_check::check(&out, cx, Scope::Full).unwrap();
    assert!(found.is_clean() && found.class == Class::Solid, "{found:?}");
    assert_eq!(out.faces().len(), 6 + n);
    volume(
        &out,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn rounds_of_unlike_radius_meet_on_a_leaning_top_far_from_the_origin() {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let far = Affine::translation(Vec3::new(630_000.0, -220_500.0, 693_000.0));
    // under the 140 m from which each step of the march works beside its place (row PF9821)
    let near = Affine::translation(Vec3::new(98_000.1, -34_300.3, 107_800.7));
    let off_grid = Affine::translation(Vec3::new(630_000.1, -220_500.3, 693_000.7));
    for (rise, n, solidcore) in [
        (-0.125, 4, 7_892.124_894_478),
        (-0.125, 3, 7_912.050_072_713),
        (0.75, 4, 8_069.205_675_505),
        (2.0, 3, 8_335.556_386_644),
    ] {
        for by in [
            Affine::IDENTITY,
            far,
            off_grid,
            far * turn,
            near,
            near * turn,
        ] {
            let v = rounded(rise, by, n);
            // the coordinates' rounding, 1.2e-10, over the block's 2400 square mm
            assert!((v - solidcore).abs() < 3e-7, "{rise} {n} {by:?}: {v}");
        }
    }
}
