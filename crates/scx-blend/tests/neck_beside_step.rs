// Written for solidcorex. Apache-2.0.
//! A neck between two crossing bores under a low top face, the crossing edge's free ends under
//! a step beside it, past the low face's plane (row `PF8623`): the ends stand past the plane
//! where the solid is higher, so the neck still goes.
//!
//! The bore `A`, r 6 along y, and the bore `B`, r 4 up z from its middle, out of a top
//! `z = 6.5` for `y > -1` and `z = 11.5` below that, the part cut at `y = -3.55`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn up(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

/// The one edge every sample of which `on` holds for.
fn edge(body: &Brep, on: impl Fn(Point3) -> bool) -> EdgeId {
    let mut found = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=4).all(|k| {
            let width = interval.max() - interval.min();
            on(curve.point(interval.min() + width * f64::from(k) / 4.0))
        }),
        EdgeShape::Collapsed => false,
    });
    let e = found.next().unwrap().id();
    assert!(found.next().is_none());
    e
}

fn blended(
    body: &Brep,
    edge: EdgeId,
    size: Size,
    section: Section,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![edge],
        size,
        section,
    }];
    let out = blend(body, &asks, &mut cx)?.done.body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    Ok(out)
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    volume(b, accuracy, &mut s, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// What the ball of 1 rolled on both bores cannot reach, below the tops and past the cut, is
/// integrated without a kernel (columns up from the bore `A` to the lowest side of the ball
/// over its positions): 1.81240.
#[test]
fn a_neck_goes_where_the_edges_ends_are_under_a_step() {
    let doc = Document::default();
    let at = |x: f64, y: f64, z: f64| up(Point3::new(x, y, z));
    let join = |a: &Brep, b: &Brep, op| {
        boolean(a, b, op, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let cuboid = |o: &Frame, s: [f64; 3]| {
        block(o, s.map(mm), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let bore = |frame: &Frame, r: f64, h: f64| {
        cylinder(frame, mm(r), mm(h), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let along = Frame::new(
        Point3::new(0.0, -20.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    // the bore's seam is in the part cut away, so the crossing is one edge
    let (sin, cos) = fmath::sin_cos((-75.0_f64).to_radians());
    let upright = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cos, sin, 0.0),
    )
    .unwrap();
    let mut body = join(
        &cuboid(&at(-15.0, -15.0, -10.0), [30.0, 30.0, 16.5]),
        &cuboid(&at(-15.0, -15.0, -10.0), [30.0, 14.0, 21.5]),
        BooleanOp::Union,
    );
    for tool in [
        bore(&along, 6.0, 40.0),
        bore(&upright, 4.0, 30.0),
        cuboid(&at(-20.0, -20.0, -20.0), [40.0, 16.45, 60.0]),
    ] {
        body = join(&body, &tool, BooleanOp::Subtract);
    }
    let crossing = edge(&body, |q| {
        (fmath::hypot(q.x, q.y) - 4.0).abs() < 1e-6 && (fmath::hypot(q.x, q.z) - 6.0).abs() < 1e-6
    });
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let size = Size::Radius(mm(1.0));
        let out = blended(&body, crossing, size, Section::Circle, proofs)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        let taken = vol(&body) - vol(&out);
        assert!((taken - 1.812_40).abs() < 5e-5, "{proofs:?}: {taken}");
    }
}
