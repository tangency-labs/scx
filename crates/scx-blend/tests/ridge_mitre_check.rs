// Written for solidcorex. Apache-2.0.
//! Rounds along a cylinder's rim under a ridge roof meet at the ridge in a mitre (row
//! `PF2742`, its periodic-cylinder half): the two rounds' faces share the mitre edge, a crease
//! that closes to a tangent joint where the mitre reaches the cylinder, and the Full check
//! must decide that pair.
//!
//! The rounds are mitre nets (`MitreNet`), each fitted about `3.3e-6` to `4e-6` from the mitre
//! edge: the least bound a band through the edge holds is then at or past the allowance, so
//! before the pair was asked whole and the intersector stalled where the crease closes on
//! the cylinder (`SsiRefused` `Stalled` at the ridge), leaving the result Ok with Full
//! undecided. The bands are now proved through the two images measured against each other
//! (`scx-check` `cross::band`, "Images measured against each other"), as side bands are.
//!
//! The pin builds and validates both; the volumes are checked against its own.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{ChainAngles, pick_at, tangent_edge_chain};
use scx_boolean::{BooleanOp, boolean_with};
use scx_brep::op::{Cx, MergeFaces, PlainCx};
use scx_brep::{Brep, Document, EdgeId, Entity, EntityKind};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

/// A cylinder of radius 5 to z 12 (its seam at `seam` degrees about z) under a ridge roof:
/// two planes through the line y = 0, z = 8, falling with slope 0.6 either side.
fn roof(seam: f64) -> Brep {
    let a = seam.to_radians();
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
    )
    .unwrap();
    let mut b = made::cylinder(&f, mm(5.0), mm(12.0), &Document::default())
        .unwrap()
        .body;
    for sign in [1.0, -1.0] {
        let n = Vec3::new(0.0, sign * 0.6, 1.0)
            .normalized()
            .unwrap()
            .as_vec();
        let yv = n.cross(Vec3::X).normalized().unwrap().as_vec();
        let o = Point3::new(0.0, 0.0, 8.0) - Vec3::X * 20.0 - yv * 20.0;
        let frame = Frame::new(o, n, Vec3::X).unwrap();
        let block = made::block(&frame, [40.0, 40.0, 20.0].map(mm), &Document::default())
            .unwrap()
            .body;
        b = with_cx(|cx| {
            boolean_with(
                &b,
                &block,
                BooleanOp::Subtract,
                MergeFaces::AcrossOperandEdges,
                cx,
            )
        })
        .unwrap()
        .body;
    }
    b
}

/// The rim edges either side of the ridge, as one tangent chain each.
fn rims(body: &Brep) -> Vec<EdgeId> {
    let (px, py) = (-2.5, 5.0 * 0.75_f64.sqrt());
    let z = 8.0 - 0.6 * py;
    let points = [Point3::new(px, py, z), Point3::new(px, -py, z)];
    let found = pick_at(
        body,
        &points,
        EntityKind::Edge,
        mm(1e-4),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let picked: Vec<EdgeId> = found
        .iter()
        .map(|near| {
            match near
                .iter()
                .min_by(|a, b| a.distance.total_cmp(&b.distance))
                .map(|n| n.entity)
            {
                Some(Entity::Edge(e)) => e,
                other => panic!("no rim edge: {other:?}"),
            }
        })
        .collect();
    let mut edges = Vec::new();
    for e in picked {
        let chain = tangent_edge_chain(
            body,
            &[e],
            &[],
            ChainAngles::one(2_f64.to_radians()),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        edges.extend(chain.edges);
    }
    edges.sort_unstable();
    edges.dedup();
    edges
}

/// Rounds the rims at `r` and checks the result at Full: a solid, nothing found, nothing
/// undecided. Returns its volume.
fn rounded_clean(seam: f64, r: f64) -> f64 {
    let body = roof(seam);
    let ask = BlendAsk {
        edges: rims(&body),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let made = with_cx(|cx| blend(&body, &[ask], cx)).unwrap();
    let b = &made.done.body;
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn ridge_mitre_of_rounds_is_decided_on_a_periodic_cylinder() {
    // The seam off the ridge's plane (60 degrees) and on it (90): the same body either way.
    let v = rounded_clean(60.0, 1.0);
    let w = rounded_clean(90.0, 1.0);
    assert!((v - w).abs() <= 1e-7 * w, "{v} {w}");
    assert!((v - PIN_R1).abs() <= 1e-7 * PIN_R1, "{v}");
}

#[test]
fn ridge_mitre_of_half_unit_rounds_is_decided() {
    let v = rounded_clean(90.0, 0.5);
    assert!((v - PIN_R05).abs() <= 1e-7 * PIN_R05, "{v}");
}

/// The pin's volume of the radius 1 rounds (seam at 60 degrees).
const PIN_R1: f64 = 524.833_942_424_818;
/// The pin's volume of the radius 0.5 rounds.
const PIN_R05: f64 = 527.447_628_046;
