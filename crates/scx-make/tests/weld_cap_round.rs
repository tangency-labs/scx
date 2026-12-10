// Written for solidcorex. Apache-2.0.
//! PF2715: SolidCraft's weld tab-slot cap round (the `Wrap` corner of a cap over a thin tab in
//! a slot) unioned with the round along the slot's side, a cylinder 100 long. The corner is
//! a quarter turn of an arc of the cylinder's own circle, cut off where the circle crosses
//! the turn's axis: a procedural revolution, its pole on the cylinder, meeting the cylinder
//! tangentially along the quarter turn's end. Its Full check left the pair undecided
//! (`SsiRefused`, `Unresolved` beside the pole): the revolution's chart is singular at the
//! pole, so the corner ball there stayed open and the tangent contact beside it was left to
//! the intersector. The ball is now proved by opposite half-spaces about the plane of the
//! edge the two faces share (scx-check's `corner` module doc, "A singular foot"), and its
//! hole takes the contact out of the asks.
//!
//! Here the cap's side is the same profile drawn 100 along the slot, so its arc's wall is the
//! round. Truth: the corner lies in `x >= 50` and the side in `x <= 50`; they meet only on
//! the plane `x = 50`, over the profile both end in. No crossing, so the union's check finds
//! nothing.

#![allow(missing_docs, clippy::pedantic, clippy::unwrap_used, clippy::panic)]

use core::f64::consts::FRAC_PI_2;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_check::{Class, Scope, check};
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// Built this far off and moved back, the corner's profile keeps the rounding of a place
/// 1000 off (its points within 1e-13 of the circle, not within the circle's own roundings), as
/// SolidCraft's placed cap does: it is not read as a spindle torus in closed form, and the
/// pair is asked of the intersector.
const FAR: f64 = 1000.0;

#[test]

fn a_cap_corner_round_on_a_long_slot_round_is_checked_clean() {
    let doc = Document::default();
    // the profile: the region's x the radius off the corner's axis (the vertical line through
    // (50, 0.025)) and its y the height; its arc is the slot round's circle, centre
    // (rho, h) = (0.15, -0.12) radius 0.2, from the base (h = 0) to the axis
    let (r, p) = (0.2_f64, Point2::new);
    let c = p(0.15, -0.12);
    let top = (r * r - c.x * c.x).sqrt() + c.y;
    let base = c.x + (r * r - c.y * c.y).sqrt();
    let profile = Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(base, 0.0)),
            Segment::arc(c, p(base, 0.0), p(0.0, top), Sense::Forward),
            Segment::line(p(0.0, top), p(0.0, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    // the corner: a quarter turn about the vertical, the profile's x from world +x to +y
    let quarter = FRAC_PI_2;
    let upright = Frame::new(
        Point3::new(50.0 + FAR, 0.025 + FAR, 0.0),
        Vec3::new(fmath::sin(quarter), -fmath::cos(quarter), 0.0),
        Vec3::new(fmath::cos(quarter), fmath::sin(quarter), 0.0),
    )
    .unwrap();
    let corner = revolve(
        &profile,
        &upright,
        Turn::Partial {
            from: -quarter,
            to: 0.0,
        },
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let mut moved = corner.edit();
    moved
        .transform(&Affine::translation(Vec3::new(-FAR, -FAR, 0.0)), &doc)
        .unwrap();
    let (corner, _) = moved.finish(&doc).unwrap();
    // the side: the profile at the corner's end (the plane x = 50), drawn 100 along -x, its
    // frame's x along world -y so the profile is mirrored into it; its arc's wall is the slot
    // round's cylinder, its parameter running from the corner
    let q = |x: f64, y: f64| p(-x, y);
    let mirrored = Region::new(
        vec![
            Segment::line(q(0.0, 0.0), q(0.0, top)),
            Segment::arc(q(c.x, c.y), q(0.0, top), q(base, 0.0), Sense::Forward),
            Segment::line(q(base, 0.0), q(0.0, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let end = Frame::new(
        Point3::new(50.0, 0.025, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
    )
    .unwrap();
    let side = extrude(
        &mirrored,
        &end,
        Span::new(Length::from_mm(0.0), Length::from_mm(100.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let union = boolean(
        &corner,
        &side,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let found = check(&union, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid, "{:?}", found.list);
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
}
