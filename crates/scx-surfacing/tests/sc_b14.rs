// Written for solidcorex. Apache-2.0.
//! SolidCraft's boundary-surface lens (`crates/kernel-solidcore/src/boundary_network.rs`,
//! PF3018 batch B14), restated on `boundary_surface` and judged against the lens's closed-form
//! area and its exact counts.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::FRAC_PI_2;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Document, EdgeShape};
use scx_curve::{Circle, Curve};
use scx_make::{EndOrder, PatchSide};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surfacing::bridge::{BoundaryCurve, CurveSource, boundary_surface};

/// The arc of radius `r` about `(0, cy)` on XY, its frame's x axis `-X` and its normal `n`
/// (`+Z` or `-Z`), from angle `pi/2 - t` to `pi/2 + t`: so both arcs below run from
/// `(-6, 0)` to `(6, 0)`.
fn arc(r: f64, cy: f64, n: f64, t: f64) -> BoundaryCurve {
    let c = Circle::new(
        Frame::new(
            Point3::new(0.0, cy, 0.0),
            Vec3::new(0.0, 0.0, n),
            Vec3::new(-1.0, 0.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    BoundaryCurve {
        source: CurveSource::Side(PatchSide::new(
            Curve::Circle(c),
            Extent1d::new(FRAC_PI_2 - t, FRAC_PI_2 + t).unwrap(),
        )),
        order: EndOrder::G0,
        strength: None,
    }
}

/// `boundary_network.rs::two_curves_meeting_at_both_ends_are_a_lens` (#11878): two arcs of
/// radius 10 over one 12 mm chord, meeting at both ends: one face, its two edges the arcs (the
/// collapsed sides are no curve edges), its area the lens's, two segments `2 (r^2 theta - 6 h)`.
#[test]
fn two_curves_meeting_at_both_ends_are_a_lens() {
    let (r, half) = (10.0_f64, 6.0_f64);
    let h = (r * r - half * half).sqrt();
    let theta = scx_num::fmath::asin(half / r);
    let up = arc(r, -h, -1.0, theta);
    let down = arc(r, h, 1.0, theta);
    let doc = Document::default();
    let m = boundary_surface(&[up, down], &[], &mut PlainCx::new().cx(&doc)).unwrap();
    let b = &m.body;
    assert_eq!(b.faces().len(), 1);
    let want = 2.0 * (r * r * theta - half * h);
    let got = area(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((got - want).abs() < 1e-6 * want, "area {got} vs {want}");
    // the pin's body drops the collapsed sides; scx keeps each as an edge collapsed to its
    // point (`EdgeShape::Collapsed`, the surface's degenerate side, as at a sphere's pole), so
    // the edges with a curve are the two arcs (row PF3078)
    let collapsed = b
        .edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
        .count();
    assert_eq!(b.edges().len() - collapsed, 2, "the two arcs");
    assert_eq!(collapsed, 2, "the two collapsed sides");
}
