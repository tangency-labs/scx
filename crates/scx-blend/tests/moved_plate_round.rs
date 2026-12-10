// Written for solidcorex. Apache-2.0.
//! Row PF2664 (SolidCraft's surfacing weld layer, a regression from row PF2602): a plate's
//! four top edges rounded at its thickness, the plate turned and moved off the axes.
//!
//! The round is as wide as the plate is thick, so each rail runs along the bottom edge of
//! its side face. Moved off the axes, the side foot at an edge's middle reads a rounding
//! error outside its face. PF2602 then started each edge a quarter in, where the same foot
//! read on for one edge and off for the other three, and the plan refused the corner
//! (`Unrolled { Off, Crowded }`). A foot within the tolerance of its face's edge is no foot
//! off the face, so the moved plate builds as the plate on the axes does.
//!
//! Closed form: the 40 x 40 x 2 block less `(4 - pi) r^2` along each edge's 40, and at each
//! corner, where the two rounds cut each other, the strips' double count put back: the
//! corner keeps the two quarter cylinders' common part, `2 r^3 / 3`, where the strips keep
//! `(pi - 2) r^3`, a gap of `16 - 4 pi - 8 / 3` at r = 2.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The edge of `b` whose middle is nearest `p`.
fn edge_near(b: &Brep, p: Point3) -> EdgeId {
    let d = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => {
            (curve.point(interval.min() + interval.length() / 2.0) - p).length()
        }
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|x, y| d(x.shape()).total_cmp(&d(y.shape())))
        .unwrap()
        .id()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The 40 x 40 x 2 plate centred on the z axis, moved by `moved`, its top edges rounded at
/// r 2.
fn plate_rounded(moved: Option<&Affine>) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let frame = Frame::new(Point3::new(-20.0, -20.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let mut b = scx_make::block(
        &frame,
        [mm(40.0), mm(40.0), mm(2.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let mut mids: Vec<Point3> = [[0.0, -20.0], [20.0, 0.0], [0.0, 20.0], [-20.0, 0.0]]
        .iter()
        .map(|m| Point3::new(m[0], m[1], 2.0))
        .collect();
    if let Some(a) = moved {
        let mut dr = b.edit();
        dr.transform(a, &doc).unwrap();
        b = dr.finish(&doc).unwrap().0;
        mids = mids.into_iter().map(|p| a.apply(p)).collect();
    }
    let edges = mids.iter().map(|&p| edge_near(&b, p)).collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&b, &[ask], cx))
}

#[test]
fn a_plate_rounded_at_its_thickness_builds_turned_and_moved() {
    let pi = core::f64::consts::PI;
    let want = 3200.0 - 160.0 * (4.0 - pi) + 4.0 * (16.0 - 4.0 * pi - 8.0 / 3.0);
    let turn =
        Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 37f64.to_radians()).unwrap();
    let moved = Affine::translation(Vec3::new(10.0, -20.0, 5.0)) * turn;
    for a in [None, Some(&moved)] {
        let v = vol(&plate_rounded(a).unwrap().done.body);
        assert!((v - want).abs() <= 1e-9 * want, "{a:?}: {v} {want}");
    }
}
