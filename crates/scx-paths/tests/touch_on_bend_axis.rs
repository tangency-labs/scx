// Written for solidcorex. Apache-2.0.
//! A triangle bent a quarter turn about an axis inside its tip (scx#1346, row 1). What is on
//! either side of the axis turns about it, so the two parts touch along the line on the axis, an
//! edge of four faces. A cap's edge that ends on that line is rounded as it is on its own part
//! alone, and the parts still share the line.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{PathFrame, Shape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{PathPiece, PathSeg, PointPath, sweep_point_path};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The bend's radius: the axis is this far from the triangle's foot, 1 inside its tip.
const BEND: f64 = 9.0;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The section through `pts`, bent a quarter turn about the line `x = BEND, z = 0`.
fn bent(pts: &[[f64; 2]]) -> Brep {
    let p = |a: &[f64; 2]| Point2::new(a[0], a[1]);
    let segs = (pts.iter().zip(pts.iter().cycle().skip(1)))
        .map(|(a, b)| Segment::line(p(a), p(b)))
        .collect();
    let path = PointPath {
        pieces: vec![PathPiece::Segs(vec![PathSeg::Arc {
            a: Point3::ORIGIN,
            centre: Point3::new(BEND, 0.0, 0.0),
            axis: Vec3::new(0.0, 1.0, 0.0),
            angle: FRAC_PI_2,
        }])],
    };
    let how = PathFrame::Shaped(Shape::PLAIN);
    with_cx(|cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        let budget = &mut Budget::unlimited();
        sweep_point_path(&region, &Frame::WORLD, &path, &how, cx, budget)
            .unwrap()
            .body
    })
}

/// `b` with the end cap's upper sloping edge rounded 0.2.
fn rounded(b: &Brep) -> Brep {
    let mid = Point3::new(BEND, 2.75, 4.5);
    let edge = b
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                curve.point(interval.mid()).distance(mid) < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap();
    let ask = BlendAsk {
        edges: vec![edge.id()],
        size: Size::Radius(Length::from_mm(0.2)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).unwrap().done.body
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-10).unwrap();
    let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
    volume(b, rel, &mut Scratch::new(), budget, &stop)
        .unwrap()
        .value
}

/// The edges of four faces.
fn touches(b: &Brep) -> usize {
    b.edges().filter(|e| e.fins().len() == 4).count()
}

#[test]
fn a_cap_edge_that_ends_on_the_bends_axis_is_rounded() {
    let body = bent(&[[0.0, -5.0], [10.0, 0.0], [0.0, 5.0]]);
    // by Pappus: the integrals of r w(r) over the section's two sides of the axis
    let tip = FRAC_PI_2 / 6.0;
    assert!((vol(&body) - (FRAC_PI_2 * 283.5 + tip)).abs() < 1e-7);
    assert_eq!(touches(&body), 1);
    let inside = bent(&[[0.0, -5.0], [BEND, -0.5], [BEND, 0.5], [0.0, 5.0]]);
    let got = rounded(&body);
    let found = with_cx(|cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
    let (v, alone) = (vol(&got), vol(&rounded(&inside)));
    assert!((v - (alone + tip)).abs() < 1e-6, "{v} for {}", alone + tip);
    assert_eq!(touches(&got), 1);
}
