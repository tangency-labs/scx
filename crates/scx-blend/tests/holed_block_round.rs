// Written for solidcorex. Apache-2.0.
//! The holed block with every edge rounded by 1 in one ask (row PF2410). The block is
//! 30 x 20 x 10, less a hole through it on the profile (10, 7), (20, 7), (20, 10), the cubic
//! from (20, 10) over (18, 14) and (12, 14) to (10, 10), and (10, 10). The hole's four
//! upright edges are concave and are rounded first; the convex rims are rounded on that
//! body, BL32 wrapping them round the concave rounds' arcs.
//!
//! Two readings refused it before. The rim of the x = 10 wall reaches its seam with the
//! concave round just in the End's plane, where the cap cuts it, though the edge beyond is
//! that round's arc and not a straight line. The rim of the cubic wall crosses the
//! concave round's straight spline seam, read across the extrusion's ruling fence.
//!
//! Truth: the pin (ba1011fe0d) builds 24 rounded edges with a volume of 5425.8630851739.
//! That is the pin's answer, not a closed form; the planar parts are checked against it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Contacts, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The block less its hole, extruded from z = 0 to z = 10.
fn holed_block() -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let line = |a: Point2, b: Point2| Segment::line(a, b);
    let doc = Document::default();
    let outer = vec![
        line(p(0.0, 0.0), p(30.0, 0.0)),
        line(p(30.0, 0.0), p(30.0, 20.0)),
        line(p(30.0, 20.0), p(0.0, 20.0)),
        line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    let hole = vec![
        line(p(10.0, 7.0), p(20.0, 7.0)),
        line(p(20.0, 7.0), p(20.0, 10.0)),
        Segment::Cubic {
            start: p(20.0, 10.0),
            c1: p(18.0, 14.0),
            c2: p(12.0, 14.0),
            end: p(10.0, 10.0),
        },
        line(p(10.0, 10.0), p(10.0, 7.0)),
    ];
    let region = Region::new(outer, vec![hole], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_make::extrude(&region, &frame, Span::new(mm(0.0), mm(10.0)), &mut cx)
        .unwrap()
        .body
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

#[test]
fn every_edge_of_the_holed_block_rounds_in_one_ask() {
    let b = holed_block();
    assert_eq!(b.edges().len(), 24);
    let ask = BlendAsk {
        edges: b.edges().map(scx_brep::Edge::id).collect(),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let round = blend(&b, &[ask], &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    let v = vol(&round);
    assert!((v - 5_425.863_085_173_9).abs() <= 1e-8 * v, "{v}");
    let report = scx_check::check(&round, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&round, &mut cx, Contacts::Refused).unwrap();
}
