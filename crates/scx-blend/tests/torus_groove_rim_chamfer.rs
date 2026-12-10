// Written for solidcorex. Apache-2.0.
//! SolidCraft's `groove_then_chamfer_tube_2_5_has_the_derived_volume` (row `PF2594`): a
//! cylinder of radius 10 and height 8 on the XY plane, less a torus groove (tube 2.5, its centre
//! circle of radius 14 about the line `x = 0, z = 18` along Y) cut through its top, then the
//! two pieces of top rim either side of the groove chamfered by `d` in one blend.
//!
//! **Truth.** A chamfer takes equal distances along the two faces at 45 degrees: it removes the
//! cylinder's points where `r + z > 18 - d`. The groove has already removed its own material, so
//! the solid is the cylinder less the union of the torus and that cone region. SolidCraft's
//! derived volumes (the integral of each vertical line's length inside the solid over the disc,
//! by adaptive Gauss-Kronrod in both orders, which agree to 3e-9; given to 1e-7) are the bar,
//! read before any kernel ran on the shape. The pin builds all four.
//!
//! Each rim piece is a circle edge between the top plane and the coaxial wall, so the chamfer is
//! the crease trim's turned region (row `BL36e`), run on past each piece's ends into the groove
//! and cut where it meets the body (the torus): the whole cone ring less what the groove took.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_make::{Turn, revolve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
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

/// The edge of `body` through `p`.
fn edge_through(body: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=256).any(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 256.0;
                (curve.point(t) - p).length() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// The cylinder less the torus groove.
fn grooved(doc: Document) -> Brep {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let cylinder = made::cylinder(&Frame::WORLD, mm(10.0), mm(8.0), &doc)
        .unwrap()
        .body;
    let axis = Frame::new(
        Point3::new(0.0, 0.0, 18.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let torus = made::torus(&axis, mm(14.0), mm(2.5), &doc).unwrap().body;
    boolean(&cylinder, &torus, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

/// The groove, the cylinder seamed at SolidCraft's frame `x` (its rim three arcs), less the
/// torus made by turning the tube's circle seamed at its `+y` point (row `PF2610`): the torus
/// face's seam is then the parallel at the tube's `+y` extreme, which meets the wall at
/// `z = 7.888`, just below the rim's ends either side of the groove, as SolidCraft's body has
/// it. A seam of an end face beside a rim's end vertex, the side edge's walk going on across
/// the seam's vertex, and the cut crossing that seam: the three steps of the row.
fn grooved_seam_up(doc: Document) -> Brep {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let x = Vec3::new(0.817_868_193_157_977_4, 0.575_405_612_260_173_8, 0.0);
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
    let cylinder = made::cylinder(&frame, mm(10.0), mm(8.0), &doc)
        .unwrap()
        .body;
    // the tube's circle in the world xy plane at z = 18, turned about the y axis
    let tube = Segment::circle_seamed_at(
        Point2::new(14.0, 0.0),
        2.5,
        Point2::new(14.0, 2.5),
        Sense::Forward,
    )
    .unwrap();
    let region = Region::new(vec![tube], vec![], doc.resolution()).unwrap();
    let axis = Frame::new(Point3::new(0.0, 0.0, 18.0), Vec3::Z, Vec3::X).unwrap();
    let torus = revolve(&region, &axis, Turn::Full, &mut cx).unwrap().body;
    boolean(&cylinder, &torus, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

/// Chamfers `rim` of `body` at each `d` and checks the derived volume.
fn chamfers_to_the_derived_volume(doc: Document, body: &Brep, rim: &[EdgeId]) {
    // the groove alone: SolidCraft's 2126.5202469 (800 pi less the groove's 386.7538760)
    assert!((vol(body) - 2_126.520_246_9).abs() < 1e-7, "{}", vol(body));
    for (d, want) in [
        (0.3, 2_124.175_494_4),
        (0.6, 2_117.251_394_5),
        (1.0, 2_101.171_591_2),
        (2.0, 2_028.895_447_4),
    ] {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = [BlendAsk {
            edges: rim.to_vec(),
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        }];
        let done = blend_with(body, &ask, &BlendOptions::default(), &mut cx)
            .unwrap()
            .done
            .body;
        let report = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{d}: {report:?}");
        scx_check::contract(&done, &mut cx, Contacts::Refused).unwrap();
        // the derived volume is given to 1e-7
        let got = vol(&done);
        assert!((got - want).abs() < 1e-7, "{d}: {got} against {want}");
    }
}

#[test]
fn both_rim_pieces_beside_a_torus_groove_chamfer_to_the_derived_volume() {
    let doc = Document::default();
    let body = grooved(doc);
    let rim = [
        edge_through(&body, [0.0, 10.0, 8.0]),
        edge_through(&body, [0.0, -10.0, 8.0]),
    ];
    assert_ne!(rim[0], rim[1]);
    chamfers_to_the_derived_volume(doc, &body, &rim);
}

#[test]
fn rim_arcs_beside_a_groove_seamed_at_its_top_chamfer_to_the_derived_volume() {
    let doc = Document::default();
    let body = grooved_seam_up(doc);
    // the torus face's seam is the tube's top parallel (y = 2.5, radius 14 about the axis)
    let seam_up = body.edges().any(|e| {
        let seam = e.fins().len() == 2
            && e.fins()
                .all(|f| Some(f.face) == e.fins().next().map(|g| g.face));
        seam && matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
            if (c.radius().mm() - 14.0).abs() < 1e-9 && (c.frame().origin().y - 2.5).abs() < 1e-9)
    });
    assert!(seam_up, "the torus seam is not the top parallel");
    // the rim: every circle piece of radius 10 at the top
    let rim: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => (c.radius().mm() - 10.0).abs() < 1e-9 && (c.frame().origin().z - 8.0).abs() < 1e-9,
            _ => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rim.len(), 3, "{rim:?}");
    chamfers_to_the_derived_volume(doc, &body, &rim);
}
