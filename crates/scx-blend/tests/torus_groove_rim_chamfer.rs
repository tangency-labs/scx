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

/// Row `PF8973`. A cube of 20 about the origin, its upright edges rounded off by a cylinder of 10.5, less the
/// torus of radii 12 and 5 about the same axis, all built by samples: a groove whose two rims are
/// each four arcs on the cube's sides and four on the cylinder, meeting at corners. All of them
/// chamfered at once by `d`.
///
/// Each arc's sections run on past its corner along the curve its own two faces go on meeting in,
/// where the arc's fitted curve is a fiftieth off in curvature. That bends the face there by 1.3e-4
/// degrees, no edge of the part, and the corner cuts the face near by: from 1.1 up the blend was
/// refused, as a section there would have ended off the face (`InsertError::Loop`).
///
/// **Truth.** The distance runs along each face square to the rim, the corners mitred: the chamfers
/// as heights over the plane square to the ring's axis, the higher of two beside a corner, less the
/// torus's own, by Gauss quadrature apart from the kernel, given to 1e-5.
#[test]
fn a_grooved_box_built_by_samples_has_its_rims_chamfered() {
    grooved_box(
        scx_num::cert::Proofs::Sample,
        &[(1.1, 5_377.014_57), (1.45, 5_332.560_20)],
    );
}

/// The same at four sizes in both modes.
#[test]
#[ignore = "over a minute; run by hand after a change to where a held chamfer bends or to a run past an edge's end"]
fn a_grooved_box_has_its_rims_chamfered_at_every_size_in_both_modes() {
    for proofs in [scx_num::cert::Proofs::Prove, scx_num::cert::Proofs::Sample] {
        let sizes = [
            (1.05, 5_382.586_21),
            (1.1, 5_377.014_57),
            (1.2, 5_365.262_56),
            (1.45, 5_332.560_20),
        ];
        grooved_box(proofs, &sizes);
    }
}

/// The grooved box built and chamfered under `proofs` at each size, with the volume it is to have.
fn grooved_box(proofs: scx_num::cert::Proofs, sizes: &[(f64, f64)]) {
    use scx_surface::Surface;
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let at = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let cube = scx_make::block(&at(-10.0, -10.0, -10.0), [mm(20.0); 3], &mut cx)
        .unwrap()
        .body;
    let rod = made::cylinder(&at(0.0, 0.0, -11.0), mm(10.5), mm(22.0), &doc)
        .unwrap()
        .body;
    let ring = made::torus(&Frame::WORLD, mm(12.0), mm(5.0), &doc)
        .unwrap()
        .body;
    let post = boolean(&cube, &rod, BooleanOp::Intersect, &mut cx)
        .unwrap()
        .body;
    let body = boolean(&post, &ring, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let rims: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let torus: Vec<bool> = e
                .uses()
                .map(|u| matches!(u.face().surface(), Surface::Torus(_)))
                .collect();
            torus.contains(&true) && torus.contains(&false)
        })
        .map(scx_brep::Edge::id)
        .collect();
    for &(d, want) in sizes {
        let ask = [BlendAsk {
            edges: rims.clone(),
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        }];
        let done = blend_with(&body, &ask, &BlendOptions::default(), &mut cx)
            .unwrap_or_else(|e| panic!("{d}: {e:?}"))
            .done
            .body;
        let report = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
        assert!(report.is_clean(), "{d}: {report:?}");
        assert_eq!(done.faces().len(), 35, "{d}");
        let got = vol(&done);
        assert!((got - want).abs() < 2e-4, "{d}: {got} against {want}");
    }
}
