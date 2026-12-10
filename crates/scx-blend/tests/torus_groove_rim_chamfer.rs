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
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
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

#[test]
fn both_rim_pieces_beside_a_torus_groove_chamfer_to_the_derived_volume() {
    let doc = Document::default();
    let body = grooved(doc);
    // the groove alone: SolidCraft's 2126.5202469 (800 pi less the groove's 386.7538760)
    assert!(
        (vol(&body) - 2_126.520_246_9).abs() < 1e-7,
        "{}",
        vol(&body)
    );
    let rim = [
        edge_through(&body, [0.0, 10.0, 8.0]),
        edge_through(&body, [0.0, -10.0, 8.0]),
    ];
    assert_ne!(rim[0], rim[1]);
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
        let done = blend_with(&body, &ask, &BlendOptions::default(), &mut cx)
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
