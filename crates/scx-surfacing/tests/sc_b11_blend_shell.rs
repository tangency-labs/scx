// Written for solidcorex. Apache-2.0.
//! SolidCraft `kernel-solidcore/src/bridge_tests.rs::the_solid_of_two_cylinders_joined_by_a_blend_shells`
//! (batch B11 of row PF3018) as an scx library test: solidcore#3458's script, an R15 cylinder
//! (z 40 to 60) whose bottom rim is blended to an R25 one's top rim (z -20 to 0) with crown
//! (3, 2.43), stitched into one closed solid of 5 faces, 7 edges and 4 vertices.
//!
//! Shelled closed by 3, the cavity repeats the solid's faces, edges and vertices (10, 14, 8);
//! open at the top, the top face is a ring from radius 12 to 15 instead of a disc and a cap of
//! the cavity (9, 14, 8), and the shell holds `3 pi 12^2` less: the cavity's top cap's disc
//! swept 3 down. The pin's volumes (SolidCraft's divergence-theorem readings of the pin's
//! blend: the solid 104346.289514, the closed shell 34180.347247) are held to 1e-6 and, where
//! the offset of the blend is a fitted surface, 1e-5. The script's other settings (a G2
//! blend, and one without crown) shell to the same counts, and the solid grown 3 outward keeps
//! its 5 faces, 7 edges and 4 vertices.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::EndOrder;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
use scx_stitch::{Want, stitch};
use scx_surfacing::bridge::{ChainSide, blend_between};

/// The crown solidcore#3458's script asks for.
const SCRIPT_CROWN: [f64; 2] = [3.0, 2.43];

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().count(), b.edges().count(), b.vertices().count())
}

fn sound(b: &Brep, what: &str) {
    let r = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// The cylinder of radius `r` from `z0` up `h`, its seam along x, with the cap at `open`
/// (`z0` or `z0 + h`) taken off: the wall and the other cap, open along the rim there.
fn cup(z0: f64, r: f64, h: f64, open: f64) -> (Brep, Vec<EdgeId>) {
    let f = Frame::new(
        Point3::new(0.0, 0.0, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let m =
        with_cx(|cx| scx_make::cylinder(&f, Length::from_mm(r), Length::from_mm(h), cx)).unwrap();
    let cap = if open > z0 {
        m.faces.top
    } else {
        m.faces.bottom
    };
    let b = m.body.without_faces(&[cap], &Document::default()).unwrap();
    let rim = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4).all(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4.0;
                (curve.point(t).z - open).abs() < 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    (b, rim)
}

/// The two cylinders joined by the blend at `orders` and `crown`, stitched into one solid.
fn blended_cylinders(order: EndOrder, crown: [f64; 2]) -> Brep {
    let (high, rh) = cup(40.0, 15.0, 20.0, 40.0);
    let (low, rl) = cup(-20.0, 25.0, 20.0, 0.0);
    let side = |body, chain| ChainSide {
        body,
        chain,
        order,
        align: None,
        seam: None,
    };
    with_cx(|cx| {
        let out = blend_between(&side(&high, &rh), &side(&low, &rl), crown, 41, cx)
            .unwrap_or_else(|e| panic!("{order:?} {crown:?}: {e:?}"));
        let sheet = out.blend.made.unwrap().body;
        stitch(&[&high, &sheet, &low], Want::Solid, cx)
            .unwrap_or_else(|e| panic!("{order:?} {crown:?}: {e:?}"))
            .done
            .body
    })
}

/// The face of `b` nearest `p` (a SolidCraft face pick).
fn face_at(b: &Brep, p: Point3) -> FaceId {
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let near =
        scx_bodyq::closest_to_point(b, &faces, &[], p, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
    assert!(near.distance.mm() < 1e-6, "{p:?}: {near:?}");
    match near.member {
        scx_brep::Entity::Face(f) => f,
        other => panic!("{p:?} is on {other:?}"),
    }
}

#[test]
#[ignore = "PF3068: the blend sheet and the cylinders do not stitch closed"]
fn the_solid_of_two_cylinders_joined_by_a_blend_shells() {
    let solid = blended_cylinders(EndOrder::G1, SCRIPT_CROWN);
    sound(&solid, "solid");
    assert_eq!(counts(&solid), (5, 7, 4));
    let v = vol(&solid);
    assert!((v - 104_346.289_514).abs() < 1e-6 * v, "solid {v}");
    let mut shelled = Vec::new();
    for (open, want) in [
        (None, (10, 14, 8)),
        (Some(Point3::new(0.0, 0.0, 60.0)), (9, 14, 8)),
    ] {
        let faces: Vec<FaceId> = open.iter().map(|&p| face_at(&solid, p)).collect();
        let b = with_cx(|cx| shell(&solid, &faces, Length::from_mm(-3.0), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("open at {open:?}: {e:?}"))
            .body;
        sound(&b, &format!("open at {open:?}"));
        assert_eq!(counts(&b), want, "open at {open:?}");
        shelled.push(vol(&b));
    }
    let (closed, open) = (shelled[0], shelled[1]);
    assert!(
        (closed - 34_180.347_247).abs() < 1e-5 * closed,
        "closed {closed}"
    );
    let cap = 3.0 * PI * 12.0 * 12.0;
    assert!(
        (closed - open - cap).abs() < 1e-5 * closed,
        "{closed} - {open} vs {cap}"
    );

    for (order, crown) in [(EndOrder::G2, SCRIPT_CROWN), (EndOrder::G1, [0.0, 0.0])] {
        let s = blended_cylinders(order, crown);
        sound(&s, &format!("{order:?} {crown:?}"));
        assert_eq!(counts(&s), (5, 7, 4), "{order:?} {crown:?}");
        let b = with_cx(|cx| shell(&s, &[], Length::from_mm(-3.0), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{order:?} {crown:?}: {e:?}"))
            .body;
        sound(&b, &format!("{order:?} {crown:?} shelled"));
        assert_eq!(counts(&b), (10, 14, 8), "{order:?} {crown:?}");
    }
    let asks: Vec<(FaceId, Length)> = solid
        .faces()
        .map(|f| (f.id(), Length::from_mm(3.0)))
        .collect();
    let grown = with_cx(|cx| offset_faces(&solid, &asks, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("outward: {e:?}"))
        .body;
    sound(&grown, "outward");
    assert_eq!(counts(&grown), (5, 7, 4), "outward");
}
