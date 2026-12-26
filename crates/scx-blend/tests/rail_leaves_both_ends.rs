// Written for solidcorex. Apache-2.0.
//! Row `PF7374` (review 1271J): a link of a rim whose ball lies on a smooth neighbour of its top
//! face over the middle and on the top itself at both ends, each stretch shorter than the
//! sixteenth the link's stations stand apart.
//!
//! A plate 110 by 110 by 10, its uprights rounded 50, so each side is 10 long. A hole of radius
//! 38 stands off the front side's middle with its top rim rounded 2: the top ends on that round
//! along a circle of radius 40. The front's rail on the top, at 0.5, cuts the circle 4.7 to
//! either side of the middle, 0.3 from the side's ends.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const R: f64 = 0.5;
/// Half the length of the front rail that lies past the circle.
const HALF: f64 = 4.7;

fn rounds(b: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> Result<Brep, String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    blend_with(b, &[ask], &BlendOptions::default(), &mut cx)
        .map(|r| r.done.body)
        .map_err(|e| format!("{e} {e:?}"))
}

/// The edges whose middle `at` takes.
fn edges(b: &Brep, at: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => at(curve.point(interval.mid())),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The plate, its hole's centre `y` from the front.
fn plate(y: f64) -> Brep {
    let doc = Document::default();
    let mm = Length::from_mm;
    let base = Frame::new(Point3::new(-55.0, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(
        &base,
        [110.0, 110.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let uprights = edges(&block, |p| (p.z + 5.0).abs() < 1e-9);
    assert_eq!(uprights.len(), 4);
    let block = rounds(&block, uprights, 50.0, Proofs::Prove).unwrap();
    let at = Frame::new(Point3::new(0.0, y, -20.0), Vec3::Z, Vec3::X).unwrap();
    let bore = scx_make::cylinder(&at, mm(38.0), mm(40.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let b = boolean(
        &block,
        &bore,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let rim = edges(&b, |p| {
        p.z.abs() < 1e-9 && ((scx_num::fmath::hypot(p.x, p.y - y)) - 38.0).abs() < 1e-9
    });
    rounds(&b, rim, 2.0, Proofs::Prove).unwrap()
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

/// What the rim's round takes, from an integral without a kernel: the front's strip column by
/// column under the balls' envelope (0.594207864), the other sides and the corners in closed form.
const TAKEN: f64 = 19.020_862_3;

/// The front link lies on the neighbour at its middle and at every station it is tried at, and
/// its rail leaves the neighbour at both ends: the run stays there between the two crossings,
/// and the link goes on along the top from each to the side's end.
#[test]
fn a_rim_link_on_the_neighbour_between_two_short_stretches_of_its_own() {
    let y = R + (40.0_f64 * 40.0 - HALF * HALF).sqrt();
    let b = plate(y);
    let top = edges(&b, |p| {
        p.z.abs() < 1e-9 && ((scx_num::fmath::hypot(p.x, p.y - y)) - 40.0).abs() > 1e-6
    });
    assert_eq!(top.len(), 8);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let body = rounds(&b, top.clone(), R, proofs).unwrap_or_else(|e| panic!("{proofs:?}: {e}"));
        for x in [-HALF, HALF] {
            for at in [Point3::new(x, R, 0.0), Point3::new(x, 0.0, -R)] {
                assert!(
                    body.vertices().any(|v| (v.point() - at).length() < 1e-9),
                    "{proofs:?}: no vertex at {at:?}"
                );
            }
        }
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
        assert_eq!(found.class, Class::Solid, "{proofs:?}");
        assert!(found.is_clean(), "{proofs:?}: {found:?}");
        // the front's band is about 8 mm2, fitted within 5e-6
        let taken = vol(&b) - vol(&body);
        assert!((taken - TAKEN).abs() < 4e-5, "{proofs:?}: {taken}");
    }
}
