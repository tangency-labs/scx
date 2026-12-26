// Written for solidcorex. Apache-2.0.
//! A slot debossed into a cylinder by the exact wrap, its floor chamfered as deep as the slot
//! (row PF4220, SolidCraft #28719's sleeve before its band is cut).
//!
//! The cylinder has radius 22 and height 20. The slot is a stadium: lines at s = +-0.5 for
//! z in 6..8, and half circles of radius 0.5 about (0, 6) and (0, 8). It is sunk 0.2 with
//! radial walls, and its four floor edges get an equal chamfer of 0.2 with a chord section.
//!
//! Truth: a chamfer of distances stands its distance along each face, measured square to the
//! floor's edge at every station of it (`docs/04`, D59). The slot's walls are radial, so 0.2 up
//! a wall from the floor is the rim at every station, and the chamfer uses the walls up whole:
//! its one end lies on the rim, its other 0.2 along the floor's cylinder. The pocket left is
//! 0.420445810 mm^3. Two separate integrals give it: one over the chamfer's own surface, and one
//! over the floor's edge of each section's area and first moment (Pappus' rule for a section
//! carried along a curve); they agree to 1e-9.
//!
//! The body an earlier law built had a pocket of 0.421860006. It set the straight walls' feet by
//! a ball 0.2 off both faces, whose foot on a straight wall is `22 - (22^2 - 0.2^2)^(1/2)` =
//! 9.091e-4 under the rim: the chamfer stood 0.19909 up the wall where 0.2 was asked. That body
//! was wrong by 1.41e-3 mm^3. Then the chamfer was refused at 0.2 exactly: the straight walls'
//! distances are held as constant offsets, worked out from the 0.2 asked, and one wall's rail was
//! read a rounding past the wall (row PF8845). Shorter chamfers leave a strip of each wall.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic
)]

use std::f64::consts::{PI, SQRT_2};

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Scope, check};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_plastic::emboss::{CylinderEmboss, emboss_cylinder};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::cylinder;

const R: f64 = 22.0;
const DEPTH: f64 = 0.2;
/// The slot's outline: two lines of 2 and two half circles of radius 0.5.
const OUTLINE: f64 = 4.0 + PI;
/// The pocket under a chamfer as deep as the slot, by two integrals (module doc).
const POCKET: f64 = 0.420_445_810;
/// The pocket under a chamfer of 0.15, by the same two integrals (module doc).
const POCKET_015: f64 = 0.477_928_573_781;

fn doc() -> Document {
    Document::default()
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_mode(Proofs::Prove, f)
}

fn with_mode<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::default().with_proofs(proofs);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The cylinder with the slot sunk into it.
fn pocket() -> Brep {
    let base = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(R),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap()
    .body;
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(-0.5, 6.0), p(-0.5, 8.0)),
        Segment::arc(p(0.0, 8.0), p(-0.5, 8.0), p(0.5, 8.0), Sense::Reversed),
        Segment::line(p(0.5, 8.0), p(0.5, 6.0)),
        Segment::arc(p(0.0, 6.0), p(0.5, 6.0), p(-0.5, 6.0), Sense::Reversed),
    ];
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let plane = frame([0.0, R, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]);
    let e = CylinderEmboss {
        regions: &[region],
        plane,
        at: None,
        depth: -DEPTH,
    };
    with_cx(|cx| emboss_cylinder(&base, &e, cx))
        .unwrap()
        .body
        .body()
        .clone()
}

/// The floor's four edges: every point at radius `R - DEPTH`, on the slot's side.
fn floor_edges(b: &Brep) -> Vec<scx_brep::EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|k| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 8.0;
                let q = curve.point(t);
                ((q.x * q.x + q.y * q.y).sqrt() - (R - DEPTH)).abs() < 1e-5 && q.y > 0.0
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn chamfered(pocket: &Brep, d: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let edges = floor_edges(pocket);
    assert_eq!(edges.len(), 4);
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    };
    with_mode(proofs, |cx| blend(pocket, &[ask], cx)).map(|b| b.done.body.clone())
}

/// How far the round ends' chamfers, traced to the model's fitting accuracy, may take the
/// volume: that accuracy over the chamfer's width and the slot's outline.
fn traced(d: f64) -> f64 {
    Document::default().resolution().approx().mm() * d * SQRT_2 * OUTLINE
}

/// That `pocket`'s chamfer of `d`, within the resolution of the slot's depth, uses every wall up and
/// leaves the true pocket: the body is the cylinder's three faces, the floor and the four chamfers.
fn uses_the_walls_up(form: &str, pocket: &Brep, by: f64, proofs: Proofs) {
    let what = format!("{form} {proofs:?} {by:e}");
    let body = chamfered(pocket, DEPTH + by, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
    let left = PI * R * R * 20.0 - volume(&body);
    // the chamfer's face, no wider than the slot's outline by its depth, moves by `by`
    let near = traced(DEPTH) + by.abs() * DEPTH * OUTLINE;
    assert!(
        (left - POCKET).abs() <= near,
        "{what}: pocket {left}, want {POCKET} to {near:.1e}"
    );
    assert_eq!(body.faces().count(), 8, "{what}");
    let found = with_mode(proofs, |cx| check(&body, cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
}

/// PF8845: the chamfer as deep as the slot ends on the rim all the way round, at that size and
/// within the model's resolution of it.
#[test]
fn a_chamfer_as_deep_as_the_wrapped_slot_uses_its_walls_up() {
    let pocket = pocket();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for by in [-1e-6, -1e-12, 0.0, 1e-9, 1e-6] {
            uses_the_walls_up("made", &pocket, by, proofs);
        }
    }
}

/// PF8845: on net walls it builds 1e-6 under the slot's depth. At the depth
/// itself it is refused by name: one round wall's rail is not read along its far edge at a knot
/// of the net, at the wall's top.
#[test]
fn on_nets_the_chamfer_builds_just_under_the_slots_depth_and_is_refused_at_it() {
    let nets = scx_bodyq::nurbs_twin(&pocket(), &[]).unwrap().body;
    for proofs in [Proofs::Sample, Proofs::Prove] {
        uses_the_walls_up("nets", &nets, -1e-6, proofs);
        let got = chamfered(&nets, DEPTH, proofs);
        assert!(
            matches!(got, Err(InsertError::Unrolled { .. })),
            "{proofs:?}: {:?}",
            got.map(|b| volume(&b))
        );
    }
}

/// PF8845: a chamfer deeper than the slot by more than the resolution would cut the rim itself,
/// and is refused.
#[test]
fn a_chamfer_deeper_than_the_wrapped_slot_is_refused() {
    let pocket = pocket();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let got = chamfered(&pocket, DEPTH + 1e-3, proofs);
        assert!(
            matches!(
                got,
                Err(InsertError::Unrolled { .. } | InsertError::TooLarge { .. })
            ),
            "{proofs:?}: {:?}",
            got.map(|b| volume(&b))
        );
    }
}

/// PF1992: a chamfer of 0.15 leaves 0.05 of each wall, and the pocket has its true volume.
#[test]
fn a_shallower_chamfer_of_the_wrapped_slot_has_its_true_volume() {
    let body =
        chamfered(&pocket(), 0.15, Proofs::Prove).expect("0.15 leaves a strip of every wall");
    let left = PI * R * R * 20.0 - volume(&body);
    assert!(
        (left - POCKET_015).abs() <= traced(0.15),
        "pocket {left}, want {POCKET_015} to {:.1e}",
        traced(0.15)
    );
    let found = with_cx(|cx| check(&body, cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
}
