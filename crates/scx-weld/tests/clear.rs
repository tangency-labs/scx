// Written for solidcorex. Apache-2.0.
//! Flat welds with a large leg on a round face (row PF9346). A plate stands along a rod, its
//! side through the axis; every volume is its section's closed form times the joint's length.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Outcome, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_surface::Surface;
use scx_weld::{
    BeadJoint, BeadRun, BeadsError, Crown, Joint, Legs, OutsideCorner, Weld, beads_with,
};

/// The plate's length along the rod.
const LONG: f64 = 30.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// The section's plane at `x`: its axes are `y` and `z`.
fn across(x: f64) -> Frame {
    Frame::new(Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap()
}

fn prism(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, x: f64, length: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    let span = Span::new(Length::ZERO, mm(length));
    extrude(&region, &across(x), span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn circle(radius: f64, sense: Sense) -> Vec<Segment> {
    vec![Segment::Circle {
        centre: Point2::new(0.0, 0.0),
        radius,
        seam: UnitVec2::X,
        sense,
    }]
}

/// A plate 2 thick, `y` from -2 to 0 and `z` from `z0` to `z1`.
fn plate(z0: f64, z1: f64) -> Brep {
    let p = [[-2.0, z0], [0.0, z0], [0.0, z1], [-2.0, z1]].map(|[y, z]| Point2::new(y, z));
    let sides = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    prism(sides, Vec::new(), 5.0, LONG)
}

fn combined(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, how, &mut cx).unwrap().body
}

fn volume(body: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(
        body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// A rod of radius `r` and the plate standing on its top.
fn rod(r: f64) -> [Brep; 2] {
    [
        prism(circle(r, Sense::Forward), Vec::new(), 0.0, 40.0),
        plate(0.0, r + 40.0),
    ]
}

/// The joint at the plate's side over `z = at`, on the two joined, legs `seat` on the round
/// face and `wall` up the plate.
fn joint(body: &Brep, at: f64, [seat, wall]: [f64; 2]) -> BeadJoint {
    let edge = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                (p.z - at).abs() < 1e-6 && p.y.abs() < 1e-6 && (p.x - 20.0).abs() < 1.0
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let side = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .find(|f| f.uses().any(|u| u.edge().id() == edge))
        .unwrap()
        .id();
    BeadJoint::Edge {
        part: 0,
        joint: Joint {
            edge,
            legs: Legs::Distances([mm(wall), mm(seat)]),
            along: Some(side),
            across: None,
        },
    }
}

fn weld(parts: &[&Brep], joints: &[BeadJoint], proofs: Proofs) -> Result<Vec<Weld>, BeadsError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let whole = BeadRun::whole();
    beads_with(
        parts,
        joints,
        Crown::Flat,
        &whole,
        OutsideCorner::Wrap,
        &mut cx,
    )
}

fn built(got: Result<Vec<Weld>, BeadsError>) -> f64 {
    let welds = got.unwrap_or_else(|e| panic!("{e}"));
    welds.iter().map(|w| volume(w.body())).sum()
}

/// The turn of a rod or a bore of radius `r` between the root and the toe `seat` from it.
fn turn(r: f64, seat: f64) -> f64 {
    2.0 * fmath::asin(0.5 * seat / r)
}

/// The weld's volume beside a rod of radius `r` (`bulge` -1) or in a bore (1): the triangle
/// of the root and the toes, less or with the round's segment under the seat leg.
fn section(r: f64, [seat, wall]: [f64; 2], bulge: f64) -> f64 {
    let t = turn(r, seat);
    let triangle = 0.5 * seat * wall * fmath::cos(0.5 * t);
    (triangle + bulge * 0.5 * r * r * (t - fmath::sin(t))) * LONG
}

/// A seat leg near the rod's radius, the wall leg clear: refused before as not certified, a
/// step of the chain from the root to the toe spanning too much of the rod's turn. The pin
/// builds both.
#[test]
fn a_seat_leg_near_the_rods_radius_is_built() {
    for (r, legs) in [(3.0, [2.9, 2.9]), (10.0, [8.0, 4.8])] {
        let [round, slab] = rod(r);
        let one = combined(&round, &slab, BooleanOp::Union);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let got = built(weld(&[&one], &[joint(&one, r, legs)], proofs));
            let want = section(r, legs, -1.0);
            assert!((got - want).abs() < 1e-6 * want, "{legs:?}: {got} {want}");
        }
    }
}
