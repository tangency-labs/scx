// Written for solidcorex. Apache-2.0.
//! A round on a hinge knuckle's cap circle (row `PF2593`).
//!
//! A leaf 40 × 30 × 3 joined with a knuckle, a cylinder `R = 4` along x about `(y, z) = (33, 4)`
//! from `x = 0` to `40`, drilled through by a pin hole `R = 2` and cut away between `x = 12`
//! and `28`. The knuckle's cap circle on the end face `x = 40` meets the leaf's top `z = 3` and
//! its side `y = 30`; a round or chamfer of 0.728 on it runs out at both ends (SolidCraft's
//! `a_round_on_a_knuckle_cap_circle`).
//!
//! The circle is one edge, open 26.9° where the leaf joins it. The rail on the cap's plane
//! crosses the leaf's side 17.9° past one end and its top 3.3° past the other, past where the
//! ends' tangent lines meet (13.4°): the runs share the open turn. The pin refuses the round
//! on this body ("failure to calculate intersection of fillet surface with side face"), and
//! builds it where the knuckle's seam splits the circle at its top: there it takes 2.564131
//! (round) and 5.883677 (chamfer), measured at 1e-10. Each body passes the check as a solid
//! and a repeat run gives the same record bytes.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn extrude(segs: Vec<Segment>, frame: &Frame, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, frame, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, kind: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, kind, &mut cx).unwrap().body
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Segment> {
    let c = [q(x0, y0), q(x1, y0), q(x1, y1), q(x0, y1)];
    (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect()
}

/// SolidCraft's oracle 63, the hinge leaf with its knuckles.
fn hinge() -> Brep {
    let leaf = extrude(rect(0.0, 0.0, 40.0, 30.0), &Frame::WORLD, 0.0, 3.0);
    // the YZ sketch plane: local x is world -z, local y world y, the normal world x
    let yz = Frame::from_axes(Point3::ORIGIN, Vec3::new(0.0, 0.0, -1.0), Vec3::X).unwrap();
    let knuckle = extrude(
        vec![Segment::circle(q(-4.0, 33.0), 4.0, Sense::Forward)],
        &yz,
        0.0,
        40.0,
    );
    let pin = extrude(
        vec![Segment::circle(q(-4.0, 33.0), 2.0, Sense::Forward)],
        &yz,
        -100.0,
        100.0,
    );
    let gap = extrude(rect(12.0, 29.0, 28.0, 40.0), &Frame::WORLD, 0.0, 10.0);
    let joined = op(&leaf, &knuckle, BooleanOp::Union);
    let drilled = op(&joined, &pin, BooleanOp::Subtract);
    op(&drilled, &gap, BooleanOp::Subtract)
}

/// The edges of the cap circle on `x = 40` outside the leaf: on the plane, at 4 from the axis.
fn cap_circle(body: &Brep) -> Vec<scx_brep::EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [0.0, 0.5, 1.0].iter().all(|&s| {
                let p = curve.point(interval.min() + s * interval.length());
                (p.x - 40.0).abs() < 1e-9
                    && ((p - Point3::new(40.0, 33.0, 4.0)).length() - 4.0).abs() < 1e-9
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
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

/// The pin's volumes taken, round and chamfer, on the hinge whose knuckle seam splits the cap
/// circle at its top (the probe's `SEAM 90`).
const PIN_ROUND: f64 = 2.564_131_223_862_205;
const PIN_CHAMFER: f64 = 5.883_677_062_425_704;

#[test]
fn a_round_or_chamfer_on_a_knuckle_cap_circle_runs_out_on_the_leaf() {
    let body = hinge();
    let edges = cap_circle(&body);
    assert_eq!(edges.len(), 1);
    let before = vol(&body);
    for (size, section, pin) in [
        (Size::Radius(mm(0.728)), Section::Circle, PIN_ROUND),
        (
            Size::Chamfer(Chamfer::Equal(mm(0.728))),
            Section::Chord,
            PIN_CHAMFER,
        ),
    ] {
        let asks = [BlendAsk {
            edges: edges.clone(),
            size,
            section,
        }];
        let a = run(&body, &asks)
            .unwrap_or_else(|e| panic!("{e}"))
            .done
            .body;
        let b = run(&body, &asks).unwrap().done.body;
        let d = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let report = scx_check::check(&a, &mut cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        scx_check::contract(&a, &mut cx, Contacts::Refused).unwrap();
        assert_eq!(
            scx_record::encode(&a).unwrap(),
            scx_record::encode(&b).unwrap()
        );
        let gone = before - vol(&a);
        assert!((gone - pin).abs() <= 1e-9, "took {gone}, the pin {pin}");
    }
}
