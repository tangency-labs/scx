// Written for solidcorex. Apache-2.0.
//! A notch in a plate's side whose mouth begins with an arc a hair beside the place where the arc's circle touches
//! the side, with exact faces and with spline copies of them (PF14189).
//!
//! The plate is 80 by 60 and 12 high, its side at `x = 40`. The tool, 7 high and level with the plate's top, runs
//! from `y = -12` to `15 - off`. Its inner outline is flat at `x = 32`, goes over at `y = 15 - sqrt(96)` into an arc
//! of radius 5 about `x = 37`, and that into an arc of radius 5 about `(35, 15)`, whose circle touches the side at
//! `y = 15`. This arc ends at `y = 15 - off`, `off^2 / 10` short of the side.
//!
//! The plate's top edge passes that arc's end within the resolution and crosses the arc nowhere.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_boolean::BooleanOp::{Intersect, Subtract, Union};
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Edge};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::Segment;

use crate::sc::{clean, frame, mm, near, p, polygon, prism, quad, volume};

/// Where the flat back goes over into the first arc.
fn back() -> f64 {
    15.0 - 96.0_f64.sqrt()
}

/// The tool in `at`, mirrored in the plane `y = 0` of it where `mirrored`.
fn tool(at: &Frame, off: f64, mirrored: bool) -> Brep {
    let m = if mirrored { -1.0 } else { 1.0 };
    let (end, middle) = (15.0 - off, 0.5 * (15.0 + back()));
    let start = [35.0 + (25.0 - off * off).sqrt(), end];
    let q = |[x, y]: [f64; 2]| p(x, m * y);
    let line = |a, b| (q(a), q(b), None);
    let pieces = [
        line([32.0, -12.0], [42.0, -12.0]),
        line([42.0, -12.0], [42.0, end]),
        line([42.0, end], start),
        (q(start), q([36.0, middle]), Some((q([35.0, 15.0]), false))),
        (
            q([36.0, middle]),
            q([32.0, back()]),
            Some((q([37.0, back()]), true)),
        ),
        line([32.0, back()], [32.0, -12.0]),
    ];
    let mut outline: Vec<Segment> = pieces
        .iter()
        .map(|&(a, b, arc)| {
            let (a, b) = if mirrored { (b, a) } else { (a, b) };
            match arc {
                None => Segment::line(a, b),
                // run backwards and mirrored, an arc keeps its sense
                Some((c, true)) => Segment::arc(c, a, b, Sense::Forward),
                Some((c, false)) => Segment::arc(c, a, b, Sense::Reversed),
            }
        })
        .collect();
    if mirrored {
        outline.reverse();
    }
    prism(outline, vec![], at, 5.0, 12.0)
}

fn plate(at: &Frame) -> Brep {
    let corners = [[-40.0, -30.0], [40.0, -30.0], [40.0, 30.0], [-40.0, 30.0]];
    prism(polygon(&corners), vec![], at, 0.0, 12.0)
}

/// The volumes of the plate, of the tool and of what they share.
fn volumes(off: f64) -> [f64; 3] {
    let (end, middle) = (15.0 - off, 0.5 * (15.0 + back()));
    // how far the tool reaches in from the side at `y`
    let half = |up: f64| (25.0 - up * up).sqrt();
    let depth = |y: f64| {
        if y < back() {
            8.0
        } else if y < middle {
            3.0 + half(y - back())
        } else {
            5.0 - half(y - 15.0)
        }
    };
    let common = 7.0 * quad(depth, &[-12.0, back(), middle, end], 400);
    [57_600.0, common + 14.0 * (end + 12.0), common]
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<Brep, BooleanError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map(|done| done.body)
}

/// Every Boolean of the two in both orders, under both kinds of proof: one clean solid of its volume.
fn all_build(plate: &Brep, tool: &Brep, off: f64, what: &str) {
    let [vp, vt, common] = volumes(off);
    for (a, b, op, want) in [
        (plate, tool, Subtract, vp - common),
        (tool, plate, Subtract, vt - common),
        (plate, tool, Union, vp + vt - common),
        (tool, plate, Union, vp + vt - common),
        (plate, tool, Intersect, common),
        (tool, plate, Intersect, common),
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("{what}, off {off:e}, {op:?} of {want}, {proofs:?}");
            let got = run(a, b, op, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
            near(volume(&got), want, 1e-11, &what);
            clean(&got, 1, &what);
        }
    }
}

fn nets(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

fn upright() -> Frame {
    frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// Turned by a 3-4-5 and a 5-12-13 angle, off the origin.
fn turned() -> Frame {
    let z = Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0);
    let x = Vec3::new(0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0);
    Frame::new(Point3::new(7.0, -3.0, 11.0), z, x).unwrap()
}

/// From an arc that ends at the touch, as good as, through the ends that stand off the touch by more than the
/// resolution and off the side by less (`1e-5 < off < 1e-2`), to a plain corner.
#[test]
fn a_notch_with_an_arc_beside_its_touch_builds_on_spline_copies() {
    for off in [1e-6, 1.1e-5, 1.15e-4, 1e-3, 9.9e-3, 1.05e-2] {
        let (a, b) = (plate(&upright()), tool(&upright(), off, false));
        let (na, nb) = (nets(&a), nets(&b));
        all_build(&a, &b, off, "exact");
        all_build(&na, &nb, off, "both on splines");
        all_build(&a, &nb, off, "the tool on splines");
        all_build(&na, &b, off, "the plate on splines");
    }
}

#[test]
fn so_it_does_turned_and_from_the_other_side() {
    for (at, mirrored) in [(upright(), true), (turned(), false), (turned(), true)] {
        let (a, b) = (plate(&at), tool(&at, 1.15e-4, mirrored));
        all_build(
            &nets(&a),
            &nets(&b),
            1.15e-4,
            &format!("mirrored {mirrored}"),
        );
    }
}

/// The edges of both state that they may lie 2e-5 off.
#[test]
fn so_it_does_with_a_stated_tolerance() {
    let stated = |body: &Brep| {
        let mut d = body.edit();
        for e in body.edges().map(Edge::id).collect::<Vec<_>>() {
            d.edge_mut(e).unwrap().accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(mm(2e-5)).unwrap(),
                basis: Basis::Measured,
            }));
        }
        let done = d.finish(&Document::default()).map_err(|u| u.cause);
        done.unwrap().0
    };
    for off in [1.6e-5, 1.15e-4] {
        let (a, b) = (
            stated(&plate(&upright())),
            stated(&tool(&upright(), off, false)),
        );
        all_build(&nets(&a), &nets(&b), off, "stated");
    }
}
