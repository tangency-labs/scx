// Written for solidcorex. Apache-2.0.
//! A 6 mm slot milled across a cam whose outline is one closed cubic (#845, PR #846, row PF10456). As
//! the slot moves from the tip to the round end it clips the tip, cuts the cam in two, then clips the
//! round end. The outline drawn as two curves, split at the round end, is the same solid with
//! one more upright.
//!
//! Truth, without the kernel: with `u = 2t - 1` the outline is `x = 30 (1 - u^2)`, `y = 12 u (1 - u^2)`,
//! so it is `24 (x / 30) sqrt(1 - x / 30)` wide at `x`, and 5 tall it holds `7200 (q^3 / 3 - q^5 / 5)`
//! beyond `x`, `q = sqrt(1 - x / 30)`: 960 in all.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Scope;
use scx_make::{Span, block, extrude_drawn};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The slot's side at the lower `x`, the solids left, their faces with the wall in one piece and
/// in two, and their volume: #845's figures, found again by an exact integral of the control polygon.
const CUTS: [(f64, usize, (usize, usize), f64); 6] = [
    (-8.0, 1, (3, 4), 960.0),
    (-3.0, 1, (4, 5), 942.611_724_943),
    (12.0, 2, (9, 10), 707.571_265_799),
    (22.5, 2, (9, 10), 731.027_831_258),
    (27.0, 1, (5, 5), 888.659_015_987),
    (32.0, 1, (3, 4), 960.0),
];

/// The cam, 5 tall, its wall one face or, `split` at `x = 30`, two.
fn cam(split: bool) -> Brep {
    let cubic = |c: [[f64; 2]; 4]| {
        let [start, c1, c2, end] = c.map(|[x, y]| Point2::new(x, y));
        Segment::Cubic { start, c1, c2, end }
    };
    let outline = if split {
        vec![
            cubic([[0.0, 0.0], [20.0, -8.0], [30.0, -4.0], [30.0, 0.0]]),
            cubic([[30.0, 0.0], [30.0, 4.0], [20.0, 8.0], [0.0, 0.0]]),
        ]
    } else {
        vec![cubic([[0.0, 0.0], [40.0, -16.0], [40.0, 16.0], [0.0, 0.0]])]
    };
    let doc = Document::default();
    // As a sketch gives it: the one curve turns more than half a turn, and still makes one wall.
    let drawn = Region::drawn(outline, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
    extrude_drawn(&drawn, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The slot's tool: 6 along `x` from `c`, past the cam everywhere else.
fn tool(c: f64) -> Brep {
    let doc = Document::default();
    let corner = Point3::new(c, -8.0, -1.0);
    let frame = Frame::new(corner, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    block(
        &frame,
        [6.0, 16.0, 7.0].map(Length::from_mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The four edges of the flat the slot leaves at `x`, each found once by its ends and middle.
fn cut_edges(body: &Brep, x: f64, at: &str) {
    let y = 12.0 * (x / 30.0) * (1.0 - x / 30.0).sqrt();
    let corners = [(-y, 0.0), (y, 0.0), (y, 5.0), (-y, 5.0)].map(|(y, z)| Point3::new(x, y, z));
    let [a, b, c, d] = corners;
    for (p, q) in [(a, b), (b, c), (c, d), (d, a)] {
        let near = |s: Point3, t: Point3| s.distance(t) <= 1e-5;
        let found = body.edges().filter(|e| {
            // The wall's own rim can run between the same two ends, so the middle counts too.
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let (s, t) = (e.start().point(), e.end().point());
            near(curve.point(interval.mid()), p.midpoint(q))
                && (near(s, p) && near(t, q) || near(s, q) && near(t, p))
        });
        assert_eq!(found.count(), 1, "{at}: the edge from {p:?} to {q:?}");
    }
}

/// The six cuts of the cam, checked in both proof modes, with geometry promotion on and off.
fn holds(split: bool, nets: bool) {
    let as_nets = |body: Brep, flats: usize| {
        if !nets {
            return body;
        }
        let twin = nurbs_twin(&body, &[]).unwrap();
        assert_eq!(twin.rewritten.len(), flats, "the flat faces, now nets");
        twin.body
    };
    let blank = as_nets(cam(split), 2);
    let doc = Document::default();
    for (c, solids, (one, two), left) in CUTS {
        let tool = as_nets(tool(c), 6);
        for (proofs, plain) in [Proofs::Prove, Proofs::Sample]
            .into_iter()
            .flat_map(|p| [(p, false), (p, true)])
        {
            let at = format!(
                "slot at {c}, split {split}, nets {nets}, {proofs:?}, no promotion {plain}"
            );
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(plain);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let body = boolean(&blank, &tool, BooleanOp::Subtract, &mut cx)
                .unwrap_or_else(|e| panic!("{at}: {e:?}"))
                .body;
            let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
            assert!(
                report.is_clean() && report.undecided.is_empty(),
                "{at}: {:?}, undecided {:?}",
                report.list,
                report.undecided
            );
            assert_eq!(body.lumps().count(), solids, "{at}: solids");
            assert_eq!(
                body.faces().len(),
                if split { two } else { one },
                "{at}: faces"
            );
            let got = volume(
                &body,
                RelAccuracy::new(1e-9).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap()
            .value;
            // The cut faces are planes and the wall is a spline, both exact: 1e-8 of the volume is slack.
            assert!((got - left).abs() <= 1e-5, "{at}: {got}, want {left}");
            for x in [c, c + 6.0] {
                if x > 0.0 && x < 30.0 {
                    cut_edges(&body, x, &at);
                }
            }
        }
    }
}

#[test]
fn a_slot_parts_a_cam_of_one_closed_curve_only_between_its_ends() {
    holds(false, false);
}

#[test]
fn a_slot_parts_a_cam_drawn_as_two_curves_the_same() {
    holds(true, false);
}

#[test]
fn a_slot_parts_the_cam_the_same_as_nets() {
    holds(false, true);
    holds(true, true);
}
