// Written for solidcorex. Apache-2.0.
//! A round's region added in the corner between a wall and a wing whose underside is an arc and
//! then a plane, 1e-5 before the region's end (row PF7587). The region ends on the arc's cylinder,
//! so its round face ends in a NURBS edge, and the plane, steeper than the arc, crosses that face
//! 1e-5 long beside the edge's last stretch. That crossing is no longer than the resolution: every
//! sample of it stands by the edge's own end, where a point has no foot on a NURBS edge, so it was
//! kept as a cut of its own beside the edge, and the face's walk was lost (`Trace`).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanError, BooleanOp, BooleanUnsupported, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
/// The arc's radius, and where it ends.
const BIG: f64 = 20.0;
const AT: f64 = 2.999_99;
/// The region's radius.
const R: f64 = 3.0;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn extruded(ring: Vec<Segment>, frame: &Frame, len: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(ring, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(len));
    made::extrude(&region, frame, span, &doc).unwrap().body
}

fn tried(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<Brep, BooleanError> {
    let (doc, stop) = (Document::default(), Stop::new());
    let (settings, mut scratch) = (Settings::new().with_proofs(proofs), Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map(|x| x.body)
}

fn done(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Brep {
    tried(a, b, op, proofs).unwrap_or_else(|e| panic!("{op:?} {proofs:?}: {e:?}"))
}

fn volume(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let to = RelAccuracy::new(1e-10).unwrap();
    scx_mass::volume(b, to, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

/// The region, the steeper plane's angle where it leaves the arc's cylinder at `AT`, and the arc's
/// height there.
fn region() -> (Brep, f64, f64) {
    // the region: the corner's square on the two feet less the ball's quarter, kept inside the
    // arc's cylinder
    let ring = vec![
        Segment::line(p(5.0, 5.0), p(5.0 + R, 5.0)),
        Segment::arc(
            p(5.0 + R, 5.0 + R),
            p(5.0 + R, 5.0),
            p(5.0, 5.0 + R),
            Sense::Reversed,
        ),
        Segment::line(p(5.0, 5.0 + R), p(5.0, 5.0)),
    ];
    let prism = extruded(
        ring,
        &Frame::new(Point3::new(0.0, 0.0, -5.0), Z, X).unwrap(),
        15.0,
    );
    let round = [p(5.0 - BIG, BIG), p(5.0 + BIG, BIG)];
    let ring = vec![
        Segment::arc(p(5.0, BIG), round[0], round[1], Sense::Forward),
        Segment::arc(p(5.0, BIG), round[1], round[0], Sense::Forward),
    ];
    let cylinder = extruded(ring, &side(-10.0), 30.0);
    let region = done(&prism, &cylinder, BooleanOp::Intersect, Proofs::Sample);
    let high = BIG - (BIG * BIG - AT * AT).sqrt();
    (region, fmath::asin(AT / BIG).to_degrees(), high)
}

fn side(x0: f64) -> Frame {
    Frame::new(Point3::new(x0, 0.0, 0.0), X, Y).unwrap()
}

/// The block with its wing, whose underside leaves the arc in a plane at `d` degrees.
fn body(d: f64, high: f64) -> Brep {
    let ring = [p(-5.0, -5.0), p(15.0, -5.0), p(15.0, 5.0), p(-5.0, 5.0)];
    let ring = (0..4)
        .map(|i| Segment::line(ring[i], ring[(i + 1) % 4]))
        .collect();
    let block = extruded(
        ring,
        &Frame::new(Point3::new(0.0, 0.0, -8.0), Z, X).unwrap(),
        18.0,
    );
    let far = high + (10.0 - AT) * fmath::tan(d.to_radians());
    let (v, k) = (p(5.0, 0.0), p(5.0 + AT, high));
    let (w, top) = (p(15.0, far), [p(15.0, 10.0), p(5.0, 10.0)]);
    let ring = vec![
        Segment::arc(p(5.0, BIG), v, k, Sense::Forward),
        Segment::line(k, w),
        Segment::line(w, top[0]),
        Segment::line(top[0], top[1]),
        Segment::line(top[1], v),
    ];
    let wing = extruded(ring, &side(-5.0), 10.0);
    done(&block, &wing, BooleanOp::Union, Proofs::Sample)
}

/// `made` is a sound solid, the two operands together to the hair the plane rises over the arc by
/// the end.
fn is_both(made: &Brep, a: &Brep, b: &Brep, what: &str) {
    let off = volume(made) - volume(a) - volume(b);
    assert!(off.abs() < 1e-7, "{what}: {off}");
    let (doc, stop) = (Document::default(), Stop::new());
    let (settings, mut scratch) = (Settings::new(), Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}");
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    assert!(report.undecided.is_empty(), "{what}");
}

#[test]
fn a_short_crossing_beside_a_nurbs_edges_end_is_that_edge() {
    let (region, tangent, high) = region();
    for d in [tangent + 0.05, 10.0, 15.0] {
        let body = body(d, high);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for (a, b) in [(&body, &region), (&region, &body)] {
                let made = done(a, b, BooleanOp::Union, proofs);
                is_both(&made, a, b, &format!("{d} {proofs:?}"));
            }
        }
    }
}

/// A slot through the region's thin end, its tip 1.5e-5 over the end edge and 1e-5 before the end:
/// a second piece of the boundary as near the short crossing as the edge is. Nothing shows that
/// the strip between crossing and edge is empty, so the crossing stays a cut and both orders are
/// refused, as they are without the rule. Here the edge would in fact stand for it: a proof that the
/// slot is outside the strip may build both, and then this asks for the two together ([`is_both`]).
#[test]
fn a_slot_beside_the_short_crossing_keeps_it_a_cut() {
    let (region, tangent, high) = region();
    let end = BIG - (BIG * BIG - R * R).sqrt();
    let (tip, up) = (p(5.0 + R - 1e-5, end + 1.5e-5), end + 1.0);
    let ring = vec![
        Segment::line(tip, p(5.0 + R - 0.1, up)),
        Segment::line(p(5.0 + R - 0.1, up), p(5.0 + R - 0.3, up)),
        Segment::line(p(5.0 + R - 0.3, up), tip),
    ];
    // along x, through the region's end at y = 8, where the wing's plane crosses it
    let slot = extruded(ring, &side(4.0), 2.0);
    let slotted = done(&region, &slot, BooleanOp::Subtract, Proofs::Sample);
    let body = body(tangent + 0.05, high);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (a, b) in [(&body, &slotted), (&slotted, &body)] {
            let got = tried(a, b, BooleanOp::Union, proofs).map(|_| ());
            assert!(
                matches!(
                    got,
                    Err(BooleanError::Unsupported(
                        BooleanUnsupported::Nurbs { .. } | BooleanUnsupported::LoopSense { .. }
                    ))
                ),
                "{proofs:?}: {got:?}"
            );
        }
    }
}
