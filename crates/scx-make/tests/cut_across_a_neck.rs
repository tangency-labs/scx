// Written for solidcorex. Apache-2.0.
//! A cut 1.1e-5 long that a face cannot lose (row PF7587). A plate's outline is pinched to a neck
//! between the tips `P` and `Q` of two notches, or of a notch and a hole, and a wedge driven into
//! the plate behind the neck has its front face through the line `PQ`. That face ends 2.5e-8 below
//! the line in a cubic edge starting at `P`, so every sample of the section `PQ` stands by the
//! edge's own end, and the section runs along the edge. On the plate it parts the top in two (two
//! notches) or joins two outlines (a notch and a hole), so it
//! has to stay a cut there.
//!
//! The edge comes back to the plate's plane 3 along: with the hole, whose far side is 2 along, the
//! plate's top is there, and the edge lies on it a second time.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanDefect, BooleanError, BooleanOp, BooleanUnsupported, NurbsSite, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, Operand};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// How far apart the tips stand: a tenth more than the resolution.
const NECK: f64 = 1.1e-5;
/// Where the wedge's cubic edge ends, and where it touches the plate's plane again.
const FAR: f64 = 3.5;
const TOUCH: f64 = 3.0;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn ring(q: &[Point2]) -> Vec<Segment> {
    (0..q.len())
        .map(|i| Segment::line(q[i], q[(i + 1) % q.len()]))
        .collect()
}

fn extruded(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, frame: &Frame, len: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(len));
    extrude(&region, frame, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The plate, its top on z = 0: `P` the tip of a notch from the left, `Q` of one from the right.
fn notches() -> Brep {
    let outer = [
        p(NECK, 0.0),
        p(5.0, 2.0),
        p(5.0, 5.0),
        p(-5.0, 5.0),
        p(-5.0, 2.0),
        p(0.0, 0.0),
        p(-5.0, -2.0),
        p(-5.0, -5.0),
        p(5.0, -5.0),
        p(5.0, -2.0),
    ];
    extruded(ring(&outer), vec![], &under(), 3.0)
}

/// The plate with a hole of the tip `Q` for the notch from the right.
fn notch_and_hole() -> Brep {
    let outer = [
        p(5.0, -5.0),
        p(5.0, 5.0),
        p(-5.0, 5.0),
        p(-5.0, 2.0),
        p(0.0, 0.0),
        p(-5.0, -2.0),
        p(-5.0, -5.0),
    ];
    let hole = [p(NECK, 0.0), p(2.0, -0.8), p(2.0, 0.8)];
    extruded(ring(&outer), vec![ring(&hole)], &under(), 3.0)
}

fn under() -> Frame {
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    Frame::new(Point3::new(0.0, 0.0, -3.0), z, x).unwrap()
}

/// The wedge: its front face through the line `PQ` leaning back at 45 degrees, driven down and
/// back into the plate, square to that face, for 1. With `u` up the front face, its lower edge is
/// `u = -c x (x - TOUCH)^2`.
fn wedge() -> Brep {
    let c = 2.5e-4;
    let a = [
        c * TOUCH * TOUCH * FAR,
        -2.0 * c * TOUCH * FAR * FAR,
        c * FAR * FAR * FAR,
    ];
    // down the face, as the frame's second axis runs
    let v = [
        0.0,
        a[0] / 3.0,
        (2.0 * a[0] + a[1]) / 3.0,
        a[0] + a[1] + a[2],
    ];
    let at = |k: usize| p(FAR * [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0][k], v[k]);
    let (low, high) = (p(-3.0, -2.0), p(FAR, -2.0));
    let outer = vec![
        Segment::line(low, high),
        Segment::line(high, at(3)),
        Segment::cubic(at(3), at(2), at(1), at(0)),
        Segment::line(at(0), low),
    ];
    let (x, n) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, -1.0));
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        n.normalized().unwrap().as_vec(),
        x,
    )
    .unwrap();
    extruded(outer, vec![], &frame, 1.0)
}

fn done(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<Brep, BooleanError> {
    let (doc, stop) = (Document::default(), Stop::new());
    let (settings, mut scratch) = (Settings::new().with_proofs(proofs), Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map(|x| x.body)
}

fn volume(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let to = RelAccuracy::new(1e-10).unwrap();
    scx_mass::volume(b, to, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

/// The class, the findings, the undecided, the solid regions, the shells and the faces on the
/// plate's top.
fn told(b: &Brep) -> (Class, usize, usize, usize, usize, usize) {
    let (doc, stop) = (Document::default(), Stop::new());
    let (settings, mut scratch) = (Settings::new(), Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let r = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    let top = b
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(s)
                if s.frame().origin().z.abs() < 1e-9
                    && Vec3::from(s.frame().z()).cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-9)
        })
        .count();
    (
        r.class,
        r.list.len(),
        r.undecided.len(),
        b.regions().count(),
        b.shells().count(),
        top,
    )
}

/// The short section stays a cut of the plate's top. The wedge's front face cannot be cut that near
/// its own edge yet, so every operation refuses there, at that edge; a body built instead has the
/// plate's top parted by the neck, or joined round the hole, and the right volume. Dropping the
/// section as the edge's own end loses the cut, and the trace then fails on the plate.
#[test]
fn a_neck_as_short_as_an_edges_end_is_not_dropped() {
    for (plate, tops) in [(notches(), 2), (notch_and_hole(), 1)] {
        let w = wedge();
        let sum = volume(&plate) + volume(&w);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for (a, b, wedge_is) in [(&plate, &w, 1), (&w, &plate, 0)] {
                let wedge_is = Operand::from_raw(wedge_is);
                let built = [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract]
                    .map(|op| (op, done(a, b, op, proofs)));
                for (op, got) in &built {
                    match got {
                        Ok(x) => {
                            let (class, findings, undecided, regions, shells, top) = told(x);
                            assert_eq!(
                                (class, findings, undecided),
                                (Class::Solid, 0, 0),
                                "{op:?}"
                            );
                            if *op == BooleanOp::Union {
                                assert_eq!((regions, shells, top), (2, 2, tops), "{proofs:?}");
                            }
                        }
                        Err(BooleanError::Unsupported(BooleanUnsupported::Nurbs {
                            operand,
                            at: Entity::Edge(_),
                            site: NurbsSite::Imprint(BooleanDefect::Trace { operand: on, .. }),
                        })) => assert_eq!((*operand, *on), (wedge_is, wedge_is), "{op:?}"),
                        Err(e) => panic!("{op:?} {proofs:?}: {e:?}"),
                    }
                }
                if let [(_, Ok(u)), (_, Ok(i)), _] = &built {
                    assert!((volume(u) + volume(i) - sum).abs() < 1e-6);
                }
            }
        }
    }
}
