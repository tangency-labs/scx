// Written for solidcorex. Apache-2.0.
//! What an edge's own distance from its face does to a piece read along it (PF12366, review 1405T): the edge
//! may stand off the face by its use's bound, with no accuracy of its own, and the crossing farther still.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::{Brep, Document};
use scx_curve::Line;
use scx_num::cert::{Cert, Claim, Method, Owed, Reads, Recorded};
use scx_num::frame::Frame;
use scx_num::vector3d::Vec3;
use scx_testkit::bodies::made::{block, cylinder};

use super::*;

/// How far off both walls the traces below stand.
const OFF: f64 = 2.3e-6;
/// The rims' ends along the edge, and half their distance.
const ENDS: [f64; 2] = [0.125, 0.875];
const HALF: f64 = 0.375;

fn certified(mm: f64) -> Basis {
    Basis::Certified(Cert {
        claim: Claim::PcurveOnSurface,
        bound: Length::from_mm(mm),
        method: Method::Interval,
        reads: Reads::NONE,
    })
}

/// The unit block with its bottom edge along `x` at `y = 0` lifted by `lift` over the bottom face, both uses' bounds
/// saying so on `basis`, and nothing recorded on the edge.
fn lifted(lift: f64, basis: Basis, doc: Document) -> (Brep, FaceId, EdgeId) {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let made = block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap();
    let low = |ed: Edge<'_>| {
        ed.middle()
            .is_some_and(|m| m.y.abs() < 1e-9 && m.z.abs() < 1e-9)
    };
    let e = made.body.edges().find(|ed| low(*ed)).unwrap().id();
    if lift == 0.0 {
        return (made.body, made.faces.bottom, e);
    }
    let mut d = made.body.edit();
    let geom = d.edge_mut(e).unwrap();
    let EdgeShape::Curve {
        curve: Curve::Line(l),
        interval,
    } = &geom.shape
    else {
        panic!("a block's edge is a line");
    };
    let up = Line::new(l.origin() + Vec3::Z * lift, l.direction()).unwrap();
    geom.shape = EdgeShape::Curve {
        curve: up.into(),
        interval: *interval,
    };
    let bound = Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(lift + 1e-10)).unwrap(),
        basis,
    });
    let faces: Vec<_> = made.body.faces().map(Face::id).collect();
    for f in faces {
        let uses = d.face_mut(f).unwrap().loops.iter_mut();
        for u in uses.flat_map(|l| l.uses.iter_mut()).filter(|u| u.edge == e) {
            u.bound = Some(Arc::clone(&bound));
        }
    }
    let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    assert!(body.edge(e).unwrap().accuracy().is_none());
    (body, made.faces.bottom, e)
}

/// What the piece is read along: the crossing of the block's bottom with an upright wall that passes through the
/// edge's two ends and stands `bulge` inside the block's bottom between them, traced `past` farther in.
fn read(lift: f64, basis: Basis, [bulge, past]: [f64; 2]) -> (Option<(Side, EdgeId)>, EdgeId) {
    let doc = Document::default();
    let (body, bottom, e) = lifted(lift, basis, doc);
    let r = HALF * HALF / (2.0 * bulge) + 0.5 * bulge;
    let foot = Frame::new(Point3::new(0.5, bulge - r, -1.0), Vec3::Z, Vec3::X).unwrap();
    let rod = cylinder(&foot, Length::from_mm(r), Length::from_mm(2.0), &doc)
        .unwrap()
        .body;
    let wall = rod
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let ops = Operands { a: &body, b: &rod };
    let of = [
        Of {
            side: Side::A,
            face: body.face(bottom).unwrap(),
        },
        Of {
            side: Side::B,
            face: wall,
        },
    ];
    let EdgeShape::Curve {
        curve: Curve::Line(edge),
        ..
    } = body.edge(e).unwrap().shape()
    else {
        panic!("an edge on a line");
    };
    let held = ENDS.map(|x| Point {
        at: Point3::new(x, 0.0, 0.0),
        anchor: None,
        gap: 0.0,
        on: [
            vec![On::Edge {
                edge: e,
                t: (x - edge.origin().x) / edge.direction().x,
            }],
            Vec::new(),
        ],
        tangent: false,
        banded: false,
        crossed: 0.0,
        inside: Vec::new(),
    });
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let poles = vec![
        [ENDS[0], 0.0, 0.0],
        [0.5, 2.0 * (bulge + past), 0.0],
        [ENDS[1], 0.0, 0.0],
    ];
    let trace = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()));
    let got = along_a_lying_edge(
        ops,
        &of,
        &trace,
        Extent1d::new(0.0, 1.0).unwrap(),
        [&held[0], &held[1]],
        (OFF, false),
        None,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    (got.unwrap(), e)
}

/// The crossing stands `hypot(bulge, lift)` from the edge. From a lift of 6.5e-6 that is past the resolution, though
/// the edge has no accuracy and lies near both walls.
#[test]
fn an_edge_lifted_off_its_face_is_not_the_crossing() {
    for lift in [0.0, 4e-6, 6.5e-6, 8e-6, 9.9e-6] {
        for past in [0.0, 0.9e-6] {
            let (got, _) = read(lift, certified(lift + 1e-10), [8e-6, past]);
            assert_eq!(got, None, "{lift:e} {past:e}");
        }
    }
}

/// The crossing is within the resolution and only its trace is past it: the edge is the piece, also one lifted a
/// little by a proved bound. By a bound not proved, or where the crossing itself is past, it is not.
#[test]
fn a_trace_past_the_resolution_is_the_edge_where_the_crossing_is_not_past_it() {
    let lift = 1e-7;
    for (lift, basis) in [(0.0, certified(0.0)), (lift, certified(lift + 1e-10))] {
        let (got, e) = read(lift, basis, [9.2e-6, 1.5e-6]);
        assert_eq!(got, Some((Side::A, e)), "{lift:e}");
    }
    let owed = Owed::MarchCert;
    for basis in [Basis::Measured, Basis::Sampled { owed }, Basis::Stated] {
        let (got, _) = read(lift, basis, [9.2e-6, 1.5e-6]);
        assert_eq!(got, None, "{basis:?}");
    }
    let (got, _) = read(0.0, certified(0.0), [1.04e-5, 0.5e-6]);
    assert_eq!(got, None, "the crossing past the resolution");
}
