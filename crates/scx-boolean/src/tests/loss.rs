// Written for solidcorex. Apache-2.0.
//! Row `PF8416`: a removal is left to a weld's or a neck's record only where that record is on
//! its faces and reaches round the whole of it ([`crate::loss`]).

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::Stop;
use scx_num::cert::EdgeEnd;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::sphere;

use super::{cuboid, pt};
use crate::faceface::DipLens;
use crate::geom::{Operands, Side};
use crate::loss::{dip_held, necks, unheld_cuts};
use crate::points::EndCut;
use crate::weld::Weld;

/// The unit cube with its top parted at `x = 0.5`: the body, the top's two parts, the bottom.
fn parted(doc: Document) -> (Brep, [FaceId; 2], FaceId) {
    let cube = cuboid([0.0; 3], [1.0; 3], doc);
    let level = |b: &Brep, z: f64| -> Vec<FaceId> {
        b.faces()
            .filter(|f| {
                f.uses().all(|u| {
                    let e = b.edge(u.record().edge).unwrap();
                    [e.start(), e.end()].iter().all(|v| v.point().z == z)
                })
            })
            .map(scx_brep::Face::id)
            .collect()
    };
    let by = Frame::new(pt([0.5, 0.0, 0.0]), Vec3::X, Vec3::Y).unwrap();
    let by = Surface::Plane(Plane::new(by));
    let (settings, mut scratch) = (Settings::new(), Scratch::new());
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let top = level(&cube, 1.0);
    let cube = crate::split_faces(&cube, &top, &[crate::Tool::Surface(&by)], &mut cx)
        .unwrap()
        .body;
    let (top, low) = (level(&cube, 1.0), level(&cube, 0.0));
    (cube, [top[0], top[1]], low[0])
}

fn weld(faces: [FaceId; 2], at: Point3, radius: f64) -> Weld {
    Weld {
        faces,
        at,
        depth: 1e-6,
        off: [5e-7; 2],
        radius,
        rounding: 1e-12,
        beside: None,
    }
}

/// The unit ball's seam: its curve is a half circle, both its sides the one face.
fn seam(ball: &Brep) -> (EdgeId, VertexId, FaceId) {
    let e = ball
        .edges()
        .find(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
        .unwrap();
    (e.id(), e.start().id(), e.fins().next().unwrap().face)
}

/// A sliver along the ball's seam from its start: the weld's record stands for it only where it
/// holds the crossing, the end and the curve between them, on the faces the crossing was read on
/// or what those run on into. Either side of the operands.
#[test]
fn a_weld_stands_for_a_sliver_it_holds_whole_and_no_other() {
    let doc = Document::default();
    let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&up, Length::from_mm(1.0), &doc).unwrap().body;
    let (cube, top, low) = parted(doc);
    let (edge, vertex, round) = seam(&ball);
    let e = ball.edge(edge).unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("a half circle");
    };
    let end = e.start().point();
    let point = |s: f64| curve.point(interval.min() + s);
    for side in [Side::A, Side::B] {
        let ops = match side {
            Side::A => Operands { a: &ball, b: &cube },
            Side::B => Operands { a: &cube, b: &ball },
        };
        let pair = |f: FaceId| match side {
            Side::A => [round, f],
            Side::B => [f, round],
        };
        let kept = |s: f64, faces: &[FaceId], w: &Weld| {
            let cut = EndCut {
                side,
                edge,
                vertex,
                at: vec![point(s)],
                end: EdgeEnd::Start,
                t: interval.min() + s,
                faces: faces.to_vec(),
            };
            unheld_cuts(ops, vec![cut], [core::slice::from_ref(w), &[]])
                .unwrap()
                .len()
                == 1
        };
        // About the end, 0.003 wide.
        let about = weld(pair(top[0]), end, 0.003);
        assert!(!kept(0.001, &[top[0]], &about), "{side:?}: held whole");
        assert!(!kept(0.001, &[top[1]], &about), "{side:?}: past the seam");
        assert!(!kept(0.001, &top, &about), "{side:?}: both parts");
        assert!(kept(0.001, &[low], &about), "{side:?}: another face");
        assert!(kept(0.001, &[top[0], low], &about), "{side:?}: one more");
        assert!(kept(0.004, &[top[0]], &about), "{side:?}: crossing outside");
        // The crossing inside, the end not.
        let off = weld(pair(top[0]), point(0.004), 0.003);
        assert!(point(0.002).distance(off.at) < off.radius);
        assert!(kept(0.002, &[top[0]], &off), "{side:?}: end outside");
        // Both inside, the curve between them not.
        let out = point(0.5) - Point3::ORIGIN;
        let bulged = weld(pair(top[0]), Point3::ORIGIN - out, 1.96);
        assert!(
            [0.0, 1.0]
                .iter()
                .all(|&s| point(s).distance(bulged.at) < 1.94)
        );
        assert!(point(0.5).distance(bulged.at) > 1.99);
        assert!(kept(1.0, &[top[0]], &bulged), "{side:?}: bulge outside");
    }
}

/// The necks held on the two parts of one side are one, in either order, its bound round both
/// bands; on another face, or past a zone, they are two. A dip is a neck's only inside it, on
/// its sheets.
#[test]
fn necks_on_one_sheet_are_one_record_that_holds_both() {
    let doc = Document::default();
    let (a, top, low) = parted(doc);
    let (b, other, _) = parted(doc);
    let ops = Operands { a: &a, b: &b };
    let zone = doc.resolution().zone().mm();
    let at = pt([0.5, 0.5, 1.0]);
    let first = weld([top[0], other[0]], at, 0.002);
    let wider = weld([top[1], other[1]], at + Vec3::X * (0.5 * zone), 0.003);
    let read = necks(ops, &[first.clone(), wider.clone()]).unwrap();
    assert_eq!(read, necks(ops, &[wider.clone(), first.clone()]).unwrap());
    assert_eq!(read.len(), 1);
    for w in [&first, &wider] {
        assert!(read[0].at.distance(w.at) + w.radius <= read[0].radius);
        assert!(w.area() <= read[0].area);
        assert!(read[0].pairs.contains(&w.faces));
    }
    let far = weld([top[1], other[1]], at + Vec3::X * (3.0 * zone), 0.003);
    assert_eq!(necks(ops, &[first.clone(), far]).unwrap().len(), 2);
    let below = weld([low, other[0]], at, 0.003);
    assert_eq!(necks(ops, &[first, below]).unwrap().len(), 2);
    let dip = |faces: [FaceId; 2], off: f64| {
        let dip = DipLens {
            point: 0,
            faces,
            at: at + Vec3::Y * off,
            gap: 0.001,
        };
        dip_held(ops, &read, &dip).unwrap()
    };
    assert!(dip([top[1], other[0]], 0.001));
    assert!(!dip([top[1], other[0]], 0.0025), "past the band");
    assert!(!dip([low, other[0]], 0.001), "on another face");
}
