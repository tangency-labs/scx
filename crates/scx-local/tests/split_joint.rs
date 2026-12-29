// Written for solidcorex. Apache-2.0.
//! A sharp joint of two flat faces, its one straight line split into many edges: whether the faces
//! are smooth there is asked at every edge, each face walked once for all of them (review 1346Y).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::LocalError;
use scx_local::blend::smooth_between;
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};

/// Two rectangles 8 wide at a right angle, their common side in `n` edges.
fn joint(n: u32) -> Brep {
    let doc = Document::default();
    let page = |z: Vec3| {
        let at = |k: u32| Point2::new(8.0 * f64::from(k) / f64::from(n), 0.0);
        let far = [Point2::new(8.0, 3.0), Point2::new(0.0, 3.0)];
        let corners: Vec<Point2> = (0..=n).map(at).chain(far).collect();
        let next = corners.iter().cycle().skip(1);
        let sides = corners.iter().zip(next);
        let sides = sides.map(|(a, b)| Segment::line(*a, *b)).collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let x = Vec3::new(1.0, 0.0, 0.0);
        let on = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x).unwrap();
        scx_make::sheet(&[region], &on, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let pages = [Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, -1.0, 0.0)].map(page);
    let cx = &mut PlainCx::new();
    stitch(&[&pages[0], &pages[1]], Want::Sheets, &mut cx.cx(&doc))
        .unwrap()
        .done
        .body
}

/// The answer within `limit`, and the units charged.
fn asked(
    b: &Brep,
    [f, g]: [FaceId; 2],
    limit: u64,
    stop: &Stop,
) -> (Result<bool, LocalError>, u64) {
    let doc = Document::default();
    let settings = Settings::new().with_budget(limit);
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    let smooth = smooth_between(b, f, g, &mut cx);
    (smooth, scratch.charged())
}

#[test]
fn a_joint_split_into_many_edges_walks_each_face_once() {
    let mut costs = Vec::new();
    for n in [8, 32, 128] {
        let b = joint(n);
        let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        let shared = b.edges().filter(|e| e.fins().len() == 2).count();
        assert_eq!((faces.len(), shared), (2, n as usize));
        let uses = b.faces().flat_map(scx_brep::Face::uses).count() as u64;
        assert_eq!(uses, 2 * (u64::from(n) + 3));
        let faces = [faces[0], faces[1]];

        let (smooth, cost) = asked(&b, faces, u64::MAX, &Stop::new());
        assert_eq!(smooth, Ok(false));
        assert!(cost >= uses, "{cost} {uses}");
        costs.push(cost);

        // the walk ends at the unit it cannot pay, on either face, and asks no more edges
        for short in [0, uses / 2, uses - 1] {
            let (cut, spent) = asked(&b, faces, short, &Stop::new());
            assert!(
                matches!(cut, Err(LocalError::SeamProofExhausted(_))),
                "{cut:?}"
            );
            assert!(spent <= short + 1, "{spent} {short}");
        }
        let stop = Stop::new();
        stop.set();
        let stopped = asked(&b, faces, u64::MAX, &stop);
        assert_eq!(stopped, (Err(LocalError::Stopped), 0));
    }
    // An edge costs its two uses and its own proof, some 80 units whatever its length, at 128
    // edges as at 8. A walk of both faces at each would add 262 at 128.
    let [few, _, many] = costs[..] else {
        unreachable!()
    };
    assert!(many * 8 <= few * 128, "{costs:?}");
}
