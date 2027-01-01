// Written for solidcorex. Apache-2.0.
//! `split_vertex_fans` and `join_vertex_fans` (the pin's `vertex_fans`, its `wr665` fixture
//! of two blocks meeting at one corner) judged by closed forms:
//!
//! - the union of two unit blocks that share a corner holds one vertex in two fans; the
//!   split gives each block its own corner (8 vertices each, 3 edges at each corner), keeps
//!   the volume 2, and the body passes the manifold contract it failed before (the blocks
//!   still meet at the corner, each at its own copy of it);
//! - neither corner splits again, and the join puts the one vertex back;
//! - two blocks laid side by side as one body, each with its own copy of the corner, join
//!   at that corner;
//! - a block's corner is one fan and is left;
//! - a vertex that takes on edges it does not reach has its accuracy raised to their ends;
//! - the join refuses the same vertex twice, vertices apart, and a vertex not in the body.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use common::{doc, mm, rel, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Contact, EdgeShape, Entity, VertexId, compound};
use scx_check::Contacts;
use scx_local::{FanRefusal, LocalError, LocalRefusal, join_vertex_fans, split_vertex_fans};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

fn cube(lo: f64) -> Brep {
    cube_at(Point3::new(lo, lo, lo))
}

fn cube_at(lo: Point3) -> Brep {
    let at = Frame::new(lo, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    scx_make::block(&at, [mm(1.0); 3], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// Two unit blocks meeting at the corner `(1, 1, 1)`, as one body of one vertex there.
fn corner_union() -> Brep {
    with_cx(|cx| boolean(&cube(0.0), &cube(1.0), BooleanOp::Union, cx))
        .unwrap()
        .body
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

fn at_corner(b: &Brep) -> Vec<VertexId> {
    b.vertices()
        .filter(|v| v.point().distance(Point3::new(1.0, 1.0, 1.0)) < 1e-12)
        .map(scx_brep::Vertex::id)
        .collect()
}

fn contract(b: &Brep, contacts: Contacts) -> bool {
    with_cx(|cx| scx_check::contract(b, cx, contacts)).is_ok()
}

#[test]
fn a_corner_two_blocks_share_splits_into_one_for_each() {
    let body = corner_union();
    assert_eq!(body.vertices().count(), 15);
    let [v] = at_corner(&body)[..] else {
        panic!("one vertex at the corner")
    };
    assert!(!contract(&body, Contacts::Manifold));

    let split = with_cx(|cx| split_vertex_fans(&body, v, cx)).unwrap();
    let out = &split.done.body;
    assert_eq!(split.made.len(), 1);
    assert_eq!(out.vertices().count(), 16);
    let corners = at_corner(out);
    assert_eq!(corners.len(), 2);
    for &c in &corners {
        assert_eq!(out.vertex(c).unwrap().edges().count(), 3);
    }
    assert!(rel(vol(out), 2.0) < 1e-12);
    assert!(contract(out, Contacts::Manifold));
    // The blocks still meet there, each at its own copy of the corner.
    let contacts = out.region_contacts();
    assert_eq!(contacts.len(), 1);
    assert_eq!(contacts[0].contact, Contact::Vertex);

    // Each corner is one fan now.
    for &c in &corners {
        let again = with_cx(|cx| split_vertex_fans(out, c, cx)).unwrap();
        assert!(again.made.is_empty());
        assert!(again.done.changes.vertices.created.is_empty());
    }

    // The join gives the one vertex back.
    let joined = with_cx(|cx| join_vertex_fans(out, v, split.made[0], cx)).unwrap();
    assert_eq!(joined.body.vertices().count(), 15);
    assert_eq!(at_corner(&joined.body), vec![v]);
    assert_eq!(joined.body.vertex(v).unwrap().edges().count(), 6);
    assert!(contract(&joined.body, Contacts::Radial));
    assert!(rel(vol(&joined.body), 2.0) < 1e-12);
}

#[test]
fn blocks_side_by_side_join_at_their_copies_of_the_corner() {
    let (body, _) = compound(&[&cube(0.0), &cube(1.0)], &doc()).unwrap();
    let [a, b] = at_corner(&body)[..] else {
        panic!("a corner for each block")
    };
    let joined = with_cx(|cx| join_vertex_fans(&body, a, b, cx)).unwrap();
    assert_eq!(joined.body.vertices().count(), 15);
    assert_eq!(joined.body.vertex(a).unwrap().edges().count(), 6);
    assert!(joined.body.vertex(b).is_none());
    let contacts = joined.body.region_contacts();
    assert_eq!(contacts.len(), 1);
    assert_eq!(contacts[0].contact, Contact::Vertex);
    assert!(contract(&joined.body, Contacts::Radial));
}

/// A vertex 0.008 from an exact one reaches its own edges by an accuracy of 0.01, on its far side:
/// they end 0.016 from the exact one. Kept, that one is raised to 0.016 and the report says so;
/// the other way round the wider vertex reaches all edges as it is.
#[test]
fn a_kept_vertex_reaches_the_edges_it_takes_on() {
    let (corner, wide) = (Point3::new(1.0, 1.0, 1.0), Point3::new(1.008, 1.0, 1.0));
    let beside = cube_at(Point3::new(1.016, 1.0, 1.0));
    let (body, _) = compound(&[&cube(0.0), &beside], &doc()).unwrap();
    let at = |b: &Brep, p: Point3| -> VertexId {
        let near = |v: &scx_brep::Vertex<'_>| v.point().distance(p) < 1e-9;
        b.vertices().find(near).unwrap().id()
    };
    let (a, b) = (at(&body, corner), at(&body, Point3::new(1.016, 1.0, 1.0)));
    let mut draft = body.edit();
    let moved = draft.vertex_mut(b).unwrap();
    moved.point = wide;
    moved.accuracy = Recorded::measured(mm(0.01)).map(std::sync::Arc::new);
    let body = draft.finish(&doc()).unwrap().0;

    for (kept, gone, reach, raised) in [(a, b, 0.016, true), (b, a, 0.01, false)] {
        let joined = with_cx(|cx| join_vertex_fans(&body, kept, gone, cx)).unwrap();
        assert_eq!(joined.body.vertices().count(), 15);
        let v = joined.body.vertex(kept).unwrap();
        assert_eq!(v.edges().count(), 6);
        let has = v.accuracy().unwrap().acc.length().mm();
        assert!((has - reach).abs() < 1e-12, "{has}, not {reach}");
        for e in v.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("a collapsed edge")
            };
            let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
            let off = ends.map(|p| p.distance(v.point()));
            assert!(off[0].min(off[1]) <= has + 1e-12, "{off:?} past {has}");
        }
        let said: Vec<Entity> = joined.report.raised.iter().map(|r| r.entity).collect();
        let want = if raised {
            vec![Entity::Vertex(kept)]
        } else {
            Vec::new()
        };
        assert_eq!(said, want);
        assert_eq!(joined.report.warnings.len(), want.len());
        assert!(rel(vol(&joined.body), 2.0) < 1e-9);
    }

    // the measuring is paid for where a caller's own budget reads it, and noted where it runs out
    let spent = |limit: u64| {
        let doc = doc();
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = join_vertex_fans(&body, a, b, &mut cx).map(|done| done.report.work);
        (made, scratch.charged(), scratch.unreported())
    };
    let (made, charged, unreported) = spent(u64::MAX);
    let work = made.unwrap();
    assert!(work > 0);
    assert_eq!((charged, unreported), (work, 0));
    let (made, charged, unreported) = spent(work - 1);
    assert!(matches!(made, Err(LocalError::Stitch(_))), "{made:?}");
    assert!(unreported > 0);
    assert_eq!(charged, unreported);
}

/// The join is paid for edge by edge and use by use: at every grant short of the work it reports, it says so and
/// gives no body, and a stop that is set is a stop.
#[test]
fn a_join_out_of_work_or_stopped_says_so() {
    let (body, _) = compound(&[&cube(0.0), &cube(1.0)], &doc()).unwrap();
    let corner = |v: &scx_brep::Vertex<'_>| v.point().distance(Point3::new(1.0, 1.0, 1.0)) < 1e-9;
    let at: Vec<VertexId> = body
        .vertices()
        .filter(corner)
        .map(scx_brep::Vertex::id)
        .collect();
    let [a, b] = at[..] else { panic!("{at:?}") };
    // three edges, each looked at, measured with its two uses, and moved; and the vertex merged
    let whole = with_cx(|cx| join_vertex_fans(&body, a, b, cx)).unwrap();
    assert_eq!(whole.report.work, 3 * (1 + 1 + 2 + 1) + 1);
    let d = doc();
    for limit in 0..whole.report.work {
        let got = join_vertex_fans(&body, a, b, &mut PlainCx::with_budget(limit).cx(&d));
        let want = LocalError::Stitch(scx_stitch::StitchError::Exhausted { limit });
        assert_eq!(got.err(), Some(want));
    }
    let enough = &mut PlainCx::with_budget(whole.report.work);
    assert!(join_vertex_fans(&body, a, b, &mut enough.cx(&d)).is_ok());
    let stop = Stop::new();
    stop.set();
    let got = join_vertex_fans(&body, a, b, &mut PlainCx::new().cx_stopping(&d, &stop));
    assert_eq!(got.err(), Some(LocalError::Stopped));
}

/// The split is paid for by the edges and the face corners it reads: at every grant short of the work it reports, it
/// says so and gives no body, its work noted, and a stop that is set is a stop. So is the reading of a corner it leaves.
#[test]
fn a_split_out_of_work_or_stopped_says_so() {
    let (two, one) = (corner_union(), cube(0.0));
    let d = doc();
    let run = |body: &Brep, limit: u64| {
        let mut own = PlainCx::with_budget(limit);
        let mut cx = own.cx(&d);
        let made = split_vertex_fans(body, at_corner(body)[0], &mut cx)
            .map(|split| (split.made.len(), split.done.report.work));
        (made, cx.scratch.charged(), cx.scratch.unreported())
    };
    // `n` edges, `f` faces of four edges, the corner, each face's pass through it, and `j` joins over the `n` ends
    let paid = |n: u64, f: u64, j: u64| n + 4 * f + (1 + n) + f + j * n;
    for (body, made, work) in [(&two, 1, paid(6, 6, 4)), (&one, 0, paid(3, 3, 2))] {
        assert_eq!(run(body, u64::MAX), (Ok((made, work)), work, 0));
        assert_eq!(run(body, work), (Ok((made, work)), work, 0));
        for limit in 0..work {
            let (got, charged, unreported) = run(body, limit);
            let e = got.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {work}: {e:?}");
            assert!(charged > limit && unreported == charged, "{limit}");
        }
    }
    let stop = Stop::new();
    stop.set();
    let got = split_vertex_fans(
        &two,
        at_corner(&two)[0],
        &mut PlainCx::new().cx_stopping(&d, &stop),
    );
    assert_eq!(got.err(), Some(LocalError::Stopped));
}

#[test]
fn a_block_corner_is_one_fan() {
    let body = cube(0.0);
    for v in body.vertices() {
        let split = with_cx(|cx| split_vertex_fans(&body, v.id(), cx)).unwrap();
        assert!(split.made.is_empty());
        assert_eq!(split.done.body.vertices().count(), 8);
    }
}

#[test]
fn the_join_refuses_what_it_cannot_take() {
    let body = cube(0.0);
    let refused = |r: Result<_, LocalError>| match r {
        Err(LocalError::Refused(LocalRefusal::Fans(why))) => why,
        other => panic!("{other:?}"),
    };
    let vs: Vec<VertexId> = body.vertices().map(scx_brep::Vertex::id).collect();
    assert_eq!(
        refused(with_cx(|cx| join_vertex_fans(&body, vs[0], vs[0], cx))),
        FanRefusal::SameVertex
    );
    assert_eq!(
        refused(with_cx(|cx| join_vertex_fans(&body, vs[0], vs[1], cx))),
        FanRefusal::Apart
    );
    // A vertex another body holds and this one does not.
    let split = with_cx(|cx| split_vertex_fans(&corner_union(), at_corner(&corner_union())[0], cx))
        .unwrap();
    let foreign = split.made[0];
    if body.vertex(foreign).is_none() {
        assert_eq!(
            refused(with_cx(|cx| join_vertex_fans(&body, vs[0], foreign, cx))),
            FanRefusal::NoVertex
        );
        match with_cx(|cx| split_vertex_fans(&body, foreign, cx)) {
            Err(LocalError::Refused(LocalRefusal::Fans(FanRefusal::NoVertex))) => {}
            other => panic!("{other:?}"),
        }
    }
}

/// A unit block and an upturned frustum (top `[1, 2]^2` at `z = 1`, bottom `[1.4, 1.8]^2` at
/// `z = 0`) standing on one slab `[0, 2]^2 x [-1, 0]`, touching only at the corner
/// `(1, 1, 1)`, their tops one face whose one loop runs round both: two lobes of the face
/// meeting at that point. Its volume is the slab's `4`, the block's `1` and the frustum's
/// `h (A1 + A2 + sqrt(A1 A2)) / 3 = (1 + 0.16 + 0.4) / 3 = 0.52`.
fn two_lobes() -> Brep {
    let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let corners = [
        p(1.0, 1.0, 1.0),
        p(2.0, 1.0, 1.0),
        p(2.0, 2.0, 1.0),
        p(1.0, 2.0, 1.0),
        p(1.4, 1.4, 0.0),
        p(1.8, 1.4, 0.0),
        p(1.8, 1.8, 0.0),
        p(1.4, 1.8, 0.0),
    ];
    let rings: [&[usize]; 6] = [
        &[0, 1, 2, 3],
        &[4, 7, 6, 5],
        &[4, 5, 1, 0],
        &[5, 6, 2, 1],
        &[6, 7, 3, 2],
        &[7, 4, 0, 3],
    ];
    let frustum = with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body;
    let slab = with_cx(|cx| {
        let at = Frame::new(
            Point3::new(0.0, 0.0, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        scx_make::block(&at, [mm(2.0), mm(2.0), mm(1.0)], cx)
    })
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&slab, &cube(0.0), BooleanOp::Union, cx))
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&body, &frustum, BooleanOp::Union, cx))
        .unwrap()
        .body;
    // The block's top and the frustum's, one face: the block's loop runs on round the
    // frustum's top where it reaches the corner.
    let top = |b: &Brep, x: f64| {
        b.faces()
            .find(|f| {
                f.uses().all(|u| (u.start().point().z - 1.0).abs() < 1e-12)
                    && f.uses().any(|u| (u.start().point().x - x).abs() < 1e-12)
            })
            .unwrap()
            .id()
    };
    let (a, b) = (top(&body, 0.0), top(&body, 2.0));
    let v = at_corner(&body)[0];
    let ring = |f| -> Vec<scx_brep::EdgeUse> {
        let face = body.face(f).unwrap();
        let uses: Vec<_> = face.record().loops[0].uses.clone();
        // Rotated to start just after the corner.
        let ends: Vec<bool> = face.uses().map(|u| u.end().id() == v).collect();
        let k = ends.iter().position(|&e| e).unwrap();
        let mut r = uses[k + 1..].to_vec();
        r.extend_from_slice(&uses[..=k]);
        r
    };
    let mut lp = ring(a);
    lp.extend(ring(b));
    let mut draft = body.edit();
    draft.merge_face(b, a).unwrap();
    draft
        .edit_face(a, |r| r.loops = vec![scx_brep::LoopRecord::new(lp)])
        .unwrap();
    draft.write_pcurves(a, &doc()).unwrap();
    draft.finish(&doc()).unwrap().0
}

/// The pin's `cut_pinched_loop` orientation test: a face's loop through a vertex twice is cut
/// there only into loops the face can have (an outer loop into one outer and one inner, an
/// inner loop into two inner). The two lobes' pieces both turn as the outer loop does, so the
/// pinch is kept: the top's corners there join the block's fan to the frustum's, the vertex
/// is one fan and is left, the body as it was (volume `5.52`).
#[test]
fn a_face_of_two_lobes_keeps_its_pinch() {
    let body = two_lobes();
    assert!(rel(vol(&body), 5.52) < 1e-12);
    let [v] = at_corner(&body)[..] else {
        panic!("one vertex at the corner")
    };
    let split = with_cx(|cx| split_vertex_fans(&body, v, cx)).unwrap();
    assert!(split.made.is_empty());
    assert!(split.done.changes.vertices.created.is_empty());
    let out = &split.done.body;
    assert_eq!(out.faces().count(), body.faces().count());
    let top = out
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z - 1.0).abs() < 1e-12))
        .unwrap();
    assert_eq!(top.loops().len(), 1);
    assert_eq!(top.uses().count(), 8);
    assert!(rel(vol(out), 5.52) < 1e-12);
}
