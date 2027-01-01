// Written for solidcorex. Apache-2.0.
//! Control-point editing of a NURBS face (research 88 PT22): each result held to the check,
//! its moved points, edges and vertices to the closed forms of the nets, and each refusal by
//! name.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::{
    LocalCause, LocalError, LocalRefusal, NetRefusal, NetUnsupported, face_net, move_face_cvs,
    move_face_net, rebuild_face, surface_net, tied_points,
};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::net_edit::{Falloff, FalloffShape, Picks, SeamMismatch};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_stitch::{Want, stitch};
use scx_surface::{Plane, Surface};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn clean(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, Class::Sheet);
}

/// A Bezier patch of degrees `p` along u and `q` along v on the net `pts` (rows by u).
fn patch(p: usize, q: usize, rows: usize, pts: Vec<[f64; 3]>) -> NurbsSurface<3> {
    let k = |d: usize, n: usize| {
        let mut v = vec![0.0; d + 1];
        let inner = n - d - 1;
        for i in 1..=inner {
            v.push(i as f64 / (inner + 1) as f64);
        }
        v.extend(vec![1.0; d + 1]);
        KnotVector::new(d, v).unwrap()
    };
    let cols = pts.len() / rows;
    NurbsSurface::new(
        k(p, rows),
        k(q, cols),
        Net::new(rows, cols, pts).unwrap(),
        None,
    )
    .unwrap()
}

/// The biquadratic patch over `[x0, x0 + 10] x [0, 10]` on `z = 0`, its middle point raised
/// by `c`.
fn bump(x0: f64, c: f64) -> NurbsSurface<3> {
    let mut pts = Vec::new();
    for i in 0..3_u8 {
        for j in 0..3_u8 {
            let z = if i == 1 && j == 1 { c } else { 0.0 };
            pts.push([x0 + 5.0 * f64::from(i), 5.0 * f64::from(j), z]);
        }
    }
    patch(2, 2, 3, pts)
}

fn sheet(s: NurbsSurface<3>) -> Brep {
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// The planar square `[x0, x0 + 10] x [0, 10]` on `z = 0`, a plane face with the bilinear
/// patch's edges.
fn plane_sheet(x0: f64) -> Brep {
    let s = patch(
        1,
        1,
        2,
        vec![
            [x0, 0.0, 0.0],
            [x0, 10.0, 0.0],
            [x0 + 10.0, 0.0, 0.0],
            [x0 + 10.0, 10.0, 0.0],
        ],
    );
    let b = sheet(s);
    let face = b.faces().next().unwrap().id();
    let mut draft = b.edit();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    draft.face_mut(face).unwrap().surface = Surface::Plane(Plane::new(frame));
    let doc = Document::default();
    draft.write_pcurves(face, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The sheets stitched into one sheet.
fn joined(sheets: &[&Brep]) -> Brep {
    with_cx(|cx| stitch(sheets, Want::Sheets, cx).unwrap())
        .done
        .body
}

fn nurbs_of(b: &Brep, face: FaceId) -> NurbsSurface<3> {
    let Surface::Nurbs(s) = b.face(face).unwrap().surface() else {
        panic!("not a NURBS face");
    };
    (**s).clone()
}

/// The faces of `b` on NURBS surfaces, in id order.
fn nurbs_faces(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .map(scx_brep::Face::id)
        .collect()
}

/// The one edge of `b` two faces use.
fn shared_edge(b: &Brep) -> scx_brep::EdgeId {
    let mut shared = b
        .edges()
        .filter(|e| e.uses().len() == 2)
        .map(scx_brep::Edge::id);
    let e = shared.next().unwrap();
    assert!(shared.next().is_none());
    e
}

fn curve_at(b: &Brep, e: scx_brep::EdgeId, s: f64) -> Point3 {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        panic!("a collapsed edge");
    };
    curve.point(interval.min() + s * (interval.max() - interval.min()))
}

fn near(a: Point3, b: [f64; 3], tol: f64) -> bool {
    a.to_array()
        .iter()
        .zip(b)
        .all(|(x, y)| (x - y).abs() <= tol)
}

#[test]
fn an_inner_point_moves_the_surface_and_nothing_else() {
    // The middle point of a biquadratic Bezier patch moved by d: the surface at (1/2, 1/2)
    // moves by B1(1/2)^2 d = d / 4, and no row of a side holds the point, so every edge,
    // vertex and pcurve stays.
    let b = sheet(bump(0.0, 2.0));
    let face = b.faces().next().unwrap().id();
    let d = [1.0, -2.0, 4.0];
    let done =
        with_cx(|cx| move_face_net(&b, face, &Picks::Points(vec![(1, 1)]), d, None, cx).unwrap());
    let after = nurbs_of(&done.body, face);
    assert_eq!(
        after.points().get(1, 1),
        Some(&[1.0 + 5.0, -2.0 + 5.0, 6.0])
    );
    let mid = Surface::Nurbs(Arc::new(after)).point(Point2::new(0.5, 0.5));
    // before: (5, 5, 2 / 4) by the same weight
    assert!(near(mid, [5.25, 4.5, 1.5], 1e-12), "{mid:?}");
    for (x, y) in b.edges().zip(done.body.edges()) {
        assert_eq!(x.shape(), y.shape());
    }
    for (x, y) in b.vertices().zip(done.body.vertices()) {
        assert_eq!(x.point(), y.point());
    }
    clean(&done.body);
}

#[test]
fn a_corner_moves_its_vertex_and_both_its_edges() {
    // The corner (0, 0) moved: its vertex goes to the point, and the two sides it is on
    // are the moved surface's boundary curves, which a Bezier patch has as its rows.
    let b = sheet(bump(0.0, 2.0));
    let face = b.faces().next().unwrap().id();
    let to = [-1.0, -1.0, 3.0];
    let done = with_cx(|cx| move_face_cvs(&b, face, &[((0, 0), to)], cx).unwrap());
    let body = &done.body;
    assert!(body.vertices().any(|v| v.point() == Point3::from_array(to)));
    let s = Surface::Nurbs(Arc::new(nurbs_of(body, face)));
    let mut moved = 0;
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        // each edge is the surface's boundary, end for end with its vertices
        let [a, z] = e.ends();
        assert!(near(
            curve.point(interval.min()),
            body.vertex(a).unwrap().point().to_array(),
            1e-12
        ));
        assert!(near(
            curve.point(interval.max()),
            body.vertex(z).unwrap().point().to_array(),
            1e-12
        ));
        let uv = |t: f64| {
            let f = body.face(face).unwrap();
            let u = f.uses().find(|u| u.edge().id() == e.id()).unwrap();
            let scx_brep::UseGeom::Pcurve { curve, .. } = u.geom() else {
                panic!()
            };
            curve.point(t)
        };
        for k in 0..=4 {
            let t = interval.min() + f64::from(k) / 4.0 * (interval.max() - interval.min());
            assert!(near(curve.point(t), s.point(uv(t)).to_array(), 1e-12));
        }
        if e.ends()
            .iter()
            .any(|&v| body.vertex(v).unwrap().point() == Point3::from_array(to))
        {
            moved += 1;
        }
    }
    assert_eq!(moved, 2);
    clean(body);
}

/// Two biquadratic patches side by side, sharing the row at `x = 10`, joined.
fn two_patches(second: NurbsSurface<3>) -> (Brep, FaceId, FaceId) {
    let a = sheet(bump(0.0, 2.0));
    let b = sheet(second);
    let body = joined(&[&a, &b]);
    let faces = nurbs_faces(&body);
    let (fa, fb) = (faces[0], faces[1]);
    // the first face is the one on x <= 10
    let x = |f| nurbs_of(&body, f).points().get(0, 0).unwrap()[0];
    if x(fa) < x(fb) {
        (body, fa, fb)
    } else {
        (body, fb, fa)
    }
}

#[test]
fn a_seam_stays_shut_when_its_point_moves() {
    // A point of the shared row moved on one face moves its twin on the other: the edge is
    // one curve of both, through the moved point's share.
    let (body, fa, fb) = two_patches(bump(10.0, -1.0));
    let ties = tied_points(&body).unwrap();
    assert_eq!(ties.len(), 1);
    let pairs = ties[0].ties.as_ref().unwrap();
    assert_eq!(pairs.len(), 3);
    let d = [0.0, 0.0, 3.0];
    let done =
        with_cx(|cx| move_face_net(&body, fa, &Picks::Points(vec![(2, 1)]), d, None, cx).unwrap());
    let (sa, sb) = (nurbs_of(&done.body, fa), nurbs_of(&done.body, fb));
    assert_eq!(sa.points().get(2, 1), Some(&[10.0, 5.0, 3.0]));
    assert_eq!(sb.points().get(0, 1), Some(&[10.0, 5.0, 3.0]));
    // the inner rows of the neighbour do not take the move
    assert_eq!(sb.points().get(1, 1), Some(&[15.0, 5.0, -1.0]));
    // the edge's middle: B1(1/2) of the raise
    let e = shared_edge(&done.body);
    assert!(near(curve_at(&done.body, e, 0.5), [10.0, 5.0, 1.5], 1e-12));
    clean(&done.body);
}

#[test]
fn a_soft_move_up_to_a_seam_keeps_it_shut() {
    // A falloff from the middle reaches the shared row; its twins follow.
    let (body, fa, fb) = two_patches(bump(10.0, 0.0));
    let falloff = Some(Falloff {
        radius: 1,
        shape: FalloffShape::Linear,
    });
    let done = with_cx(|cx| {
        move_face_net(
            &body,
            fa,
            &Picks::Points(vec![(1, 1)]),
            [0.0, 0.0, 2.0],
            falloff,
            cx,
        )
        .unwrap()
    });
    let (sa, sb) = (nurbs_of(&done.body, fa), nurbs_of(&done.body, fb));
    for j in 0..3 {
        assert_eq!(sa.points().get(2, j), sb.points().get(0, j));
    }
    clean(&done.body);
}

#[test]
fn a_seam_that_is_not_one_curve_refuses_a_move_on_it() {
    // The second face is linear along the shared row (three points, one inner knot): the
    // same straight edge, but not the first face's quadratic row, so no twins.
    let mut pts = Vec::new();
    for i in 0..3_u8 {
        for j in 0..3_u8 {
            pts.push([10.0 + 5.0 * f64::from(i), 5.0 * f64::from(j), 0.0]);
        }
    }
    let (body, fa, _) = two_patches(patch(2, 1, 3, pts));
    let ties = tied_points(&body).unwrap();
    assert!(matches!(ties[0].ties, Err(SeamMismatch::Degree { .. })));
    let on = with_cx(|cx| move_face_cvs(&body, fa, &[((2, 1), [10.0, 5.0, 1.0])], cx));
    assert!(matches!(
        on,
        Err(LocalError::Unsupported(LocalCause::Net(
            NetUnsupported::SeamMismatch { .. }
        )))
    ));
    // off the seam, the move is the face's own
    let off = with_cx(|cx| move_face_cvs(&body, fa, &[((1, 1), [5.0, 5.0, 1.0])], cx).unwrap());
    clean(&off.body);
}

#[test]
fn a_planar_neighbour_takes_the_moved_edge_in_its_plane() {
    // The shared row's middle moved in the plane: the plane face takes the new edge, its
    // pcurves made again; the edge bows to x = 9 at its middle.
    let a = sheet(bump(0.0, 2.0));
    let body = joined(&[&a, &plane_sheet(10.0)]);
    let fa = nurbs_faces(&body)[0];
    let done = with_cx(|cx| {
        move_face_net(
            &body,
            fa,
            &Picks::Points(vec![(2, 1)]),
            [-2.0, 0.0, 0.0],
            None,
            cx,
        )
        .unwrap()
    });
    let e = shared_edge(&done.body);
    assert!(near(curve_at(&done.body, e, 0.5), [9.0, 5.0, 0.0], 1e-12));
    clean(&done.body);
    // out of the plane it is refused
    let up = with_cx(|cx| {
        move_face_net(
            &body,
            fa,
            &Picks::Points(vec![(2, 1)]),
            [0.0, 0.0, 1.0],
            None,
            cx,
        )
    });
    assert!(matches!(
        up,
        Err(LocalError::Unsupported(LocalCause::Net(
            NetUnsupported::LeavesPlane { .. }
        )))
    ));
}

#[test]
fn a_corner_a_curve_of_the_plane_ends_is_left_behind() {
    // The shared row's end moved: the plane's own edge from that corner is not a line, so
    // it cannot follow and the move is refused by name.
    let a = sheet(bump(0.0, 2.0));
    let body = joined(&[&a, &plane_sheet(10.0)]);
    let fa = nurbs_faces(&body)[0];
    let r = with_cx(|cx| move_face_cvs(&body, fa, &[((2, 0), [11.0, -1.0, 0.0])], cx));
    assert!(matches!(
        r,
        Err(LocalError::Unsupported(LocalCause::Net(
            NetUnsupported::EdgeLeftBehind { .. }
        )))
    ));
}

/// A plane face's net is the Coons spline of its edges (row PF2987; main refused it as
/// `NotNurbs`): the square's bilinear 2 by 2, its four edges on the four sides.
#[test]
fn a_plane_faces_net_is_its_coons_spline() {
    let p = plane_sheet(0.0);
    let face = p.faces().next().unwrap().id();
    let net = with_cx(|cx| face_net(&p, face, cx)).unwrap();
    assert_eq!(net.dims(), (2, 2));
    assert_eq!(net.sides.len(), 4);
    let b = sheet(bump(0.0, 1.0));
    let f = b.faces().next().unwrap().id();
    let net = with_cx(|cx| face_net(&b, f, cx)).unwrap();
    assert_eq!(net.dims(), (3, 3));
    assert_eq!(net.sides.len(), 4);
    assert!(net.ties.is_empty());
    // a point past the net is refused
    let past = with_cx(|cx| move_face_cvs(&b, f, &[((3, 0), [0.0; 3])], cx));
    assert!(matches!(past, Err(LocalError::Refused(_))));
}

#[test]
fn moved_twice_by_halves_is_moved_once() {
    // Two moves of d / 2 give the move of d, point for point (exact in binary halves).
    let b = sheet(bump(0.0, 2.0));
    let f = b.faces().next().unwrap().id();
    let picks = Picks::Rows(vec![0]);
    let once = with_cx(|cx| move_face_net(&b, f, &picks, [0.0, 0.0, 2.0], None, cx).unwrap());
    let half = with_cx(|cx| move_face_net(&b, f, &picks, [0.0, 0.0, 1.0], None, cx).unwrap());
    let twice =
        with_cx(|cx| move_face_net(&half.body, f, &picks, [0.0, 0.0, 1.0], None, cx).unwrap());
    assert_eq!(
        nurbs_of(&once.body, f).points(),
        nurbs_of(&twice.body, f).points()
    );
    clean(&twice.body);
}

/// The largest distance between `a` and `b` at the same parameters, on a 41 by 41 grid of
/// `[0, 1]²`.
fn sampled_gap(a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> f64 {
    use scx_nurbs::Approach::Below;
    let mut most = 0.0_f64;
    for i in 0..=40_u8 {
        for j in 0..=40_u8 {
            let uv = [f64::from(i) / 40.0, f64::from(j) / 40.0];
            let (p, q) = (
                a.point(uv, [Below, Below]).unwrap(),
                b.point(uv, [Below, Below]).unwrap(),
            );
            let d = Point3::from_array(p).distance(Point3::from_array(q));
            most = most.max(d);
        }
    }
    most
}

/// The bicubic patch on two spans each way over `[0, 10]²`, its inner points waved.
fn wave() -> NurbsSurface<3> {
    let mut pts = Vec::new();
    for i in 0..5_u8 {
        for j in 0..5_u8 {
            let z = if (1..4).contains(&i) && (1..4).contains(&j) {
                if (i + j) % 2 == 0 { 2.0 } else { -2.0 }
            } else {
                0.0
            };
            pts.push([2.5 * f64::from(i), 2.5 * f64::from(j), z]);
        }
    }
    patch(3, 3, 5, pts)
}

/// Ported from the pin (`rebuild`'s exact case): a biquadratic patch refitted to bicubic on
/// one span is the same surface (a degree raise holds it), so the certified bound is
/// rounding; the face keeps its edges and vertices, and the result is clean.
#[test]
fn a_rebuild_to_a_higher_degree_is_the_same_surface() {
    let b = sheet(bump(0.0, 2.0));
    let face = nurbs_faces(&b)[0];
    let r = with_cx(|cx| rebuild_face(&b, face, (3, 3), (1, 1), 1e-9, cx).unwrap());
    assert!(r.bound <= 1e-9, "{}", r.bound);
    let s = nurbs_of(&r.done.body, face);
    assert_eq!(s.degree(ParamAxis::U), 3);
    assert_eq!(s.degree(ParamAxis::V), 3);
    assert_eq!((s.points().nrows(), s.points().ncols()), (4, 4));
    assert!(sampled_gap(&s, &bump(0.0, 2.0)) <= 1e-9);
    assert_eq!(r.done.body.edges().count(), b.edges().count());
    assert_eq!(r.done.body.vertices().count(), b.vertices().count());
    clean(&r.done.body);
}

/// A bicubic wave refitted to a coarser biquadratic: the certified bound holds every
/// sampled distance, and a tolerance below the bound is refused with that bound.
#[test]
fn a_rebuild_s_bound_holds_the_refit_and_refuses_past_the_tolerance() {
    let b = sheet(wave());
    let face = nurbs_faces(&b)[0];
    let r = with_cx(|cx| rebuild_face(&b, face, (2, 2), (2, 2), 10.0, cx).unwrap());
    let s = nurbs_of(&r.done.body, face);
    let gap = sampled_gap(&s, &wave());
    assert!(gap > 1e-3, "{gap}");
    assert!(gap <= r.bound, "{gap} > {}", r.bound);
    clean(&r.done.body);
    // the edges are the refit's isos: a corner vertex sits on the refit's corner
    let corner = s.points().get(0, 0).unwrap();
    assert!(
        r.done
            .body
            .vertices()
            .any(|v| near(v.point(), *corner, 0.0))
    );
    let tol = r.bound / 2.0;
    let err = with_cx(|cx| rebuild_face(&b, face, (2, 2), (2, 2), tol, cx).unwrap_err());
    match err {
        LocalError::Refused(LocalRefusal::Net(NetRefusal::PastTolerance {
            bound, tol: t, ..
        })) => {
            assert_eq!(bound, r.bound);
            assert_eq!(t, tol);
        }
        other => panic!("{other:?}"),
    }
}

/// A rational surface is refitted with a certified bound near its true gap (the pin refuses
/// it): a quarter cylinder (rational quadratic across, a line along) as a polynomial cubic on
/// four spans, off by about `8e-4`, is kept at `1e-2` and refused past `1e-4`.
#[test]
fn a_rational_face_is_rebuilt_with_a_certified_bound() {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let quarter = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(
            3,
            2,
            vec![
                [5.0, 0.0, 0.0],
                [5.0, 0.0, 10.0],
                [5.0, 5.0, 0.0],
                [5.0, 5.0, 10.0],
                [0.0, 5.0, 0.0],
                [0.0, 5.0, 10.0],
            ],
        )
        .unwrap(),
        Some(Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap()),
    )
    .unwrap();
    let b = sheet(quarter);
    let face = nurbs_faces(&b)[0];
    let r = with_cx(|cx| rebuild_face(&b, face, (3, 1), (4, 1), 1e-2, cx).unwrap());
    assert!(r.bound > 5e-4 && r.bound < 5e-3, "{}", r.bound);
    let fit = nurbs_of(&r.done.body, face);
    assert!(!fit.is_rational());
    let seen = sampled_gap(&nurbs_of(&b, face), &fit);
    assert!(seen <= r.bound && seen > 1e-4, "{seen} against {}", r.bound);
    clean(&r.done.body);
    let err = with_cx(|cx| rebuild_face(&b, face, (3, 1), (4, 1), 1e-4, cx).unwrap_err());
    assert!(
        matches!(
            err,
            LocalError::Refused(LocalRefusal::Net(NetRefusal::PastTolerance { .. }))
        ),
        "{err:?}"
    );
}

/// A planar neighbour takes the refit's edge while it stays in its plane, as an edit's; the
/// corners, refitted within the zone, keep their vertices, so the plane's other edges stay.
#[test]
fn a_rebuild_carries_a_planar_neighbour() {
    let body = joined(&[&sheet(bump(0.0, 2.0)), &plane_sheet(10.0)]);
    let fa = nurbs_faces(&body)[0];
    let r = with_cx(|cx| rebuild_face(&body, fa, (3, 2), (2, 1), 1e-9, cx).unwrap());
    assert_eq!(r.done.body.faces().count(), 2);
    for (v, w) in body.vertices().zip(r.done.body.vertices()) {
        assert_eq!(v.point(), w.point());
    }
    clean(&r.done.body);
}

/// Degrees of 0, no spans and a tolerance not finite or negative are refused. A net face on
/// a neighbour net face is rebuilt where the refit holds their shared row (PF4576, the pin's
/// `edit_faces`): the biquadratic's row raised to a cubic of one span is that row exactly, so
/// the edge is held, kept as it was with the neighbour.
#[test]
fn a_rebuild_refuses_what_it_cannot_take() {
    let b = sheet(bump(0.0, 2.0));
    let face = nurbs_faces(&b)[0];
    for (d, n, tol) in [
        ((0, 2), (1, 1), 1.0),
        ((2, 2), (0, 1), 1.0),
        ((2, 2), (1, 1), f64::NAN),
        ((2, 2), (1, 1), -1.0),
        ((2, 2), (4096, 4096), 1.0),
    ] {
        let err = with_cx(|cx| rebuild_face(&b, face, d, n, tol, cx).unwrap_err());
        assert!(
            matches!(
                err,
                LocalError::Refused(LocalRefusal::Net(NetRefusal::Rebuild))
            ),
            "{d:?} {n:?} {tol}: {err:?}"
        );
    }
    let (body, fa, fb) = two_patches(bump(10.0, 1.0));
    let r = with_cx(|cx| rebuild_face(&body, fa, (3, 3), (1, 1), 1.0, cx).unwrap());
    // a degree raise holds the whole surface: the bound is rounding
    assert!(r.bound <= 1e-12, "{}", r.bound);
    let e = shared_edge(&body);
    assert_eq!(
        r.done.body.edge(e).unwrap().shape(),
        body.edge(e).unwrap().shape()
    );
    assert_eq!(nurbs_of(&r.done.body, fb), nurbs_of(&body, fb));
    clean(&r.done.body);
}

/// The pin's `a_ruled_sheets_face_net_reports_its_knots_and_degrees` (#26261), on the
/// biquadratic bump: a 3 by 3 net of degree 2 each way on 0, 0, 0, 1, 1, 1, clamped, not
/// periodic, on the box [0, 1] x [0, 1]; untrimmed, polynomial, the net the edits read. A
/// sheet has no material side, so its sense is the natural one: `same_sense` is `Some(true)`,
/// as the pin gives a sheet's face its shell use's sense (`assert!(read.same_sense.is_some(),
/// "its shell uses it")`; SolidCraft's control-net reply reads it as a boolean).
#[test]
fn a_sheets_surface_net_reports_its_knots_and_degrees() {
    let b = sheet(bump(0.0, 1.0));
    let face = b.faces().next().unwrap().id();
    let read = surface_net(&b, face, 1000).unwrap();
    let s = &read.surface;
    assert_eq!((s.points().nrows(), s.points().ncols()), (3, 3));
    let quadratic = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    for axis in [ParamAxis::U, ParamAxis::V] {
        assert_eq!(s.degree(axis), 2);
        assert_eq!(s.knots(axis), quadratic.as_slice());
    }
    assert_eq!((read.clamped, read.periodic), ([true; 2], [false; 2]));
    let d = s.domain();
    assert_eq!(
        (d.x_min(), d.x_max(), d.y_min(), d.y_max()),
        (0.0, 1.0, 0.0, 1.0)
    );
    assert!(read.ties.is_empty() && !read.is_rational(), "{read:?}");
    assert_eq!((read.trimmed, read.same_sense), (None, Some(true)));
    assert_eq!(read.edit_refusal(), None);
    // the same net the edits read
    assert_eq!(
        read.surface,
        with_cx(|cx| face_net(&b, face, cx)).unwrap().surface
    );
}

/// The pin's `a_face_net_reads_trimmed_faces_and_refuses_by_kind_and_size` (#26261): a
/// trimmed face's net reads (its whole surface's), flagged trimmed, and the edits refuse it by
/// the same cause; a face on a plane is refused by its kind, a net past the cap by its size,
/// a face the body does not hold by its id; a surface on periodic knots says so, and the edits
/// refuse it by name.
#[test]
fn a_surface_net_reads_trimmed_faces_and_refuses_by_kind_and_size() {
    let whole = sheet(bump(0.0, 1.0));
    let whole_face = whole.faces().next().unwrap().id();
    let half = scx_num::extent2d::Extent2d::from_intervals(
        scx_num::extent1d::Extent1d::new(0.0, 0.5).unwrap(),
        scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap(),
    );
    let trimmed = scx_make::nurbs_sheet(
        bump(0.0, 1.0),
        Some(&scx_make::Bound::Box(half)),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let face = trimmed.faces().next().unwrap().id();
    let read = surface_net(&trimmed, face, 1000).unwrap();
    let why = read.trimmed.expect("a trimmed face");
    assert!(matches!(why, NetUnsupported::Trimmed { .. }), "{why:?}");
    assert_eq!(read.edit_refusal(), Some(why));
    assert_eq!(
        read.surface.points(),
        surface_net(&whole, whole_face, 1000)
            .unwrap()
            .surface
            .points()
    );
    assert!(matches!(
        with_cx(|cx| face_net(&trimmed, face, cx)),
        Err(LocalError::Unsupported(LocalCause::Net(
            NetUnsupported::Trimmed { .. }
        )))
    ));
    assert!(matches!(
        surface_net(&whole, whole_face, 8),
        Err(LocalError::Refused(LocalRefusal::Net(
            NetRefusal::TooLarge { count: 9, max: 8 }
        )))
    ));
    assert!(surface_net(&whole, whole_face, 9).is_ok());
    let p = plane_sheet(0.0);
    let plane = p.faces().next().unwrap().id();
    assert!(matches!(
        surface_net(&p, plane, 1000),
        Err(LocalError::Unsupported(LocalCause::Net(
            NetUnsupported::NotNurbs(_)
        )))
    ));
    assert!(matches!(
        surface_net(&whole, FaceId::from_raw(u32::MAX), 1000),
        Err(LocalError::Refused(LocalRefusal::NoFace(_)))
    ));
}

/// The solid cylinder of radius 5 and height 10 on the z axis, and its side face.
fn solid_cylinder() -> (Brep, FaceId) {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let m = scx_make::cylinder(
        &frame,
        scx_num::units::Length::from_mm(5.0),
        scx_num::units::Length::from_mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    (m.body, m.faces.wall)
}

fn volume_of(b: &Brep) -> f64 {
    let spec = scx_mass::MassSpec::new(scx_mass::RelAccuracy::new(1e-12).unwrap())
        .with_about(Point3::ORIGIN);
    scx_mass::mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The area `curve` bounds in its plane `z = const`, by the shoelace formula on `n` points
/// (the closed curve's polygon; its error falls as `1 / n^2`).
fn enclosed(curve: &scx_nurbs::NurbsCurve<3>, n: u32) -> f64 {
    let d = curve.domain();
    let at = |k: u32| {
        let t = d.min() + (d.max() - d.min()) * f64::from(k) / f64::from(n);
        curve.point(t, scx_nurbs::Approach::Above).unwrap()
    };
    let mut sum = 0.0;
    let mut p = at(0);
    for k in 1..=n {
        let q = at(k);
        sum += p[0] * q[1] - q[0] * p[1];
        p = q;
    }
    0.5 * sum
}

/// Control points of a cylinder's side moved (row PF2961; main refused it as `NotNurbs`):
/// the face is edited on its exact NURBS form, as the pin's `move_face_cvs` makes it a sheet
/// first (`editable_sheet`). The bottom rim's points at 45, 90 and 135 degrees, `(5, 5, 0)`,
/// `(0, 5, 0)` and `(-5, 5, 0)`, moved 1 along y stay in the bottom's plane and keep the rim
/// tangent-continuous at its knots (each moved point stays on the lines through its
/// neighbours the circle's tangents ran along; one point alone moved off them creases the
/// face at the knot, in the pin as here), so the bottom face takes the moved rim. The body
/// passes the full check; its volume is the ruled solid's between the moved rim and the top
/// circle (every cross-section `(1 - t) C0 + t C1`, the two rows of equal weights, so its
/// area is quadratic in `t` and Simpson's rule in `t` is exact over the shoelace areas) and
/// the pin's 824.668071567320908 (`move_face_cvs` on `make_cylinder`, the same points).
#[test]
fn a_cylinders_side_takes_moved_control_points() {
    let (b, wall) = solid_cylinder();
    let before = volume_of(&b);
    let form = with_cx(|cx| scx_make::editable_sheet(&b, wall, cx).unwrap().unwrap());
    let Surface::Nurbs(n) = form.body.face(form.faces.face).unwrap().surface().clone() else {
        panic!("a NURBS form");
    };
    let net = n.points();
    let find = |x: f64, y: f64| {
        let mut at = None;
        for i in 0..net.nrows() {
            for j in 0..net.ncols() {
                let p = net.get(i, j).unwrap();
                if (p[0] - x).abs() < 1e-9 && (p[1] - y).abs() < 1e-9 && p[2].abs() < 1e-9 {
                    at = Some((i, j));
                }
            }
        }
        at.expect("a rim point")
    };
    let moves = [(5.0, 5.0), (0.0, 5.0), (-5.0, 5.0)].map(|(x, y)| (find(x, y), [x, y + 1.0, 0.0]));
    let done = with_cx(|cx| move_face_cvs(&b, wall, &moves, cx).unwrap());
    let r = done.body;
    let found = with_cx(|cx| scx_check::check(&r, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, Class::Solid);
    assert_eq!(r.faces().count(), b.faces().count());
    assert_eq!(r.edges().count(), b.edges().count());
    // the face is on the moved form, the moved point where it was put
    let Surface::Nurbs(m) = r.face(wall).unwrap().surface().clone() else {
        panic!("the side on its form");
    };
    for (at, to) in moves {
        assert_eq!(m.points().get(at.0, at.1), Some(&to));
    }
    // the truth: the ruled solid between the two rims
    let d = m.domain();
    let (v0, v1) = (d.y_interval().min(), d.y_interval().max());
    let (axis, low, high) = if (m
        .point([d.x_min(), v0], [scx_nurbs::Approach::Above; 2])
        .unwrap()[2])
        .abs()
        < 1e-12
        && (m
            .point([d.x_min(), v1], [scx_nurbs::Approach::Above; 2])
            .unwrap()[2]
            - 10.0)
            .abs()
            < 1e-12
    {
        (ParamAxis::V, v0, v1)
    } else {
        let (u0, u1) = (d.x_interval().min(), d.x_interval().max());
        (ParamAxis::U, u0, u1)
    };
    let c0 = m.iso(axis, low).unwrap();
    let c1 = m.iso(axis, high).unwrap();
    let blend = |t: f64| {
        let pts: Vec<[f64; 3]> = c0
            .points()
            .iter()
            .zip(c1.points())
            .map(|(p, q)| {
                [
                    (1.0 - t) * p[0] + t * q[0],
                    (1.0 - t) * p[1] + t * q[1],
                    (1.0 - t) * p[2] + t * q[2],
                ]
            })
            .collect();
        scx_nurbs::NurbsCurve::new(
            c0.knot_vector().clone(),
            pts,
            c0.weights().map(<[f64]>::to_vec),
        )
        .unwrap()
    };
    let n = 200_000;
    let a = [0.0, 0.5, 1.0].map(|t| enclosed(&blend(t), n).abs());
    let truth = 10.0 * (a[0] + 4.0 * a[1] + a[2]) / 6.0;
    let got = volume_of(&r);
    assert!((got - truth).abs() < 1e-8 * truth, "{got} vs {truth}");
    let pin = 824.668_071_567_320_9;
    assert!((got - pin).abs() < 1e-9 * pin, "{got} vs the pin's {pin}");
    assert!(got > before);
}

/// A cone's side to its apex takes moved rim points (row PF2961): its form's apex row is a
/// pole (a collapsed edge, whose use is a point in uv), read as the side it stands on, and
/// it stays one point. The same three rim points as the cylinder's move 1 along y; the
/// volume is a cone's, a third of the height times the area the moved rim bounds, and the
/// pin's 287.979326579064491 (`move_face_cvs` on `make_cone(5, 0, 10)`).
#[test]
fn a_cones_side_takes_moved_rim_points_and_keeps_its_apex() {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let m = scx_make::cone(
        &frame,
        [
            scx_num::units::Length::from_mm(5.0),
            scx_num::units::Length::from_mm(0.0),
        ],
        scx_num::units::Length::from_mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let (b, wall) = (m.body, m.faces.wall);
    let form = with_cx(|cx| scx_make::editable_sheet(&b, wall, cx).unwrap().unwrap());
    let Surface::Nurbs(n) = form.body.face(form.faces.face).unwrap().surface().clone() else {
        panic!("a NURBS form");
    };
    let net = n.points();
    let find = |x: f64, y: f64| {
        let mut at = None;
        for i in 0..net.nrows() {
            for j in 0..net.ncols() {
                let p = net.get(i, j).unwrap();
                if (p[0] - x).abs() < 1e-9 && (p[1] - y).abs() < 1e-9 && p[2].abs() < 1e-9 {
                    at = Some((i, j));
                }
            }
        }
        at.expect("a rim point")
    };
    let moves = [(5.0, 5.0), (0.0, 5.0), (-5.0, 5.0)].map(|(x, y)| (find(x, y), [x, y + 1.0, 0.0]));
    let r = with_cx(|cx| move_face_cvs(&b, wall, &moves, cx).unwrap()).body;
    let found = with_cx(|cx| scx_check::check(&r, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, Class::Solid);
    let collapsed = r
        .edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
        .count();
    assert_eq!(collapsed, 1, "the apex stays a pole");
    let top = r.vertices().map(|v| v.point().z).fold(f64::MIN, f64::max);
    assert!((top - 10.0).abs() < 1e-12);
    // the truth: the moved rim, the bottom face's one edge
    let Surface::Nurbs(s) = r.face(wall).unwrap().surface().clone() else {
        panic!("the side on its form");
    };
    let d = s.domain();
    let rim = [
        d.y_interval().min(),
        d.y_interval().max(),
        d.x_interval().min(),
        d.x_interval().max(),
    ]
    .into_iter()
    .zip([ParamAxis::V, ParamAxis::V, ParamAxis::U, ParamAxis::U])
    .map(|(at, axis)| s.iso(axis, at).unwrap())
    .find(|c| {
        let dm = c.domain();
        let p = c.point(dm.min(), scx_nurbs::Approach::Above).unwrap();
        let q = c
            .point(0.5 * (dm.min() + dm.max()), scx_nurbs::Approach::Above)
            .unwrap();
        p[2].abs() < 1e-12 && q[2].abs() < 1e-12 && (p[0] - q[0]).abs() > 1.0
    })
    .expect("the rim");
    let truth = 10.0 * enclosed(&rim, 200_000).abs() / 3.0;
    let got = volume_of(&r);
    assert!((got - truth).abs() < 1e-8 * truth, "{got} vs {truth}");
    let pin = 287.979_326_579_064_5;
    assert!((got - pin).abs() < 1e-9 * pin, "{got} vs the pin's {pin}");
}

/// Ported from the pin (PF5057 D7, `a_one_span_bilinear_rebuild_runs_through_the_corners` and the
/// bilinear half of `a_rebuild_past_the_tolerance_is_refused_with_its_bound`): the bent wave is
/// no bilinear patch, so a bilinear refit on one span is refused at a tight tolerance with its
/// bound above it; at a loose one it is a 2 x 2 net through the wave's four corners (a clamped
/// surface passes through them) with a positive bound.
#[test]
fn a_one_span_bilinear_rebuild_runs_through_the_corners() {
    let b = sheet(wave());
    let face = nurbs_faces(&b)[0];
    let err = with_cx(|cx| rebuild_face(&b, face, (1, 1), (1, 1), 1e-6, cx).unwrap_err());
    match err {
        LocalError::Refused(LocalRefusal::Net(NetRefusal::PastTolerance { bound, .. })) => {
            assert!(bound > 1e-6, "{bound}");
        }
        other => panic!("{other:?}"),
    }
    let r = with_cx(|cx| rebuild_face(&b, face, (1, 1), (1, 1), 100.0, cx).unwrap());
    assert!(r.bound > 0.0 && r.bound <= 100.0, "{}", r.bound);
    let (was, fit) = (nurbs_of(&b, face), nurbs_of(&r.done.body, face));
    assert_eq!((fit.points().nrows(), fit.points().ncols()), (2, 2));
    let last = (was.points().nrows() - 1, was.points().ncols() - 1);
    for (a, c) in [
        ((0, 0), (0, 0)),
        ((last.0, 0), (1, 0)),
        ((0, last.1), (0, 1)),
        ((last.0, last.1), (1, 1)),
    ] {
        let (p, q) = (
            was.points().get(a.0, a.1).unwrap(),
            fit.points().get(c.0, c.1).unwrap(),
        );
        assert!(
            p.iter().zip(q).all(|(x, y)| (x - y).abs() <= 1e-9),
            "corner {a:?}: {p:?} {q:?}"
        );
    }
    clean(&r.done.body);
}

/// The pin's `a_lone_panel_rebuilt_into_its_own_space_is_itself`: a panel refitted into its own
/// degrees and spans comes back itself: its bound is rounding, its net the same shape, its
/// edges and vertices where they were, and the result is clean.
#[test]
fn a_lone_panel_rebuilt_into_its_own_space_is_itself() {
    let b = sheet(wave());
    let face = nurbs_faces(&b)[0];
    let r = with_cx(|cx| rebuild_face(&b, face, (3, 3), (2, 2), 1e-9, cx).unwrap());
    assert!(r.bound < 1e-12, "{}", r.bound);
    let (was, now) = (nurbs_of(&b, face), nurbs_of(&r.done.body, face));
    assert_eq!(
        (now.points().nrows(), now.points().ncols()),
        (was.points().nrows(), was.points().ncols())
    );
    assert!(sampled_gap(&now, &was) <= 1e-12);
    assert_eq!(r.done.body.faces().count(), b.faces().count());
    assert_eq!(r.done.body.edges().count(), b.edges().count());
    assert_eq!(r.done.body.vertices().count(), b.vertices().count());
    clean(&r.done.body);
}

/// The pin's `a_cancelled_rebuild_is_a_cancel` (solidcraft#32569's review): a rebuild under a
/// set stop flag stops with `Stopped`, not a refusal of the face, and the same rebuild with
/// the flag clear is made.
#[test]
fn a_cancelled_rebuild_is_a_cancel() {
    let b = sheet(wave());
    let face = nurbs_faces(&b)[0];
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    stop.set();
    let stopped = {
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        rebuild_face(&b, face, (3, 3), (2, 2), 1e-9, &mut cx)
    };
    assert!(matches!(stopped, Err(LocalError::Stopped)), "{stopped:?}");
    assert!(with_cx(|cx| rebuild_face(&b, face, (3, 3), (2, 2), 1e-9, cx)).is_ok());
}

/// The pin's `a_dense_sheet_rebuilds_within_its_tolerance`: a dense wave sheet (a section of
/// 289 control points along u, a straight span across: the wave `3 T8(x / 50 - 1)` over x in
/// [0, 100], each point at its Greville abscissa, so x runs evenly with the parameter)
/// rebuilt to fewer cubic spans along its section and one straight span across. The certified
/// bound falls as the spans grow, a rebuild is kept when its bound is within the tolerance
/// and refused with that bound when it is not, and a kept one is the net the spans make:
/// `spans + 3` by 2.
#[test]
fn a_dense_sheet_rebuilds_within_its_tolerance() {
    let n = 289_usize;
    let wave_at = |x: f64| {
        let s = x / 50.0 - 1.0;
        let (mut a, mut b) = (1.0, s);
        for _ in 1..8 {
            (a, b) = (b, 2.0 * s * b - a);
        }
        3.0 * b
    };
    let spans = n - 3;
    let knot = |i: usize| (i.saturating_sub(3).min(spans)) as f64 / spans as f64;
    let mut pts = Vec::new();
    for i in 0..n {
        let g = (knot(i + 1) + knot(i + 2) + knot(i + 3)) / 3.0;
        let x = 100.0 * g;
        for y in [0.0, 20.0] {
            pts.push([x, y, wave_at(x)]);
        }
    }
    let b = sheet(patch(3, 1, n, pts));
    let face = nurbs_faces(&b)[0];
    assert_eq!(nurbs_of(&b, face).points().nrows(), n, "a dense net");
    let rebuilt =
        |along: usize, tol: f64| with_cx(|cx| rebuild_face(&b, face, (3, 1), (along, 1), tol, cx));
    let fine = rebuilt(147, 100.0).unwrap();
    let coarse = rebuilt(20, 100.0).unwrap();
    assert!(fine.bound < coarse.bound, "{} {}", fine.bound, coarse.bound);
    let net = nurbs_of(&fine.done.body, face);
    assert_eq!((net.points().nrows(), net.points().ncols()), (150, 2));
    clean(&fine.done.body);
    // the bound is the contract: asked for less, the rebuild is refused with it; asked for it, kept
    for (r, along) in [(&fine, 147), (&coarse, 20)] {
        let less = r.bound * 0.5;
        match rebuilt(along, less).unwrap_err() {
            LocalError::Refused(LocalRefusal::Net(NetRefusal::PastTolerance {
                bound,
                tol,
                ..
            })) => {
                assert_eq!((bound, tol), (r.bound, less));
            }
            other => panic!("{other:?}"),
        }
        assert!(rebuilt(along, r.bound).is_ok());
    }
}

/// The 2 x 3 x 1 box, its bottom on its own plane or refitted as a bilinear NURBS face.
fn flat_box(nurbs_bottom: bool, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let m = scx_make::block(
        &frame,
        [2.0, 3.0, 1.0].map(scx_num::units::Length::from_mm),
        cx,
    )
    .unwrap();
    let (top, bottom) = (m.faces.top, m.faces.bottom);
    if !nurbs_bottom {
        return (m.body, top);
    }
    let refit = rebuild_face(&m.body, bottom, (1, 1), (1, 1), 1e-6, cx).unwrap();
    let surface = refit.done.body.face(bottom).unwrap().surface();
    assert!(matches!(surface, Surface::Nurbs(_)));
    (refit.done.body, top)
}

/// `f` for each proofs mode and each form of the box's bottom.
fn each_box(f: impl Fn(&Brep, FaceId, &mut Cx<'_>)) {
    let d = Document::default();
    for proofs in [scx_num::cert::Proofs::Sample, scx_num::cert::Proofs::Prove] {
        for nurbs_bottom in [false, true] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            let (b, top) = flat_box(nurbs_bottom, &mut cx);
            f(&b, top, &mut cx);
        }
    }
}

/// `b` is a solid with nothing found by the full check and of volume `want`.
fn clean_solid(b: &Brep, want: f64, cx: &mut Cx<'_>) {
    let found = scx_check::check(b, cx, Scope::Full).unwrap();
    assert!(found.is_clean(), "{:?} {:?}", found.list, found.undecided);
    assert_eq!(found.class, Class::Solid);
    let v = volume_of(b);
    assert!((v - want).abs() < 1e-9, "{v}, not {want}");
}

/// The pin's `a_box_corner_pushed_through_its_bottom_is_refused`: the top of a 2 x 3 x 1 box
/// with a corner control point moved down to height `z`. The top is then the bilinear patch
/// over the box's floor plan, so the solid is the region between the two while `z > 0`, of
/// volume 6 less the corner's drop times a quarter of the floor's area, `6 - 1.5 (1 - z)`. At
/// `z = 0` the corner is the bottom's own; below it the top passes through the bottom,
/// whatever the sign of the volume between them (zero at `z = -3`). Each is refused by name.
#[test]
fn a_box_corner_pushed_through_its_bottom_is_refused() {
    each_box(|b, top, cx| {
        let net = face_net(b, top, cx).unwrap();
        let pts = net.surface.points();
        let corner = (0..pts.nrows())
            .flat_map(|i| (0..pts.ncols()).map(move |j| (i, j)))
            .find(|&(i, j)| {
                near(
                    Point3::from_array(*pts.get(i, j).unwrap()),
                    [0.0, 0.0, 1.0],
                    1e-9,
                )
            })
            .expect("the corner (0, 0, 1)");
        for z in [0.0, 5e-6] {
            let met = move_face_cvs(b, top, &[(corner, [0.0, 0.0, z])], cx);
            assert!(
                matches!(
                    met,
                    Err(LocalError::Refused(LocalRefusal::Net(
                        NetRefusal::VerticesMeet { .. }
                    )))
                ),
                "z {z}: {met:?}"
            );
        }
        for z in [-0.001, -0.5, -1.0, -2.9, -3.0, -3.1, -6.0] {
            let through = move_face_cvs(b, top, &[(corner, [0.0, 0.0, z])], cx);
            assert!(
                matches!(
                    through,
                    Err(LocalError::Refused(LocalRefusal::Net(
                        NetRefusal::LoopsCross { .. }
                    )))
                ),
                "z {z}: {through:?}"
            );
        }
        for z in [0.001, 0.5, 2.0] {
            let kept = move_face_cvs(b, top, &[(corner, [0.0, 0.0, z])], cx).unwrap();
            clean_solid(&kept.body, 6.0 - 1.5 * (1.0 - z), cx);
        }
    });
}

/// The box's top as one bicubic Bezier patch, and the place of its inner point (1, 1), over
/// (2/3, 1) or its mirror, with the sign of the way in x to the wall nearest it.
fn cubic_top(b: &Brep, top: FaceId, cx: &mut Cx<'_>) -> (Brep, [f64; 3], f64) {
    let b = rebuild_face(b, top, (3, 3), (1, 1), 1e-6, cx)
        .unwrap()
        .done
        .body;
    let net = nurbs_of(&b, top);
    assert_eq!((net.points().nrows(), net.points().ncols()), (4, 4));
    let at = *net.points().get(1, 1).unwrap();
    (b, at, if at[0] < 1.0 { -1.0 } else { 1.0 })
}

/// Whether an edit is refused because a face of its solid would fold over itself.
fn folds<T>(r: &Result<T, LocalError>) -> bool {
    matches!(
        r,
        Err(LocalError::Refused(LocalRefusal::Net(
            NetRefusal::FaceFolds { .. }
        )))
    )
}

/// Whether an edit is refused because two faces of its solid would pass through each other.
fn crosses<T>(r: &Result<T, LocalError>) -> bool {
    matches!(
        r,
        Err(LocalError::Refused(LocalRefusal::Net(
            NetRefusal::FacesCross { .. } | NetRefusal::EdgeCrossed { .. }
        )))
    )
}

/// The box's bicubic top, its inner point (1, 1) moved down by `d`: no edge moves, and the
/// top dips by `d B1(u) B1(v)`, at most `(4/9)^2 d` (at `u = v = 1/3`), so it reaches the
/// bottom, 1 below, at `d = 81/16 = 5.0625`. Up to that and at it, where the two faces touch
/// at one point as the pin allows them to, the body is a solid of volume `6 - 6 d / 16`; past
/// it the volume is still positive but the top runs through the bottom, and the move is
/// refused (PF5257).
#[test]
fn a_box_top_dipped_through_its_bottom_is_refused() {
    each_box(|b, top, cx| {
        let (b, [x, y, _], _) = cubic_top(b, top, cx);
        for d in [2.0, 5.0, 81.0 / 16.0] {
            let kept = move_face_cvs(&b, top, &[((1, 1), [x, y, 1.0 - d])], cx).unwrap();
            clean_solid(&kept.body, 6.0 - 6.0 * d / 16.0, cx);
        }
        for d in [5.1, 8.0] {
            let through = move_face_cvs(&b, top, &[((1, 1), [x, y, 1.0 - d])], cx);
            assert!(crosses(&through), "d {d}: {through:?}");
        }
    });
}

/// The box's bicubic top, its inner point moved `s` towards the wall x = 0 and to height `z`
/// (PF6870). At `v = 1/3` the top's `x` is `2 u - (4/9) s B1(u)`, whose slope at the wall is
/// `2 - (4/3) s`: past `s = 1.5` the top leaves the box through the wall below the edge the
/// two share, where `z < 1`. Above the box (`z = 2`) it only leans out over the wall, and
/// crosses nothing: at one `v` the points of one height are at different `x`. Moving in x
/// changes no volume, `6 + 6 (z - 1) / 16`.
#[test]
fn a_box_top_pushed_out_through_its_wall_is_refused() {
    each_box(|b, top, cx| {
        let (b, [x, y, _], out) = cubic_top(b, top, cx);
        let volume = |z: f64| 6.0 + 6.0 * (z - 1.0) / 16.0;
        for (z, s) in [
            (0.5, 1.4),
            (-1.0, 1.4),
            (1.0, 1.4),
            (2.0, 1.4),
            (2.0, 14.0 / 3.0),
        ] {
            let kept = move_face_cvs(&b, top, &[((1, 1), [x + out * s, y, z])], cx).unwrap();
            clean_solid(&kept.body, volume(z), cx);
        }
        for (z, s) in [(0.5, 1.505), (0.5, 2.0), (-1.0, 1.505), (-1.0, 2.0)] {
            let through = move_face_cvs(&b, top, &[((1, 1), [x + out * s, y, z])], cx);
            assert!(crosses(&through), "z {z} s {s}: {through:?}");
        }
        // In its own plane the top crosses no other face: it folds.
        for s in [1.51, 1.55, 1.7, 2.0] {
            let folded = move_face_cvs(&b, top, &[((1, 1), [x + out * s, y, 1.0])], cx);
            assert!(folds(&folded), "s {s}: {folded:?}");
        }
    });
}

/// The top's inner point pushed out over the wall by 2, 0.5 along it and up by `h`: the top turns back
/// over itself, the turned part `h` times as far over the rest as `B1(u) B1(v)`. Raised by 0.02 the two
/// lie within the zone of each other for a thirtieth of it beside the turn (scx-make's `face_folds.rs`
/// derives it): a sound solid, which the check of folds cannot settle, kept and owing `EditPairs`. Its
/// volume is `6 + 6 h / 16`, as the push sideways adds the integral of `B B_u` and of `B B_v`, both
/// zero. Raised by 1e-4 they do for a thousand zones: refused as folding.
#[test]
fn a_top_leaning_over_its_wall_is_kept_unless_it_is_proved_to_fold() {
    each_box(|b, top, cx| {
        let (b, [x, y, z], out) = cubic_top(b, top, cx);
        let mut to = |h: f64| {
            let at = [x + out * 2.0, y + 0.5, z + h];
            move_face_cvs(&b, top, &[((1, 1), at)], cx)
        };
        let kept = to(0.02).unwrap();
        assert!(owes(&kept.report), "{:?}", kept.report);
        let v = volume_of(&kept.body);
        assert!((v - 6.0075).abs() < 1e-9, "{v}");
        let folded = to(1e-4);
        assert!(folds(&folded), "{folded:?}");
    });
}

/// The two bodies that stand owing `EditPairs` (a top that leans over its wall, one tangent to it), and then an edit
/// of the box's floor, far from the pair left undecided: it is not asked again, and the body is not proved for that,
/// before nor after. The check of the whole still leaves the pair undecided.
#[test]
fn a_pair_left_undecided_is_not_proved_by_an_edit_elsewhere() {
    use scx_num::cert::{Basis, Proofs, Recorded};
    use scx_num::units::{Accuracy, Length};
    each_box(|b, top, cx| {
        let (b, [x, y, z], out) = cubic_top(b, top, cx);
        for to in [[x + out * 2.0, y + 0.5, z + 0.02], [x + out * 1.5, y, 0.5]] {
            let made = move_face_cvs(&b, top, &[((1, 1), to)], cx).unwrap();
            assert!(owes(&made.report), "{:?}", made.report);
            let base = made.body;
            let floor = (base.edges())
                .find(|e| {
                    [e.start(), e.end()]
                        .iter()
                        .all(|v| v.point().z.abs() < 1e-9)
                })
                .unwrap()
                .id();
            let mut d = base.edit();
            d.edge_mut(floor).unwrap().accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(2e-5)).unwrap(),
                basis: Basis::Measured,
            }));
            let after = d.finish(cx.doc).map_err(|u| u.cause).unwrap().0;
            for proofs in Proofs::ALL {
                let settings = cx.settings.with_proofs(proofs);
                let mut ask = |f: &dyn Fn(&mut Cx<'_>) -> scx_check::Findings| {
                    f(&mut Cx::new(
                        cx.doc, &settings, cx.scratch, cx.stop, cx.trace,
                    ))
                };
                let before = ask(&|cx| scx_check::check(&base, cx, Scope::Full).unwrap());
                let edited = ask(&|cx| {
                    scx_check::check_edit(&after, &base, Some(&before), cx, Scope::Feature).unwrap()
                });
                let since = ask(&|cx| {
                    scx_check::check_since(&after, &base, Some(&before), &[], cx, Scope::Feature)
                        .unwrap()
                });
                let whole = ask(&|cx| scx_check::check(&after, cx, Scope::Full).unwrap());
                for found in [&before, &edited, &since, &whole] {
                    assert!(!found.is_proved(), "{proofs:?} {to:?}");
                }
                for found in [&edited, &since] {
                    let owed = scx_num::cert::Owed::EditPairs;
                    assert!(
                        found.unchecked.iter().any(|x| x.1 == owed),
                        "{proofs:?} {to:?}"
                    );
                }
                assert!(!before.undecided.is_empty() && !whole.undecided.is_empty());
            }
        }
    });
}

/// Limits from 16 units up, each a quarter more than the last, to past `most`.
fn limits(most: u64) -> impl Iterator<Item = u64> {
    core::iter::successors(Some(16_u64), |l| Some(l + l / 4)).take_while(move |&l| l < 8 * most)
}

/// The box's bicubic top with an inner point of its edge raised by 0.3: a top and an edge that
/// are both splines.
fn raised_side(b: &Brep, top: FaceId, cx: &mut Cx<'_>) -> Brep {
    let net = face_net(b, top, cx).unwrap();
    let [x, y, z] = *net.surface.points().get(0, 1).unwrap();
    move_face_cvs(b, top, &[((0, 1), [x, y, z + 0.3])], cx)
        .unwrap()
        .body
}

/// A net edit on any budget gives the answer it gives on an unlimited one, or is out of work
/// (PF5257): never a body whose check was cut short, nor a fault named while the check of the
/// body before was. The questions share the budget, so one may run out of its share while work
/// is left for those after it. Edits that are built and edits that are refused, the last on a
/// top with a spline edge, which is asked against itself.
#[test]
fn a_net_edit_on_any_budget_is_out_of_work_or_gives_its_answer() {
    use scx_num::cert::Proofs;
    let d = Document::default();
    let stop = Stop::new();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let settings = Settings::new().with_proofs(proofs);
        each_box(|b, top, cx| {
            let (b, [x, y, _], out) = cubic_top(b, top, cx);
            let side = raised_side(&b, top, cx);
            for (b, to) in [
                (&b, [x, y, 0.5]),
                (&b, [x, y, -4.1]),
                (&b, [x + out * 2.0, y, 0.5]),
                (&side, [x, y, 0.5]),
                (&side, [x, y, -4.1]),
            ] {
                let run = |settings: Settings| {
                    let mut s = Scratch::new();
                    let mut cx = Cx::new(&d, &settings, &mut s, &stop, &NoTrace);
                    let r = move_face_cvs(b, top, &[((1, 1), to)], &mut cx);
                    let work = cx.scratch.charged();
                    match r {
                        Err(e) if e.kind() == scx_num::error::ErrorKind::Exhausted => (None, work),
                        Err(e) => (Some(format!("{e:?}")), work),
                        Ok(r) => (Some(format!("{:?}", r.report.warnings)), work),
                    }
                };
                let (whole, work) = run(settings);
                assert!(whole.is_some() && work > 16, "{to:?}: {work}");
                let (mut short, mut done) = (0, 0);
                for limit in limits(work) {
                    match run(settings.with_budget(limit)).0 {
                        None => short += 1,
                        got => {
                            assert_eq!(got, whole, "{proofs:?} {to:?} on {limit} of {work}");
                            done += 1;
                        }
                    }
                }
                assert!(short > 0 && done > 0, "{to:?}: {short} short, {done} done");
            }
        });
    }
}

/// A check on any budget finds what it finds on an unlimited one, or says that it ran short
/// (`Findings::ran_short`), also under `Proofs::Sample`, which files an open pair of faces, or
/// an edge open against itself, as owed (PF5257).
#[test]
fn a_check_on_any_budget_says_that_it_ran_short_or_finds_all() {
    use scx_num::cert::Proofs;
    let d = Document::default();
    let stop = Stop::new();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let settings = Settings::new().with_proofs(proofs);
        each_box(|b, top, cx| {
            let (b, _, _) = cubic_top(b, top, cx);
            let b = raised_side(&b, top, cx);
            let run = |settings: Settings| {
                let mut s = Scratch::new();
                scx_check::check(
                    &b,
                    &mut Cx::new(&d, &settings, &mut s, &stop, &NoTrace),
                    Scope::Full,
                )
            };
            let whole = run(settings).unwrap();
            assert!(!whole.ran_short());
            let (mut short, mut done) = (0, 0);
            for limit in limits(whole.spent.work) {
                match run(settings.with_budget(limit)) {
                    Err(scx_check::CheckError::Exhausted { .. }) => short += 1,
                    Err(e) => panic!("{e:?}"),
                    Ok(f) if f.ran_short() => short += 1,
                    Ok(f) => {
                        let all = |f: &scx_check::Findings| {
                            format!("{:?} {:?} {:?}", f.list, f.undecided, f.unchecked)
                        };
                        assert_eq!(all(&f), all(&whole), "{proofs:?} on {limit}");
                        done += 1;
                    }
                }
            }
            assert!(short > 0 && done > 0, "{short} short, {done} done");
        });
    }
}

/// Whether `r` says that the edited faces' crossings were not all settled.
fn owes<C>(r: &scx_brep::op::Report<C>) -> bool {
    r.warnings.iter().any(|w| {
        matches!(
            w.kind,
            scx_brep::op::WarningKind::Sampled {
                owed: scx_num::cert::Owed::EditPairs
            }
        )
    })
}

/// The top's inner point first moved out until the top is tangent to the wall at their edge
/// (`s = 1.5`), where the check leaves the faces' order there open and the body stands, owing;
/// then on to `s = 2`, through the wall (PF6870). The check of the first body did not settle
/// that the faces kept clear, so the second edit isn't blamed for it: the body stands and owes.
#[test]
fn a_crossing_the_body_before_may_have_had_is_owed_not_refused() {
    each_box(|b, top, cx| {
        let (b, [x, y, _], out) = cubic_top(b, top, cx);
        let tangent = move_face_cvs(&b, top, &[((1, 1), [x + out * 1.5, y, 0.5])], cx).unwrap();
        assert!(owes(&tangent.report), "{:?}", tangent.report);
        let to = [x + out * 2.0, y, 0.5];
        let on = move_face_cvs(&tangent.body, top, &[((1, 1), to)], cx).unwrap();
        assert!(owes(&on.report), "{:?}", on.report);
        assert!(crosses(&move_face_cvs(&b, top, &[((1, 1), to)], cx)));
    });
}
