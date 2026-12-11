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
        LocalError::Refused(LocalRefusal::Net(NetRefusal::PastTolerance { bound, tol: t })) => {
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

/// Degrees of 0, no spans and a tolerance not finite or negative are refused, as a net face
/// on its neighbour net face is (the neighbour would not follow).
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
    let (body, fa, _) = two_patches(bump(10.0, 1.0));
    let err = with_cx(|cx| rebuild_face(&body, fa, (3, 3), (1, 1), 1.0, cx).unwrap_err());
    assert!(
        matches!(
            err,
            LocalError::Unsupported(LocalCause::Net(NetUnsupported::Neighbour { .. }))
        ),
        "{err:?}"
    );
}

/// The pin's `a_ruled_sheets_face_net_reports_its_knots_and_degrees` (#26261), on the
/// biquadratic bump: a 3 by 3 net of degree 2 each way on 0, 0, 0, 1, 1, 1, clamped, not
/// periodic, on the box [0, 1] x [0, 1]; untrimmed, polynomial, the net the edits read. A
/// sheet has no material side, so its sense is the natural one and `same_sense` is `None`.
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
    assert_eq!((read.trimmed, read.same_sense), (None, None));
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
