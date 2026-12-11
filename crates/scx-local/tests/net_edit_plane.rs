// Written for solidcorex. Apache-2.0.
//! Control-point editing of a plane face (row PF2987): the face is edited on the Coons
//! spline of its edges, as the pin's `move_face_cvs` makes it a sheet first
//! (`face_spline_sheet`). Each result held to the full check and to a closed-form volume or
//! area and the pin's; each plane face the spline does not take refused by name.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use crate::common::{doc, mm, plain, total_area, with_cx};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_local::{
    LocalCause, LocalError, NetUnsupported, face_net, move_face_cvs, move_face_net, rebuild_face,
};
use scx_make::{EditableUnsupported, Span};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::net_edit::Picks;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The outline `segs` extruded along `frame`'s z from 0 to `h`.
fn extrude(
    segs: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    frame: &Frame,
    h: f64,
) -> scx_make::Made<scx_make::ExtrudeFaces> {
    let region = Region::new(segs, holes, doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        frame,
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

/// The closed polygon through `pts`, as lines.
fn polygon(pts: &[(f64, f64)]) -> Vec<Segment> {
    (0..pts.len())
        .map(|k| {
            let (a, b) = (pts[k], pts[(k + 1) % pts.len()]);
            Segment::line(p(a.0, a.1), p(b.0, b.1))
        })
        .collect()
}

/// The body passes the full check, of class `class`.
fn full(b: &Brep, class: Class) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, class);
}

/// The index of the net point of face `f` at `at` (to 1e-12 in each coordinate).
fn index_at(b: &Brep, f: FaceId, at: [f64; 3]) -> (usize, usize) {
    let net = with_cx(|cx| face_net(b, f, cx).unwrap());
    let pts = net.surface.points();
    for i in 0..pts.nrows() {
        for j in 0..pts.ncols() {
            let q = pts.get(i, j).unwrap();
            if (0..3).all(|k| (q[k] - at[k]).abs() <= 1e-12) {
                return (i, j);
            }
        }
    }
    panic!("no net point at {at:?}");
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

/// The pin's `a_box_corner_raised_takes_its_vertical_edge_along` (solidcore-ops
/// `face_cvs.rs`): the top of a 2 by 3 by 4 box with a corner point raised 1 along the box's
/// vertical edge there. The two top edges at the corner tilt within their walls, the
/// vertical edge runs on to the raised corner, and the top is the bilinear patch of its
/// corners, so the volume is the box's and the corner's rise times a quarter of the top's
/// area: 25.5, the pin's to 1e-6 (its test's bar; the pin's own figure is 25.5 to 1e-14).
/// The bottom face, whose plane faces the other way, takes the same edit downward.
#[test]
fn a_box_corner_raised_takes_its_vertical_edge_along() {
    let m = extrude(
        polygon(&[(0.0, 0.0), (2.0, 0.0), (2.0, 3.0), (0.0, 3.0)]),
        vec![],
        &plain(),
        4.0,
    );
    let b = m.body;
    for (face, at, to) in [
        (m.faces.end, [0.0, 0.0, 4.0], [0.0, 0.0, 5.0]),
        (m.faces.start, [0.0, 0.0, 0.0], [0.0, 0.0, -1.0]),
    ] {
        let c = index_at(&b, face, at);
        let done = with_cx(|cx| move_face_cvs(&b, face, &[(c, to)], cx).unwrap());
        let r = done.body;
        full(&r, Class::Solid);
        assert_eq!(counts(&r), counts(&b));
        assert!(
            done.report.warnings.is_empty(),
            "{:?}",
            done.report.warnings
        );
        assert!(matches!(r.face(face).unwrap().surface(), Surface::Nurbs(_)));
        let v = vol(&r);
        assert!((v - 25.5).abs() < 1e-12 * 25.5, "{v}");
    }
}

/// A triangle's face is a three-sided Coons spline, its fourth side a pole at the loop's
/// first vertex, which the edited face passes as a collapsed edge (one edge more than the
/// pin's record, whose face drops the degenerate side). Each top corner of the prism on the triangle (0, 0), (4, 0), (0, 3), 2
/// high, raised 1 (the pole too: its tied points move together): every point of the spline
/// is the corners' barycentric combination, so the top stays the flat triangle through the
/// moved corners and the volume is the area times the corners' mean height, 6 * 7 / 3 = 14.
#[test]
fn each_corner_of_a_triangle_raised_keeps_it_flat() {
    let m = extrude(
        polygon(&[(0.0, 0.0), (4.0, 0.0), (0.0, 3.0)]),
        vec![],
        &plain(),
        2.0,
    );
    let b = m.body;
    for (x, y) in [(0.0, 0.0), (4.0, 0.0), (0.0, 3.0)] {
        let c = index_at(&b, m.faces.end, [x, y, 2.0]);
        let done = with_cx(|cx| move_face_cvs(&b, m.faces.end, &[(c, [x, y, 3.0])], cx).unwrap());
        full(&done.body, Class::Solid);
        // one more edge: the pole, collapsed
        let [f, e, v] = counts(&b);
        assert_eq!(counts(&done.body), [f, e + 1, v]);
        let v = vol(&done.body);
        assert!((v - 14.0).abs() < 1e-12 * 14.0, "corner ({x}, {y}): {v}");
    }
}

/// A quarter disc of radius 5 (a sheet: two lines and the arc between them) with its pole
/// (the origin, where the loop starts) raised 1: the lines follow, the arc does not move.
/// The arc is kept as the spline's side (its rational parameter is not the arc's), so its
/// edge is a NURBS curve on the same circle. The spline is ruled between the raised pole
/// and the arc, a quarter of the right circular cone of radius 5 and height 1: its area is
/// a quarter of `pi r s`, `s = sqrt(26)` the slant.
#[test]
fn a_quarter_discs_pole_raised_is_a_quarter_cone() {
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(5.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(5.0, 0.0), p(0.0, 5.0), Sense::Forward),
        Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let made = scx_make::sheet(&[region], &plain(), &mut PlainCx::new().cx(&doc())).unwrap();
    let (b, f) = (made.body, made.faces.faces[0]);
    let c = index_at(&b, f, [0.0, 0.0, 0.0]);
    let r = with_cx(|cx| move_face_cvs(&b, f, &[(c, [0.0, 0.0, 1.0])], cx).unwrap()).body;
    full(&r, Class::Sheet);
    let [f, e, v] = counts(&b);
    assert_eq!(counts(&r), [f, e + 1, v]);
    let truth = PI * 5.0 * 26.0_f64.sqrt() / 4.0;
    let a = total_area(&r);
    assert!((a - truth).abs() < 1e-10 * truth, "{a} vs {truth}");
    // the arc's edge: a NURBS curve on the circle of radius 5 in z = 0
    let arc = r
        .edges()
        .find(|e| {
            e.ends()
                .iter()
                .all(|&v| r.vertex(v).unwrap().point().z == 0.0)
        })
        .unwrap();
    let EdgeShape::Curve {
        curve: Curve::Nurbs(n),
        interval,
    } = arc.shape()
    else {
        panic!("the arc as the spline's side: {:?}", arc.shape());
    };
    for k in 0..=8 {
        let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 8.0;
        let q = n.point(t, scx_nurbs::Approach::Above).unwrap();
        assert!(
            (scx_num::fmath::hypot(q[0], q[1]) - 5.0).abs() < 1e-12 && q[2] == 0.0,
            "{q:?}"
        );
    }
}

/// The quarter disc extruded 1 high, its top's pole raised 1: the arc's edge would take
/// the spline's side as its curve, which its other face, the quarter cylinder, cannot
/// take, so the edit is refused naming that face. The pin builds it (23.942851100432012),
/// its kept arc's pcurve made again on the spline: an exact pcurve of a kept conic on the
/// spline's side is a follow-up row.
#[test]
fn a_kept_arc_whose_wall_is_a_cylinder_is_refused_naming_the_wall() {
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(5.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(5.0, 0.0), p(0.0, 5.0), Sense::Forward),
        Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
    ];
    let m = extrude(segs, vec![], &plain(), 1.0);
    let wall = m.faces.walls[0][1];
    let c = index_at(&m.body, m.faces.end, [0.0, 0.0, 1.0]);
    let got = with_cx(|cx| move_face_cvs(&m.body, m.faces.end, &[(c, [0.0, 0.0, 2.0])], cx));
    assert!(
        matches!(
            got,
            Err(LocalError::Unsupported(LocalCause::Net(NetUnsupported::Neighbour { face }))) if face == wall
        ),
        "{got:?}"
    );
}

/// The pin's `a_corner_raised_where_a_round_ends_is_refused_naming_the_round_s_arc`: a 2 by
/// 3 by 4 box with its top front edge rounded (radius 0.5), here extruded along x from its
/// rounded profile. The top's corner at the round raised: the round's end arc on the end
/// wall ends at the moved vertex but bounds the round's cylinder, so it cannot run on: the
/// edit is refused naming that arc. The top's far corner raised builds: the top's edge on
/// the round is a kept line, its pcurve affine on the spline, so the round is untouched;
/// the volume is the profile's area times 2 plus a quarter of the top's 2 by 2.5.
#[test]
fn a_corner_raised_where_a_round_ends_is_refused_naming_the_round_s_arc() {
    let r = 0.5;
    // the profile in (y, z), extruded along x
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(3.0, 0.0)),
        Segment::line(p(3.0, 0.0), p(3.0, 4.0)),
        Segment::line(p(3.0, 4.0), p(r, 4.0)),
        Segment::arc(p(r, 4.0 - r), p(r, 4.0), p(0.0, 4.0 - r), Sense::Forward),
        Segment::line(p(0.0, 4.0 - r), p(0.0, 0.0)),
    ];
    let m = extrude(segs, vec![], &frame, 2.0);
    let b = m.body;
    let top = m.faces.walls[0][2];
    // the round's arc on the end wall x = 0
    let arc = b
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) && e.ends().iter().any(|&v| {
                let q = b.vertex(v).unwrap().point();
                q.x == 0.0 && q.z == 4.0
            })
        })
        .unwrap()
        .id();
    let c = index_at(&b, top, [0.0, r, 4.0]);
    let refused = with_cx(|cx| move_face_cvs(&b, top, &[(c, [0.0, r, 5.0])], cx));
    assert!(
        matches!(
            refused,
            Err(LocalError::Unsupported(LocalCause::Net(NetUnsupported::EdgeLeftBehind { edge }))) if edge == arc
        ),
        "{refused:?}, the arc is {arc:?}"
    );
    let c = index_at(&b, top, [0.0, 3.0, 4.0]);
    let done = with_cx(|cx| move_face_cvs(&b, top, &[(c, [0.0, 3.0, 5.0])], cx).unwrap());
    full(&done.body, Class::Solid);
    assert_eq!(counts(&done.body), counts(&b));
    let truth = 2.0 * (12.0 - r * r + PI * r * r / 4.0) + 2.0 * 2.5 / 4.0;
    let v = vol(&done.body);
    assert!((v - truth).abs() < 1e-12 * truth, "{v} vs {truth}");
}

/// The plane faces the Coons spline does not take, refused by name as the pin refuses
/// them: a disc (one edge), a pentagon (five), a face with a hole.
#[test]
fn plane_faces_the_spline_does_not_take_are_refused_by_name() {
    let disc =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let pentagon = extrude(
        polygon(&[(0.0, 0.0), (4.0, 0.0), (5.0, 3.0), (2.0, 5.0), (-1.0, 3.0)]),
        vec![],
        &plain(),
        1.0,
    );
    let ring =
        vec![Segment::circle_seamed_at(p(5.0, 5.0), 2.0, p(7.0, 5.0), Sense::Forward).unwrap()];
    let holed = extrude(
        polygon(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]),
        vec![ring],
        &plain(),
        3.0,
    );
    for (b, f, why) in [
        (
            &disc.body,
            disc.faces.top,
            EditableUnsupported::Sides { count: 1 },
        ),
        (
            &pentagon.body,
            pentagon.faces.end,
            EditableUnsupported::Sides { count: 5 },
        ),
        (&holed.body, holed.faces.end, EditableUnsupported::Holes),
    ] {
        let want = NetUnsupported::Editable { face: f, why };
        for got in [
            with_cx(|cx| face_net(b, f, cx)).map(|_| ()),
            with_cx(|cx| move_face_cvs(b, f, &[((0, 0), [0.0; 3])], cx)).map(|_| ()),
            with_cx(|cx| {
                move_face_net(
                    b,
                    f,
                    &Picks::Points(vec![(0, 0)]),
                    [0.0, 0.0, 1.0],
                    None,
                    cx,
                )
            })
            .map(|_| ()),
            with_cx(|cx| rebuild_face(b, f, (2, 2), (1, 1), 1e-3, cx)).map(|_| ()),
        ] {
            assert!(
                matches!(&got, Err(LocalError::Unsupported(LocalCause::Net(n))) if *n == want),
                "{got:?} vs {want:?}"
            );
        }
    }
}

/// A box's top refitted (`rebuild_face`) to a bicubic over its own box: the refit is the
/// same plane, within the zone of every corner, so the body keeps its volume.
#[test]
fn a_box_top_rebuilt_is_the_same_box() {
    let m = extrude(
        polygon(&[(0.0, 0.0), (2.0, 0.0), (2.0, 3.0), (0.0, 3.0)]),
        vec![],
        &plain(),
        4.0,
    );
    let done = with_cx(|cx| rebuild_face(&m.body, m.faces.end, (3, 3), (2, 2), 1e-9, cx).unwrap());
    assert!(done.bound <= 1e-9, "{}", done.bound);
    full(&done.done.body, Class::Solid);
    let v = vol(&done.done.body);
    assert!((v - 24.0).abs() < 1e-12 * 24.0, "{v}");
}

/// The box of [`a_box_corner_raised_takes_its_vertical_edge_along`] with its top's corner at
/// the origin raised 1 (the top a net face now, on its spline).
fn box_top_raised() -> (scx_make::Made<scx_make::ExtrudeFaces>, Brep) {
    let m = extrude(
        polygon(&[(0.0, 0.0), (2.0, 0.0), (2.0, 3.0), (0.0, 3.0)]),
        vec![],
        &plain(),
        4.0,
    );
    let top = m.faces.end;
    let c = index_at(&m.body, top, [0.0, 0.0, 4.0]);
    let r = with_cx(|cx| move_face_cvs(&m.body, top, &[(c, [0.0, 0.0, 5.0])], cx).unwrap()).body;
    (m, r)
}

/// A wall edited after the top (PF2987 review F1): the box's top raised at the origin, then
/// the wall x = 0 (or y = 0) raised 1 more at that corner. The wall is a plane, edited on its
/// spline; the top, a net face tied to it along their edge, moves with it and gives the
/// edge its iso in its own parameter; the wall's use takes the axis line affine in it. The
/// top is the bilinear patch of corner heights 6, 4, 4, 4: the volume is 2 * 3 * 18 / 4 =
/// 27, the pin's (27 to 1e-15). Each was a defect (the top's pcurve on the old interval).
#[test]
fn a_wall_edited_after_the_top_takes_the_top_along_their_edge() {
    let (m, r) = box_top_raised();
    for wall in [m.faces.walls[0][3], m.faces.walls[0][0]] {
        let c = index_at(&r, wall, [0.0, 0.0, 5.0]);
        let done = with_cx(|cx| move_face_cvs(&r, wall, &[(c, [0.0, 0.0, 6.0])], cx).unwrap());
        full(&done.body, Class::Solid);
        assert_eq!(counts(&done.body), counts(&r));
        let v = vol(&done.body);
        assert!((v - 27.0).abs() < 1e-12 * 27.0, "{v}");
    }
}

/// The top edited again (PF2987 review F2): after its corner at the origin is raised, its
/// corner at (2, 3) or (2, 0) raised 1 too, and the wall x = 2 raised at (2, 0). The first
/// edit's kept edges took pcurves affine in their own parameter; the second takes the iso
/// afresh there. Each top is bilinear with corner heights summing to 18: volume 27, the
/// pin's (27 to 1e-15). Each was refused `Trimmed`.
#[test]
fn a_top_edited_twice_takes_its_kept_edges_afresh() {
    let (m, r) = box_top_raised();
    let top = m.faces.end;
    for (face, at) in [
        (top, [2.0, 3.0, 4.0]),
        (top, [2.0, 0.0, 4.0]),
        (m.faces.walls[0][1], [2.0, 0.0, 4.0]),
    ] {
        let c = index_at(&r, face, at);
        let to = [at[0], at[1], 5.0];
        let done = with_cx(|cx| move_face_cvs(&r, face, &[(c, to)], cx).unwrap());
        full(&done.body, Class::Solid);
        assert_eq!(counts(&done.body), counts(&r));
        let v = vol(&done.body);
        assert!((v - 27.0).abs() < 1e-12 * 27.0, "{at:?}: {v}");
    }
}

/// A wall of a triangle prism edited after its top (PF2987 review F1): the prism on (0, 0),
/// (4, 0), (0, 3), 2 high, its top raised 1 at (4, 0); then its wall x = 0 raised 0.5 at
/// either top corner. The top stays the flat triangle through its corners, so the volume is
/// the area times their mean height: 6 * 7.5 / 3 = 15. The pin refuses both
/// (`EdgeLeftBehind`: its top drops the pole's side); here the top's pole is a collapsed edge
/// and the edit builds.
#[test]
fn a_triangle_prisms_wall_edited_after_its_top() {
    let m = extrude(
        polygon(&[(0.0, 0.0), (4.0, 0.0), (0.0, 3.0)]),
        vec![],
        &plain(),
        2.0,
    );
    let top = m.faces.end;
    let c = index_at(&m.body, top, [4.0, 0.0, 2.0]);
    let r = with_cx(|cx| move_face_cvs(&m.body, top, &[(c, [4.0, 0.0, 3.0])], cx).unwrap()).body;
    let wall = m.faces.walls[0][2];
    for (y, z) in [(0.0, 2.0), (3.0, 2.0)] {
        let c = index_at(&r, wall, [0.0, y, z]);
        let to = [0.0, y, z + 0.5];
        let done = with_cx(|cx| move_face_cvs(&r, wall, &[(c, to)], cx).unwrap());
        full(&done.body, Class::Solid);
        assert_eq!(counts(&done.body), counts(&r));
        let v = vol(&done.body);
        assert!((v - 15.0).abs() < 1e-12 * 15.0, "({y}, {z}): {v}");
    }
}

/// A shallow dart (0, 0), (4, 0), (t, t), (0, 4) prism, 1 high (PF2987 review F3): for
/// 1.6 < t < 2 its top's spline folds at the reflex corner (Jacobian `8 t - 16`), which the
/// pin's sampled grid misses: the pin builds each corner's edit, a folded top (raising the
/// reflex corner at t = 1.7 gives its body a volume of -7.73). Refused `Folds` from the
/// net's corner, exact. At t = 2.2 (convex) each corner raised 1 builds: the bilinear top's
/// volume is the area `4 t` plus a twelfth of the Jacobians at the raised corner and its two
/// neighbours (16 at the origin, `4 t` at (4, 0) and (0, 4), `8 t - 16` at (t, t)), the
/// pin's to 1e-9.
#[test]
fn a_shallow_darts_folded_spline_is_refused_and_a_convex_one_builds() {
    for t in [1.7, 1.8, 1.95] {
        let m = extrude(
            polygon(&[(0.0, 0.0), (4.0, 0.0), (t, t), (0.0, 4.0)]),
            vec![],
            &plain(),
            1.0,
        );
        let f = m.faces.end;
        let want = NetUnsupported::Editable {
            face: f,
            why: EditableUnsupported::Folds,
        };
        let got = with_cx(|cx| face_net(&m.body, f, cx)).map(|_| ());
        assert!(
            matches!(&got, Err(LocalError::Unsupported(LocalCause::Net(n))) if *n == want),
            "t = {t}: {got:?}"
        );
    }
    let t = 2.2;
    let m = extrude(
        polygon(&[(0.0, 0.0), (4.0, 0.0), (t, t), (0.0, 4.0)]),
        vec![],
        &plain(),
        1.0,
    );
    let (j0, j1, j2) = (16.0, 4.0 * t, 8.0 * t - 16.0);
    for (at, raise) in [
        ([0.0, 0.0], j0 + 2.0 * j1),
        ([4.0, 0.0], j0 + j1 + j2),
        ([t, t], j2 + 2.0 * j1),
    ] {
        let c = index_at(&m.body, m.faces.end, [at[0], at[1], 1.0]);
        let to = [at[0], at[1], 2.0];
        let done = with_cx(|cx| move_face_cvs(&m.body, m.faces.end, &[(c, to)], cx).unwrap());
        full(&done.body, Class::Solid);
        let truth = 4.0 * t + raise / 12.0;
        let v = vol(&done.body);
        assert!((v - truth).abs() < 1e-12 * truth, "{at:?}: {v} vs {truth}");
    }
}

/// An analytic face edited beside a net face (the PF2987 review's check of PF2961's exact
/// form for F1's gap): a half cylinder of radius 5, 2 high, its wall two quarter cylinders.
/// The first quarter's top corner at (5, 0) pulled out to (5.5, 0) (in its plane wall and
/// its top: the quarter a net face now); then the second quarter's top corner on their
/// shared edge pulled out to (0, 5.5). The first, tied along that edge, moves with it and
/// gives the edge its iso; the second's form takes the axis line affine in it. Volumes the
/// pin's (78.54 + 1.25 = 79.79, then 82.33), to its 1e-9.
#[test]
fn an_analytic_face_edited_beside_a_net_face_takes_its_edge() {
    let segs = vec![
        Segment::arc(p(0.0, 0.0), p(5.0, 0.0), p(0.0, 5.0), Sense::Forward),
        Segment::arc(p(0.0, 0.0), p(0.0, 5.0), p(-5.0, 0.0), Sense::Forward),
        Segment::line(p(-5.0, 0.0), p(5.0, 0.0)),
    ];
    let m = extrude(segs, vec![], &plain(), 2.0);
    let [a, b] = [m.faces.walls[0][0], m.faces.walls[0][1]];
    let c = index_at(&m.body, a, [5.0, 0.0, 2.0]);
    let r = with_cx(|cx| move_face_cvs(&m.body, a, &[(c, [5.5, 0.0, 2.0])], cx).unwrap()).body;
    full(&r, Class::Solid);
    let v = vol(&r);
    assert!((v - 79.789_816_339_744_82).abs() < 1e-9 * v, "{v}");
    let c = index_at(&r, b, [0.0, 5.0, 2.0]);
    let done = with_cx(|cx| move_face_cvs(&r, b, &[(c, [0.0, 5.5, 2.0])], cx).unwrap());
    full(&done.body, Class::Solid);
    assert_eq!(counts(&done.body), counts(&r));
    let v = vol(&done.body);
    assert!((v - 82.325_583_312_511_91).abs() < 1e-9 * v, "{v}");
}
