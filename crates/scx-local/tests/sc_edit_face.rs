// Written for solidcorex. Apache-2.0.
//! Edit Face (row PF6090; SolidCraft `cmd::edit_face` tests, #33993 and #35146): a face's
//! control points moved and kept as an offset field ([`field_of_moves`]), added to the face
//! again on every evaluation ([`field_face`]). Each SolidCraft test's geometry restated on a
//! plain body: the edited net is the old one plus the moves exactly, the field follows its face
//! through an upstream change, a cylinder widened at its top is a frustum with its cap
//! following, a box's top raised takes its walls along, a lifted rim and held or stray points
//! are refused by name. The pin's ops tests (`face_cvs.rs`, Edit Face) are the cylinder's.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use crate::common::{doc, mm, plain, with_cx};
use scx_brep::op::{Cx, Mm, NoTrace, PlainCx, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, EdgeShape, FaceId, UseGeom};
use scx_check::{Class, Scope};
use scx_local::{
    LocalCause, LocalError, LocalRefusal, NetRefusal, NetUnsupported, face_net, field_face,
    field_of_moves, move_face_cvs,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::net_edit::NetEditError;
use scx_nurbs_surface::offset_field::{FieldError, Lock, Locks, OffsetField};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;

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

/// The body passes the full check, of class `class`.
fn full(b: &Brep, class: Class) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, class);
}

/// SolidCraft's panel: the control-point cubic through (0, 0), (10, 10), (20, -10), (30, 0)
/// (u, one cubic span) at `z = 0`, `10` and `top` (v, one quadratic span): a net with a point
/// inside it each way, as one sheet.
fn panel_surface(top: f64) -> NurbsSurface<3> {
    let cubic = [[0.0, 0.0], [10.0, 10.0], [20.0, -10.0], [30.0, 0.0]];
    let pts: Vec<[f64; 3]> = cubic
        .iter()
        .flat_map(|&[x, y]| [0.0, 10.0, top].map(|z| [x, y, z]))
        .collect();
    NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(4, 3, pts).unwrap(),
        None,
    )
    .unwrap()
}

fn sheet(s: NurbsSurface<3>) -> Brep {
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn only_face(b: &Brep) -> FaceId {
    let mut faces = b.faces();
    let f = faces.next().unwrap().id();
    assert!(faces.next().is_none(), "one face");
    f
}

fn nurbs_of(b: &Brep, f: FaceId) -> NurbsSurface<3> {
    match b.face(f).unwrap().surface() {
        Surface::Nurbs(n) => (**n).clone(),
        other => panic!("not on a NURBS surface: {other:?}"),
    }
}

fn sum(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn near(a: [f64; 3], b: [f64; 3], tol: f64) -> bool {
    a.iter().zip(b).all(|(x, y)| (x - y).abs() <= tol)
}

/// `body`'s face `f` displaced by the field of `moves` made on it, `locks` held.
fn edited(body: &Brep, f: FaceId, moves: &[((usize, usize), [f64; 3])], locks: Locks) -> Brep {
    let field = with_cx(|cx| field_of_moves(body, f, moves, locks, cx).unwrap());
    with_cx(|cx| field_face(body, f, &field, cx).unwrap()).body
}

/// SolidCraft `an_inner_point_moves_by_exactly_its_move_and_the_sides_stay`: point (1, 1)
/// moved by (0, 4, 3), |(0, 4, 3)| = 5. The edited net is the old one with that point
/// displaced and every other point (each side's row with it) where it was: one face, the
/// same edges at the same places.
#[test]
fn an_inner_point_moves_by_exactly_its_move_and_the_sides_stay() {
    let b = sheet(panel_surface(20.0));
    let f = only_face(&b);
    let before = nurbs_of(&b, f);
    let by = [0.0, 4.0, 3.0];
    let field = with_cx(|cx| field_of_moves(&b, f, &[((1, 1), by)], Locks::default(), cx).unwrap());
    let largest = field
        .vectors()
        .points()
        .iter()
        .map(|v| v.iter().map(|c| c * c).sum::<f64>().sqrt())
        .fold(0.0, f64::max);
    assert!((largest - 5.0).abs() <= 1e-12, "{largest}");
    assert_eq!(field.degrees(), [3, 2], "the face's own degrees");
    let r = with_cx(|cx| field_face(&b, f, &field, cx).unwrap()).body;
    full(&r, Class::Sheet);
    assert_eq!(r.faces().count(), 1);
    assert_eq!(r.edges().count(), b.edges().count());
    let after = nurbs_of(&r, f);
    assert_eq!(after.knots(ParamAxis::U), before.knots(ParamAxis::U));
    assert_eq!(after.knots(ParamAxis::V), before.knots(ParamAxis::V));
    for i in 0..4 {
        for j in 0..3 {
            let p = *before.points().get(i, j).unwrap();
            let want = if (i, j) == (1, 1) { sum(p, by) } else { p };
            assert_eq!(*after.points().get(i, j).unwrap(), want, "point ({i}, {j})");
        }
    }
    // no edge moved: every vertex where it was
    for (v, w) in b.vertices().zip(r.vertices()) {
        assert_eq!(v.point(), w.point());
    }
}

/// SolidCraft `the_edit_follows_its_face_through_an_upstream_change`: the field made on the
/// panel, added to the panel built again with its top section at 35, is that panel's net with
/// the same point displaced the same way, as the panel built that way from the start and
/// edited there.
#[test]
fn the_edit_follows_its_face_through_an_upstream_change() {
    let by = [0.0, -6.0, 0.0];
    let first = sheet(panel_surface(20.0));
    let f = only_face(&first);
    let field =
        with_cx(|cx| field_of_moves(&first, f, &[((1, 1), by)], Locks::default(), cx).unwrap());
    let later = sheet(panel_surface(35.0));
    let g = only_face(&later);
    let r = with_cx(|cx| field_face(&later, g, &field, cx).unwrap()).body;
    full(&r, Class::Sheet);
    let base = nurbs_of(&later, g);
    let now = nurbs_of(&r, g);
    for i in 0..4 {
        for j in 0..3 {
            let p = *base.points().get(i, j).unwrap();
            let want = if (i, j) == (1, 1) { sum(p, by) } else { p };
            assert!(
                near(*now.points().get(i, j).unwrap(), want, 1e-12),
                "point ({i}, {j})"
            );
        }
    }
    // the same as the panel built at 35 and edited there
    assert_eq!(
        now.points(),
        nurbs_of(&edited(&later, g, &[((1, 1), by)], Locks::default()), g).points()
    );
}

/// The pin's kernel `a_field_follows_the_surface_after_its_net_changes_upstream`, on a body:
/// the panel's face built again on another net (knots inserted along u, v raised to cubic,
/// the same shape) takes the field of an inner move on its own box, `S + D` at every point;
/// no side moved, so its edges stay.
#[test]
fn a_field_on_a_face_whose_net_changed_upstream_is_added_on_its_box() {
    let s = panel_surface(20.0);
    let b = sheet(s.clone());
    let f = only_face(&b);
    let by = [1.0, 2.0, -3.0];
    let field = with_cx(|cx| field_of_moves(&b, f, &[((1, 1), by)], Locks::default(), cx).unwrap());
    let refined = s
        .insert_knot(ParamAxis::U, 0.4, 1)
        .unwrap()
        .elevate(ParamAxis::V, 1)
        .unwrap();
    let other = sheet(refined.clone());
    let g = only_face(&other);
    let r = with_cx(|cx| field_face(&other, g, &field, cx).unwrap()).body;
    full(&r, Class::Sheet);
    let now = nurbs_of(&r, g);
    let moved = s
        .with_points({
            let mut n = s.points().clone();
            n.row_mut(1).unwrap()[1] = sum(n.row(1).unwrap()[1], by);
            n
        })
        .unwrap();
    let at = |x: &NurbsSurface<3>, u: f64, v: f64| x.point([u, v], [Approach::Above; 2]).unwrap();
    for a in 0..=10_u32 {
        for c in 0..=10_u32 {
            let (u, v) = (f64::from(a) / 10.0, f64::from(c) / 10.0);
            assert!(near(at(&now, u, v), at(&moved, u, v), 1e-9), "({u}, {v})");
        }
    }
    for (v, w) in other.vertices().zip(r.vertices()) {
        assert_eq!(v.point(), w.point());
    }
}

/// The panel's upper neighbour: it stands on the panel's top side, `z` 20 to 40, and leans out.
fn upper_surface() -> NurbsSurface<3> {
    let cubic = [[0.0, 0.0], [10.0, 10.0], [20.0, -10.0], [30.0, 0.0]];
    let pts: Vec<[f64; 3]> = cubic
        .iter()
        .flat_map(|&[x, y]| [[x, y, 20.0], [x, y + 1.0, 30.0], [x, y + 4.0, 40.0]])
        .collect();
    panel_surface(20.0)
        .with_points(Net::new(4, 3, pts).unwrap())
        .unwrap()
}

/// The panel on a finer net: a knot more along u, one degree higher along v (5 by 4 points, not 4
/// by 3), the same surface.
fn finer(s: &NurbsSurface<3>) -> NurbsSurface<3> {
    s.insert_knot(ParamAxis::U, 0.4, 1)
        .unwrap()
        .elevate(ParamAxis::V, 1)
        .unwrap()
}

/// Turned about a slanted axis and carried far from the origin.
fn far_off() -> Affine {
    let turn =
        Affine::rotation(Point3::new(3.0, 4.0, 5.0), Vec3::new(1.0, -2.0, 0.5), 0.7).unwrap();
    Affine::translation(Vec3::new(20_000.0, -7_000.0, 31_000.0)) * turn
}

fn carried(b: &Brep, by: &Affine) -> Brep {
    let mut draft = b.edit();
    draft.transform(by, &doc()).unwrap();
    draft.finish(&doc()).unwrap().0
}

/// The face of `b` whose surface starts at `p`.
fn face_from(b: &Brep, p: [f64; 3]) -> FaceId {
    b.faces()
        .map(scx_brep::Face::id)
        .find(|&f| near(nurbs_of(b, f).points().row(0).unwrap()[0], p, 1e-6))
        .unwrap()
}

/// `r`'s face `f` is `want` at every place of its box, its sides with it, and so are its edges: each
/// edge's points are the face's own side and its vertices `want`'s corners. Full clean.
fn is_everywhere(r: &Brep, f: FaceId, want: &NurbsSurface<3>, tol: f64, what: &str) {
    full(r, Class::Sheet);
    let now = nurbs_of(r, f);
    let at = |x: &NurbsSurface<3>, u: f64, v: f64| x.point([u, v], [Approach::Above; 2]).unwrap();
    let ticks = || (0..=40_u32).map(|k| f64::from(k) / 40.0);
    for u in ticks() {
        for v in ticks() {
            let (p, q) = (at(&now, u, v), at(want, u, v));
            assert!(near(p, q, tol), "{what} ({u}, {v}): {p:?} {q:?}");
        }
    }
    for u in r.face(f).unwrap().uses() {
        let e = r.edge(u.record().edge).unwrap();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("{what}: an edge with no curve");
        };
        let UseGeom::Pcurve { curve: along, .. } = u.geom() else {
            panic!("{what}: a use with no curve");
        };
        for k in ticks() {
            let t = interval.min() + k * (interval.max() - interval.min());
            let on = curve.point(t).to_array();
            let uv = along.point(t);
            assert!(near(on, at(want, uv.x, uv.y), tol), "{what}: edge at {t}");
        }
        let [a, b] = e.ends().map(|v| r.vertex(v).unwrap().point().to_array());
        let ends = [interval.min(), interval.max()].map(|t| curve.point(t).to_array());
        assert!(
            near(a, ends[0], tol) && near(b, ends[1], tol),
            "{what}: ends"
        );
    }
}

/// A side moved by an edit made on another net (#4815): the field is the displacement saved for
/// each place, so the face is `S + D`, its sides with it, where no other face has to follow. The
/// panel alone, and the same panel with another standing on its top side; as they stand, and
/// turned and far off. The fields: an inner point of the free side `u = 0`; that side's lower
/// corner with its neighbours on both free sides. The panel above stays as it was.
#[test]
fn a_free_side_moves_by_what_was_saved_for_each_place_on_another_net() {
    let (low, high) = (panel_surface(20.0), upper_surface());
    let pair = with_cx(|cx| {
        scx_stitch::stitch(
            &[&sheet(low.clone()), &sheet(high)],
            scx_stitch::Want::Sheets,
            cx,
        )
        .unwrap()
    });
    let pair = pair.done.body;
    assert_eq!((pair.faces().count(), pair.edges().count()), (2, 7));
    let by = Vec3::new(1.0, 2.0, -3.0);
    for (place, tol) in [(Affine::IDENTITY, 1e-9), (far_off(), 1e-7)] {
        let saved = carried(&sheet(finer(&low)), &place);
        let on = only_face(&saved);
        let by = place.apply_vec(by).to_array();
        for picks in [&[(0, 1)][..], &[(0, 0), (0, 1), (1, 0)]] {
            let moves: Vec<_> = picks.iter().map(|&p| (p, by)).collect();
            let field =
                with_cx(|cx| field_of_moves(&saved, on, &moves, Locks::default(), cx).unwrap());
            let want = nurbs_of(&edited(&saved, on, &moves, Locks::default()), on);
            for body in [&sheet(low.clone()), &pair] {
                let body = carried(body, &place);
                let f = face_from(&body, place.apply(Point3::ORIGIN).to_array());
                let what = format!("{} faces, {picks:?}", body.faces().count());
                let r = with_cx(|cx| field_face(&body, f, &field, cx).unwrap()).body;
                is_everywhere(&r, f, &want, tol, &what);
                for g in body.faces().map(scx_brep::Face::id).filter(|&g| g != f) {
                    assert_eq!(nurbs_of(&r, g), nurbs_of(&body, g), "{what}");
                }
            }
        }
    }
}

/// On another net a side that another face shares may not move, its ends included: a point inside
/// the shared side, and the free side's point on the shared corner, are refused as before. The same
/// moves made on the face's own net are taken, the face above following.
#[test]
fn a_shared_side_keeps_the_refusal_on_another_net_to_its_ends() {
    let low = panel_surface(20.0);
    let pair = with_cx(|cx| {
        scx_stitch::stitch(
            &[&sheet(low.clone()), &sheet(upper_surface())],
            scx_stitch::Want::Sheets,
            cx,
        )
        .unwrap()
    });
    let pair = pair.done.body;
    let f = face_from(&pair, [0.0; 3]);
    let saved = sheet(finer(&low));
    let on = only_face(&saved);
    let by = [0.5, 1.0, 0.5];
    for (other, own) in [((2, 3), (1, 2)), ((0, 3), (0, 2))] {
        let field =
            with_cx(|cx| field_of_moves(&saved, on, &[(other, by)], Locks::default(), cx).unwrap());
        let refused = with_cx(|cx| field_face(&pair, f, &field, cx).unwrap_err());
        assert!(
            matches!(refused, LocalError::Unsupported(LocalCause::Net(NetUnsupported::NetChanged(h))) if h == f),
            "{other:?}: {refused:?}"
        );
        full(
            &edited(&pair, f, &[(own, by)], Locks::default()),
            Class::Sheet,
        );
    }
}

/// A bumped plate over (0, 0) to (10, 10) on the range `r`, and beside its side y = 10 a flat wall or a quarter round.
fn plate_beside(round: bool, r: [[f64; 2]; 2]) -> (Brep, FaceId, FaceId, NurbsSurface<3>) {
    use scx_curve::{Circle, Curve, Curve2, Line, Line2};
    use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace, SplinePcurve};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use std::sync::Arc;
    let kv = |[a, b]: [f64; 2]| KnotVector::new(3, vec![a, a, a, a, b, b, b, b]).unwrap();
    let pts: Vec<[f64; 3]> = (0..4)
        .flat_map(|i| {
            (0..4).map(move |j| {
                let z = if (1..3).contains(&i) && (1..3).contains(&j) {
                    1.0
                } else {
                    0.0
                };
                [f64::from(i) * 10.0 / 3.0, f64::from(j) * 10.0 / 3.0, z]
            })
        })
        .collect();
    let plate = NurbsSurface::new(kv(r[0]), kv(r[1]), Net::new(4, 4, pts).unwrap(), None).unwrap();
    let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let (far, down) = if round { (13.0, -3.0) } else { (10.0, -5.0) };
    let points = vec![
        p(0., 0., 0.),
        p(10., 0., 0.),
        p(10., 10., 0.),
        p(0., 10., 0.),
        p(10., far, down),
        p(0., far, down),
    ];
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let quarter = Extent1d::new(0.0, PI / 2.0).unwrap();
    let line = |a: usize, b: usize| SplineEdge {
        curve: Curve::Line(Line::through(points[a], points[b]).unwrap()),
        interval: unit,
        ends: [a, b],
        accuracy: None,
    };
    let fr = |x: f64| {
        Frame::new(
            p(x, 10.0, -3.0),
            Vec3::new(-1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap()
    };
    let side = |x: f64, a: usize, b: usize| {
        if round {
            SplineEdge {
                curve: Curve::Circle(Circle::new(fr(x), mm(3.0), Sense::Forward).unwrap()),
                interval: quarter,
                ends: [a, b],
                accuracy: None,
            }
        } else {
            line(a, b)
        }
    };
    let edges = vec![
        line(0, 1),
        line(1, 2),
        line(2, 3),
        line(3, 0),
        side(10.0, 2, 4),
        line(4, 5),
        side(0.0, 3, 5),
    ];
    let pc = |e: usize, s: Sense, a: [f64; 2], b: [f64; 2], t: Extent1d| {
        let (a, b) = (Point2::new(a[0], a[1]), Point2::new(b[0], b[1]));
        SplinePcurve {
            edge: e,
            sense: s,
            pcurve: Curve2::Line(Line2::new(a, (b - a) * (1.0 / t.length())).unwrap()),
            interval: t,
        }
    };
    let (fw, rv) = (Sense::Forward, Sense::Reversed);
    let [[u0, u1], [v0, v1]] = r;
    let top = SplineFace {
        surface: Surface::Nurbs(Arc::new(plate.clone())),
        front: fw,
        loops: vec![vec![(0, fw), (1, fw), (2, fw), (3, fw)]],
        pcurves: vec![
            pc(0, fw, [u0, v0], [u1, v0], unit),
            pc(1, fw, [u1, v0], [u1, v1], unit),
            pc(2, fw, [u1, v1], [u0, v1], unit),
            pc(3, fw, [u0, v1], [u0, v0], unit),
        ],
    };
    let (surface, at, t): (Surface, [[f64; 2]; 4], _) = if round {
        (
            Surface::Cylinder(scx_surface::Cylinder::new(fr(0.0), mm(3.0), fw).unwrap()),
            [[0., 0.], [0., -10.], [PI / 2., -10.], [PI / 2., 0.]],
            quarter,
        )
    } else {
        (
            Surface::Plane(scx_surface::Plane::new(
                Frame::new(p(0., 10., 0.), Vec3::new(0., 1., 0.), Vec3::new(1., 0., 0.)).unwrap(),
            )),
            [[0., 0.], [10., 0.], [10., 5.], [0., 5.]],
            unit,
        )
    };
    let beside = SplineFace {
        surface,
        front: fw,
        loops: vec![vec![(2, rv), (4, fw), (5, fw), (6, rv)]],
        pcurves: vec![
            pc(2, rv, at[1], at[0], unit),
            pc(4, fw, at[1], at[2], t),
            pc(5, fw, at[2], at[3], unit),
            pc(6, rv, at[0], at[3], t),
        ],
    };
    let body = SplineBody {
        points,
        edges,
        collapsed: Vec::new(),
        faces: vec![top, beside],
        kind: BodyKind::Sheet,
    };
    let made = scx_make::spline_body(&body, &PlainCx::new().cx(&doc())).unwrap();
    let f = made.faces.faces.clone();
    (made.body, f[0], f[1], plate)
}

/// The free side of a plate beside a flat wall and beside a quarter round, each on its analytic surface (#4815): the
/// plate on ranges of its own, the field on other nets than the plate's. Inside a free side, at the corner of two free
/// sides, and right beside the corner of the shared side: the plate is `S + D` and the face beside keeps its
/// surface. At that corner and inside the shared side the field is refused.
#[test]
fn a_free_side_moves_beside_a_flat_and_a_round_face() {
    let ranges = [
        [[0.0, 1.0]; 2],
        [[0.0, 10.0], [0.0, 3.0]],
        [[2.0, 2.5], [-7.0, 40.0]],
    ];
    let clamped = |p: usize, inner: &[f64]| {
        let k = [vec![0.0; p + 1], inner.to_vec(), vec![1.0; p + 1]].concat();
        KnotVector::new(p, k).unwrap()
    };
    let nets = [
        (clamped(3, &[0.2, 0.6]), clamped(3, &[0.5])),
        (clamped(2, &[0.3, 0.7]), clamped(2, &[0.45])),
    ];
    let by = [0.3, -0.5, 0.8];
    for (round, r) in [false, true]
        .into_iter()
        .flat_map(|round| ranges.map(|r| (round, r)))
    {
        let (body, f, g, plate) = plate_beside(round, r);
        full(&body, Class::Sheet);
        for (ku, kv) in &nets {
            let count = [ku, kv].map(|k| k.knots().len() - k.degree() - 1);
            let last = count[1] - 1;
            for (at, free) in [
                ((0, 1), true),
                ((1, 0), true),
                ((0, 0), true),
                ((0, last - 1), true),
                ((0, last), false),
                ((1, last), false),
            ] {
                let what = format!("round {round}, {r:?}, {count:?}, {at:?}");
                let mut moves = vec![[0.0; 3]; count[0] * count[1]];
                moves[at.0 * count[1] + at.1] = by;
                let knots = [ku.knots().to_vec(), kv.knots().to_vec()];
                let degrees = [ku.degree(), kv.degree()];
                let field = OffsetField::new(degrees, knots, count, &moves).unwrap();
                let made = with_cx(|cx| field_face(&body, f, &field, cx));
                if !free {
                    let refused = made.unwrap_err();
                    assert!(
                        matches!(refused, LocalError::Unsupported(LocalCause::Net(NetUnsupported::NetChanged(h))) if h == f),
                        "{what}: {refused:?}"
                    );
                    continue;
                }
                let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}")).body;
                full(&made, Class::Sheet);
                let beside = |b: &Brep| b.face(g).unwrap().surface().clone();
                assert_eq!(beside(&made), beside(&body), "{what}");
                // `D` by itself, read at the same fractions of its own box
                let net = Net::new(count[0], count[1], moves).unwrap();
                let moved = NurbsSurface::new(ku.clone(), kv.clone(), net, None).unwrap();
                let now = nurbs_of(&made, f);
                for (a, b) in (0..=20_u32).flat_map(|a| (0..=20_u32).map(move |b| (a, b))) {
                    let (a, b) = (f64::from(a) / 20.0, f64::from(b) / 20.0);
                    let uv = [
                        r[0][0] + a * (r[0][1] - r[0][0]),
                        r[1][0] + b * (r[1][1] - r[1][0]),
                    ];
                    let at = |s: &NurbsSurface<3>, uv| s.point(uv, [Approach::Above; 2]).unwrap();
                    let want = sum(at(&plate, uv), at(&moved, [a, b]));
                    assert!(near(at(&now, uv), want, 1e-9), "{what} ({a}, {b})");
                }
            }
        }
    }
}

/// A field is read in fractions of the face's range (#4815). The panel on a range of its own, `u`
/// from 2 to 7 and `v` from -1 to 3, with the field of the panel on `[0, 1]`: a field that holds no
/// range moves the free side by what was saved at the same fraction; one that holds its range is
/// refused where it moves the side, and named where it moves the inside alone. On the range it was
/// made on neither is said, whether or not that is `[0, 1]`.
#[test]
fn a_field_stretches_with_a_face_whose_range_changed_and_says_so_where_it_can() {
    let low = panel_surface(20.0);
    let on = |s: &NurbsSurface<3>, u: [f64; 2], v: [f64; 2]| {
        let knots = |a: ParamAxis, [lo, hi]: [f64; 2]| {
            let k = s.knot_vector(a);
            let to = k.knots().iter().map(|t| lo + t * (hi - lo)).collect();
            KnotVector::new(k.degree(), to).unwrap()
        };
        let (ku, kv) = (knots(ParamAxis::U, u), knots(ParamAxis::V, v));
        NurbsSurface::new(ku, kv, s.points().clone(), None).unwrap()
    };
    let (u, v) = ([2.0, 7.0], [-1.0, 3.0]);
    let (unit, wide) = (sheet(low.clone()), sheet(on(&low, u, v)));
    let by = [1.0, 2.0, -3.0];
    let bare = |f: &OffsetField| {
        let k = [ParamAxis::U, ParamAxis::V].map(|a| f.knots(a).to_vec());
        let net = f.vectors();
        let count = [net.nrows(), net.ncols()];
        OffsetField::new(f.degrees(), k, count, net.points()).unwrap()
    };
    let face = only_face(&wide);
    for at in [(0, 1), (1, 1)] {
        for s in [finer(&low), low.clone()] {
            let saved = sheet(s.clone());
            let g = only_face(&saved);
            let field =
                with_cx(|cx| field_of_moves(&saved, g, &[(at, by)], Locks::default(), cx).unwrap());
            assert_eq!(field.range(), Some([[0.0, 1.0]; 2]));
            let want = nurbs_of(&edited(&saved, g, &[(at, by)], Locks::default()), g);
            let is_want = |r: &Brep, f: FaceId, [u0, u1]: [f64; 2], [v0, v1]: [f64; 2]| {
                full(r, Class::Sheet);
                let now = nurbs_of(r, f);
                for (a, b) in (0..=10_u32).flat_map(|a| (0..=10_u32).map(move |b| (a, b))) {
                    let (a, b) = (f64::from(a) / 10.0, f64::from(b) / 10.0);
                    let uv = [u0 + a * (u1 - u0), v0 + b * (v1 - v0)];
                    let p = now.point(uv, [Approach::Above; 2]).unwrap();
                    let q = want.point([a, b], [Approach::Above; 2]).unwrap();
                    assert!(near(p, q, 1e-9), "{at:?} ({a}, {b}): {p:?} {q:?}");
                }
            };
            let said = |r: &[Warning]| {
                let kind = WarningKind::EditStretched;
                r.iter().filter(|w| w.kind == kind).count()
            };
            // The range it was made on: taken, and nothing said.
            let same = with_cx(|cx| field_face(&unit, only_face(&unit), &field, cx).unwrap());
            is_want(&same.body, only_face(&unit), [0.0, 1.0], [0.0, 1.0]);
            assert_eq!(said(&same.report.warnings), 0);
            let named = bare(&field).with_range([u, v]).unwrap();
            let same = with_cx(|cx| field_face(&wide, face, &named, cx).unwrap());
            is_want(&same.body, face, u, v);
            assert_eq!(said(&same.report.warnings), 0);
            // Another range, and the field holds none: in fractions, and nothing can be said.
            let none = with_cx(|cx| field_face(&wide, face, &bare(&field), cx).unwrap());
            is_want(&none.body, face, u, v);
            assert_eq!(said(&none.report.warnings), 0);
            // Another range, and the field holds its own.
            let held = with_cx(|cx| field_face(&wide, face, &field, cx));
            if at == (0, 1) {
                assert!(
                    matches!(
                        held.unwrap_err(),
                        LocalError::Refused(LocalRefusal::Net(NetRefusal::RangeChanged { face: f, made_on }))
                            if f == face && made_on == [[0.0, 1.0]; 2]
                    ),
                    "{at:?}"
                );
            } else {
                let held = held.unwrap();
                is_want(&held.body, face, u, v);
                assert_eq!(said(&held.report.warnings), 1);
            }
        }
    }
    let field = bare(&OffsetField::from_moves(&low, &[((1, 1), by)], Locks::default()).unwrap());
    for bad in [[[1.0, 1.0], v], [u, [3.0, -1.0]], [[0.0, f64::NAN], v]] {
        assert_eq!(field.clone().with_range(bad), Err(FieldError::Shape));
    }
}

/// The net of both is counted and paid for before it is built: over the cap it is refused by its
/// size, and a budget smaller than it ends the edit. A strip of 2 by 1,025 points and a field of
/// 1,025 by 2 make 1,025 by 1,025, more than 2^20; one of 1,000 by 2 makes 1,025,000, which the
/// cap takes.
#[test]
fn the_net_of_both_is_paid_for_before_it_is_built() {
    let ticks = |n: u32| (0..n).map(move |k| f64::from(k) / f64::from(n - 1));
    let knots = |n: u32| {
        let k = [vec![0.0], ticks(n).collect(), vec![1.0]].concat();
        KnotVector::new(1, k).unwrap()
    };
    let strip = |n: u32| {
        let pts: Vec<[f64; 3]> = [0.0, 10.0]
            .into_iter()
            .flat_map(|x| ticks(n).map(move |y| [x, 1000.0 * y, 0.0]))
            .collect();
        let net = Net::new(2, n as usize, pts).unwrap();
        NurbsSurface::new(knots(2), knots(n), net, None).unwrap()
    };
    let field = |n: u32| {
        let count = [n as usize, 2];
        let mut by = vec![[0.0; 3]; 2 * n as usize];
        by[3] = [0.0, 0.0, 1.0];
        let k = [knots(n).knots().to_vec(), knots(2).knots().to_vec()];
        OffsetField::new([1, 1], k, count, &by).unwrap()
    };
    let b = sheet(strip(1025));
    let f = only_face(&b);
    let refused = with_cx(|cx| field_face(&b, f, &field(1025), cx).unwrap_err());
    assert!(
        matches!(
            refused,
            LocalError::Refused(LocalRefusal::Net(NetRefusal::Edit(NetEditError::NetSize {
                rows: 1025,
                cols: 1025
            })))
        ),
        "{refused:?}"
    );
    assert_eq!(field(1000).joint_dims(&nurbs_of(&b, f)), Some([1000, 1025]));
    let small = sheet(strip(30));
    let g = only_face(&small);
    let run = |grant: u64| {
        let (d, settings, mut scratch, stop) = (
            doc(),
            Settings::new().with_budget(grant),
            Scratch::new(),
            Stop::new(),
        );
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let made = field_face(&small, g, &field(20), &mut cx);
        (made, scratch.charged())
    };
    let (ended, _) = run(20 * 30 - 1);
    assert_eq!(ended.unwrap_err().kind(), ErrorKind::Exhausted);
    let (made, charged) = run(u64::MAX);
    let net = nurbs_of(&made.unwrap().body, g);
    assert_eq!((net.points().nrows(), net.points().ncols()), (20, 30));
    // the points, and before them the knots of both nets
    assert!(charged >= 20 * 30 + (4 + 32) + (22 + 4), "{charged}");
}

/// A range far from 0 is known to have changed as well as one at it: the free side of the panel moved
/// on `v` from 1e12 to 1e12 + 1 is refused on 1e12 to 1e12 + 1.5, and a move of the inside is named.
/// So it is on 10000 to 10001 with an end 1e-9 off; one rounding step off, it is made, and nothing
/// is said.
#[test]
fn a_range_that_changed_far_from_zero_is_not_missed() {
    let on = |b: f64, e: f64| {
        let low = panel_surface(20.0);
        let v = KnotVector::new(2, vec![b, b, b, e, e, e]).unwrap();
        let u = low.knot_vector(ParamAxis::U).clone();
        sheet(NurbsSurface::new(u, v, low.points().clone(), None).unwrap())
    };
    let (far, near) = (on(1e12, 1e12 + 1.0), on(1e4, 10001.0));
    let step = on(1e4, 10001.0_f64.next_up());
    // eight rounding steps wide at 1e12, and ten
    let h = 1e12_f64.next_up() - 1e12;
    let short = on(1e12, 1e12 + 8.0 * h);
    for (was, now, at, named) in [
        (&far, on(1e12, 1e12 + 1.5), (0, 1), None),
        (&far, on(1e12, 1e12 + 1.5), (1, 1), Some(1)),
        (&short, on(1e12, 1e12 + 10.0 * h), (0, 1), None),
        (&short, on(1e12, 1e12 + 10.0 * h), (1, 1), Some(1)),
        (&near, on(1e4, 10001.0 + 1e-9), (0, 1), None),
        (&near, on(1e4, 10001.0 + 1e-9), (1, 1), Some(1)),
        (&near, step.clone(), (0, 1), Some(0)),
        (&near, step, (1, 1), Some(0)),
    ] {
        let moves = [(at, [1.0, 2.0, -3.0])];
        let face = only_face(was);
        let field = with_cx(|cx| field_of_moves(was, face, &moves, Locks::default(), cx).unwrap());
        let said = |b: &Brep| {
            let done = with_cx(|cx| field_face(b, only_face(b), &field, cx));
            done.map(|d| {
                let kinds = d.report.warnings.iter().map(|w| w.kind);
                kinds.filter(|k| *k == WarningKind::EditStretched).count()
            })
        };
        assert_eq!(said(was).unwrap(), 0);
        match named {
            Some(n) => assert_eq!(said(&now).unwrap(), n),
            None => assert!(matches!(
                said(&now).unwrap_err(),
                LocalError::Refused(LocalRefusal::Net(NetRefusal::RangeChanged { .. }))
            )),
        }
    }
}

/// Far from 0 the places a range can hold lie apart, and a knot one of them off is another knot. A
/// flat sheet of degree 2 along `v`, from 1e12 to 1e12 + 1, its inner knot in the middle; the same
/// plane with the knot up to two steps to either side, as it is and with a knot more along `u`. The
/// edit saved on the first stands 0.5 high in the middle on each.
#[test]
fn a_knot_one_step_off_far_from_zero_moves_no_place_otherwise() {
    let b = 1e12;
    let h = 1e12_f64.next_up() - b;
    let plane = |steps: i32| {
        let t = 0.5 + f64::from(steps) * h;
        let v = KnotVector::new(2, vec![b, b, b, b + t, b + 1.0, b + 1.0, b + 1.0]).unwrap();
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let pts = [0.0, 20.0]
            .into_iter()
            .flat_map(|x| [0.0, 10.0 * t, 10.0 + 10.0 * t, 20.0].map(|y| [x, y, 0.0]));
        NurbsSurface::new(u, v, Net::new(2, 4, pts.collect()).unwrap(), None).unwrap()
    };
    let was = sheet(plane(0));
    let moves = [((0, 1), [0.0, 0.0, 1.0])];
    let f = only_face(&was);
    let field = with_cx(|cx| field_of_moves(&was, f, &moves, Locks::default(), cx).unwrap());
    for steps in -2..=2 {
        let now = plane(steps);
        for now in [now.clone(), now.insert_knot(ParamAxis::U, 0.5, 1).unwrap()] {
            let now = sheet(now);
            let r = with_cx(|cx| field_face(&now, only_face(&now), &field, cx).unwrap()).body;
            let s = nurbs_of(&r, only_face(&r));
            let p = s.point([0.0, b + 0.5], [Approach::Above; 2]).unwrap();
            assert!(near(p, [0.0, 10.0, 0.5], 1e-9), "{steps}: {p:?}");
        }
    }
}

/// A cylinder of radius 10 and height 20 on the plain frame.
fn can() -> scx_make::Made<scx_make::CylinderFaces> {
    scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc())).unwrap()
}

/// The net points of face `f` of `b` an Edit Face moves, with their indices.
fn edit_points(b: &Brep, f: FaceId) -> Vec<((usize, usize), [f64; 3])> {
    let net = with_cx(|cx| face_net(b, f, cx).unwrap());
    let pts = net.surface.points();
    let mut out = Vec::new();
    for i in 0..pts.nrows() {
        for j in 0..pts.ncols() {
            out.push(((i, j), *pts.get(i, j).unwrap()));
        }
    }
    out
}

/// SolidCraft `a_cylinder_widened_at_its_top_is_a_frustum_with_its_cap_following` (and the
/// pin's ops `an_edit_face_widens_a_cylinder_s_top_and_the_cap_follows`): the side on its
/// exact rational form, every point of its top row moved out from the axis by half the
/// radius. Each point moves with its weight kept, so the top rim is a circle of radius 15 and
/// the side a cone's frustum; the top cap follows the rim in its plane, the bottom stays. The
/// volume is the frustum's, `pi h (r^2 + r R + R^2) / 3`, the same three faces.
#[test]
fn a_cylinder_widened_at_its_top_is_a_frustum_with_its_cap_following() {
    let m = can();
    let (b, wall) = (m.body, m.faces.wall);
    assert!((vol(&b) - PI * 100.0 * 20.0).abs() < 1e-9 * vol(&b));
    let moves: Vec<_> = edit_points(&b, wall)
        .into_iter()
        .filter(|(_, p)| (p[2] - 20.0).abs() < 1e-9)
        .map(|(at, p)| (at, [0.5 * p[0], 0.5 * p[1], 0.0]))
        .collect();
    assert!(moves.len() >= 3, "{moves:?}");
    let r = edited(&b, wall, &moves, Locks::default());
    full(&r, Class::Solid);
    assert_eq!(r.faces().count(), 3, "the same three faces");
    for v in r.vertices() {
        let p = v.point();
        let r2 = p.x * p.x + p.y * p.y;
        if (p.z - 20.0).abs() < 1e-9 {
            assert!((r2 - 225.0).abs() < 1e-8, "{p:?}");
        } else {
            assert!(p.z.abs() < 1e-9 && (r2 - 100.0).abs() < 1e-8, "{p:?}");
        }
    }
    let frustum = PI * 20.0 * (100.0 + 150.0 + 225.0) / 3.0;
    let v = vol(&r);
    assert!((v - frustum).abs() <= 1e-9 * frustum, "{v} vs {frustum}");
}

/// SolidCraft `a_box_top_raised_takes_its_walls_along_and_a_lifted_rim_is_refused`: a 10 mm
/// cube's flat top on its exact form (the Coons spline of its edges), all its points raised by
/// 2: the walls follow the top's edges up in their own planes, and the box is 2 taller, 1200.
/// The cylinder's top row lifted off its flat cap where y > 5 is refused naming the plane
/// that cannot follow (the pin's ops `an_edit_face_that_lifts_a_rim_off_its_flat_cap_is_
/// refused_in_words`).
#[test]
fn a_box_top_raised_takes_its_walls_along_and_a_lifted_rim_is_refused() {
    let m = scx_make::block(&plain(), [mm(10.0); 3], &mut PlainCx::new().cx(&doc())).unwrap();
    let (b, top) = (m.body, m.faces.top);
    let moves: Vec<_> = edit_points(&b, top)
        .into_iter()
        .map(|(at, _)| (at, [0.0, 0.0, 2.0]))
        .collect();
    let r = edited(&b, top, &moves, Locks::default());
    full(&r, Class::Solid);
    assert_eq!(r.faces().count(), 6);
    let v = vol(&r);
    assert!((v - 1200.0).abs() <= 1e-9 * 1200.0, "{v}");

    let m = can();
    let (c, wall) = (m.body, m.faces.wall);
    let moves: Vec<_> = edit_points(&c, wall)
        .into_iter()
        .filter(|(_, p)| (p[2] - 20.0).abs() < 1e-9 && p[1] > 5.0)
        .map(|(at, _)| (at, [0.0, 0.0, 3.0]))
        .collect();
    assert!(!moves.is_empty());
    let field = with_cx(|cx| field_of_moves(&c, wall, &moves, Locks::default(), cx).unwrap());
    let lifted = with_cx(|cx| field_face(&c, wall, &field, cx).unwrap_err());
    assert!(
        matches!(lifted, LocalError::Unsupported(LocalCause::Net(NetUnsupported::LeavesPlane { face, .. })) if face == m.faces.top),
        "{lifted:?}"
    );
    assert!(lifted.to_string().contains("plane"), "{lifted}");
}

/// SolidCraft `locked_points_and_hostile_moves_are_refused`: a point a lock holds, a point
/// past the net and a move not finite are refused by name; moves that move nothing make a
/// field that is zero (the client refuses it as moving nothing).
#[test]
fn locked_points_and_stray_moves_are_refused() {
    let b = sheet(panel_surface(20.0));
    let f = only_face(&b);
    let field = |moves: &[((usize, usize), [f64; 3])], locks| {
        with_cx(|cx| field_of_moves(&b, f, moves, locks, cx))
    };
    let refusal = |e: Result<OffsetField, LocalError>| match e {
        Err(LocalError::Refused(LocalRefusal::Net(NetRefusal::Field(why)))) => why,
        other => panic!("{other:?}"),
    };
    let held = Locks {
        u_min: Lock::G1,
        v_min: Lock::G1,
        ..Locks::default()
    };
    let e = refusal(field(&[((1, 1), [0.0, 1.0, 0.0])], held));
    assert_eq!(e, FieldError::Held { row: 1, column: 1 });
    assert!(e.to_string().contains("lock"), "{e}");
    let e = refusal(field(&[((40, 1), [0.0, 1.0, 0.0])], Locks::default()));
    assert_eq!(e, FieldError::OutsideNet { row: 40, column: 1 });
    assert!(e.to_string().contains("outside the net"), "{e}");
    let e = refusal(field(
        &[((1, 1), [0.0, f64::INFINITY, 0.0])],
        Locks::default(),
    ));
    assert_eq!(e, FieldError::NotFinite);
    assert!(
        field(&[((1, 1), [0.0; 3])], Locks::default())
            .unwrap()
            .is_zero()
    );
}

/// The flat plate from (0, 0) to (10, 10), a cubic of 4 by 4 control points.
fn flat_plate() -> NurbsSurface<3> {
    let third = |k: usize| 10.0 * f64::from(u32::try_from(k).unwrap()) / 3.0;
    let pts = (0..16).map(|k| [third(k / 4), third(k % 4), 0.0]).collect();
    let knots = || KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
    NurbsSurface::new(knots(), knots(), Net::new(4, 4, pts).unwrap(), None).unwrap()
}

/// `b` edited by `field` on face `f`, on a context that proves or samples.
fn taken(
    b: &Brep,
    f: FaceId,
    field: &OffsetField,
    proofs: Proofs,
) -> Result<scx_brep::op::Done<scx_local::NetMoved>, LocalError> {
    let (d, settings) = (doc(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    field_face(
        b,
        f,
        field,
        &mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace),
    )
}

/// Whether `r` is the refusal of face `f` as folding over itself.
fn folds<T>(r: &Result<T, LocalError>, f: FaceId) -> bool {
    matches!(r, Err(LocalError::Refused(LocalRefusal::Net(NetRefusal::FaceFolds { face }))) if *face == f)
}

/// Issue 4981: the free side's control point (0, 1) of the plate moved by `d` along x. At `v = 1/3`,
/// where that point weighs most (4/9), `x = 10 u + 4/9 d (1 - u)^3`, which runs back from `u = 0`
/// where `d > 7.5`: past it the plate folds over itself and is refused, under it and the other way
/// it is built, of area `100 - 2.5 d`. A plate beside it on the side `y = 10`, which stays, changes
/// nothing; nor does a fault the other plate has.
#[test]
fn a_sheet_that_would_fold_is_refused_and_one_that_does_not_is_built() {
    let plate = sheet(flat_plate());
    let beside = |fold: f64| {
        let mut cvs = flat_plate().points().points().to_vec();
        for p in &mut cvs {
            p[1] += 10.0;
        }
        cvs[14][0] += fold;
        sheet(
            flat_plate()
                .with_points(Net::new(4, 4, cvs).unwrap())
                .unwrap(),
        )
    };
    let pair = |fold: f64| {
        let want = scx_stitch::Want::Sheets;
        let made = with_cx(|cx| scx_stitch::stitch(&[&plate, &beside(fold)], want, cx).unwrap());
        made.done.body
    };
    // the other plate's far side x = 10 folds over the plate itself
    let (one, two, faulty) = (plate.clone(), pair(0.0), pair(-40.0));
    for b in [&one, &two, &faulty] {
        let f = face_from(b, [0.0, 0.0, 0.0]);
        for (by, folded) in [
            (-40.0, false),
            (-8.0, false),
            (7.4, false),
            (8.0, true),
            (40.0, true),
        ] {
            let moves = [((0, 1), [by, 0.0, 0.0])];
            let field = with_cx(|cx| field_of_moves(b, f, &moves, Locks::default(), cx).unwrap());
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let r = taken(b, f, &field, proofs);
                assert_eq!(folds(&r, f), folded, "{by} {proofs:?}: {r:?}");
                if folded {
                    continue;
                }
                let r = r.unwrap();
                let got = crate::common::one_area(&r.body, f);
                assert!((got - (100.0 - 2.5 * by)).abs() < 1e-6, "{by}: {got}");
                assert!(r.report.warnings.is_empty(), "{:?}", r.report.warnings);
            }
            let to = [by, 10.0 / 3.0, 0.0];
            let r = with_cx(|cx| move_face_cvs(b, f, &[((0, 1), to)], cx));
            assert_eq!(folds(&r, f), folded, "{by}: {r:?}");
        }
    }
}

/// An inner point moved by `d` along x folds the plate past 22.5 one way and past 7.5 the other
/// (`x = 10 u + 4/9 d 3 u (1 - u)^2` at `v = 1/3`, whose rate is `10 + 4/3 d (1 - u) (1 - 3 u)`: least
/// at `u = 2/3` and at `u = 0`). A plane face and its spline copy answer alike.
#[test]
fn an_inner_move_that_folds_a_sheet_is_refused_on_a_plane_and_on_its_spline_copy() {
    let spline = sheet(flat_plate());
    let moves = |d: f64| [((1, 1), [d, 0.0, 0.0])];
    let p = scx_num::vector2d::Point2::new;
    let corners = [p(0.0, 0.0), p(10.0, 0.0), p(10.0, 10.0), p(0.0, 10.0)];
    let segs = (0..4)
        .map(|k| scx_planar::Segment::line(corners[k], corners[(k + 1) % 4]))
        .collect();
    let region = scx_planar::Region::new(segs, vec![], doc().resolution()).unwrap();
    let plane = with_cx(|cx| scx_make::sheet(&[region], &plain(), cx).unwrap()).body;
    for (d, folded) in [
        (-9.0, true),
        (-7.0, false),
        (22.0, false),
        (26.0, true),
        (60.0, true),
    ] {
        let on = only_face(&spline);
        let field =
            with_cx(|cx| field_of_moves(&spline, on, &moves(d), Locks::default(), cx).unwrap());
        for b in [&spline, &plane] {
            let f = only_face(b);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let r = taken(b, f, &field, proofs);
                assert_eq!(folds(&r, f), folded, "{d} {proofs:?}: {r:?}");
                if let Ok(r) = r {
                    full(&r.body, Class::Sheet);
                }
            }
        }
    }
}

/// Issue 4981: a field of degree 1 with a knot in the middle raises the plate's middle to a tent of
/// height `h`. Beside the middle the two halves climb by `h / 5` and fall by it, one along x and one
/// along y, so the normals across the crease part by `acos(1 / (1 + 2 (h / 5)^2))`. The sheet
/// carries a warning with that angle and the place (5, 5, h). A block 10 high whose top is raised
/// so, by `25 h` of volume, is a solid, and is not told. Under one degree nothing is said; the same crease left as it was
/// by a later edit is not told again, one made sharper is, and one taken back leaves nothing.
#[test]
fn a_sheet_that_an_edit_creases_says_where_and_how_sharply() {
    let tent = |h: f64| {
        let mut by = [[0.0; 3]; 9];
        by[4] = [0.0, 0.0, h];
        let k = || vec![0.0, 0.0, 0.5, 1.0, 1.0];
        OffsetField::new([1, 1], [k(), k()], [3, 3], &by).unwrap()
    };
    let said = |r: &scx_brep::op::Done<scx_local::NetMoved>, f: FaceId| {
        let mut all = r.report.warnings.iter().filter_map(|w| match w.kind {
            WarningKind::FaceCreased { at, angle } => {
                assert_eq!(w.entity, scx_brep::Entity::Face(f));
                Some((at.map(Mm::mm), angle.rad()))
            }
            _ => None,
        });
        let first = all.next();
        assert!(all.next().is_none(), "one a face");
        first
    };
    let block = with_cx(|cx| scx_make::block(&plain(), [mm(10.0); 3], cx).unwrap());
    let plate = sheet(flat_plate());
    let (f, top) = (only_face(&plate), block.faces.top);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for h in [-1.0, 0.5, 1.0, 4.0] {
            let r = taken(&plate, f, &tent(h), proofs).unwrap();
            let (at, angle) = said(&r, f).unwrap();
            let want = scx_num::vector3d::acos(1.0 / (1.0 + 0.08 * h * h));
            assert!((angle - want).abs() < 1e-9, "{h}: {angle} {want}");
            assert!(near(at, [5.0, 5.0, h], 1e-9), "{at:?}");
            // as it was, sharper, and taken back
            let again = taken(&r.body, f, &tent(0.0), proofs).unwrap();
            assert_eq!(said(&again, f), None, "{h}");
            let more = taken(&r.body, f, &tent(h), proofs).unwrap();
            assert!(said(&more, f).unwrap().1 > angle, "{h}");
            let back = taken(&r.body, f, &tent(-h), proofs).unwrap();
            assert_eq!(said(&back, f), None, "{h}");
            let solid = taken(&block.body, top, &tent(h), proofs).unwrap();
            assert_eq!(said(&solid, top), None, "{h}");
            assert!((vol(&solid.body) - (1000.0 + 25.0 * h)).abs() < 1e-6);
        }
        let small = taken(&plate, f, &tent(0.01), proofs).unwrap();
        assert_eq!(said(&small, f), None);
    }
}

/// The sheet 1 wide along y, linear both ways over the inner knots `knots`, its section climbing by
/// `slopes` degrees over successive runs of 1 along x.
fn strip(knots: &[f64], slopes: &[f64]) -> Brep {
    let mut pts = vec![[0.0; 3], [0.0, 1.0, 0.0]];
    let mut z = 0.0;
    for (x, a) in (1_u32..).zip(slopes) {
        z += scx_num::fmath::tan(a.to_radians());
        pts.extend([0.0, 1.0].map(|y| [f64::from(x), y, z]));
    }
    let along = [&[0.0; 2], knots, &[1.0; 2]].concat();
    let along = KnotVector::new(1, along).unwrap();
    let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(slopes.len() + 1, 2, pts).unwrap();
    sheet(NurbsSurface::new(along, across, net, None).unwrap())
}

/// Two knots 5e-10 of the range apart, their lines 1 mm apart on the sheet, are two to an edit: a
/// crease of 20 degrees it makes on the second, beside an old one of 30 on the first, is told with
/// its own angle and place; an old one of 30 on the second, that the edit leaves as sharp, is not,
/// though the first is flat.
#[test]
fn a_crease_an_edit_makes_beside_an_old_one_is_told_and_the_old_one_is_not() {
    let pair = [0.5, 0.5 + 5e-10];
    let tan = |a: f64| scx_num::fmath::tan(a.to_radians());
    let said = |b: &Brep, to: [f64; 2]| {
        let moves = [0.0, 1.0].map(|y| ((3, usize::from(y > 0.5)), [to[0], y, to[1]]));
        let r = with_cx(|cx| move_face_cvs(b, only_face(b), &moves, cx).unwrap());
        let all: Vec<_> = r
            .report
            .warnings
            .iter()
            .filter_map(|w| match w.kind {
                WarningKind::FaceCreased { at, angle } => Some((at.map(Mm::mm), angle.rad())),
                _ => None,
            })
            .collect();
        all
    };
    let first = strip(&pair, &[0.0, 30.0, 30.0]);
    let made = said(&first, [3.0, tan(30.0) + tan(50.0)]);
    assert_eq!(made.len(), 1, "{made:?}");
    let (at, angle) = made[0];
    assert!((angle - 20.0_f64.to_radians()).abs() < 1e-9, "{angle}");
    assert!(near(at, [2.0, 0.0, tan(30.0)], 1e-9), "{at:?}");
    let second = strip(&pair, &[0.0, 0.0, 30.0]);
    assert_eq!(said(&second, [3.5, 1.5 * tan(30.0)]), []);
}

/// The check of a sheet is paid: with the units it takes the edit is made, with one fewer it ends
/// as out of work, a fold included, and a stop set before ends it as stopped.
#[test]
fn the_check_of_a_sheet_is_paid_and_stopped() {
    let b = sheet(flat_plate());
    let f = only_face(&b);
    let run = |by: f64, grant: u64, halt: bool| {
        let (d, settings) = (doc(), Settings::new().with_budget(grant));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if halt {
            stop.set();
        }
        let to = [by, 10.0 / 3.0, 0.0];
        move_face_cvs(
            &b,
            f,
            &[((0, 1), to)],
            &mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace),
        )
        .map(drop)
    };
    for by in [5.0, 40.0] {
        let whole = run(by, u64::MAX, false);
        assert_eq!(folds(&whole, f), by > 7.5);
        let out = |r: &Result<(), LocalError>| {
            r.as_ref().is_err_and(|e| e.kind() == ErrorKind::Exhausted)
        };
        let (mut short, mut enough) = (0_u64, 1_u64 << 40);
        assert!(out(&run(by, short, false)) && !out(&run(by, enough, false)));
        while enough - short > 1 {
            let mid = short + (enough - short) / 2;
            if out(&run(by, mid, false)) {
                short = mid;
            } else {
                enough = mid;
            }
        }
        assert!(enough > 1, "{enough}");
        assert_eq!(folds(&run(by, enough, false), f), by > 7.5);
        assert!(matches!(run(by, u64::MAX, true), Err(LocalError::Stopped)));
    }
}
