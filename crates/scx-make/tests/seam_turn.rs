// Written for solidcorex. Apache-2.0.
//! A seam turned about its axis (research 80 `SE1a`, `scx_brep::seam`) changes only the
//! parameterisation: the turned body is valid and measures the same volume, area and
//! centroid as the input, within the measures' stated errors, with the same counts.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::PlainCx;
use scx_brep::seam::{
    Kept, Region, SeamError, SeamRoom, seam_frame, seam_room, turn_back, turn_seam,
};
use scx_brep::{Brep, Document};
use scx_num::vector3d::Point3;
use scx_testkit::bodies::{Kind, generate};
use scx_testkit::relations::{agree, measure, valid};

fn doc() -> Document {
    Document::default()
}

/// The turned body, per kind and size: the loops' room where it turns, else a footprint
/// beside the axis (the wrapping faces).
#[test]
fn a_turned_body_is_valid_and_measures_the_same() {
    let mut judged = 0;
    for kind in [Kind::Cylinder, Kind::Cone, Kind::Sphere, Kind::Torus] {
        for size in 1..=3 {
            let b: Brep = generate(kind, 1, size)
                .unwrap()
                .draft
                .finish(&doc())
                .unwrap()
                .0;
            let before = measure(&b).unwrap();
            for f in b.faces().map(scx_brep::Face::id).collect::<Vec<_>>() {
                let Ok(frame) = seam_frame(b.face(f).unwrap().surface(), f) else {
                    continue;
                };
                let what = format!("{} n{size} {f:?}", kind.name());
                let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
                let near: Vec<Point3> = [(0.5, -0.2), (2.0, -0.2), (0.5, 0.2), (2.0, 0.2)]
                    .map(|(a, c)| frame.origin() + x * a + y * c)
                    .to_vec();
                let room = match seam_room(&b, f, &Region::Loops) {
                    Ok(r @ SeamRoom::Turn { .. }) => r,
                    _ => match seam_room(&b, f, &Region::Footprint(near)) {
                        Ok(r) => r,
                        Err(SeamError::NoGap { .. }) => continue,
                        Err(e) => panic!("{what}: {e}"),
                    },
                };
                let mut d = b.edit();
                match turn_seam(&mut d, f, &room, &doc()) {
                    Ok(_) => {}
                    Err(SeamError::Crossing { .. } | SeamError::SeamShape { .. }) => continue,
                    Err(e) => panic!("{what}: {e}"),
                }
                let turned = d
                    .finish_checking_all(&doc())
                    .unwrap_or_else(|u| panic!("{what}: {}", u.cause))
                    .0;
                valid(&turned).unwrap_or_else(|e| panic!("{what}: {e}"));
                let after = measure(&turned).unwrap();
                agree(&before, &after, 0.0, true).unwrap_or_else(|e| panic!("{what}: {e}"));
                judged += 1;
            }
        }
    }
    assert!(judged >= 8, "{judged}");
}

/// The plate 40 x 40 x 10 joined to a pin r 3 along -Y from (20, 0, 5), its seam at
/// `seam` degrees from +X toward +Z, with a vertical hole r 1 at (20.5, -10) cut through
/// both; the pin face's id.
fn cross_hole(seam: f64) -> (Brep, scx_brep::FaceId) {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    let mm = Length::from_mm;
    let d = doc();
    let plate = scx_make::block(
        &Frame::WORLD,
        [mm(40.0), mm(40.0), mm(10.0)],
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let (s, c) = scx_num::fmath::sin_cos(seam.to_radians());
    let pin_frame = Frame::new(
        Point3::new(20.0, 0.0, 5.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(c, 0.0, s),
    )
    .unwrap();
    let pin = scx_make::cylinder(&pin_frame, mm(3.0), mm(20.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let hole_frame = Frame::new(
        Point3::new(20.5, -10.0, -5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let hole = scx_make::cylinder(&hole_frame, mm(1.0), mm(20.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let joined = boolean(&plate, &pin, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let b = boolean(&joined, &hole, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let face = b
        .faces()
        .find(|f| {
            matches!(f.surface(), scx_surface::Surface::Cylinder(c)
                if (c.radius().mm() - 3.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    (b, face)
}

use scx_num::budget::Stop;

/// #24554 (the pin's `seam_pieces`): a hole that crosses the pin's seam splits it into
/// pieces of one line, the hole's edges between them. The turn carries the seam whole
/// past the hole, the hole's edges become a loop of their own, and they are joined where
/// the seam split them: at 60.001 degrees the seam's vertices cut the hole's top edge
/// into three, joined into one closed edge; at 60.0001 the hole's top is already one
/// closed edge at the seam's vertex, and nothing joins. The body stays valid with the
/// same measures, one seam edge fewer. The turn back puts it back across the hole where
/// each crossing is proved: at all four (row `PF2841` proved the shallow crossings near the
/// hole's sides single).
#[test]
fn a_split_seam_is_carried_whole_and_the_hole_joined() {
    for (seam, joins) in [(60.001, 2), (60.0001, 0), (99.5938, 2), (80.0, 2)] {
        let what = format!("seam {seam}");
        let (b, face) = cross_hole(seam);
        let before = measure(&b).unwrap();
        // The face's seam meets edges no rotation carries, but the split seam is carried.
        let room = seam_room(&b, face, &Region::Loops).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(matches!(room, SeamRoom::Turn { .. }), "{what}");
        let mut d = b.edit();
        let t = turn_seam(&mut d, face, &room, &doc()).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(t.carried_whole(), "{what}");
        assert_eq!(t.joins().len(), joins, "{what}: {:?}", t.joins());
        let turned = d
            .finish_checking_all(&doc())
            .unwrap_or_else(|u| panic!("{what}: {}", u.cause))
            .0;
        valid(&turned).unwrap_or_else(|e| panic!("{what}: {e}"));
        let after = measure(&turned).unwrap();
        agree(&before, &after, 0.0, false).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(turned.faces().len(), b.faces().len(), "{what}");
        assert_eq!(turned.edges().len(), b.edges().len() - 1 - joins, "{what}");
        // The pin face: one seam edge, used twice.
        let rec = turned.face(face).unwrap().record();
        let seams = rec
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .filter(|u| {
                rec.loops
                    .iter()
                    .flat_map(|l| &l.uses)
                    .filter(|w| w.edge == u.edge)
                    .count()
                    == 2
            })
            .count();
        assert_eq!(seams, 2, "{what}");
        // The turn back puts the input ruling back across the hole, cut there again and the
        // hole's loop merged into the seam's (the pin's `turn_seam` back): valid, the same
        // measures, each seam piece on the input ruling, the hole's top cut again by the
        // seam's vertices. Near the hole's sides (60.001, 99.5938) the ruling crosses the
        // hole's top shallowly, but the top's tangent cone there is clear of the ruling's
        // plane by more than rounding, so each crossing is proved single (row `PF2841`; before
        // it the count asked a curve pair's parting angle and these kept the turned seam).
        let mut d = turned.edit();
        let undone = turn_back(&mut d, std::slice::from_ref(&t), &doc()).unwrap();
        assert_eq!(undone.back, vec![face], "{what}: {undone:?}");
        let undone = d
            .finish_checking_all(&doc())
            .unwrap_or_else(|u| panic!("{what}: {}", u.cause))
            .0;
        valid(&undone).unwrap_or_else(|e| panic!("{what}: {e}"));
        agree(&before, &measure(&undone).unwrap(), 0.0, false)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(undone.faces().len(), b.faces().len(), "{what}");
        // at 60.0001 the input's seam meets the hole's top at the top's own vertex; the
        // ruling put back is cut where it crosses the top, each crossing proved single (row
        // `PF2841`): two edges more than the input
        let extra = if seam == 60.0001 { 2 } else { 0 };
        assert_eq!(undone.edges().len(), b.edges().len() + extra, "{what}");
        let rec = undone.face(face).unwrap().record();
        let input = b.face(face).unwrap().record();
        assert_eq!(rec.loops.len(), input.loops.len(), "{what}");
        let (s, c) = scx_num::fmath::sin_cos(seam.to_radians());
        let mut pieces = 0;
        for u in rec.loops.iter().flat_map(|l| &l.uses) {
            if rec.loops[0]
                .uses
                .iter()
                .filter(|w| w.edge == u.edge)
                .count()
                != 2
            {
                continue;
            }
            let e = undone.edge(u.edge).unwrap();
            let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("{what}");
            };
            let m = curve.point(0.5 * (interval.min() + interval.max()));
            let (x, z) = (m.x - 20.0, m.z - 5.0);
            assert!(
                (x - 3.0 * c).abs() < 1e-9 && (z - 3.0 * s).abs() < 1e-9,
                "{what}: {m:?}"
            );
            pieces += 1;
        }
        assert_eq!(pieces, 4, "{what}");
    }
}

/// The r 10 x 50 cylinder about +Z, its seam at +X, less a notch r 1.2 x 10 in its top rim
/// at each of `at` degrees; the cylinder face's id.
fn notched(at: &[f64]) -> (Brep, scx_brep::FaceId) {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    let mm = Length::from_mm;
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let mut b = scx_make::cylinder(&Frame::WORLD, mm(10.0), mm(50.0), &mut cx)
        .unwrap()
        .body;
    for a in at {
        let (s, c) = scx_num::fmath::sin_cos(a.to_radians());
        let frame = Frame::new(
            Point3::new(10.0 * c, 10.0 * s, 40.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let notch = scx_make::cylinder(&frame, mm(1.2), mm(10.0), &mut cx)
            .unwrap()
            .body;
        b = boolean(&b, &notch, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
    }
    let face = b
        .faces()
        .find(|f| {
            matches!(f.surface(), scx_surface::Surface::Cylinder(c)
                if (c.radius().mm() - 10.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    (b, face)
}

/// PF610: a seam that ends between two arcs of a notched rim slides along them, either way
/// round. Every id stays, the body stays valid with the same measures, and the turn back
/// leaves no change. [`Region::Loops`] still refuses such a face.
#[test]
fn a_seam_on_a_notched_rim_slides_clear_of_the_notch_and_back() {
    for at in [
        vec![10.0],
        vec![-10.0],
        vec![10.0, -25.0],
        vec![10.0, 180.0],
    ] {
        let what = format!("notches at {at:?}");
        let (b, face) = notched(&at);
        assert!(
            matches!(
                seam_room(&b, face, &Region::Loops),
                Err(SeamError::SeamShape { .. })
            ),
            "{what}"
        );
        let room = seam_room(&b, face, &Region::Features).unwrap_or_else(|e| panic!("{what}: {e}"));
        let mut d = b.edit();
        let t = turn_seam(&mut d, face, &room, &doc()).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(t.slid() && !t.carried_whole(), "{what}");
        let (turned, changes) = d
            .finish_checking_all(&doc())
            .unwrap_or_else(|u| panic!("{what}: {}", u.cause));
        valid(&turned).unwrap_or_else(|e| panic!("{what}: {e}"));
        agree(&measure(&b).unwrap(), &measure(&turned).unwrap(), 0.0, true)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        let ids = |b: &Brep| {
            let edges: Vec<_> = b.edges().map(scx_brep::Edge::id).collect();
            let vertices: Vec<_> = b.vertices().map(scx_brep::Vertex::id).collect();
            (edges, vertices)
        };
        assert_eq!(ids(&b), ids(&turned), "{what}");
        // The seam, its two ends' arcs and the closed bottom circle.
        assert_eq!(t.edges().len(), 4, "{what}");
        for (id, ..) in t.edges() {
            assert!(changes.edges.touch(*id).is_some(), "{what}: {id:?}");
        }
        assert!(
            matches!(
                seam_room(&turned, face, &Region::Features),
                Ok(SeamRoom::Clear { .. })
            ),
            "{what}"
        );
        let mut d = b.edit();
        let t = turn_seam(&mut d, face, &room, &doc()).unwrap();
        assert_eq!(turn_back(&mut d, &[t], &doc()).unwrap().back, vec![face]);
        let (_, changes) = d.finish_checking_all(&doc()).unwrap();
        assert!(changes.is_empty(), "{what}: {changes:?}");
    }
}

/// PF610: a turn that would carry the seam's end past its two arcs is refused, and the
/// draft is left as it was. The arcs run from the notch at 10 to the one at -25 degrees;
/// the room, read from a footprint round that stretch, lies on the far side, where the rim's
/// other arc is.
#[test]
fn a_seam_is_not_slid_past_the_arcs_it_ends_between() {
    let (b, face) = notched(&[10.0, -25.0]);
    let near = vec![
        Point3::new(12.0, -8.0, 0.0),
        Point3::new(12.0, 8.0, 0.0),
        Point3::new(5.0, -8.0, 0.0),
        Point3::new(5.0, 8.0, 0.0),
    ];
    let room = seam_room(&b, face, &Region::Footprint(near)).unwrap();
    assert!(matches!(room, SeamRoom::Turn { .. }), "{room:?}");
    let mut d = b.edit();
    let refused = turn_seam(&mut d, face, &room, &doc()).unwrap_err();
    assert!(matches!(refused, SeamError::Crossing { .. }), "{refused}");
    assert!(d.finish_checking_all(&doc()).unwrap().1.is_empty());
}

/// #24728's frustum, r 25 at z = 0 to r 10 at z = 50, its seam at +X, less a notch r 1.2
/// from z = 40 up in its top rim at each of `at` degrees, each notch's seam at +X too; the
/// frustum's side and the notches' walls.
fn notched_frustum(at: &[f64]) -> (Brep, Vec<scx_brep::FaceId>) {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    let mm = Length::from_mm;
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let mut b = scx_make::cone(&Frame::WORLD, [mm(25.0), mm(10.0)], mm(50.0), &mut cx)
        .unwrap()
        .body;
    for a in at {
        let (s, c) = scx_num::fmath::sin_cos(a.to_radians());
        let frame = Frame::new(
            Point3::new(10.0 * c, 10.0 * s, 40.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let notch = scx_make::cylinder(&frame, mm(1.2), mm(10.0), &mut cx)
            .unwrap()
            .body;
        b = boolean(&b, &notch, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
    }
    let faces = b
        .faces()
        .filter(|f| seam_frame(f.surface(), f.id()).is_ok())
        .map(scx_brep::Face::id)
        .collect();
    (b, faces)
}

/// #24728: a seam that ends on the dip where a notch's wall and a frustum's side meet moves
/// off it, onto the arc of the rim at its new place: the notch wall's seam (the notch at 0
/// and at 30 degrees) and the frustum's own (the notch at 0). The seam's faces stay valid
/// with the same measures and their seams clear. The turn back carries the end back to the
/// vertex it left and joins the rim's arc where it landed, as the pin's `seams_back` turns
/// the seam back to its input ruling (row PF994): the body has the input's faces, edges and
/// vertices again, valid with the same measures. [`Region::Loops`] still refuses such a
/// face.
#[test]
fn a_seam_on_a_dip_moves_off_it_onto_the_rim() {
    for (at, lifts) in [(0.0, 2), (30.0, 1)] {
        let (b, faces) = notched_frustum(&[at]);
        let before = measure(&b).unwrap();
        let mut lifted = 0;
        for face in faces {
            let what = format!("notch at {at}, {face:?}");
            let Ok(room @ SeamRoom::Turn { .. }) = seam_room(&b, face, &Region::Features) else {
                continue;
            };
            let mut d = b.edit();
            let t =
                turn_seam(&mut d, face, &room, &doc()).unwrap_or_else(|e| panic!("{what}: {e}"));
            if !t.lifted() {
                continue;
            }
            assert!(t.slid() && !t.carried_whole(), "{what}");
            lifted += 1;
            assert!(
                matches!(
                    seam_room(&b, face, &Region::Loops),
                    Err(SeamError::SeamShape { .. })
                ),
                "{what}"
            );
            let turned = d
                .finish_checking_all(&doc())
                .unwrap_or_else(|u| panic!("{what}: {}", u.cause))
                .0;
            valid(&turned).unwrap_or_else(|e| panic!("{what}: {e}"));
            agree(&before, &measure(&turned).unwrap(), 0.0, false)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            assert!(
                matches!(
                    seam_room(&turned, face, &Region::Features),
                    Ok(SeamRoom::Clear { .. })
                ),
                "{what}"
            );
            // An operation that cut a moved edge leaves the turned seam, decided before
            // anything is written (PF1024).
            let mut cut = turned.edit();
            let (id, _, after) = &t.edges()[0];
            let scx_brep::EdgeShape::Curve { interval, .. } = after else {
                panic!("{what}: {after:?}");
            };
            cut.split_edge(*id, 0.5 * (interval.min() + interval.max()))
                .unwrap();
            let kept = turn_back(&mut cut, core::slice::from_ref(&t), &doc()).unwrap();
            assert!(kept.back.is_empty(), "{what}");
            assert_eq!(kept.kept, vec![(face, Kept::Moved)], "{what}");
            let mut d = turned.edit();
            assert_eq!(
                turn_back(&mut d, &[t], &doc()).unwrap().back,
                vec![face],
                "{what}"
            );
            let back = d
                .finish_checking_all(&doc())
                .unwrap_or_else(|u| panic!("{what}: {}", u.cause))
                .0;
            valid(&back).unwrap_or_else(|e| panic!("{what}: {e}"));
            agree(&before, &measure(&back).unwrap(), 0.0, false)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let counts = |b: &Brep| (b.faces().count(), b.edges().count(), b.vertices().count());
            assert_eq!(counts(&back), counts(&b), "{what}");
            assert!(
                matches!(
                    seam_room(&back, face, &Region::Loops),
                    Err(SeamError::SeamShape { .. })
                ),
                "{what}: the seam is back on the dip"
            );
        }
        assert_eq!(lifted, lifts, "notch at {at}");
    }
}

/// #24728: a seam that ends on a dip is not moved to an angle another notch covers: the turn
/// is refused and the draft is left as it was.
#[test]
fn a_seam_on_a_dip_is_not_moved_onto_another_notch() {
    let (b, faces) = notched_frustum(&[0.0, 180.0]);
    let side = faces
        .into_iter()
        .find(|f| matches!(b.face(*f).unwrap().surface(), scx_surface::Surface::Cone(_)))
        .unwrap();
    // A box on the near side: its room is the far side's middle, the other notch's angle.
    let near = [(5.0, -8.0), (30.0, -8.0), (5.0, 8.0), (30.0, 8.0)]
        .map(|(x, y)| Point3::new(x, y, 0.0))
        .to_vec();
    let room = seam_room(&b, side, &Region::Footprint(near)).unwrap();
    assert!(matches!(room, SeamRoom::Turn { .. }), "{room:?}");
    let mut d = b.edit();
    let refused = turn_seam(&mut d, side, &room, &doc()).unwrap_err();
    assert!(
        matches!(
            refused,
            SeamError::Crossing { .. } | SeamError::SeamShape { .. }
        ),
        "{refused}"
    );
    assert!(d.finish_checking_all(&doc()).unwrap().1.is_empty());
}

/// A cylinder r 5 x 4 about +Z on a closed B-spline wall: the exact rational quadratic circle
/// (nine points, `u` over `[0, 4]`, a quarter turn a span) moved along z, its rims that
/// wall's iso lines at `v = 0` and `v = 1`, its seam the iso line at `u = 0`, planar caps;
/// the wall's id.
fn spline_cylinder() -> (Brep, scx_brep::FaceId) {
    spline_cylinder_as(false)
}

/// [`spline_cylinder`], its wall the net itself or, `extruded`, the linear extrusion of its
/// bottom rim by 4 along z (a procedural surface, the pin's `SurfOfExtrusion`; built here,
/// as the STEP import waits on a B-spline profile): the same `u` and `v`, so the same edges.
fn spline_cylinder_as(extruded: bool) -> (Brep, scx_brep::FaceId) {
    spline_cylinder_topped(extruded, None)
}

/// [`spline_cylinder_as`], its top cap `top` in place of the plane at `z = 4` where given (a
/// surface through the top rim, the circle r 5 at `z = 4`).
fn spline_cylinder_topped(
    extruded: bool,
    top: Option<scx_surface::Surface>,
) -> (Brep, scx_brep::FaceId) {
    use core::f64::consts::{FRAC_1_SQRT_2, PI};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_curve::Curve;
    use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace, spline_body};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector3d::Vec3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_surface::{Plane, Surface};
    use std::sync::Arc;
    let (r, h) = (5.0, 4.0);
    let ring = |z: f64| -> (Vec<[f64; 3]>, Vec<f64>) {
        (0..9)
            .map(|k| {
                let (d, w) = if k % 2 == 1 {
                    (r * 2f64.sqrt(), FRAC_1_SQRT_2)
                } else {
                    (r, 1.0)
                };
                let (s, c) = scx_num::fmath::sin_cos(f64::from(k) * PI / 4.0);
                ([d * c, d * s, z], w)
            })
            .unzip()
    };
    let around = KnotVector::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
    )
    .unwrap();
    let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let (lo, w) = ring(0.0);
    let (hi, _) = ring(h);
    let pts: Vec<[f64; 3]> = lo.iter().zip(&hi).flat_map(|(a, b)| [*a, *b]).collect();
    let ws: Vec<f64> = w.iter().flat_map(|&w| [w, w]).collect();
    let wall = NurbsSurface::new(
        around,
        up,
        Net::new(9, 2, pts).unwrap(),
        Some(Net::new(9, 2, ws).unwrap()),
    )
    .unwrap();
    let iso = |axis, t| Curve::Nurbs(Arc::new(wall.iso(axis, t).unwrap()));
    let cap = |z: f64| {
        Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, z),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ))
    };
    let edge = |curve, to, ends| SplineEdge {
        curve,
        interval: Extent1d::new(0.0, to).unwrap(),
        ends,
        accuracy: None,
    };
    let (f, b) = (Sense::Forward, Sense::Reversed);
    let body = SplineBody {
        collapsed: Vec::new(),
        points: vec![Point3::new(r, 0.0, 0.0), Point3::new(r, 0.0, h)],
        edges: vec![
            edge(iso(ParamAxis::V, 0.0), 4.0, [0, 0]),
            edge(iso(ParamAxis::V, 1.0), 4.0, [1, 1]),
            edge(iso(ParamAxis::U, 0.0), 1.0, [0, 1]),
        ],
        faces: vec![
            SplineFace {
                // a procedural face takes no fit: its iso lines, stated
                pcurves: if extruded {
                    use scx_curve::{Curve2, Line2};
                    use scx_make::SplinePcurve;
                    use scx_num::vector2d::{Point2, Vec2};
                    let line = |edge, sense, o: [f64; 2], d: [f64; 2], to| SplinePcurve {
                        edge,
                        sense,
                        pcurve: Curve2::Line(
                            Line2::new(Point2::new(o[0], o[1]), Vec2::new(d[0], d[1])).unwrap(),
                        ),
                        interval: Extent1d::new(0.0, to).unwrap(),
                    };
                    vec![
                        line(0, f, [0.0, 0.0], [1.0, 0.0], 4.0),
                        line(2, f, [4.0, 0.0], [0.0, 1.0], 1.0),
                        line(1, b, [0.0, 1.0], [1.0, 0.0], 4.0),
                        line(2, b, [0.0, 0.0], [0.0, 1.0], 1.0),
                    ]
                } else {
                    Vec::new()
                },
                surface: if extruded {
                    let rim = iso(ParamAxis::V, 0.0);
                    let x = scx_surface::Extrusion::new(
                        &rim,
                        Extent1d::new(0.0, 4.0).unwrap(),
                        Vec3::new(0.0, 0.0, h),
                        Extent1d::new(0.0, 1.0).unwrap(),
                    )
                    .unwrap();
                    Surface::Procedural(Arc::new(scx_surface::Procedural::new(x).unwrap()))
                } else {
                    Surface::Nurbs(Arc::new(wall.clone()))
                },
                front: f,
                loops: vec![vec![(0, f), (2, f), (1, b), (2, b)]],
            },
            SplineFace {
                pcurves: Vec::new(),
                surface: cap(0.0),
                front: b,
                loops: vec![vec![(0, f)]],
            },
            SplineFace {
                pcurves: Vec::new(),
                surface: top.unwrap_or_else(|| cap(h)),
                front: f,
                loops: vec![vec![(1, f)]],
            },
        ],
        kind: BodyKind::Solid,
    };
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let made = spline_body(&body, &cx).unwrap();
    let face = made.faces.faces[0];
    (made.body, face)
}

/// `turned` is `b` again: [`valid`] with the same [`measure`]s ([`agree`], the same counts
/// where `counts`) for the B-spline wall. On the extruded wall the check leaves the radial order at the procedural face's
/// edges undecided (`Enclosure`) on the input as well, so there each finds nothing wrong
/// and leaves no more undecided than the input and the edges it gained, and the volume and area agree within the
/// mass errors.
fn same_wall(b: &Brep, turned: &Brep, extruded: bool, counts: bool) -> Result<(), String> {
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_mass::{MassSpec, RelAccuracy};
    use scx_num::budget::Budget;
    if !extruded {
        valid(turned)?;
        agree(&measure(b)?, &measure(turned)?, 0.0, counts)?;
        return Ok(());
    }
    let judge = |body: &Brep| -> Result<(usize, scx_mass::Mass), String> {
        let (d, settings, stop) = (doc(), Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(body, &mut cx, scx_check::Scope::Import)
            .map_err(|e| format!("check: {e:?}"))?;
        if !found.list.is_empty() {
            return Err(format!("check: {:?}", found.list));
        }
        let m = scx_mass::mass(
            body,
            &MassSpec::new(RelAccuracy::new(1e-9).map_err(|e| format!("{e:?}"))?),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &stop,
        )
        .map_err(|e| format!("mass: {e:?}"))?;
        Ok((found.undecided.len(), m))
    };
    let ((was, a), (now, t)) = (judge(b)?, judge(turned)?);
    // One undecided order per edge of the procedural face at most: a lifted seam's end
    // splits a rim's arc, one edge more.
    let grown = turned.edges().count().saturating_sub(b.edges().count());
    if now > was + grown || (counts && grown > 0) {
        return Err(format!(
            "{now} undecided, the input {was}, {grown} edges more"
        ));
    }
    if (a.volume - t.volume).abs() > a.error.volume + t.error.volume
        || (a.area - t.area).abs() > a.error.area + t.error.area
    {
        return Err(format!(
            "volume {} area {}, the input's {} {}",
            t.volume, t.area, a.volume, a.area
        ));
    }
    Ok(())
}

/// #19691 (the pin's `spline_seam_in_gap`): a closed B-spline wall's seam moves in the
/// parameter, the net cut at the new place and joined on the old seam. Its loops leave the
/// whole period free, so the seam stays ([`SeamRoom::Clear`]); moved a quarter round, the
/// seam is the iso line through `(0, 5)`, its vertices and the rims started there, every id
/// kept, the body valid with the same measures. The move back leaves no change.
#[test]
fn a_closed_spline_walls_seam_moves_in_the_parameter_and_back() {
    moves_in_the_parameter_and_back(false);
}

/// #19691, the extrusion arm of the pin's `spline_seam_at`: the wall of
/// [`a_closed_spline_walls_seam_moves_in_the_parameter_and_back`] as the extrusion of its
/// bottom rim. The generator's seam moves with the net, and the extrusion is made again on it.
#[test]
fn an_extruded_spline_walls_seam_moves_in_the_parameter_and_back() {
    moves_in_the_parameter_and_back(true);
}

fn moves_in_the_parameter_and_back(extruded: bool) {
    use scx_brep::seam::Gap;
    let (b, face) = spline_cylinder_as(extruded);
    assert!(matches!(
        seam_room(&b, face, &Region::Loops),
        Ok(SeamRoom::Clear { .. })
    ));
    assert!(seam_frame(b.face(face).unwrap().surface(), face).is_err());
    let room = SeamRoom::Turn {
        by: 0.25,
        gap: Gap::WHOLE,
    };
    let mut d = b.edit();
    let t = turn_seam(&mut d, face, &room, &doc()).unwrap();
    // The seam and the two rims.
    assert_eq!(t.edges().len(), 3);
    let (turned, changes) = d
        .finish_checking_all(&doc())
        .unwrap_or_else(|u| panic!("{}", u.cause));
    same_wall(&b, &turned, extruded, true).unwrap();
    assert_eq!(
        matches!(
            turned.face(face).unwrap().surface(),
            scx_surface::Surface::Procedural(_)
        ),
        extruded
    );
    let ids = |b: &Brep| {
        let edges: Vec<_> = b.edges().map(scx_brep::Edge::id).collect();
        let vertices: Vec<_> = b.vertices().map(scx_brep::Vertex::id).collect();
        (edges, vertices)
    };
    assert_eq!(ids(&b), ids(&turned));
    for (id, ..) in t.edges() {
        assert!(changes.edges.touch(*id).is_some(), "{id:?}");
    }
    for v in turned.vertices() {
        let p = v.point();
        assert!(p.x.abs() < 1e-12 && (p.y - 5.0).abs() < 1e-12, "{p:?}");
    }
    let mut d = b.edit();
    let t = turn_seam(&mut d, face, &room, &doc()).unwrap();
    assert_eq!(turn_back(&mut d, &[t], &doc()).unwrap().back, vec![face]);
    let (_, changes) = d.finish_checking_all(&doc()).unwrap();
    assert!(changes.is_empty(), "{changes:?}");
}

/// #19691: a hole through a closed B-spline wall beside its seam leaves the widest gap on the
/// far side; the seam moves into it, clear of the hole, valid with the same measures, and
/// [`Region::Loops`] finds it clear after.
#[test]
fn a_closed_spline_walls_seam_moves_clear_of_a_hole() {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    let (b, face) = spline_cylinder();
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    // A pin r 0.5 along +Y through x = 4, z = 2: through the wall at about 37 degrees
    // either side of the seam, the gap between them over the seam the narrower.
    let frame = Frame::new(
        Point3::new(4.0, -10.0, 2.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let pin = scx_make::cylinder(&frame, Length::from_mm(0.5), Length::from_mm(20.0), &mut cx)
        .unwrap()
        .body;
    let holed = boolean(&b, &pin, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let before = measure(&holed).unwrap();
    let room = seam_room(&holed, face, &Region::Loops).unwrap();
    assert!(matches!(room, SeamRoom::Turn { .. }), "{room:?}");
    let mut dr = holed.edit();
    turn_seam(&mut dr, face, &room, &doc()).unwrap();
    let turned = dr
        .finish_checking_all(&doc())
        .unwrap_or_else(|u| panic!("{}", u.cause))
        .0;
    valid(&turned).unwrap();
    agree(&before, &measure(&turned).unwrap(), 0.0, true).unwrap();
    assert!(matches!(
        seam_room(&turned, face, &Region::Loops),
        Ok(SeamRoom::Clear { .. })
    ));
}

/// The spline cylinder ([`spline_cylinder`]) less a notch r 0.6 x 2 in its top rim at each of
/// `at` degrees.
fn notched_spline(at: &[f64]) -> (Brep, scx_brep::FaceId) {
    notched_spline_as(false, at)
}

/// [`notched_spline`] on [`spline_cylinder_as`].
fn notched_spline_as(extruded: bool, at: &[f64]) -> (Brep, scx_brep::FaceId) {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    let (mut b, face) = spline_cylinder_as(extruded);
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    for a in at {
        let (s, c) = scx_num::fmath::sin_cos(a.to_radians());
        let frame = Frame::new(
            Point3::new(5.0 * c, 5.0 * s, 3.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let notch = scx_make::cylinder(&frame, Length::from_mm(0.6), Length::from_mm(2.0), &mut cx)
            .unwrap()
            .body;
        b = boolean(&b, &notch, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
    }
    (b, face)
}

/// #19691: a closed B-spline wall's seam that ends between two arcs of a notched rim slides
/// along them clear of the notch, either way round, as a cylinder's does (PF610). The arcs
/// become the moved net's iso lines meeting at the new place; every id stays, the body stays
/// valid with the same measures, and the move back leaves no change. [`Region::Loops`]
/// still refuses such a face.
#[test]
fn a_closed_spline_walls_seam_on_a_notched_rim_slides_clear_and_back() {
    slides_clear_and_back(false);
}

/// #19691: [`a_closed_spline_walls_seam_on_a_notched_rim_slides_clear_and_back`] on the
/// extruded wall.
#[test]
fn an_extruded_spline_walls_seam_on_a_notched_rim_slides_clear_and_back() {
    slides_clear_and_back(true);
}

fn slides_clear_and_back(extruded: bool) {
    for at in [
        vec![10.0],
        vec![-10.0],
        vec![10.0, -25.0],
        vec![10.0, 180.0],
    ] {
        let what = format!("notches at {at:?}, extruded {extruded}");
        let (b, face) = notched_spline_as(extruded, &at);
        assert!(
            matches!(
                seam_room(&b, face, &Region::Loops),
                Err(SeamError::SeamShape { .. })
            ),
            "{what}"
        );
        let room = seam_room(&b, face, &Region::Features).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(matches!(room, SeamRoom::Turn { .. }), "{what}: {room:?}");
        let mut d = b.edit();
        let t = turn_seam(&mut d, face, &room, &doc()).unwrap_or_else(|e| panic!("{what}: {e}"));
        // The seam, the bottom rim and the top rim's two arcs.
        assert_eq!(t.edges().len(), 4, "{what}");
        let (turned, _) = d
            .finish_checking_all(&doc())
            .unwrap_or_else(|u| panic!("{what}: {}", u.cause));
        same_wall(&b, &turned, extruded, true).unwrap_or_else(|e| panic!("{what}: {e}"));
        let ids = |b: &Brep| {
            let edges: Vec<_> = b.edges().map(scx_brep::Edge::id).collect();
            let vertices: Vec<_> = b.vertices().map(scx_brep::Vertex::id).collect();
            (edges, vertices)
        };
        assert_eq!(ids(&b), ids(&turned), "{what}");
        assert!(
            matches!(
                seam_room(&turned, face, &Region::Features),
                Ok(SeamRoom::Clear { .. })
            ),
            "{what}"
        );
        let mut d = b.edit();
        let t = turn_seam(&mut d, face, &room, &doc()).unwrap();
        assert_eq!(turn_back(&mut d, &[t], &doc()).unwrap().back, vec![face]);
        let (_, changes) = d.finish_checking_all(&doc()).unwrap();
        assert!(changes.is_empty(), "{what}: {changes:?}");
    }
}

/// #19691: a move that would carry a closed B-spline wall's seam end past the two arcs it
/// ends between (from the notch at 10 degrees round to the one at -25, the half turn lies
/// on the rim's other arc) is refused, and the draft is left as it was.
#[test]
fn a_closed_spline_walls_seam_is_not_slid_past_its_arcs() {
    use scx_brep::seam::Gap;
    let (b, face) = notched_spline(&[10.0, -25.0]);
    let room = SeamRoom::Turn {
        by: 0.5,
        gap: Gap::WHOLE,
    };
    let mut d = b.edit();
    let refused = turn_seam(&mut d, face, &room, &doc()).unwrap_err();
    assert!(matches!(refused, SeamError::Crossing { .. }), "{refused}");
    assert!(d.finish_checking_all(&doc()).unwrap().1.is_empty());
}

/// #19691 with #24728's lift: a closed B-spline wall whose seam ends on the floor of a notch
/// cut over it (the notch at 0 or 3 degrees either way, alone or with a second at 180) moves
/// off the floor onto the top rim's arc at its new place, as a cone's seam leaves a dip. The
/// body stays valid with the same measures and its seam clear; the turn back carries the
/// end back to the floor and joins the rim's arc again: the input's ids and measures, the
/// seam on the floor. [`Region::Loops`] still refuses such a face.
#[test]
fn a_closed_spline_walls_seam_on_a_notch_floor_lifts_onto_the_rim_and_back() {
    lifts_onto_the_rim_and_back(false);
}

/// [`a_closed_spline_walls_seam_on_a_notch_floor_lifts_onto_the_rim_and_back`] on the
/// extruded wall.
#[test]
fn an_extruded_spline_walls_seam_on_a_notch_floor_lifts_onto_the_rim_and_back() {
    lifts_onto_the_rim_and_back(true);
}

fn lifts_onto_the_rim_and_back(extruded: bool) {
    let ids = |b: &Brep| {
        let edges: Vec<_> = b.edges().map(scx_brep::Edge::id).collect();
        let vertices: Vec<_> = b.vertices().map(scx_brep::Vertex::id).collect();
        (edges, vertices)
    };
    for at in [vec![0.0], vec![3.0], vec![-3.0], vec![0.0, 180.0]] {
        let what = format!("notches at {at:?}, extruded {extruded}");
        let (b, face) = notched_spline_as(extruded, &at);
        assert!(
            matches!(
                seam_room(&b, face, &Region::Loops),
                Err(SeamError::SeamShape { .. })
            ),
            "{what}"
        );
        let room = seam_room(&b, face, &Region::Features).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(matches!(room, SeamRoom::Turn { .. }), "{what}: {room:?}");
        let mut d = b.edit();
        let t = turn_seam(&mut d, face, &room, &doc()).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(t.lifted() && t.slid() && !t.carried_whole(), "{what}");
        let (turned, _) = d
            .finish_checking_all(&doc())
            .unwrap_or_else(|u| panic!("{what}: {}", u.cause));
        same_wall(&b, &turned, extruded, false).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(
            matches!(
                seam_room(&turned, face, &Region::Features),
                Ok(SeamRoom::Clear { .. })
            ),
            "{what}"
        );
        let mut d = turned.edit();
        assert_eq!(
            turn_back(&mut d, &[t], &doc()).unwrap().back,
            vec![face],
            "{what}"
        );
        let (back, _) = d
            .finish_checking_all(&doc())
            .unwrap_or_else(|u| panic!("{what}: {}", u.cause));
        same_wall(&b, &back, extruded, true).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(ids(&back), ids(&b), "{what}");
        assert!(
            matches!(
                seam_room(&back, face, &Region::Loops),
                Err(SeamError::SeamShape { .. })
            ),
            "{what}: the seam is back on the floor"
        );
    }
}

/// PF1620 (extrusions): the extruded wall of [`spline_cylinder_as`] under a flat B-spline
/// cap (a bilinear patch over `[-6, 6]^2` at `z = 4`, the top rim its loop): the wall
/// against the cap has no closed form, so the full check asks the general intersector. A
/// procedural extrusion is asked as its net (the definition's exact rational image, within
/// `Procedural::bound` of it), as the B-spline wall itself is: nothing undecided on either,
/// where the extrusion's pair with the cap was refused `SsiRefused`, `Procedural` before.
#[test]
fn an_extruded_wall_under_a_spline_cap_checks_clean() {
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;
    use std::sync::Arc;
    let lin = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [-6.0, -6.0, 4.0],
        [-6.0, 6.0, 4.0],
        [6.0, -6.0, 4.0],
        [6.0, 6.0, 4.0],
    ];
    let flat = NurbsSurface::new(lin(), lin(), Net::new(2, 2, pts).unwrap(), None).unwrap();
    for extruded in [false, true] {
        let top = Surface::Nurbs(Arc::new(flat.clone()));
        let (body, _) = spline_cylinder_topped(extruded, Some(top));
        let (d, settings, stop) = (doc(), Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(
            found.list.is_empty(),
            "extruded {extruded}: {:?}",
            found.list
        );
        assert!(
            found.undecided.is_empty(),
            "extruded {extruded}: {:?}",
            found.undecided
        );
        assert_eq!(found.class, scx_check::Class::Solid, "extruded {extruded}");
    }
}
