// Written for solidcorex. Apache-2.0.
//! `replace_faces` (research 78 LO3): closed-form volumes after a replacement, the result
//! held to the check by the test, and each refusal by name.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId, VertexId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_local::{
    GapCause, LocalCause, LocalError, LocalRefusal, ReplaceRefusal, ReplaceUnsupported, Replaced,
    replace_faces,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Plane, Surface};

use core::f64::consts::PI;
use std::sync::Arc;

use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame_at(z: f64, up: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, up),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn replace(b: &Brep, with: &[(FaceId, Surface)]) -> Result<Done<Replaced>, LocalError> {
    with_cx(|cx| replace_faces(b, with, cx))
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

/// The check's class, applied by the test (the operation does not run it).
fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// A 10 x 10 x 10 block.
fn block() -> scx_make::Made<scx_make::BlockFaces> {
    scx_make::block(
        &frame_at(0.0, 1.0),
        [mm(10.0); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
}

/// A cylinder of radius 5 and height 10.
fn cylinder() -> scx_make::Made<scx_make::CylinderFaces> {
    scx_make::cylinder(
        &frame_at(0.0, 1.0),
        mm(5.0),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
}

fn plane(z: f64, up: f64) -> Surface {
    Surface::Plane(Plane::new(frame_at(z, up)))
}

#[test]
fn box_top_to_a_parallel_plane() {
    for d in [3.0, -4.0, 0.5] {
        let m = block();
        let done = replace(&m.body, &[(m.faces.top, plane(10.0 + d, 1.0))]).unwrap();
        close(vol(&done.body), 100.0 * (10.0 + d));
        assert_eq!(class(&done.body), Class::Solid);
        // The SSI calls: one per edge of the top; the vertex hits: one per corner. The rest is what
        // they took past their number, and the reading of the new loops.
        assert_eq!(done.report.work, 4 + 4 + 40, "work for d = {d}");
        assert_eq!(done.body.faces().len(), 6);
        assert_eq!(done.body.edges().len(), 12);
    }
}

/// A face asked to take the surface it already has changes nothing: the rest is replaced as
/// if it were not asked and it is named by a `PickNotHonoured` warning (row PF3129, 07 §12
/// rule 4), never skipped in silence. Asked alone, the body comes back as it was, named.
#[test]
fn a_face_given_its_own_surface_is_named() {
    let m = block();
    let side = m.faces.sides[0];
    let own = m.body.face(side).unwrap().surface().clone();
    let named = |done: &Done<Replaced>| -> Vec<scx_brep::op::Warning> {
        done.report
            .warnings
            .iter()
            .copied()
            .filter(|w| matches!(w.kind, scx_brep::op::WarningKind::PickNotHonoured { .. }))
            .collect()
    };
    let want = [scx_brep::op::Warning {
        entity: scx_brep::Entity::Face(side),
        kind: scx_brep::op::WarningKind::PickNotHonoured {
            why: scx_brep::op::NotHonoured::SurfaceUnchanged,
        },
    }];
    let both = replace(
        &m.body,
        &[(m.faces.top, plane(13.0, 1.0)), (side, own.clone())],
    )
    .unwrap();
    let top = replace(&m.body, &[(m.faces.top, plane(13.0, 1.0))]).unwrap();
    assert_eq!(named(&both), want);
    assert!(named(&top).is_empty());
    close(vol(&both.body), vol(&top.body));
    let full = with_cx(|cx| scx_check::check(&both.body, cx, Scope::Full)).unwrap();
    assert!(full.is_clean(), "{full:?}");
    let alone = replace(&m.body, &[(side, own)]).unwrap();
    assert_eq!(named(&alone), want);
    close(vol(&alone.body), 1000.0);
}

/// A face asked twice with one surface is one pick (row PF3132, 07 §12 rule 5): replaced
/// as if asked once, and asked with its own surface twice it is named once. Asked with two
/// surfaces it is two requests for one face: refused, `Repeated`.
#[test]
fn a_face_asked_twice_is_one_pick() {
    let m = block();
    let (top, side) = (m.faces.top, m.faces.sides[0]);
    let own = m.body.face(side).unwrap().surface().clone();
    let once = replace(&m.body, &[(top, plane(13.0, 1.0)), (side, own.clone())]).unwrap();
    let twice = replace(
        &m.body,
        &[
            (top, plane(13.0, 1.0)),
            (side, own.clone()),
            (top, plane(13.0, 1.0)),
            (side, own),
        ],
    )
    .unwrap();
    assert_eq!(twice.report.warnings, once.report.warnings);
    assert_eq!(vol(&twice.body), vol(&once.body));
    let e = replace(&m.body, &[(top, plane(13.0, 1.0)), (top, plane(12.0, 1.0))]).unwrap_err();
    assert!(
        matches!(
            e,
            LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::Repeated { face }))
                if face == top
        ),
        "{e:?}"
    );
}

#[test]
fn box_top_with_its_normal_turned_is_oriented_by_the_old_face() {
    let m = block();
    let done = replace(&m.body, &[(m.faces.top, plane(12.0, -1.0))]).unwrap();
    close(vol(&done.body), 1200.0);
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn box_top_and_a_side_together() {
    let m = block();
    let side = m.faces.sides[0];
    let s = m.body.face(side).unwrap().surface().clone();
    // The side moved out by 2 along its own normal.
    let Surface::Plane(p) = &s else { panic!() };
    let f = p.frame();
    let n = f.z().as_vec();
    let moved = Frame::new(f.origin() + n * 2.0, n, f.x().as_vec()).unwrap();
    let done = replace(
        &m.body,
        &[
            (m.faces.top, plane(13.0, 1.0)),
            (side, Surface::Plane(Plane::new(moved))),
        ],
    )
    .unwrap();
    close(vol(&done.body), 10.0 * 12.0 * 13.0);
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn cylinder_to_a_larger_radius() {
    for r in [7.5, 3.0] {
        let m = cylinder();
        let wall =
            Surface::Cylinder(Cylinder::new(frame_at(0.0, 1.0), mm(r), Sense::Forward).unwrap());
        let done = replace(&m.body, &[(m.faces.wall, wall)]).unwrap();
        close(vol(&done.body), PI * r * r * 10.0);
        assert_eq!(class(&done.body), Class::Solid);
        // Two rim sections; two vertex hits (the seam ruling on each cap). The rest as on the box.
        assert_eq!(done.report.work, 2 + 2 + 4, "work for r = {r}");
    }
}

/// The pin's `a_cylinder_given_a_wider_cylinder_with_its_seam_turned_is_built_on_its_own_parameters`
/// (#28437): the wall given a coaxial cylinder of radius 7.5 whose seam is turned 1 rad about
/// the axis builds the wider cylinder, `pi 7.5^2 10`.
#[test]
fn cylinder_to_a_larger_radius_with_its_seam_turned() {
    let m = cylinder();
    let turned = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(scx_num::fmath::cos(1.0), scx_num::fmath::sin(1.0), 0.0),
    )
    .unwrap();
    let wall = Surface::Cylinder(Cylinder::new(turned, mm(7.5), Sense::Forward).unwrap());
    let done = replace(&m.body, &[(m.faces.wall, wall)]).unwrap();
    close(vol(&done.body), PI * 7.5 * 7.5 * 10.0);
    assert_eq!(class(&done.body), Class::Solid);
}

/// The pin's `a_hole_wall_given_a_coaxial_cylinder_of_another_radius_is_built_on_its_own_parameters`
/// (#28437): a 10 x 10 x 2 plate with a hole of radius 2 at (5, 5), its wall (a full turn,
/// facing the axis) given the coaxial cylinder of radius 3 or 1.5, is the plate less the new
/// hole, `200 - 2 pi r^2`.
#[test]
fn a_hole_wall_to_another_radius() {
    let doc = Document::default();
    let plate = scx_make::block(
        &frame_at(0.0, 1.0),
        [mm(10.0), mm(10.0), mm(2.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let axis = Frame::new(
        Point3::new(5.0, 5.0, -1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let hole = scx_make::cylinder(&axis, mm(2.0), mm(4.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let holed = with_cx(|cx| {
        scx_boolean::boolean(&plate, &hole, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let (wall, sense) = holed
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some((f.id(), c.sense())),
            _ => None,
        })
        .unwrap();
    for r in [3.0, 1.5] {
        let given = Surface::Cylinder(Cylinder::new(axis, mm(r), sense).unwrap());
        let done = replace(&holed, &[(wall, given)]).unwrap_or_else(|e| panic!("{r}: {e:?}"));
        close(vol(&done.body), 200.0 - 2.0 * PI * r * r);
        assert_eq!(class(&done.body), Class::Solid, "{r}");
    }
}

/// The two ends use interior parameters of the cutter's seam. Losing
/// its interval used to leave an unbounded face on a successful edit.
#[test]
fn replacing_a_translated_bore_keeps_the_trimmed_seam() {
    let b = block().body;
    let axis = Frame::new(Point3::new(5., 5., -5.), Vec3::Z, Vec3::X).unwrap();
    let drill = with_cx(|cx| {
        scx_make::cylinder(&axis, mm(1.5), mm(20.), cx)
            .unwrap()
            .body
    });
    let cut = with_cx(|cx| {
        scx_boolean::boolean(&b, &drill, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let wall = cut
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let moved = wall
        .surface()
        .transformed(&scx_num::math::Affine::translation(Vec3::X * 2.))
        .unwrap()
        .0;
    let out = replace(&cut, &[(wall.id(), moved)]).unwrap();
    let check = with_cx(|cx| scx_check::check(&out.body, cx, Scope::Full).unwrap());
    assert!(check.is_clean() && check.class == Class::Solid);
    close(vol(&out.body), 1000. - 10. * PI * 1.5 * 1.5);
}

#[test]
fn cylinder_cap_moved() {
    let m = cylinder();
    let done = replace(&m.body, &[(m.faces.top, plane(14.0, 1.0))]).unwrap();
    close(vol(&done.body), PI * 25.0 * 14.0);
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn cylinder_wall_to_a_frustum() {
    // Radius 5 at z = 0 narrowing to 3 at z = 10.
    let m = cylinder();
    let a = scx_num::fmath::atan(-0.2);
    let wall = Surface::Cone(Cone::new(frame_at(0.0, 1.0), mm(5.0), a, Sense::Forward).unwrap());
    let done = replace(&m.body, &[(m.faces.wall, wall)]).unwrap();
    let want = PI * 10.0 / 3.0 * (25.0 + 15.0 + 9.0);
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn own_surface_is_no_change() {
    let m = block();
    let own = m.body.face(m.faces.top).unwrap().surface().clone();
    let done = replace(&m.body, &[(m.faces.top, own)]).unwrap();
    assert_eq!(done.report.work, 0);
    close(vol(&done.body), 1000.0);
}

#[test]
fn top_below_the_bottom_does_not_close() {
    let m = block();
    let e = replace(&m.body, &[(m.faces.top, plane(-5.0, 1.0))]).unwrap_err();
    let LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose {
        cause: GapCause::EdgeVanishes { edge },
        ..
    })) = e
    else {
        panic!("{e:?}");
    };
    // An upright edge: it stands on neither end, and its new top is below its foot.
    let edge = m.body.edge(edge).unwrap();
    assert!((edge.start().point().z - edge.end().point().z).abs() > 1.0);
}

#[test]
fn cone_past_its_apex() {
    // Apex at z = 5, between the caps.
    let m = cylinder();
    let a = scx_num::fmath::atan(-1.0);
    let wall = Surface::Cone(Cone::new(frame_at(0.0, 1.0), mm(5.0), a, Sense::Forward).unwrap());
    let e = replace(&m.body, &[(m.faces.wall, wall)]).unwrap_err();
    assert_eq!(
        e,
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::ConePastApex {
            face: m.faces.wall
        }))
    );
}

#[test]
fn cone_closing_the_top_rim() {
    // Apex exactly on the top cap: the top rim would shrink to a point.
    let m = cylinder();
    let a = scx_num::fmath::atan(-0.5);
    let wall = Surface::Cone(Cone::new(frame_at(0.0, 1.0), mm(5.0), a, Sense::Forward).unwrap());
    let e = replace(&m.body, &[(m.faces.wall, wall)]).unwrap_err();
    assert!(
        matches!(
            e,
            LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::ClosesBand { .. }))
        ),
        "{e:?}"
    );
}

#[test]
fn seam_on_a_plane_opens() {
    let m = cylinder();
    let flat = Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(5.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap(),
    ));
    let e = replace(&m.body, &[(m.faces.wall, flat)]).unwrap_err();
    assert_eq!(
        e,
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::SeamOpens {
            face: m.faces.wall
        }))
    );
}

#[test]
fn a_nurbs_top_raised_is_the_taller_block() {
    // The top given the NURBS image of the plane z = 12 over [-20, 20]^2: its edges are
    // traced (the general method) and its pcurves fitted (LO3n).
    let m = block();
    let Surface::Plane(p) = plane(12.0, 1.0) else {
        panic!()
    };
    let over = Extent2d::from_intervals(
        Extent1d::new(-20.0, 20.0).unwrap(),
        Extent1d::new(-20.0, 20.0).unwrap(),
    );
    let n = Surface::Nurbs(Arc::new(p.to_nurbs(&over).unwrap()));
    let done = replace(&m.body, &[(m.faces.top, n)]).unwrap();
    close(vol(&done.body), 1200.0);
    assert_eq!(class(&done.body), Class::Solid);
    assert!(done.report.work > 0);
}

/// A biquadratic Bezier patch over the square `[0, 10]^2` at height `h`: `x` and `y`
/// linear in `u` and `v`, and `z = h + c B1(u) B1(v)` with `B1(t) = 2t(1 - t)`, its middle
/// control point raised by `c`. It lies on the square's sides at `z = h`.
fn bump(h: f64, c: f64) -> Surface {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..3_u8 {
        for j in 0..3_u8 {
            let z = if i == 1 && j == 1 { h + c } else { h };
            pts.push([5.0 * f64::from(i), 5.0 * f64::from(j), z]);
        }
    }
    let net = Net::new(3, 3, pts).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
}

#[test]
fn a_bezier_top_adds_its_closed_form_volume() {
    // Over the unit square the bump's height above h integrates to c (1/3)^2: the block
    // gains 100 c / 9.
    let m = block();
    let c = 3.0;
    let done = replace(&m.body, &[(m.faces.top, bump(10.0, c))]).unwrap();
    close(vol(&done.body), 100.0 * (10.0 + c / 9.0));
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn a_bspline_face_replaced_by_its_parallel_copy_moves_the_volume_by_its_area() {
    // The bump top made first, then given its copy moved by d along z: the sides' edges
    // with it are met again, and the volume changes by the square's area times d.
    let m = block();
    let c = 3.0;
    let first = replace(&m.body, &[(m.faces.top, bump(10.0, c))]).unwrap();
    let before = vol(&first.body);
    for d in [2.0, -1.5] {
        let done = replace(&first.body, &[(m.faces.top, bump(10.0 + d, c))]).unwrap();
        close(vol(&done.body) - before, 100.0 * d);
        assert_eq!(class(&done.body), Class::Solid);
    }
}

/// The block with its x = 10 side on that plane's NURBS image over exactly the face's own
/// uv box: a surface that ends at the face's edges, fitted pcurves on it.
fn block_with_a_nurbs_side() -> (scx_make::Made<scx_make::BlockFaces>, Brep) {
    let m = block();
    let side = m.faces.sides[1];
    let face = m.body.face(side).unwrap();
    let s = face.surface().clone();
    let Surface::Plane(p) = &s else { panic!() };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let uvs: Vec<_> = face
        .uses()
        .map(|u| {
            s.invert(u.start().point(), None, None, &mut budget, &stop)
                .unwrap()
                .foot()
                .at
        })
        .collect();
    let over = Extent2d::from_intervals(
        Extent1d::hull(uvs.iter().map(|q| q.x)).unwrap(),
        Extent1d::hull(uvs.iter().map(|q| q.y)).unwrap(),
    );
    let n = Surface::Nurbs(Arc::new(p.to_nurbs(&over).unwrap()));
    let doc = Document::default();
    let mut d = m.body.edit();
    d.face_mut(side).unwrap().surface = n;
    d.write_pcurves_fitting(side, &doc, scx_brep::op::Proofs::Prove, &mut budget, &stop)
        .unwrap();
    let b = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    (m, b)
}

#[test]
fn a_nurbs_side_is_extended_to_meet_a_raised_top() {
    // The top raised to z = 13 leaves the side's NURBS domain (z up to 10): the side is
    // continued past it (LO1) and keeps the continued surface, its new edge on it.
    let (m, b) = block_with_a_nurbs_side();
    assert_eq!(class(&b), Class::Solid);
    let done = replace(&b, &[(m.faces.top, plane(13.0, 1.0))]).unwrap();
    close(vol(&done.body), 1300.0);
    assert_eq!(class(&done.body), Class::Solid);
    // Lowered to z = 7 the side's new edges stay on its own domain: it keeps its surface.
    let side = m.faces.sides[1];
    let lowered = replace(&b, &[(m.faces.top, plane(7.0, 1.0))]).unwrap();
    close(vol(&lowered.body), 700.0);
    assert_eq!(class(&lowered.body), Class::Solid);
    assert_eq!(
        lowered.body.face(side).unwrap().surface(),
        b.face(side).unwrap().surface()
    );
}

/// Row PF3905 (26766's cabin block, the R40 round's E33): [`block_with_a_nurbs_side`] with a
/// collapsed edge on the NURBS side at its corner `(10, 10, 10)`, used after the use that
/// arrives there, as a record keeps a trim edge shorter than the resolution. The side's net
/// is flat and collapses nowhere: the edge is a pole of no surface.
fn block_with_a_collapsed_trim_edge() -> (scx_make::Made<scx_make::BlockFaces>, Brep) {
    let (m, b) = block_with_a_nurbs_side();
    let side = m.faces.sides[1];
    let corner = Point3::new(10.0, 10.0, 10.0);
    let face = b.face(side).unwrap();
    let s = face.surface().clone();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let uv = s
        .invert(corner, None, None, &mut budget, &stop)
        .unwrap()
        .foot()
        .at;
    let at = face
        .uses()
        .position(|u| u.end().point().distance(corner) <= 1e-12)
        .unwrap();
    let top = face.uses().nth(at).unwrap().end().id();
    let doc = Document::default();
    let mut d = b.edit();
    let trim = d
        .add_edge(scx_brep::EdgeGeom::new(EdgeShape::Collapsed, [top, top]))
        .unwrap();
    d.edit_face(side, |rec| {
        rec.loops.first_mut().unwrap().uses.insert(
            at + 1,
            scx_brep::EdgeUse::new(trim, Sense::Forward, scx_brep::UseGeom::Point(uv)),
        );
    })
    .unwrap();
    (m, d.finish(&doc).map_err(|u| u.cause).unwrap().0)
}

/// Row PF3905: a collapsed edge that is a pole of none of its faces' surfaces (a trim edge
/// shorter than the resolution) goes when its vertex moves, and the vertex is met as any
/// other: the top lowered to `z = 7` or raised to `z = 13` gives the block of that height, with
/// the edge gone. It used to be refused `Collapsed`, the edge taken for a pole that the new
/// surfaces leave.
#[test]
fn a_collapsed_trim_edge_that_is_no_pole_goes_with_its_moved_vertex() {
    let (m, b) = block_with_a_collapsed_trim_edge();
    let collapsed = |b: &Brep| {
        b.edges()
            .filter(|e| matches!(e.geometry().shape, EdgeShape::Collapsed))
            .count()
    };
    assert_eq!(collapsed(&b), 1);
    for h in [7.0, 13.0] {
        let done = replace(&b, &[(m.faces.top, plane(h, 1.0))]).unwrap();
        close(vol(&done.body), 100.0 * h);
        assert_eq!(class(&done.body), Class::Solid);
        assert_eq!(collapsed(&done.body), 0);
        assert_eq!(done.body.edges().len(), 12);
    }
}

#[test]
fn a_kept_nurbs_side_is_continued_by_its_reach_and_the_move() {
    // Row PT80c, the pin's local_extension_reach: the top raised by h = 3 meets the side's
    // plane h past the old edge (reach h) and stands h off it (shift h), so the side is
    // continued 2h = 6 past its face's box on every side, at the plane net's constant
    // chord speed: over y and z from -6 to 16 (before: one domain width, -10 to 20).
    let (m, b) = block_with_a_nurbs_side();
    let side = m.faces.sides[1];
    let done = replace(&b, &[(m.faces.top, plane(13.0, 1.0))]).unwrap();
    let s = done.body.face(side).unwrap().surface().clone();
    let Surface::Nurbs(_) = &s else {
        panic!("{s:?}")
    };
    let d = s.domain();
    let (scx_num::domain::ParamDomain::Bounded(u), scx_num::domain::ParamDomain::Bounded(v)) =
        (d.u, d.v)
    else {
        panic!()
    };
    let corners = [
        s.point(scx_num::vector2d::Point2::new(u.min(), v.min())),
        s.point(scx_num::vector2d::Point2::new(u.max(), v.max())),
    ];
    let (lo, hi) = (
        corners[0]
            .y
            .min(corners[1].y)
            .min(corners[0].z.min(corners[1].z)),
        corners[0]
            .y
            .max(corners[1].y)
            .max(corners[0].z.max(corners[1].z)),
    );
    assert!(
        (lo + 6.0).abs() < 1e-9 && (hi - 16.0).abs() < 1e-9,
        "{corners:?}"
    );
}

#[test]
fn a_tangent_meet_at_a_half_cylinder_end_has_its_closed_form_volume() {
    // The +x side replaced by a cylinder about a y-parallel axis at x = z = 5 of radius 5:
    // tangent to the top and the bottom along x = 5. The tangent edges are the closed-form
    // lines; their vertices are placed where they cross the y sides. The block keeps
    // x < 5 and gains the half disc: 10 (50 + 25 pi / 2).
    let m = block();
    let side = m.faces.sides[1];
    let axis = Frame::new(
        Point3::new(5.0, 0.0, 5.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl = Surface::Cylinder(Cylinder::new(axis, mm(5.0), Sense::Forward).unwrap());
    let done = replace(&m.body, &[(side, cyl)]).unwrap();
    close(vol(&done.body), 500.0 + 125.0 * PI);
    assert_eq!(class(&done.body), Class::Solid);
    for p in [Point3::new(5.0, 0.0, 10.0), Point3::new(5.0, 10.0, 0.0)] {
        assert!(done.body.vertices().any(|v| v.point().distance(p) <= 1e-9));
    }
}

#[test]
fn a_face_named_twice_is_refused() {
    let m = block();
    let e = replace(
        &m.body,
        &[
            (m.faces.top, plane(11.0, 1.0)),
            (m.faces.top, plane(12.0, 1.0)),
        ],
    )
    .unwrap_err();
    assert_eq!(
        e,
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::Repeated {
            face: m.faces.top
        }))
    );
}

#[test]
fn errors_are_the_crates_one_type_with_computed_kinds() {
    // A face the body does not hold is the crate's shared refusal, not a replace cause.
    let m = block();
    let nine = FaceId::from_raw(99);
    let e = replace(&m.body, &[(nine, plane(11.0, 1.0))]).unwrap_err();
    assert_eq!(e, LocalError::Refused(LocalRefusal::NoFace(nine)));
    assert_eq!(e.kind(), ErrorKind::Refused);
    // A procedural top (a NURBS one is answered since LO3n).
    let e = replace(&m.body, &[(m.faces.top, extruded_plane(12.0))]).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    assert_eq!(LocalError::Stopped.kind(), ErrorKind::Cancelled);
}

/// The plane `z = h` over `[-20, 20]^2` as a procedural surface: a line extruded.
fn extruded_plane(h: f64) -> Surface {
    let line =
        scx_curve::Line::new(Point3::new(-20.0, -20.0, h), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let e = scx_surface::Extrusion::new(
        &Curve::Line(line),
        Extent1d::new(0.0, 40.0).unwrap(),
        Vec3::new(0.0, 40.0, 0.0),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
    .unwrap();
    Surface::Procedural(Arc::new(scx_surface::Procedural::new(e).unwrap()))
}

#[test]
fn a_procedural_top_is_unsupported_by_name() {
    // The general method refuses procedural surfaces, so the replacement names the face
    // rather than guessing.
    let m = block();
    let s = extruded_plane(12.0);
    let top = m.faces.top;
    assert!(matches!(
        replace(&m.body, &[(top, s)]).unwrap_err(),
        LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::Procedural { face }))
            if face == top
    ));
}

/// A lone 4 x 3 sheet in the plane z = 0, its corner at the origin.
fn lone_sheet() -> (Brep, FaceId) {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let pts = [
        Point2::new(0.0, 0.0),
        Point2::new(4.0, 0.0),
        Point2::new(4.0, 3.0),
        Point2::new(0.0, 3.0),
    ];
    let segs = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let made =
        scx_make::sheet(&[region], &frame_at(0.0, 1.0), &mut PlainCx::new().cx(&doc)).unwrap();
    let face = *made.faces.faces.first().unwrap();
    (made.body, face)
}

/// A lone sheet face given a plane parallel to its own, the same way round, moves onto it
/// whole (the pin's `a_lone_lamina_face` and `moved_surface_on_own_frame`): each corner
/// moved along the normal by the planes' distance, the area kept, nothing met again.
#[test]
fn a_lone_sheet_face_moves_onto_a_parallel_plane() {
    for d in [2.5, -1.0] {
        let (b, g) = lone_sheet();
        let done = replace(&b, &[(g, plane(d, 1.0))]).unwrap();
        // the reading of its loop alone
        assert_eq!(done.report.work, 4);
        assert_eq!(done.body.faces().len(), 1);
        assert_eq!(done.body.edges().len(), 4);
        let mut corners: Vec<[f64; 3]> = done
            .body
            .vertices()
            .map(|v| {
                let p = v.point();
                [p.x, p.y, p.z]
            })
            .collect();
        corners.sort_by(|p, q| p.partial_cmp(q).unwrap());
        assert_eq!(
            corners,
            vec![[0.0, 0.0, d], [0.0, 3.0, d], [4.0, 0.0, d], [4.0, 3.0, d]]
        );
        let a = scx_mass::area(
            &done.body,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        close(a, 12.0);
    }
}

/// A lone sheet face given a plane turned the other way, or tilted, is not a move along its
/// normal: its open edges have no second face to meet the new plane with.
#[test]
fn a_lone_sheet_face_given_another_plane_is_refused() {
    let (b, g) = lone_sheet();
    let tilted = Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    for s in [plane(1.0, -1.0), tilted] {
        assert!(matches!(
            replace(&b, &[(g, s)]).unwrap_err(),
            LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::NonManifold { .. }))
        ));
    }
}

/// A lone 4 x 3 sheet on a bilinear net in the plane z = 0, raised at its middle by `c`
/// (flat when `c` is zero): its corner at the origin.
fn lone_net_sheet(c: f64) -> (Brep, FaceId) {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..3_u8 {
        for j in 0..3_u8 {
            let z = if i == 1 && j == 1 { c } else { 0.0 };
            pts.push([2.0 * f64::from(i), 1.5 * f64::from(j), z]);
        }
    }
    let net = NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap();
    let made = with_cx(|cx| scx_make::nurbs_sheet(net, None, cx)).unwrap();
    (made.body, made.faces)
}

/// A lone sheet face on a flat net given a plane parallel to the net's, the same way round,
/// moves onto it whole (the pin's `net_moved_translation`): its corners moved along the
/// normal onto the plane, which the face now lies on, and its area kept.
#[test]
fn a_lone_sheet_face_on_a_flat_net_moves_onto_a_parallel_plane() {
    for d in [2.5, -1.0] {
        let (b, g) = lone_net_sheet(0.0);
        let done = replace(&b, &[(g, plane(d, 1.0))]).unwrap();
        // the reading of its loop alone
        assert_eq!(done.report.work, 4);
        assert_eq!(done.body.faces().len(), 1);
        let face = done.body.faces().next().unwrap();
        assert!(matches!(face.surface(), Surface::Plane(_)));
        let mut corners: Vec<[f64; 3]> = done
            .body
            .vertices()
            .map(|v| {
                let p = v.point();
                [p.x, p.y, p.z]
            })
            .collect();
        corners.sort_by(|p, q| p.partial_cmp(q).unwrap());
        assert_eq!(
            corners,
            vec![[0.0, 0.0, d], [0.0, 3.0, d], [4.0, 0.0, d], [4.0, 3.0, d]]
        );
        let a = scx_mass::area(
            &done.body,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        close(a, 12.0);
    }
}

/// A lone sheet face on a net that is not flat, or on a flat net given a plane turned the
/// other way, is not a move along a normal: still refused at its open edges.
#[test]
fn a_lone_sheet_face_on_a_curved_or_turned_net_is_refused() {
    for (c, up) in [(0.5, 1.0), (0.0, -1.0)] {
        let (b, g) = lone_net_sheet(c);
        assert!(matches!(
            replace(&b, &[(g, plane(1.0, up))]).unwrap_err(),
            LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::NonManifold { .. }))
        ));
    }
}

/// The plane through (0, 0, `d`) whose normal leans from z toward y by `tilt` radians.
fn leaning(d: f64, tilt: f64) -> Surface {
    Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(0.0, 0.0, d),
            Vec3::new(0.0, scx_num::fmath::sin(tilt), scx_num::fmath::cos(tilt)),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ))
}

/// A lone sheet face, on a plane or a flat net, given a plane parallel to its own within the
/// resolution over the face (its normal off by rounding) is carried onto it: each corner
/// lies on the given plane within the resolution. Leaning by a thousandth over the 4 x 3
/// face, the plane is not parallel and is refused at the open edges.
#[test]
fn a_lone_sheet_face_given_a_plane_parallel_within_rounding_moves_onto_it() {
    let zone = Document::default().resolution().zone().mm();
    for (b, g) in [lone_sheet(), lone_net_sheet(0.0)] {
        let s = leaning(2.0, 1e-13);
        let Surface::Plane(p) = &s else {
            unreachable!()
        };
        let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
        let done = replace(&b, &[(g, s.clone())]).unwrap();
        assert_eq!(done.body.faces().len(), 1);
        assert_eq!(done.body.vertices().count(), 4);
        for v in done.body.vertices() {
            assert!((v.point() - o).dot(n).abs() <= zone, "{:?}", v.point());
        }
        assert!(matches!(
            replace(&b, &[(g, leaning(2.0, 1e-3))]).unwrap_err(),
            LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::NonManifold { .. }))
        ));
    }
}

/// The square pyramid over `[-5, 5]^2` with its apex at `(0, 0, 10)`, its faces planes, or
/// with `nets` each side a bilinear net with its far side collapsed onto the apex (a pole),
/// as the pin's `bicubic_pyramid` makes its sides; each pole a collapsed edge used along that
/// side, where the pin's loop jumps (PF2813).
fn pyramid(nets: bool) -> Brep {
    use scx_make::loft::{Section, loft_hull_to_point};
    use scx_num::vector2d::Point2;
    use scx_planar::Segment;
    let p = [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]];
    let sq: Vec<Segment> = p
        .iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect();
    let apex = Point3::new(0.0, 0.0, 10.0);
    let m = loft_hull_to_point(
        &Section::new(frame_at(0.0, 1.0), sq),
        apex,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    if !nets {
        return m.body;
    }
    let doc = Document::default();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let walls: Vec<FaceId> = m
        .body
        .faces()
        .filter(|f| f.uses().any(|u| u.start().point() == apex))
        .map(scx_brep::Face::id)
        .collect();
    let mut d = m.body.edit();
    for &w in &walls {
        let face = m.body.face(w).unwrap();
        // the base edge, in the face's loop order
        let base = face
            .uses()
            .find(|u| u.start().point() != apex && u.end().point() != apex)
            .unwrap();
        let (a, b) = (base.start().point(), base.end().point());
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let pts = [a, apex, b, apex].map(|q| [q.x, q.y, q.z]).to_vec();
        let net = Net::new(2, 2, pts).unwrap();
        // the pole: a collapsed edge used along the net's collapsed side, after the use
        // that arrives at the apex (the pin's loop jumps there; scx's is closed in uv, PF2813)
        let at = face.uses().position(|u| u.end().point() == apex).unwrap();
        let top = face.uses().nth(at).unwrap().end().id();
        let pole = d
            .add_edge(scx_brep::EdgeGeom::new(EdgeShape::Collapsed, [top, top]))
            .unwrap();
        d.edit_face(w, |rec| {
            rec.surface = Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()));
            rec.loops.first_mut().unwrap().uses.insert(
                at + 1,
                scx_brep::EdgeUse::new(
                    pole,
                    Sense::Forward,
                    scx_brep::UseGeom::Point(Point2::new(0.0, 1.0)),
                ),
            );
        })
        .unwrap();
        d.write_pcurves_fitting(w, &doc, scx_brep::op::Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Row `LO15` (the pin's gen0091, `local_operation`'s
/// `a_pyramid_side_moved_past_its_apex_splits_it_on_the_planes_beside`): a pyramid's side
/// `2x + z = 10` moved `d` along its normal, to `2x + z = c` with `c = 10 + d sqrt(5)`.
/// The four sides no longer meet in one point: the apex splits into two vertices and a new
/// edge, on the two sides beside the moved one (`y = 0, z = 10`) moved out, on the moved
/// side and the one across from it moved in. The body is the convex solid of the five
/// planes, five faces, nine edges and six vertices, for the flat apex and for the net one,
/// whose kept sides beside the split continue as their planes (`continued_planes`): its
/// volume in closed form, the slice at
/// height `z` is `((c + 10 - 2z) / 2) (10 - z)`, up to `z = 10` moved out and to
/// `z = (c + 10) / 2` moved in, so with `a = c + 10` the volume is `25 a - 500 / 3` out and
/// `5 a^2 / 4 - a^3 / 48` in. Its corners are the planes' meets.
#[test]
fn a_pyramid_side_moved_past_its_apex_splits_the_apex_with_a_ridge() {
    for nets in [false, true] {
        pyramid_side_moved(&pyramid(nets), nets);
    }
}

fn pyramid_side_moved(b: &Brep, nets: bool) {
    let n = Vec3::new(2.0, 0.0, 1.0) * (1.0 / 5.0_f64.sqrt());
    let side = b
        .faces()
        .find(|f| {
            f.uses().all(|u| {
                (u.start().point() - Point3::new(5.0, 0.0, 0.0))
                    .dot(n)
                    .abs()
                    <= 1e-12
            })
        })
        .unwrap()
        .id();
    for d in [1.0, -1.0] {
        let c = 10.0 + d * 5.0_f64.sqrt();
        let frame = Frame::new(
            Point3::new(5.0, 0.0, 0.0) + n * d,
            n,
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let done = replace(b, &[(side, Surface::Plane(Plane::new(frame)))]).unwrap();
        let out = &done.body;
        assert_eq!(
            (
                out.faces().count(),
                out.edges().count(),
                out.vertices().count()
            ),
            (5, 9, 6),
            "{nets} {d}"
        );
        assert_eq!(class(out), Class::Solid, "{nets} {d}");
        let a = c + 10.0;
        let want = if d > 0.0 {
            25.0 * a - 500.0 / 3.0
        } else {
            1.25 * a * a - a * a * a / 48.0
        };
        close(vol(out), want);
        // The top two corners: on the ridge `y = 0, z = 10` out, on `x = (c - 10) / 4,
        // z = (c + 10) / 2` in.
        let top: Vec<Point3> = if d > 0.0 {
            vec![
                Point3::new(0.0, 0.0, 10.0),
                Point3::new((c - 10.0) / 2.0, 0.0, 10.0),
            ]
        } else {
            let (x, z) = ((c - 10.0) / 4.0, a / 2.0);
            vec![
                Point3::new(x, -(10.0 - z) / 2.0, z),
                Point3::new(x, (10.0 - z) / 2.0, z),
            ]
        };
        for p in top {
            assert!(
                out.vertices().any(|v| v.point().distance(p) <= 1e-12),
                "{nets} {d}: no corner at {p:?}"
            );
        }
    }
}

/// The pin's `curved_corner_split` (#24317, row PF1102 part 3): the same pyramid side moved
/// out by 1, given as a degree-1 NURBS patch on the moved plane, which the split reads as a
/// curved face: the corners come from the edges' sections on the ridge planes (`y = 0` and
/// `z = 10`, both still planes), and the body is the plane split's, its volume
/// `25 a - 500 / 3` with `a = 20 + sqrt 5`, its top corners `(0, 0, 10)` and
/// `(sqrt 5 / 2, 0, 10)`.
#[test]
fn a_pyramid_side_moved_out_as_a_nurbs_plane_splits_the_apex_as_the_plane_does() {
    let b = pyramid(false);
    let n = Vec3::new(2.0, 0.0, 1.0) * (1.0 / 5.0_f64.sqrt());
    let side = b
        .faces()
        .find(|f| {
            f.uses().all(|u| {
                (u.start().point() - Point3::new(5.0, 0.0, 0.0))
                    .dot(n)
                    .abs()
                    <= 1e-12
            })
        })
        .unwrap()
        .id();
    // The moved plane `2x + z = 10 + sqrt 5`, spanned by `y` and `(1, 0, -2) / sqrt 5`,
    // over 40 mm each way about its point on the x axis.
    let o = Point3::new(5.0, 0.0, 0.0) + n;
    let (e1, e2) = (
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, -2.0) * (1.0 / 5.0_f64.sqrt()),
    );
    let at = |s: f64, t: f64| {
        let q = o + e1 * s + e2 * t;
        [q.x, q.y, q.z]
    };
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        // u along `e2`, v along `y`: the normal `e2 x y` is the side's outward `n`.
        vec![
            at(-40.0, -40.0),
            at(40.0, -40.0),
            at(-40.0, 40.0),
            at(40.0, 40.0),
        ],
    )
    .unwrap();
    let flat = Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()));
    let done = replace(&b, &[(side, flat)]).unwrap();
    let out = &done.body;
    assert_eq!(
        (
            out.faces().count(),
            out.edges().count(),
            out.vertices().count()
        ),
        (5, 9, 6)
    );
    assert_eq!(class(out), Class::Solid);
    let a = 20.0 + 5.0_f64.sqrt();
    close(vol(out), 25.0 * a - 500.0 / 3.0);
    for p in [
        Point3::new(0.0, 0.0, 10.0),
        Point3::new(5.0_f64.sqrt() / 2.0, 0.0, 10.0),
    ] {
        assert!(
            out.vertices().any(|v| v.point().distance(p) <= 1e-9),
            "no corner at {p:?}"
        );
    }
}

/// The pin's gen0044 (`local_operation`'s
/// `a_pyramid_side_given_the_plane_through_its_edges_stays_sound`): a net pyramid's side
/// given the plane through its old edges moves nothing; its neighbours, nets with their
/// pole at the apex, continue as their planes, and the body keeps its five faces, eight
/// edges and five vertices and its volume, `1000 / 3`.
#[test]
fn a_net_pyramid_side_given_the_plane_through_its_edges_stays() {
    let b = pyramid(true);
    let n = Vec3::new(2.0, 0.0, 1.0) * (1.0 / 5.0_f64.sqrt());
    let side = b
        .faces()
        .find(|f| {
            f.uses().all(|u| {
                (u.start().point() - Point3::new(5.0, 0.0, 0.0))
                    .dot(n)
                    .abs()
                    <= 1e-12
            })
        })
        .unwrap()
        .id();
    let frame = Frame::new(Point3::new(5.0, 0.0, 0.0), n, Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let done = replace(&b, &[(side, Surface::Plane(Plane::new(frame)))]).unwrap();
    let out = &done.body;
    assert_eq!(
        (
            out.faces().count(),
            out.edges().count(),
            out.vertices().count()
        ),
        (5, 8, 5)
    );
    assert_eq!(class(out), Class::Solid);
    close(vol(out), 1000.0 / 3.0);
}

// ---------------------------------------------------------------- PF610: a passed seam

/// A cylinder of radius `r` and height `h` on `z0` about +Z, its seam ruling at the frame's x
/// axis turned `seam` radians, centred at `c`.
fn turned_cylinder(c: [f64; 2], z0: f64, r: f64, h: f64, seam: f64) -> Brep {
    let f = Frame::new(
        Point3::new(c[0], c[1], z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(scx_num::fmath::cos(seam), scx_num::fmath::sin(seam), 0.0),
    )
    .unwrap();
    scx_make::cylinder(
        &f,
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The cylinder r 10, 50 high (its seam at x), notched at each of `at` degrees round the axis
/// by a cylinder r 1.2, 10 high from z 40 through the rim.
fn notched(at: &[f64]) -> Brep {
    at.iter()
        .fold(turned_cylinder([0.0; 2], 0.0, 10.0, 50.0, 0.0), |b, d| {
            let a = d.to_radians();
            let notch = turned_cylinder(
                [10.0 * scx_num::fmath::cos(a), 10.0 * scx_num::fmath::sin(a)],
                40.0,
                1.2,
                10.0,
                0.0,
            );
            with_cx(|cx| scx_boolean::boolean(&b, &notch, scx_boolean::BooleanOp::Subtract, cx))
                .unwrap()
                .body
        })
}

/// The faces on a cylinder of radius `r` (about the +Z through any point).
fn cylinders_of(b: &Brep, r: f64) -> Vec<FaceId> {
    b.faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9),
        )
        .map(scx_brep::Face::id)
        .collect()
}

/// Every wall and notch wall of `b` replaced at the shell's inward offset 1 (the outer wall to
/// r 9, each notch's to r 2.2, about their own axes).
fn offset_walls(b: &Brep) -> Vec<(FaceId, Surface)> {
    let mut with = Vec::new();
    for (r, to) in [(10.0, 9.0), (1.2, 2.2)] {
        for id in cylinders_of(b, r) {
            let Surface::Cylinder(c) = b.face(id).unwrap().surface() else {
                unreachable!()
            };
            with.push((
                id,
                Surface::Cylinder(Cylinder::new(*c.frame(), mm(to), Sense::Forward).unwrap()),
            ));
        }
    }
    with
}

/// The area of the overlap of two discs of radii `r1`, `r2` whose centres are `d` apart.
fn discs_overlap(r1: f64, r2: f64, d: f64) -> f64 {
    let a1 = scx_num::fmath::acos((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1));
    let a2 = scx_num::fmath::acos((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2));
    let k = ((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2)).sqrt();
    r1 * r1 * a1 + r2 * r2 * a2 - 0.5 * k
}

/// PF610 (the pin's #23976): the replacement alone, as the shell makes it of a cylinder notched
/// on its rim. Replacing the wall (r 10 to 9) and the notch's wall (r 1.2 to 2.2) grows the notch
/// over 12.3 degrees of the rim, it started with 6.9. Truth: the part is the cylinder r 9 less the
/// lens of the notch's disc r 2.2 on its axis, 10 deep.
///
/// A notch 20 degrees from the seam leaves the seam on the rim (the arc between them is
/// longer than what the notch took), so the body is built to that closed form. One 9 degrees
/// from it grows over the seam's top end, on either side: the end goes on to the notch's floor,
/// the seam where it was (row PF9303), and nothing is tried twice.
#[test]
fn a_notch_grown_over_a_seams_end_takes_it_to_its_floor() {
    let want = PI * 81.0 * 50.0 - 10.0 * discs_overlap(9.0, 2.2, 10.0);
    for at in [20.0, 9.0, -9.0, 7.0, -11.0] {
        let b = notched(&[at]);
        let done =
            replace(&b, &offset_walls(&b)).unwrap_or_else(|e| panic!("notch at {at}: {e:?}"));
        close(vol(&done.body), want);
        assert_eq!(class(&done.body), Class::Solid, "notch at {at}");
        let floor = |v: VertexId| (done.body.vertex(v).unwrap().point().z - 40.0).abs() < 1e-9;
        let seams = done.body.edges().filter(|e| {
            let on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            matches!(on.as_slice(), [f, g] if f == g) && e.ends().into_iter().any(floor)
        });
        assert_eq!(
            seams.count(),
            usize::from(at < 12.0 && at > -12.0),
            "notch at {at}"
        );
    }
}

/// PF610, PF1747: where no seam helps (two notches grown into each other consume the rim
/// between them, the pin's `Winds`), the replacement is refused wherever the seam is, as
/// `EndsPassed` naming the consumed arc: not a passed seam's, and no defect. The arc is the
/// one between the two notches on the top rim: both its ends are notch vertices, and its
/// faces are the wall and the top.
#[test]
fn notches_grown_into_each_other_are_refused_naming_the_consumed_arc() {
    for at in [[8.0, -8.0], [8.0, -15.0], [5.0, 20.0], [100.0, 115.0]] {
        let b = notched(&at);
        let e = replace(&b, &offset_walls(&b)).unwrap_err();
        let LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::EndsPassed { edge })) = e
        else {
            panic!("notches at {at:?}: {e:?}");
        };
        let arc = b.edge(edge).unwrap();
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = &arc.geometry().shape
        else {
            panic!("notches at {at:?}: {edge:?} is no arc");
        };
        assert!(
            (c.radius().mm() - 10.0).abs() < 1e-9,
            "notches at {at:?}: {c:?}"
        );
        // the arc between the notches, of what is left of the gap between their centres
        let gap = (at[0] - at[1]).abs().to_radians();
        assert!(
            interval.max() - interval.min() < gap,
            "notches at {at:?}: {interval:?}"
        );
        assert!(
            arc.ends()
                .iter()
                .all(|&v| (b.vertex(v).unwrap().point().z - 50.0).abs() < 1e-9),
            "notches at {at:?}: the arc is off the top rim"
        );
    }
}

// ---------------------------------------------------------------- PF111: walls that touch

/// The block `[-2, 2]^2 x [0, 1]` with the cylinders `pins` (centre, radius) down to z = -0.14
/// and the boxes `ribs` (`[x0, x1, y0, y1]`) too, all united.
fn block_on_pins(pins: &[([f64; 2], f64)], ribs: &[[f64; 4]]) -> Brep {
    let union = |a: &Brep, b: &Brep| {
        with_cx(|cx| scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Union, cx))
            .unwrap()
            .body
    };
    let mut body = scx_make::block(
        &Frame::new(
            Point3::new(-2.0, -2.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [mm(4.0), mm(4.0), mm(1.0)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    for &(c, r) in pins {
        body = union(&body, &turned_cylinder(c, -0.14, r, 0.14, 0.0));
    }
    for &[x0, x1, y0, y1] in ribs {
        let rib = scx_make::block(
            &Frame::new(
                Point3::new(x0, y0, -0.14),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            [mm(x1 - x0), mm(y1 - y0), mm(0.14)],
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        body = union(&body, &rib);
    }
    body
}

/// The block's bottom, the plane face at z = 0 facing down.
fn bottom_of(b: &Brep) -> FaceId {
    bottom_of_at(b, 0.0)
}

/// The plane face at `z` facing down that has more than four edges.
fn bottom_of_at(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin().z - z).abs() < 1e-12
                    && p.frame().z().as_vec().z.abs() > 0.5
                    && f.uses().count() > 4
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// The block's bottom replaced by the plane `z = -d` (moved out by `d`, or in for `d < 0`) over
/// feet that touch: the block is `4 x 4 x (1 + d)` and the feet stand `0.14 - d` below it, so
/// the volume is `16 (1 + d) + (0.14 - d) a` for the feet's footprint `a`.
fn bottom_moved_over_touching_feet(pins: &[([f64; 2], f64)], ribs: &[[f64; 4]], a: f64) {
    let b = block_on_pins(pins, ribs);
    close(vol(&b), 16.0 + 0.14 * a);
    let bottom = bottom_of(&b);
    // the bottom's loops pass a vertex twice (a touch), and still bound a region
    assert_eq!(scx_local::touching_loops_hold(&b, bottom), Some(true));
    for d in [0.07, -0.05] {
        let done =
            replace(&b, &[(bottom, plane(-d, -1.0))]).unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        close(vol(&done.body), 16.0 * (1.0 + d) + (0.14 - d) * a);
        assert_eq!(class(&done.body), Class::Solid, "d {d}");
        let moved = bottom_of_at(&done.body, -d);
        assert_eq!(
            scx_local::touching_loops_hold(&done.body, moved),
            Some(true),
            "d {d}"
        );
    }
}

/// PF111 (the pin's #25285): three pins in a row, each touching the next along a vertical edge
/// (r 0.07, centres 0.14 apart), under a block. The unions close the crevices between the
/// pins into one foot (PF2995, Brett's Q4-A: a line contact within the resolution joins), so
/// the bottom's loops no longer touch; moved out 0.07 or in 0.05 the block is
/// `4 x 4 x (1 + d)` and the foot stands `0.14 - d` below it, three disks (the closed crevices
/// add about 1e-9, inside the check). Before PF2995 the bottom's loop passed the two touch
/// vertices twice (`Some(true)`); the touching loops stay covered by
/// [`a_bottom_moved_past_two_ribs_touching_at_a_corner_builds_to_its_closed_form`].
#[test]
fn a_bottom_moved_past_three_pins_touching_in_a_row_builds_to_its_closed_form() {
    let r = 0.07;
    let a = 3.0 * PI * r * r;
    let b = block_on_pins(
        &[([0.0, -2.0 * r], r), ([0.0, 0.0], r), ([0.0, 2.0 * r], r)],
        &[],
    );
    close(vol(&b), 16.0 + 0.14 * a);
    let bottom = bottom_of(&b);
    assert_eq!(scx_local::touching_loops_hold(&b, bottom), None);
    for d in [0.07, -0.05] {
        let done =
            replace(&b, &[(bottom, plane(-d, -1.0))]).unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        close(vol(&done.body), 16.0 * (1.0 + d) + (0.14 - d) * a);
        assert_eq!(class(&done.body), Class::Solid, "d {d}");
    }
}

/// A pin split between two contacts, with a planar neighbour common
/// to all three pins. Part both contacts by moving its walls together.
#[test]
fn the_middle_pin_parts_from_both_neighbours() {
    let r = 0.07;
    let body = block_on_pins(
        &[([0.0, -2.0 * r], r), ([0.0, 0.0], r), ([0.0, 2.0 * r], r)],
        &[],
    );
    let walls: Vec<_> = body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Cylinder(k) if k.frame().origin().y == 0.0 => Some(f.id()),
            _ => None,
        })
        .collect();
    assert_eq!(walls.len(), 2);
    let shift = scx_local::Motion::Translate(Vec3::new(0.3, 0.0, 0.0));
    let moved = with_cx(|cx| scx_local::move_faces(&body, &walls, shift, cx)).unwrap();
    assert_eq!(class(&moved.body), Class::Solid);
    close(vol(&moved.body), 16.0 + 0.14 * 3.0 * PI * r * r);
    // The middle wall can remain split into two faces.
    let mut centres: Vec<_> = moved
        .body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Cylinder(k) => {
                let o = k.frame().origin();
                Some((o.x, o.y))
            }
            _ => None,
        })
        .collect();
    centres.sort_by(|a, b| a.1.total_cmp(&b.1));
    centres.dedup();
    assert_eq!(centres, [(0.0, -2.0 * r), (0.3, 0.0), (0.0, 2.0 * r)]);
}

/// PF111's touching loops (as the pin's #25285 had them): two ribs `[0, 0.5]^2` and
/// `[0.5, 1]^2` under the block, touching along the vertical edge over `(0.5, 0.5)` only.
/// The bottom's loops pass that corner twice and still bound a region; moved out 0.07 or in
/// 0.05 the block is `4 x 4 x (1 + d)` and the ribs stand `0.14 - d` below it, footprint 0.5.
#[test]
fn a_bottom_moved_past_two_ribs_touching_at_a_corner_builds_to_its_closed_form() {
    bottom_moved_over_touching_feet(&[], &[[0.0, 0.5, 0.0, 0.5], [0.5, 1.0, 0.5, 1.0]], 0.5);
}

/// PF111: a pin touching a flat side (a line wall against an arc): a rib `[1, 1.4] x [-1, 1]`
/// and a pin r 0.07 tangent to its x = 1 side at y = 0. The union closes the crevice between
/// pin and rib into one foot (PF2957, Brett's Q4-A: a line contact within the resolution
/// joins), so the bottom's loops no longer touch; the same moves build to the closed form, the
/// feet's footprint the rib `0.4 x 2` and the disk (the closed crevice adds about 1e-9, inside
/// the check). Before PF2957 the bottom's loops touched at the line's foot (`Some(true)`).
#[test]
fn a_bottom_moved_past_a_pin_joined_to_a_ribs_flat_side_builds_to_its_closed_form() {
    let r = 0.07;
    let a = 0.8 + PI * r * r;
    let b = block_on_pins(&[([1.0 - r, 0.0], r)], &[[1.0, 1.4, -1.0, 1.0]]);
    close(vol(&b), 16.0 + 0.14 * a);
    let bottom = bottom_of(&b);
    assert_eq!(scx_local::touching_loops_hold(&b, bottom), None);
    for d in [0.07, -0.05] {
        let done =
            replace(&b, &[(bottom, plane(-d, -1.0))]).unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        close(vol(&done.body), 16.0 * (1.0 + d) + (0.14 - d) * a);
        assert_eq!(class(&done.body), Class::Solid, "d {d}");
    }
}

/// PF3009: the PF111 rib and pin with the pin the resolution off the rib's `x = 1` side. The
/// union reads the line within the coincidence reach as a touch: a four-fin line on the pin,
/// the resolution off the rib, recorded so. Each move keeps that line on its curve over a
/// new run (shorter for `d` 0.07, longer for `d` -0.05); its record is proved afresh over
/// that run, so the rib's pcurves are written to it. Before PF3009 the record was dropped and
/// both moves answered `Defect(Pcurves(OffSurface { miss: 1e-5 }))`.
#[test]
fn a_bottom_moved_past_a_pin_the_resolution_off_a_ribs_flat_side_builds_to_its_closed_form() {
    let r = 0.07;
    let res = Document::default().resolution().zone().mm();
    let (pins, ribs) = ([([1.0 - r - res, 0.0], r)], [[1.0, 1.4, -1.0, 1.0]]);
    bottom_moved_over_touching_feet(&pins, &ribs, 0.8 + PI * r * r);
    // The line's record on each result: certified on its faces, the resolution off the rib.
    let b = block_on_pins(&pins, &ribs);
    for d in [0.07, -0.05] {
        let done = replace(&b, &[(bottom_of(&b), plane(-d, -1.0))]).unwrap();
        let line = done
            .body
            .edges()
            .find(|e| e.fins().len() == 4)
            .unwrap_or_else(|| panic!("d {d}: no four-fin line"));
        let rec = line
            .accuracy()
            .unwrap_or_else(|| panic!("d {d}: no record"));
        let Basis::Certified(c) = rec.basis else {
            panic!("d {d}: {rec:?}")
        };
        assert_eq!(c.claim, Claim::CurveOnSurfaces, "d {d}");
        let acc = rec.acc.length().mm();
        assert!(acc >= res && acc < 1.01 * res, "d {d}: {acc}");
    }
}

/// PF3021: the PF111 rib and pin with the pin half and nine tenths of the resolution off the
/// rib's `x = 1` side: a touch the union reads within the zone with no record on its line (a
/// line standing up to the zone off the rib that the exact pcurve writer once met as
/// `Defect(Pcurves(NeedsFit))`, row PF3021, review of PF3009). Each move, out 0.07, in 0.05 and
/// in 0.5, builds to the closed form `16 (1 + d) + (0.14 - d) a`, a solid. The pin's union of
/// these operands is not manifold, and its offset of the bottom refuses (`Argument`).
#[test]
fn a_bottom_moved_past_a_pin_within_the_resolution_off_a_ribs_flat_side_builds_to_its_closed_form()
{
    let r = 0.07;
    let res = Document::default().resolution().zone().mm();
    let a = 0.8 + PI * r * r;
    for k in [0.5, 0.9] {
        let b = block_on_pins(&[([1.0 - r - k * res, 0.0], r)], &[[1.0, 1.4, -1.0, 1.0]]);
        let bottom = bottom_of(&b);
        for d in [0.07, -0.05, -0.5] {
            let done = replace(&b, &[(bottom, plane(-d, -1.0))])
                .unwrap_or_else(|e| panic!("k {k} d {d}: {e:?}"));
            close(vol(&done.body), 16.0 * (1.0 + d) + (0.14 - d) * a);
            assert_eq!(class(&done.body), Class::Solid, "k {k} d {d}");
        }
    }
}

/// The block over `z0 .. 1` with a cone (r 0.07 at z -0.14, narrowing by 0.02 over 0.15) and a
/// rib leaning along the cone's generator at angle 0 standing up to it, that generator `k`
/// resolutions off the rib's side `x = 1` at the foot, both run up into the block.
fn block_on_a_cone_beside_a_leaning_rib(z0: f64, k: f64) -> Brep {
    let union = |a: &Brep, b: &Brep| {
        with_cx(|cx| scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Union, cx))
            .unwrap()
            .body
    };
    let made = |f: Frame, size: [f64; 3]| {
        scx_make::block(
            &f,
            size.map(mm),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    };
    let res = Document::default().resolution().zone().mm();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let block = made(
        Frame::new(Point3::new(-2.0, -2.0, z0), up, x).unwrap(),
        [4.0, 4.0, 1.0 - z0],
    );
    let (r0, h) = (0.07, 0.15 + z0.max(0.0));
    let t: f64 = 0.02 / 0.15;
    let n = (1.0 + t * t).sqrt();
    let (s, c) = (t / n, 1.0 / n);
    let cone = scx_make::cone(
        &Frame::new(Point3::new(1.0 - k * res / c - r0, 0.0, -0.14), up, x).unwrap(),
        [mm(r0), mm(r0 - t * h)],
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let rib = made(
        Frame::new(
            Point3::new(1.0, -1.0, -0.14),
            Vec3::new(-s, 0.0, c),
            Vec3::new(c, 0.0, s),
        )
        .unwrap(),
        [0.4, 2.0, 0.2 + z0.max(0.0)],
    );
    union(&union(&block, &cone), &rib)
}

/// PF3021: a cone standing on the PF111 rib's foot, its generator along the rib's side, which
/// leans to follow it, half and one resolution off it: the union reads the touch within the
/// zone, a four-fin line with no record. At half the resolution the line stands the
/// approximation tolerance itself off the rib, where the exact pcurve writer's samples read it
/// past (`Defect(Pcurves(NeedsFit))` before); at one resolution the rib's side runs down
/// the line and back, a slit its region check read as a degenerate lobe (`LoopsUnchecked`).
/// Each move of the bottom, out 0.07, in 0.05 and in 0.1, builds the solid the union of the
/// same operands builds at the moved bottom. The pin's union of these operands is not manifold
/// and its offset refuses (`Argument`; docs/12 `touch-within-zone-union-not-manifold`).
#[test]
fn a_bottom_moved_past_a_cone_within_the_resolution_off_a_leaning_rib_builds_the_union() {
    for k in [0.0, 0.5, 1.0] {
        let b = block_on_a_cone_beside_a_leaning_rib(0.0, k);
        let bottom = bottom_of(&b);
        for d in [0.07, -0.05, -0.1] {
            let done = replace(&b, &[(bottom, plane(-d, -1.0))])
                .unwrap_or_else(|e| panic!("k {k} d {d}: {e:?}"));
            close(
                vol(&done.body),
                vol(&block_on_a_cone_beside_a_leaning_rib(-d, k)),
            );
            assert_eq!(class(&done.body), Class::Solid, "k {k} d {d}");
        }
    }
}

/// The faces of `b` whose every edge starts at `x <= at`.
fn faces_left_of(b: &Brep, faces: &[FaceId], at: f64) -> Vec<FaceId> {
    faces
        .iter()
        .copied()
        .filter(|&p| {
            b.face(p)
                .unwrap()
                .loops()
                .flat_map(|l| {
                    l.uses()
                        .map(|u| u.edge().start().point().x)
                        .collect::<Vec<_>>()
                })
                .all(|x| x <= at + 1e-9)
        })
        .collect()
}

/// The three local operations where the pin's `split_edges_at_step_corners_in` splits an
/// edge at a gap end before its check refuses the body (an instrumented pin, ledger-offset-29
/// handoff): `local_operation`'s `a_far_top_on_a_unit_square_plane_is_refused_as_not_sound`
/// and `a_coplanar_neighbour_raised_off_its_twin_is_refused_as_not_sound`, and p1's
/// `a_quarter_turned_top_is_refused_typed_not_a_port_invariant`. Each refusal comes from the
/// plane's parameterisation the pin's tests give it (a unit square at 20 mm a unit, a frame
/// other than the face's, a quarter-turned frame; the pin's own docs call the first a defect
/// of its own). An scx plane is its frame only, and the geometry is a valid solid: scx builds
/// each at its closed form, with no split at a gap end (solidcore bug
/// `plane-parameterisation-refused`).
#[test]
fn the_pins_step_corner_split_cases_build_at_their_closed_forms() {
    let doc = Document::default();
    // a 20 cube's top moved to z = 80: 20 * 20 * 80
    let m = scx_make::block(
        &frame_at(0.0, 1.0),
        [mm(20.0); 3],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let done = replace(&m.body, &[(m.faces.top, plane(80.0, 1.0))]).unwrap();
    close(vol(&done.body), 32000.0);
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(done.body.faces().len(), 6);
    // the 10 cube's top on the plane through (0, 0, 11) tilted 2 degrees about x, its frame a
    // quarter turn from the face's: 10 * 10 * (11 + 5 tan 2)
    let m = block();
    let (s, c) = (
        scx_num::fmath::sin(2.0_f64.to_radians()),
        scx_num::fmath::cos(2.0_f64.to_radians()),
    );
    let tilted = Frame::new(
        Point3::new(0.0, 0.0, 11.0),
        Vec3::new(0.0, -s, c),
        Vec3::new(0.0, c, s),
    )
    .unwrap();
    let done = replace(
        &m.body,
        &[(m.faces.top, Surface::Plane(Plane::new(tilted)))],
    )
    .unwrap();
    close(vol(&done.body), 100.0 * (11.0 + 5.0 * s / c));
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(done.body.faces().len(), 6);
    // a 60 x 40 x 20 block, its top split at x = 30 and the piece x < 30 raised 1: a step,
    // 60 * 40 * 20 + 30 * 40
    let b = scx_make::block(
        &frame_at(0.0, 1.0),
        [mm(60.0), mm(40.0), mm(20.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let cut = Surface::Plane(Plane::new(
        Frame::new(Point3::new(30.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
    ));
    let split = with_cx(|cx| {
        scx_boolean::split_faces(
            &b.body,
            &[b.faces.top],
            &[scx_boolean::Tool::Surface(&cut)],
            cx,
        )
    })
    .unwrap();
    let pieces = split
        .changes
        .faces
        .split_of(b.faces.top)
        .unwrap()
        .pieces
        .clone();
    let [piece] = faces_left_of(&split.body, &pieces, 30.0)[..] else {
        panic!("one piece left of x = 30");
    };
    let done = replace(&split.body, &[(piece, plane(21.0, 1.0))]).unwrap();
    close(vol(&done.body), 48000.0 + 1200.0);
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(done.body.faces().len(), 8);
}

/// PF1981: a block `20 x 20 x 10` with a boss r 5 at (14, 10) standing from z 0 to 15, its top
/// replaced by the plane through (0, 0, 10) turned `t` about x (`z = 10 + y tan t`). Truth, the
/// block under the plane with the boss over it: `4000 + 4000 tan t` and, over the disk, the
/// boss above the plane, `int 2 sqrt(25 - s^2) (5 - 10 tan t - s tan t) ds` (s = y - 10) up to
/// where the plane meets the boss top, `s0 = 5 / tan t - 10`, in closed form.
fn boss_under_a_tilted_top(deg: f64) -> (Brep, FaceId, f64) {
    let at = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let doc = Document::default();
    let block = scx_make::block(
        &at(0.0, 0.0, 0.0),
        [mm(20.0), mm(20.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let boss = scx_make::cylinder(
        &at(14.0, 10.0, 0.0),
        mm(5.0),
        mm(15.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let b = with_cx(|cx| {
        scx_boolean::boolean(&block.body, &boss.body, scx_boolean::BooleanOp::Union, cx)
    })
    .unwrap()
    .body;
    let top = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.bounding_box().is_some_and(|x| {
                    (x.min().z - 10.0).abs() < 1e-3 && (x.max().z - 10.0).abs() < 1e-3
                })
        })
        .unwrap()
        .id();
    let t = scx_num::fmath::tan(deg.to_radians());
    let f = |s: f64| {
        s * (25.0 - s * s).max(0.0).sqrt() + 25.0 * scx_num::fmath::asin((s / 5.0).clamp(-1.0, 1.0))
    };
    let g = |s: f64| {
        let r = (25.0 - s * s).max(0.0);
        -(2.0 / 3.0) * r * r.sqrt()
    };
    let s0 = (5.0 / t - 10.0).min(5.0);
    let truth = 4000.0 + 4000.0 * t + (5.0 - 10.0 * t) * (f(s0) - f(-5.0)) - t * (g(s0) - g(-5.0));
    (b, top, truth)
}

fn tilted_top(deg: f64) -> Surface {
    let a = deg.to_radians();
    let (sn, cs) = scx_num::fmath::sin_cos(a);
    let n = Vec3::new(0.0, -sn, cs);
    Surface::Plane(Plane::new(
        Frame::new(Point3::new(0.0, 0.0, 10.0), n, Vec3::X).unwrap(),
    ))
}

/// Under `tan t = 1/3` the plane stays under the boss top: the boss's wall keeps one foot
/// curve below its top rim and the body is the truth.
#[test]
fn a_top_tilted_under_a_boss_top_builds_to_its_closed_form() {
    for deg in [5.0, 15.0] {
        let (b, top, truth) = boss_under_a_tilted_top(deg);
        let done = replace(&b, &[(top, tilted_top(deg))]).unwrap();
        assert_eq!(class(&done.body), Class::Solid, "{deg}");
        let v = vol(&done.body);
        assert!((v - truth).abs() <= 1e-9 * truth, "{deg}: {v} vs {truth}");
    }
}

/// The pin refuses this valley top over the boss (docs/12 `valley-top-over-boss-refused`): the
/// block's top replaced by the cylinder of radius 12 along x through (., 10, 25.5), its lower
/// half `z = 25.5 - sqrt(144 - s^2)` (s = y - 10), lowest 13.5 under the boss top's 15. Truth:
/// the block under the valley, `20 (20 * 25.5 - int_-10^10 sqrt(144 - s^2) ds)`, and the boss
/// over it, `int_-5^5 2 sqrt(25 - s^2) (sqrt(144 - s^2) - 10.5) ds` (the valley stays under 15
/// across the boss, `sqrt(144 - 25) > 10.5`); the last by Simpson in `s = 5 sin a`, where the
/// integrand is smooth.
#[test]
fn a_valley_top_over_a_boss_builds_to_its_closed_form() {
    let (b, top, _) = boss_under_a_tilted_top(0.0);
    let (zc, r) = (25.5_f64, 12.0_f64);
    let q = |s: f64| 0.5 * (s * (r * r - s * s).sqrt() + r * r * scx_num::fmath::asin(s / r));
    let block = 20.0 * (20.0 * zc - (q(10.0) - q(-10.0)));
    let h = zc - 15.0;
    let g = |a: f64| {
        let (sn, cs) = scx_num::fmath::sin_cos(a);
        let s = 5.0 * sn;
        2.0 * 25.0 * cs * cs * ((r * r - s * s).sqrt() - h)
    };
    let n = 2000;
    let da = PI / f64::from(n);
    let mut sum = g(-0.5 * PI) + g(0.5 * PI);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * g(-0.5 * PI + da * f64::from(i));
    }
    let truth = block + sum * da / 3.0;
    assert!((truth - 6133.1177).abs() < 1e-3, "{truth}");
    let fr = Frame::new(Point3::new(-5.0, 10.0, zc), Vec3::X, Vec3::Z).unwrap();
    let valley = Surface::Cylinder(Cylinder::new(fr, mm(r), Sense::Forward).unwrap());
    let done = replace(&b, &[(top, valley)]).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(done.body.faces().count(), 8);
    let v = vol(&done.body);
    assert!((v - truth).abs() <= 1e-9 * truth, "{v} vs {truth}");
}

/// A valley top deep enough over the boss that its sides rise past the boss top on both
/// sides of the boss: the cylinder of radius 12 along x through (., 10, 26.5), its lower half
/// `z = 26.5 - sqrt(144 - s^2)` (s = y - 10), lowest 14.5 under the boss top's 15, and 15
/// at `|s| = s_h = sqrt(144 - 11.5^2)` (3.43, inside the boss's 5). The wall's foot crosses
/// its top rim four times: two lenses (the foot above the rim at `s > s_h` and `s < -s_h`),
/// each cut along the valley's and the boss top's section `s = ±s_h`, and the wall comes
/// apart into the two pieces between them, about `x = 14 ± 5` (each lens pinches the wall's
/// band; the pin's one face per region). Truth: the block under the valley,
/// `20 (20 * 26.5 - int_-10^10 sqrt(144 - s^2) ds)`, and the boss between the valley and 15,
/// `int_-s_h^s_h 2 sqrt(25 - s^2) (15 - 26.5 + sqrt(144 - s^2)) ds` by Simpson (smooth on
/// it). Beyond the pin, which refuses the valley top over a boss (docs/12
/// `valley-top-over-boss-refused`).
#[test]
fn a_valley_top_past_a_boss_top_on_both_sides_cuts_two_lenses() {
    let (b, top, _) = boss_under_a_tilted_top(0.0);
    let (zc, r) = (26.5_f64, 12.0_f64);
    let q = |s: f64| 0.5 * (s * (r * r - s * s).sqrt() + r * r * scx_num::fmath::asin(s / r));
    let block = 20.0 * (20.0 * zc - (q(10.0) - q(-10.0)));
    let sh = (r * r - (zc - 15.0) * (zc - 15.0)).sqrt();
    let g = |s: f64| 2.0 * (25.0 - s * s).sqrt() * (15.0 - zc + (r * r - s * s).sqrt());
    let n = 2000;
    let ds = 2.0 * sh / f64::from(n);
    let mut sum = g(-sh) + g(sh);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * g(-sh + ds * f64::from(i));
    }
    let truth = block + sum * ds / 3.0;
    let fr = Frame::new(Point3::new(-5.0, 10.0, zc), Vec3::X, Vec3::Z).unwrap();
    let valley = Surface::Cylinder(Cylinder::new(fr, mm(r), Sense::Forward).unwrap());
    let done = replace(&b, &[(top, valley)]).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    // the block's six, the boss top, and the wall in two pieces
    assert_eq!(done.body.faces().count(), 9);
    let v = vol(&done.body);
    assert!((v - truth).abs() <= 1e-9 * truth, "{v} vs {truth}");
}

/// PF1981, PF1998: at 20 degrees the plane rises past the boss top for y > 13.74, so the
/// wall's foot curve crosses its top rim in the wall's uv. It was built as a Solid of 5562.718
/// against the truth's 5563.788 (wrong), then refused as the pin's local operation refuses it
/// (`LoopsCross`). Now the wall is cut where its loop crosses itself and the tilted top and
/// the boss top meet along their section between the two crossings
/// (`scx_local::crossing::itself`): the truth, with the wall's seam gone inside it and the
/// two crossings new vertices.
#[test]
fn a_top_tilted_past_a_boss_top_cuts_the_wall_where_its_loop_crosses() {
    let (b, top, truth) = boss_under_a_tilted_top(20.0);
    assert!((truth - 5563.788).abs() < 1e-3, "{truth}");
    let done = replace(&b, &[(top, tilted_top(20.0))]).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(done.body.faces().count(), 8);
    assert_eq!(done.body.vertices().count(), 12);
    let v = vol(&done.body);
    assert!((v - truth).abs() <= 1e-9 * truth, "{v} vs {truth}");
}

/// A block `20 x 20 x 10` with a boss r 5 at (10, 10) from z 0 to 15, its top replaced by the
/// lower half of the cylinder of radius 20 about the line `y = 10, z = c` (along x). Truth: the
/// block under the cylinder, `20 (20 c - int_-10^10 sqrt(400 - s^2) ds)` in closed form, and
/// the boss over it, `int 50 cos^2 p (15 - c + sqrt(400 - 25 sin^2 p)) dp` over the strips
/// `y = 10 + 5 sin p` where the cylinder stays under the boss top (`|5 sin p| < s0`,
/// `s0^2 = 400 - (c - 15)^2`), by Simpson's rule on a smooth integrand.
fn boss_under_a_saddle_top(c: f64) -> (Brep, FaceId, Surface, f64) {
    let at = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let doc = Document::default();
    let block = scx_make::block(
        &at(0.0, 0.0, 0.0),
        [mm(20.0), mm(20.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let boss = scx_make::cylinder(
        &at(10.0, 10.0, 0.0),
        mm(5.0),
        mm(15.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let b = with_cx(|cx| {
        scx_boolean::boolean(&block.body, &boss.body, scx_boolean::BooleanOp::Union, cx)
    })
    .unwrap()
    .body;
    let top = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.bounding_box().is_some_and(|x| {
                    (x.min().z - 10.0).abs() < 1e-3 && (x.max().z - 10.0).abs() < 1e-3
                })
        })
        .unwrap()
        .id();
    let axis = Frame::new(Point3::new(0.0, 10.0, c), Vec3::X, Vec3::Z).unwrap();
    let cyl = Surface::Cylinder(Cylinder::new(axis, mm(20.0), Sense::Reversed).unwrap());
    let f = |s: f64| 0.5 * (s * (400.0 - s * s).sqrt() + 400.0 * scx_num::fmath::asin(s / 20.0));
    let under = 20.0 * (20.0 * c - (f(10.0) - f(-10.0)));
    let s0 = (400.0 - (c - 15.0) * (c - 15.0)).sqrt().min(5.0);
    let p0 = scx_num::fmath::asin(s0 / 5.0);
    let g = |p: f64| {
        let (sn, cs) = scx_num::fmath::sin_cos(p);
        50.0 * cs * cs * (15.0 - c + (400.0 - 25.0 * sn * sn).sqrt())
    };
    let n = 20_000;
    let h = 2.0 * p0 / f64::from(n);
    let mut sum = g(-p0) + g(p0);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * g(-p0 + f64::from(i) * h);
    }
    (b, top, cyl, under + sum * h / 3.0)
}

/// The boss's foot, carried up a top curved across it, rises past its top rim on both sides
/// (for `c` 34.5 and 34.7 the cylinder is under the boss top at y = 10 and over it at y = 5
/// and 15): the wall's loop crosses itself four times, round two lenses. Each lens is cut off
/// along the section of the top and the boss top that holds its two crossings
/// (`scx_local::crossing::itself`, ledger-offset-43 slice 1; one lens was the most before):
/// the truth. The pin's local operation refuses a face of one loop crossing itself
/// (`LoopsCross SharesEdge`), as for one lens (docs/12 turned-top-offset-past-boss-top-refused).
#[test]
fn a_saddle_top_past_a_boss_top_cuts_both_lenses_of_its_wall() {
    for c in [34.5, 34.7] {
        let (b, top, cyl, truth) = boss_under_a_saddle_top(c);
        let done = replace(&b, &[(top, cyl)]).unwrap();
        assert_eq!(class(&done.body), Class::Solid, "{c}");
        // The wall in two pieces; the four crossings join the block's ten.
        assert_eq!(done.body.faces().count(), 9, "{c}");
        assert_eq!(done.body.vertices().count(), 14, "{c}");
        let v = vol(&done.body);
        assert!((v - truth).abs() <= 1e-9 * truth, "{c}: {v} vs {truth}");
    }
}

/// The block's `x = 10` side as a wall that leans out as it rises: `x = 10 + c (z / 10)^2`
/// over `y` in `[0, 10]`, `z` in `[0, 10]` (a Bezier patch linear in `u` along `y`, quadratic
/// in `v` along `z`, its outward normal along `+x`). It ends at the top's plane, so a top
/// raised past it meets the wall's continuation past its domain.
fn leaning_wall(c: f64) -> Surface {
    let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for y in [0.0, 10.0] {
        for (x, z) in [(10.0, 0.0), (10.0, 5.0), (10.0 + c, 10.0)] {
            pts.push([x, y, z]);
        }
    }
    let net = Net::new(2, 3, pts).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()))
}

#[test]
#[ignore = "PF2430: a vertex on a kept edge with a bounded curve (traced, ending at the old top) is not moved past the curve's end, LoopOpen gap h"]
fn a_kept_nurbs_wall_runs_on_ruled_past_its_domain_when_the_top_rises() {
    // Row PF2416: a kept NURBS face is continued past its box as the pin's executive
    // continues it, ruled along its rows' end tangents (`extended_by_margin`,
    // `Continuity::Ruled`), not by its end span's polynomial. The wall's tangent at its top
    // is (2c, 0, 10) per unit v, so above z = 10 it runs on as x = 10 + c + 2c (z - 10) / 10.
    // Below the old top the body holds 10 (10 * 10 + c * 10 / 3); the h above it add
    // 10 ((10 + c) h + c h^2 / 10). The natural continuation, x = 10 + c (z / 10)^2, would add
    // 10 ((10 + c) h + c h^2 / 10 + c h^3 / 300) instead.
    let m = block();
    let c = 2.0;
    let walled = replace(&m.body, &[(m.faces.sides[1], leaning_wall(c))]).unwrap();
    close(vol(&walled.body), 10.0 * (100.0 + c * 10.0 / 3.0));
    assert_eq!(class(&walled.body), Class::Solid);
    // The two sides the wall meets are given their own planes again, so their edges with the
    // wall (traced, ending at the old top) are met again too: only the wall is kept.
    let again = |f: FaceId| (f, walled.body.face(f).unwrap().surface().clone());
    for h in [1.0, 3.0] {
        let done = replace(
            &walled.body,
            &[
                (m.faces.top, plane(10.0 + h, 1.0)),
                again(m.faces.sides[0]),
                again(m.faces.sides[2]),
            ],
        )
        .unwrap();
        let ruled = 10.0 * (100.0 + c * 10.0 / 3.0 + (10.0 + c) * h + c * h * h / 10.0);
        close(vol(&done.body), ruled);
        assert_eq!(class(&done.body), Class::Solid);
    }
}

/// The plane `y = at`, its normal along `y`.
fn y_plane(at: f64) -> Surface {
    Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(0.0, at, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ))
}

#[test]
fn a_nurbs_wall_whose_every_neighbour_moves_runs_on_ruled_past_both_ends() {
    // Row PF2416: as above, but every face round the leaning wall moves (the top up by h, the
    // bottom down by 1, the y sides out by 1), so no edge of the wall is kept and every one
    // is met again on its continuation. The pin's executive continues the wall along its
    // rows' end tangents: below z = 0 (tangent (0, 0, 10) per unit v) as x = 10, above
    // z = 10 as x = 10 + c + 2c (z - 10) / 10, and along y (linear) as itself. Over y in
    // [-1, 11] the body holds 12 (10 + 100 + 10 c / 3 + (10 + c) h + c h^2 / 10). The natural
    // continuation, x = 10 + c (z / 10)^2 on both ends, would add 12 c (1 + h^3) / 300
    // (2.24 for c = 2, h = 3).
    let m = block();
    let c = 2.0;
    let walled = replace(&m.body, &[(m.faces.sides[1], leaning_wall(c))]).unwrap();
    for h in [1.0, 3.0] {
        let done = replace(
            &walled.body,
            &[
                (m.faces.top, plane(10.0 + h, 1.0)),
                (m.faces.bottom, plane(-1.0, -1.0)),
                (m.faces.sides[0], y_plane(-1.0)),
                (m.faces.sides[2], y_plane(11.0)),
            ],
        )
        .unwrap();
        let ruled = 12.0 * (110.0 + c * 10.0 / 3.0 + (10.0 + c) * h + c * h * h / 10.0);
        close(vol(&done.body), ruled);
        assert_eq!(class(&done.body), Class::Solid);
    }
}

fn post_with_bevel() -> Brep {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    let q = Point2::new;
    let profile = [
        q(0., 0.),
        q(10., 0.),
        q(10., 16.25),
        q(9.25, 17.),
        q(0., 17.),
    ];
    let sides = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    with_cx(|cx| {
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        scx_make::revolve(&region, &frame, scx_make::Turn::Full, cx)
            .unwrap()
            .body
    })
}

/// A divider between two halves of the bevel meets the cylinder seam.
/// The corner follows the divider when the wall translates across it.
/// The seam must end on the outline again, leaving the same material
/// as on the post without the divider.
#[test]
fn a_translated_seam_leaves_a_divider_on_the_bevel() {
    use scx_num::math::Affine;
    let check = |b: &Brep| {
        let result = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
        assert_eq!(result.class, Class::Solid);
        assert!(result.is_clean(), "{result:?}");
    };
    let body = post_with_bevel();
    let bevel = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .unwrap()
        .id();
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap(),
    ));
    let cut = with_cx(|cx| {
        scx_boolean::split_faces(&body, &[bevel], &[scx_boolean::Tool::Surface(&plane)], cx)
    })
    .unwrap()
    .body;
    assert_eq!(cut.faces().len(), body.faces().len() + 1);
    for dy in [-0.12, 0.12] {
        let shifted = |b: &Brep, distance: f64| {
            let map = Affine::translation(Vec3::Y * distance);
            let wall = b
                .faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .unwrap();
            let support = wall.surface().transformed(&map).unwrap().0;
            replace(b, &[(wall.id(), support)]).unwrap()
        };
        let reference = shifted(&body, dy);
        let moved = shifted(&cut, dy);
        check(&moved.body);
        close(vol(&moved.body), vol(&reference.body));
        assert_eq!(moved.body.faces().len(), cut.faces().len());
        assert_eq!(moved.body.edges().len(), cut.edges().len() + 1);

        // The bounded trace between the two corners shrinks to a point
        // when the intersection becomes a circle again.
        let back = shifted(&moved.body, -dy);
        check(&back.body);
        close(vol(&back.body), vol(&cut));
        assert_eq!(back.body.faces().len(), cut.faces().len());
        assert_eq!(back.body.edges().len(), cut.edges().len());
        assert_eq!(back.body.vertices().len(), cut.vertices().len());
    }
}

/// `body` with its conical faces cut by the plane y = 0, in which the round wall's seam lies.
fn cones_cut_on_the_seam(body: &Brep) -> Brep {
    let cones: Vec<FaceId> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cone(_)))
        .map(scx_brep::Face::id)
        .collect();
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap(),
    ));
    with_cx(|cx| scx_boolean::split_faces(body, &cones, &[scx_boolean::Tool::Surface(&plane)], cx))
        .unwrap()
        .body
}

/// Under both kinds of proof.
fn in_both(mut f: impl FnMut(&mut Cx<'_>)) {
    for proofs in [scx_num::cert::Proofs::Prove, scx_num::cert::Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (d, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace));
    }
}

fn solid_and_clean(b: &Brep) {
    let check = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(check.is_clean(), "{check:?}");
    assert_eq!(check.class, Class::Solid);
}

/// A post of radius 10 and height 17 about z, beveled by 0.75 at both rims, its seam at +x.
fn post_with_two_bevels() -> Brep {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    let q = Point2::new;
    let profile = [
        q(0., 0.),
        q(9.25, 0.),
        q(10., 0.75),
        q(10., 16.25),
        q(9.25, 17.),
        q(0., 17.),
    ];
    let sides = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    with_cx(|cx| {
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        scx_make::revolve(&region, &frame, scx_make::Turn::Full, cx)
            .unwrap()
            .body
    })
}

/// A post beveled at both rims, both bevels cut in two on the wall's seam: the moved wall leaves
/// the corners at both ends of the seam, and each end goes on to its own rim. The post without
/// the cuts, moved away from its seam, has the same volume; the history names each rim's two
/// pieces and every face. The pin builds the move towards +y, with two more edges as here.
#[test]
fn a_seam_leaves_the_dividers_of_the_bevels_at_both_its_ends() {
    use scx_num::math::Affine;

    let whole = post_with_two_bevels();
    let cut = cones_cut_on_the_seam(&whole);
    assert_eq!(cut.faces().len(), whole.faces().len() + 2);
    let wall = |b: &Brep, by: Vec3| {
        let wall = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let to = wall.surface().transformed(&Affine::translation(by));
        (wall.id(), to.unwrap().0)
    };
    in_both(|cx| {
        for d in [0.01, 0.12, 0.5] {
            let want = vol(&replace(&whole, &[wall(&whole, Vec3::X * d)]).unwrap().body);
            for way in [Vec3::Y, -Vec3::Y] {
                let moved = replace_faces(&cut, &[wall(&cut, way * d)], cx).unwrap();
                solid_and_clean(&moved.body);
                close(vol(&moved.body), want);
                assert_eq!(moved.body.edges().len(), cut.edges().len() + 2);
                for f in cut.faces() {
                    assert_eq!(moved.changes.faces.kept(f.id()), [f.id()]);
                }
                let pieces: Vec<_> = cut
                    .edges()
                    .map(|e| moved.changes.edges.kept(e.id()))
                    .collect();
                assert_eq!(pieces.iter().filter(|p| p.len() == 2).count(), 2);
                let named: std::collections::BTreeSet<_> = pieces.into_iter().flatten().collect();
                assert!(moved.body.edges().all(|e| named.contains(&e.id())));
                // and back: both arcs beside the seam's ends close again
                let own = wall(&cut, Vec3::ZERO);
                let back = replace_faces(&moved.body, &[own], cx).unwrap().body;
                solid_and_clean(&back);
                close(vol(&back), vol(&cut));
                assert_eq!(back.edges().len(), cut.edges().len());
                assert_eq!(back.vertices().len(), cut.vertices().len());
            }
        }
    });
}

/// The same post with a pocket in its wall beside the seam, 8 to 10 from the axis. Where the moved
/// wall brings the seam across the pocket, at half its height or with the pocket's floor exactly
/// there, the seam has no one run between the rims: refused by name. With the pocket clear of the
/// seam it builds, to the volume of the moved post without its cuts less the pocket's own.
#[test]
fn a_seam_with_both_ends_lost_is_not_run_across_a_pocket() {
    use scx_num::math::Affine;
    let whole = post_with_two_bevels();
    let with_pocket = |y: f64, z: f64| {
        let tool = with_cx(|cx| {
            let f = Frame::new(Point3::new(8., y, z), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&f, [mm(4.), mm(2.), mm(1.5)], cx)
                .unwrap()
                .body
        });
        with_cx(|cx| scx_boolean::boolean(&whole, &tool, scx_boolean::BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let moved = |b: &Brep, way: Vec3, cx: &mut Cx<'_>| {
        let wall = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let to = wall.surface().transformed(&Affine::translation(way * 0.5));
        replace_faces(b, &[(wall.id(), to.unwrap().0)], cx)
    };
    in_both(|cx| {
        for (y, z, crossed) in [
            (0.3, 7.75, true),
            (0.3, 8.5, true),
            (0.3, 7., true),
            (0.3, 3., true),
            (1., 7.75, false),
        ] {
            let body = with_pocket(y, z);
            let got = moved(&cones_cut_on_the_seam(&body), Vec3::Y, cx);
            if crossed {
                let e = got.map(|d| vol(&d.body)).unwrap_err();
                assert!(
                    matches!(
                        e,
                        LocalError::Refused(LocalRefusal::Replace(
                            ReplaceRefusal::GapDoesNotClose {
                                cause: GapCause::NoPoint { .. },
                                ..
                            }
                        ))
                    ),
                    "{y} {z}: {e:?}"
                );
            } else {
                let got = got.unwrap().body;
                solid_and_clean(&got);
                let post = moved(&whole, Vec3::X, cx).unwrap().body;
                // under the wall's circle from y = 1 to 3, its middle at 0.5, down to x = 8
                let under = |t: f64| {
                    0.5 * (t * (100. - t * t).sqrt() + 100. * scx_num::fmath::asin(t / 10.))
                };
                let pocket = 1.5 * (under(2.5) - under(0.5) - 8. * 2.);
                close(vol(&got), vol(&post) - pocket);
            }
        }
    });
}

/// A post with a notch in its rim, 9 degrees from the wall's seam: the wall and both caps move
/// over the notch as one, so that every face round the seam's old end goes with it, and still
/// the seam ends on the notch's floor. The volume is the post's less the notch's lens.
#[test]
fn a_carried_seam_ends_where_the_outline_is_and_not_where_the_move_took_it() {
    let post = with_cx(|cx| {
        scx_make::cylinder(&frame_at(0.0, 1.0), mm(10.0), mm(17.0), cx)
            .unwrap()
            .body
    });
    let (s, c) = scx_num::fmath::sin_cos(9_f64.to_radians());
    let at = Point3::new(10. * c, 10. * s, 10.);
    let tool = with_cx(|cx| {
        let f = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        scx_make::cylinder(&f, mm(1.2), mm(10.), cx).unwrap().body
    });
    let body = with_cx(|cx| {
        scx_boolean::boolean(&post, &tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let faces: Vec<FaceId> = body
        .faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(c) => c.radius().mm() > 5.,
            _ => (f.uses().next().unwrap().start().point().z - 10.).abs() > 1.,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(faces.len(), 3);
    in_both(|cx| {
        for d in [0.4, 0.5] {
            let by = scx_local::Motion::Translate(Vec3::Y * d);
            let moved = scx_local::move_faces(&body, &faces, by, cx).unwrap().body;
            solid_and_clean(&moved);
            let apart = (at.x * at.x + (at.y - d) * (at.y - d)).sqrt();
            close(
                vol(&moved),
                1700. * PI - 7. * discs_overlap(10., 1.2, apart),
            );
        }
    });
}

/// A cylindrical post with a conical chamfer. Move either wall
/// transversely. By rotational symmetry the volume must be the same
/// as when moving along the original seam's radial direction.
#[test]
fn eccentric_rims_keep_a_common_seam_vertex() {
    use scx_num::math::Affine;
    let body = post_with_bevel();
    let mut tested = 0;
    for f in body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cone(_) | Surface::Cylinder(_)))
    {
        let id = f.id();
        let shifted = |axis| {
            let move_by = Affine::translation(axis * 0.12);
            let support = f.surface().transformed(&move_by).unwrap().0;
            replace(&body, &[(id, support)]).unwrap()
        };
        let reference = shifted(Vec3::X);
        let moved = shifted(Vec3::Y);
        close(vol(&reference.body), vol(&moved.body));
        assert!(
            body.faces()
                .all(|g| moved.changes.faces.kept(g.id()) == [g.id()])
        );
        assert!(
            body.edges()
                .all(|e| moved.changes.edges.kept(e.id()) == [e.id()])
        );
        assert_eq!(moved.body.vertices().len(), body.vertices().len());
        let back = replace(&moved.body, &[(id, f.surface().clone())]).unwrap();
        close(vol(&body), vol(&back.body));
        for b in [&moved.body, &back.body] {
            let check = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
            assert!(check.is_clean());
            assert_eq!(check.class, Class::Solid);
        }
        tested += 1;
    }
    assert_eq!(tested, 2);
}

/// PF8035: a post chamfered at both rims stands on its axis. Its round wall has a fixed seam at
/// either end, a chamfer has one; each is moved sideways, across the seams too, from just past
/// the resolution to half a millimetre. The volume hangs on how far, not on which way.
#[test]
fn a_wall_between_two_chamfers_moves_any_way_by_any_step() {
    use scx_num::math::Affine;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    let q = Point2::new;
    let profile = [
        q(0., 0.),
        q(9.25, 0.),
        q(10., 0.75),
        q(10., 16.25),
        q(9.25, 17.),
        q(0., 17.),
    ];
    let sides = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let body = with_cx(|cx| {
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        scx_make::revolve(&region, &frame, scx_make::Turn::Full, cx)
            .unwrap()
            .body
    });
    let walls: Vec<_> = body
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(|f| (f.id(), f.surface().clone()))
        .collect();
    assert_eq!(walls.len(), 3);
    for (id, wall) in &walls {
        for by in [2e-5, 3e-5, 0.5] {
            let mut volumes = Vec::new();
            for degrees in [0_f64, 37., 90., 250.] {
                let (s, c) = scx_num::fmath::sin_cos(degrees.to_radians());
                let to = Affine::translation(Vec3::new(c, s, 0.) * by);
                let moved = replace(&body, &[(*id, wall.transformed(&to).unwrap().0)])
                    .unwrap_or_else(|e| panic!("{id:?} {by} {degrees}: {e:?}"));
                let back = replace(&moved.body, &[(*id, wall.clone())])
                    .unwrap_or_else(|e| panic!("{id:?} {by} {degrees} back: {e:?}"));
                close(vol(&back.body), vol(&body));
                for b in [&moved.body, &back.body] {
                    let check = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
                    assert!(check.is_clean(), "{id:?} {by} {degrees}: {check:?}");
                    assert_eq!(b.vertices().len(), body.vertices().len());
                }
                volumes.push(vol(&moved.body));
            }
            for v in &volumes {
                close(*v, volumes[0]);
            }
            // the walls of 0.5 mm, by an integral over the three of them
            if by > 0.1 {
                let want = if matches!(wall, Surface::Cylinder(_)) {
                    5298.395413
                } else {
                    5302.321791
                };
                assert!((volumes[0] - want).abs() < 2e-6, "{} {want}", volumes[0]);
            }
        }
    }
}

/// A leaning post of radius 10 from -8.5 to 8.5 along its axis,
/// both rims chamfered by 0.75, has one cap and its chamfer scaled together about the post's
/// middle. The chamfers' seams stand at an angle on their surfaces, as after a turn of the
/// seam; the replacement carries that angle only between equal frames, and a scale leaves the
/// frame as it was. The volume is the cylinder's and the two frusta's.
#[test]
fn a_cap_and_its_chamfer_scaled_together_keep_the_seam() {
    use scx_num::math::Affine;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    let q = Point2::new;
    let profile = [
        q(0., -8.5),
        q(9.25, -8.5),
        q(10., -7.75),
        q(10., 7.75),
        q(9.25, 8.5),
        q(0., 8.5),
    ];
    let sides = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let (s, c) = scx_num::fmath::sin_cos(0.025);
    let axis = Vec3::new(s, 0., c);
    let out = Vec3::new(axis.z, 0., -axis.x);
    let body = with_cx(|cx| {
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, out.cross(axis), out).unwrap();
        let made = scx_make::revolve(&region, &frame, scx_make::Turn::Full, cx).unwrap();
        let mut turned = made.body.edit();
        for f in made.body.faces() {
            if let Surface::Cone(c) = f.surface() {
                let frame = c.frame().turned(-0.7).unwrap();
                let cone = Cone::new(frame, c.radius(), c.half_angle(), c.sense()).unwrap();
                turned.face_mut(f.id()).unwrap().surface = cone.into();
                turned.write_pcurves(f.id(), cx.doc).unwrap();
            }
        }
        turned.finish(cx.doc).map_err(|u| u.cause).unwrap().0
    });
    // half the post, its cap and chamfer scaled by `k`: the chamfer's cone passes radius 10
    // at `foot`
    let half = |k: f64| {
        let (foot, top, r) = (17.75 * k - 10., 8.5 * k, 9.25 * k);
        PI * (100. * foot + (top - foot) * (100. + 10. * r + r * r) / 3.)
    };
    close(vol(&body), 2. * half(1.));
    let along = |f: &scx_brep::Face<'_>| {
        let (sum, n) = f.uses().fold((0., 0.), |(s, n), u| {
            (s + (u.start().point() - Point3::ORIGIN).dot(axis), n + 1.)
        });
        sum / n
    };
    for end in [-1., 1.] {
        let mut picked: Vec<_> = body
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Cylinder(_)) && along(f) * end > 0.)
            .map(|f| (f.id(), f.surface().clone()))
            .collect();
        assert_eq!(picked.len(), 2);
        for k in [0.9875, 0.995, 0.998, 0.999, 1.001, 1.002, 1.005, 1.0125] {
            let by = Affine::uniform_scaling(Point3::ORIGIN, k).unwrap();
            picked.reverse();
            let scaled: Vec<_> = picked
                .iter()
                .map(|(f, s)| (*f, s.transformed(&by).unwrap().0))
                .collect();
            let made = replace(&body, &scaled).unwrap_or_else(|e| panic!("{end} {k}: {e:?}"));
            close(vol(&made.body), half(1.) + half(k));
            let back = replace(&made.body, &picked).unwrap_or_else(|e| panic!("{end} {k}: {e:?}"));
            close(vol(&back.body), vol(&body));
            for b in [&made.body, &back.body] {
                assert_eq!(b.vertices().len(), body.vertices().len());
                let check = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
                assert!(check.is_clean(), "{end} {k}: {check:?}");
                assert_eq!(check.class, Class::Solid);
            }
        }
    }
}

/// Row `PF8422`: a ball leaning in a plate's top, the top put on its plane in another frame and the
/// ball's rim given as the circle it is. The ball's seam is laid again on the rim, so nothing crosses
/// the circle to place the rim's one vertex, which stays where it was.
#[test]
fn the_vertex_of_a_given_rim_on_a_leaning_ball_stays_on_it() {
    let axis = Vec3::new(0.3, -0.4, 0.86);
    let lean = Frame::new(Point3::ORIGIN, axis, Vec3::new(1.0, 0.2, 0.0)).unwrap();
    let corner = Frame::new(
        Point3::new(-10.0, -10.0, -10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = with_cx(|cx| {
        let plate = scx_make::block(&corner, [mm(20.0), mm(20.0), mm(10.0)], cx).unwrap();
        let ball = scx_make::sphere(&lean, mm(5.0), cx).unwrap();
        let op = scx_boolean::BooleanOp::Subtract;
        scx_boolean::boolean(&plate.body, &ball.body, op, cx)
            .unwrap()
            .body
    });
    let rim = (b.edges())
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) && e.start().id() == e.end().id()
        })
        .unwrap();
    let at = rim.start();
    assert_eq!(at.edges().count(), 2, "the rim and the ball's seam");
    let EdgeShape::Curve { curve, .. } = rim.shape() else {
        unreachable!()
    };
    let top = (rim.fins().map(|f| f.face))
        .find(|f| matches!(b.face(*f).unwrap().surface(), Surface::Plane(_)))
        .unwrap();
    let turned = Frame::new(
        Point3::new(1.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(0.6, 0.8, 0.0),
    )
    .unwrap();
    let plane = Surface::Plane(Plane::new(turned));
    let given = [(rim.id(), curve.clone())].into();
    let done =
        with_cx(|cx| scx_local::replace_faces_given(&b, &[(top, plane)], given, cx)).unwrap();
    assert_eq!(class(&done.body), class(&b));
    close(vol(&done.body), 4000.0 - 250.0 * PI / 3.0);
    let near = |v: scx_brep::Vertex<'_, _>| (v.point() - at.point()).length() < 1e-9;
    assert!(done.body.vertices().any(near), "the rim's vertex moved");
}

/// A spherical cut reaches the side and top. The sphere's seam splits
/// the bevel into two faces on one cone. Scale both faces with the two
/// planes, keeping the sphere and its seam fixed.
#[test]
fn a_conical_divider_stays_on_the_ruling_at_the_sphere_seam() {
    use scx_num::math::Affine;

    // A block from (-10,-14,-9.4) to (10,14,9.4) minus a ball at
    // (6,5,8) of radius 7, with a 0.25 equal chamfer on the +X arcs.
    // Keep the split input: blending anew may coalesce the two cones.
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = scx_record::read_text(
        include_str!("data/split-cone.scx.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    let valid = |body: &Brep, cx: &mut Cx<'_>| {
        let c = scx_check::check(body, cx, Scope::Full).unwrap();
        assert!(c.is_clean() && c.class == Class::Solid, "{c:?}");
        scx_check::contract(body, cx, scx_check::Contacts::Manifold).unwrap();
        vol(body)
    };
    let mut previous = valid(&b, cx);
    for k in [1.00875, 1.0175, 1.02625] {
        let map = Affine::from_axes(Vec3::X * k, Vec3::Y * k, Vec3::Z * k, Point3::ORIGIN);
        let with = b
            .faces()
            .filter(|f| match f.surface() {
                Surface::Plane(p) => {
                    p.frame().z().as_vec().x > 0.99 || p.frame().z().as_vec().z > 0.99
                }
                Surface::Cone(_) => true,
                _ => false,
            })
            .map(|f| (f.id(), f.surface().transformed(&map).unwrap().0))
            .collect::<Vec<_>>();
        assert_eq!(with.len(), 4);
        let out = replace_faces(&b, &with, cx).unwrap().body;
        let v = valid(&out, cx);
        assert!(v > previous);
        previous = v;
        let mut split = out.edges().filter(|e| {
            e.fins()
                .filter(|u| matches!(out.face(u.face).unwrap().surface(), Surface::Cone(_)))
                .count()
                == 2
        });
        let edge = split.next().unwrap();
        assert!(split.next().is_none());
        let (a, b) = (edge.start().point(), edge.end().point());
        // One end lies on the fixed sphere's seam, the other on the
        // scaled side. Both must have the same azimuth about the new axis.
        let (rim, seam) = if a.x > b.x { (a, b) } else { (b, a) };
        assert!((rim.x - 10. * k).abs() < 1e-8);
        assert!((seam.y - 5.).abs() < 1e-8);
        assert!((seam.distance(Point3::new(6., 5., 8.)) - 7.).abs() < 1e-8);
        let radial = |p: Point3| Vec3::new(0., p.y - 5. * k, p.z - 8. * k);
        assert!(radial(rim).cross(radial(seam)).length() < 1e-8);
        assert!(radial(rim).dot(radial(seam)) > 0.);
    }
}

/// The same cone/sphere section has different orders of its three
/// pieces as the block turns. With one end on a seam, joining only
/// the first run between the ends can leave out the arc we need.
#[test]
fn a_split_section_keeps_the_same_arc_as_the_body_turns() {
    use scx_num::math::Affine;

    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = scx_record::read_text(
        include_str!("data/split-cone.scx.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    let ids: Vec<_> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => p.frame().z().as_vec().x > 0.99 || p.frame().z().as_vec().z > 0.99,
            Surface::Cone(_) => true,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(ids.len(), 4);
    for k in [0.99125, 1.0175] {
        let scale = Affine::from_axes(Vec3::X * k, Vec3::Y * k, Vec3::Z * k, Point3::ORIGIN);
        let mut reference: Option<Brep> = None;
        for angle in [0., -0.37, 0.37] {
            let turn = Affine::rotation(Point3::ORIGIN, Vec3::Y, angle).unwrap();
            let mut draft = b.edit();
            draft.transform(&turn, &doc).unwrap();
            let body = draft.finish(&doc).unwrap().0;
            let with: Vec<_> = ids
                .iter()
                .map(|&id| {
                    let s = body.face(id).unwrap().surface();
                    (id, s.transformed(&scale).unwrap().0)
                })
                .collect();
            let out = replace_faces(&body, &with, cx).unwrap().body;
            let check = scx_check::check(&out, cx, Scope::Full).unwrap();
            assert!(check.is_clean() && check.class == Class::Solid, "{check:?}");
            scx_check::contract(&out, cx, scx_check::Contacts::Manifold).unwrap();
            assert_eq!(out.edges().len(), b.edges().len());
            assert_eq!(out.faces().len(), b.faces().len());
            if let Some(base) = &reference {
                close(vol(&out), vol(base));
                for v in base.vertices() {
                    let expected = turn.apply(v.point());
                    let actual = out.vertex(v.id()).unwrap().point();
                    assert!(expected.distance(actual) <= doc.resolution().zone().mm());
                }
            } else {
                assert!((vol(&out) - vol(&b)) * (k - 1.) > 0.);
                reference = Some(out);
            }
        }
    }
}

/// The two bands share a seam vertex. The short cone's frame is
/// turned relative to that seam, as on a bevel around a tapered post.
#[test]
fn replacing_a_turned_pair_of_cones_keeps_their_common_seam() {
    use scx_num::math::Affine;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    let q = Point2::new;
    let profile = [q(0., 0.), q(6., 0.), q(3., 15.), q(2., 16.), q(0., 16.)];
    let sides = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let body = with_cx(|cx| {
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        let made = scx_make::revolve(&region, &frame, scx_make::Turn::Full, cx).unwrap();
        let mut draft = made.body.edit();
        for f in made.body.faces() {
            if let Surface::Cone(c) = f.surface()
                && c.half_angle().abs() > 0.5
            {
                let frame = c.frame().turned(PI / 2.).unwrap();
                let cone = Cone::new(frame, c.radius(), c.half_angle(), c.sense()).unwrap();
                draft.face_mut(f.id()).unwrap().surface = cone.into();
                draft.write_pcurves(f.id(), cx.doc).unwrap();
            }
        }
        draft.finish(cx.doc).map_err(|u| u.cause).unwrap().0
    });
    let selected: Vec<_> = body
        .faces()
        .filter(|f| f.uses().any(|u| u.start().point().z > 14.))
        .map(|f| (f.id(), f.surface().clone()))
        .collect();
    assert_eq!(selected.len(), 3);
    for angle in [-0.015, 0.015] {
        let map = Affine::rotation(Point3::ORIGIN, Vec3::Y, angle).unwrap();
        let mut targets: Vec<_> = selected
            .iter()
            .map(|(f, s)| (*f, s.transformed(&map).unwrap().0))
            .collect();
        let ids: Vec<_> = selected.iter().map(|p| p.0).collect();
        let by = scx_local::Motion::Rotate {
            point: Point3::ORIGIN,
            axis: Vec3::Y.normalized().unwrap(),
            angle,
        };
        let expected = with_cx(|cx| scx_local::move_faces(&body, &ids, by, cx).unwrap().body);
        for _ in 0..2 {
            let got = replace(&body, &targets).unwrap().body;
            close(vol(&got), vol(&expected));
            let back = replace(&got, &selected).unwrap().body;
            close(vol(&back), vol(&body));
            for b in [&got, &back] {
                assert_eq!(b.vertices().len(), body.vertices().len());
                let check = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
                assert!(check.is_clean(), "{check:?}");
                assert_eq!(check.class, Class::Solid);
            }
            targets.reverse();
        }
    }
}

/// Three bands whose seams all stand at one angle off their surfaces' zeros, the lowest turned
/// by a rounding less than the others: the zero angles meet after the turn, so every seam goes
/// there. A pair told by its turns alone kept its old angle, off the seam of the third band.
#[test]
fn three_cones_turned_nearly_alike_keep_one_seam() {
    use scx_num::math::Affine;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    let q = Point2::new;
    let profile = [
        q(0., 0.),
        q(6., 0.),
        q(5., 8.),
        q(3., 14.),
        q(2., 15.),
        q(0., 15.),
    ];
    let sides = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let body = with_cx(|cx| {
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        let made = scx_make::revolve(&region, &frame, scx_make::Turn::Full, cx).unwrap();
        let mut draft = made.body.edit();
        for f in made.body.faces() {
            if let Surface::Cone(c) = f.surface() {
                let frame = c.frame().turned(0.6).unwrap();
                let cone = Cone::new(frame, c.radius(), c.half_angle(), c.sense()).unwrap();
                draft.face_mut(f.id()).unwrap().surface = cone.into();
                draft.write_pcurves(f.id(), cx.doc).unwrap();
            }
        }
        draft.finish(cx.doc).map_err(|u| u.cause).unwrap().0
    });
    // every face but the foot's, and whether it is the lowest band
    let picked: Vec<_> = body
        .faces()
        .filter(|f| f.uses().any(|u| u.start().point().z > 1.))
        .map(|f| {
            let low = f.uses().any(|u| u.start().point().z < 1.);
            (f.id(), f.surface().clone(), low)
        })
        .collect();
    assert_eq!(picked.len(), 4);
    let ids: Vec<_> = picked.iter().map(|p| p.0).collect();
    let by = scx_local::Motion::Rotate {
        point: Point3::ORIGIN,
        axis: Vec3::Y.normalized().unwrap(),
        angle: 0.015,
    };
    let expected = with_cx(|cx| scx_local::move_faces(&body, &ids, by, cx).unwrap().body);
    for more in [0., 1e-14, 1e-12, 1e-9] {
        let turn = |angle| Affine::rotation(Point3::ORIGIN, Vec3::Y, angle).unwrap();
        let mut targets: Vec<_> = picked
            .iter()
            .map(|(f, s, low)| {
                let map = turn(if *low { 0.015 } else { 0.015 + more });
                (*f, s.transformed(&map).unwrap().0)
            })
            .collect();
        for _ in 0..2 {
            let got = replace(&body, &targets).unwrap_or_else(|e| panic!("{more}: {e:?}"));
            close(vol(&got.body), vol(&expected));
            let check = with_cx(|cx| scx_check::check(&got.body, cx, Scope::Full).unwrap());
            assert!(check.is_clean(), "{more}: {check:?}");
            targets.reverse();
        }
    }
}

/// A tapered, bevelled post with a tapered, countersunk bore, all but the foot turned about the
/// origin. The volume by hand: the outer frusta less the inner ones, and what the slanted foot
/// adds. The cone of slope `k` from its apex, `h` up the axis, to a plane at `t` to square is
/// `pi k^2 h^3 / 3 (1 - k^2 tan^2 t)^(-3/2)`. The same whether the zero angles agree or not, and
/// the body holds each surface as it was given.
#[test]
fn a_turned_bored_post_has_the_frusta_by_hand() {
    use scx_num::math::Affine;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    let q = Point2::new;
    let profile = [
        q(3., 0.),
        q(10., 0.),
        q(8.5, 15.),
        q(7.5, 16.),
        q(5., 16.),
        q(4., 15.),
    ];
    let frustum = |a: f64, b: f64, h: f64| PI * h * (a * a + a * b + b * b) / 3.;
    let hollow =
        frustum(10., 8.5, 15.) + frustum(8.5, 7.5, 1.) - frustum(3., 4., 15.) - frustum(4., 5., 1.);
    let angle = 0.015;
    let slant = |k: f64, h: f64| {
        let t = scx_num::fmath::tan(angle);
        let f = 1. - k * k * t * t;
        PI * k * k * h * h * h / 3. * (1. / (f * f.sqrt()) - 1.)
    };
    // the wall's apex stands above the foot, the bore's below it
    let want = hollow + slant(0.1, 100.) + slant(1. / 15., 45.);
    for quarter in [0., PI / 2.] {
        let sides = profile
            .iter()
            .zip(profile.iter().cycle().skip(1))
            .map(|(&a, &b)| Segment::line(a, b))
            .collect();
        let body = with_cx(|cx| {
            let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
            let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
            let made = scx_make::revolve(&region, &frame, scx_make::Turn::Full, cx).unwrap();
            let mut draft = made.body.edit();
            for f in made.body.faces() {
                if let Surface::Cone(c) = f.surface()
                    && c.half_angle().abs() > 0.5
                {
                    let frame = c.frame().turned(quarter).unwrap();
                    let cone = Cone::new(frame, c.radius(), c.half_angle(), c.sense()).unwrap();
                    draft.face_mut(f.id()).unwrap().surface = cone.into();
                    draft.write_pcurves(f.id(), cx.doc).unwrap();
                }
            }
            draft.finish(cx.doc).map_err(|u| u.cause).unwrap().0
        });
        close(vol(&body), hollow);
        for by in [-angle, angle] {
            let map = Affine::rotation(Point3::ORIGIN, Vec3::Y, by).unwrap();
            let given: Vec<_> = body
                .faces()
                .filter(|f| f.uses().any(|u| u.start().point().z > 1.))
                .map(|f| (f.id(), f.surface().transformed(&map).unwrap().0))
                .collect();
            assert_eq!(given.len(), 5);
            let got = replace(&body, &given).unwrap_or_else(|e| panic!("{quarter} {by}: {e:?}"));
            close(vol(&got.body), want);
            assert!((want - hollow).abs() > 1e-3, "the slant is told");
            for (f, s) in &given {
                assert_eq!(got.body.face(*f).unwrap().surface(), s, "{quarter} {by}");
            }
            let check = with_cx(|cx| scx_check::check(&got.body, cx, Scope::Full).unwrap());
            assert!(check.is_clean(), "{quarter} {by}: {check:?}");
        }
    }
}

#[test]
fn four_face_vertex_picks_crossing_on_all_incident_faces() {
    // Two equal-radius perpendicular cylinders meeting at the origin have two four-face
    // vertices at (0, ±R, 0) where both cylinders and both near end caps meet. Growing both
    // cylinders by +2 mm and moving both near caps out by 2 mm keeps the topology; a
    // curve-surface meet at (0, ±R, 0) has two equidistant roots of which only one lies on the
    // fourth face.
    let f1 = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let f2 = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let r = 13.0;
    let d = 2.0;
    let len = 80.0;
    let joined = with_cx(|cx| {
        let b1 = scx_make::cylinder(&f1, mm(r), mm(len), cx).unwrap().body;
        let b2 = scx_make::cylinder(&f2, mm(r), mm(len), cx).unwrap().body;
        scx_boolean::boolean(&b1, &b2, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let mut updates: Vec<(FaceId, Surface)> = Vec::new();
    for f in joined.faces() {
        match f.surface() {
            Surface::Cylinder(c) => {
                let grown = Cylinder::new(*c.frame(), mm(r + d), c.sense()).unwrap();
                updates.push((f.id(), Surface::Cylinder(grown)));
            }
            Surface::Plane(p) => {
                let o = p.frame().origin();
                let n = p.frame().z().as_vec();
                // Move only the two near end caps at the origin out by `d`.
                if o.distance(Point3::ORIGIN) < 1e-6 {
                    let out_n = if n.dot(Vec3::new(1.0, 0.0, 1.0)) > 0.0 {
                        -n
                    } else {
                        n
                    };
                    let moved = Frame::new(o + out_n * d, n, *p.frame().x()).unwrap();
                    updates.push((f.id(), Surface::Plane(Plane::new(moved))));
                }
            }
            _ => {}
        }
    }
    let out = replace(&joined, &updates).unwrap().body;
    assert_eq!(class(&out), Class::Solid);

    // Closed-form volume of the extended mitre: each leg (z >= max(-d, x) and x >= max(-d, z))
    // is disjoint across the mitre plane x = z and has volume
    // pi * R'^2 * len + d * (R'^2 * acos(d / R') - d * Y) - (2/3) * Y^3, where Y = sqrt(R'^2 - d^2).
    let rr = r + d;
    let y = (rr * rr - d * d).sqrt();
    let want = 2.0
        * (PI * rr * rr * len + d * (rr * rr * scx_num::fmath::acos(d / rr) - d * y)
            - (2.0 / 3.0) * y * y * y);
    close(vol(&out), want);
}

/// A post with a 45 degree bevel. Two axes within the section's
/// coincidence distance can still be too far apart for a level rim.
#[test]
fn the_bevel_meets_a_slightly_eccentric_post_at_both_heights() {
    use scx_num::math::Affine;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    let q = Point2::new;
    let profile = [
        q(0., 0.),
        q(10., 0.),
        q(10., 16.25),
        q(9.25, 17.),
        q(0., 17.),
    ];
    for (normal, radial) in [(-Vec3::Y, Vec3::X), (Vec3::X, Vec3::Y)] {
        let body = with_cx(|cx| {
            let sides = profile
                .iter()
                .zip(profile.iter().cycle().skip(1))
                .map(|(&a, &b)| Segment::line(a, b))
                .collect();
            let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
            let frame = Frame::new(Point3::ORIGIN, normal, radial).unwrap();
            scx_make::revolve(&region, &frame, scx_make::Turn::Full, cx)
                .unwrap()
                .body
        });
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let cone = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cone(_)))
            .unwrap();
        for dy in [-9e-6, 9e-6] {
            let shift = Affine::translation(Vec3::Y * dy);
            let target = wall.surface().transformed(&shift).unwrap().0;
            let done = replace(&body, &[(wall.id(), target)]).unwrap();
            let b = &done.body;
            assert!(
                body.faces()
                    .all(|f| done.changes.faces.kept(f.id()) == [f.id()])
            );
            let rim = b
                .edges()
                .find(|e| {
                    [wall.id(), cone.id()]
                        .iter()
                        .all(|id| e.fins().any(|f| f.face == *id))
                })
                .unwrap();
            let EdgeShape::Curve { curve, interval } = rim.shape() else {
                unreachable!()
            };
            // The post is ten from its moved axis. On the fixed bevel
            // the radius from the old axis plus the height is 26.25.
            let mut lo = f64::INFINITY;
            let mut hi = f64::NEG_INFINITY;
            for i in 0..=64 {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 64.);
                let radius = |y| Vec3::new(p.x, p.y - y, 0.).length();
                assert!((radius(dy) - 10.).abs() < 1e-7);
                assert!((radius(0.) + p.z - 26.25).abs() < 1e-7);
                lo = lo.min(p.z);
                hi = hi.max(p.z);
            }
            assert!((lo - (16.25 - dy.abs())).abs() < 1e-7);
            assert!((hi - (16.25 + dy.abs())).abs() < 1e-7);
            let back = replace(b, &[(wall.id(), wall.surface().clone())]).unwrap();
            close(vol(&back.body), vol(&body));
            for solid in [b, &back.body] {
                let report = with_cx(|cx| scx_check::check(solid, cx, Scope::Full).unwrap());
                assert_eq!(report.class, Class::Solid);
                assert!(report.is_clean(), "{report:?}");
            }
        }
    }
}

/// The same post, its wall moved by a thousandth of the resolution up to the whole of it, along
/// its seam and square to it, near, 1e5 out and 2^28 up its axis, in both modes (PF10961). Up to
/// half the resolution the rim stays a circle, and its edge states how far that stands off the
/// bevel and the wall; past that it is traced. The volume is the ring's integral, `V0 - 5 pi d^2`
/// to `d^4`.
#[test]
fn a_bevels_rim_states_how_far_it_stands_off_a_wall_moved_by_less_than_the_resolution() {
    use scx_num::cert::Proofs;
    use scx_num::math::Affine;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    let q = Point2::new;
    let profile = [
        q(0., 0.),
        q(10., 0.),
        q(10., 16.25),
        q(9.25, 17.),
        q(0., 17.),
    ];
    let v0 = PI * (100. * 16.25 + 0.25 * (100. + 92.5 + 9.25 * 9.25));
    for (o, proofs) in [
        (Point3::ORIGIN, Proofs::Prove),
        (Point3::ORIGIN, Proofs::Sample),
        (Point3::new(1e5, -7e4, 3e4), Proofs::Prove),
        (Point3::new(0., 0., f64::from(1_u32 << 28)), Proofs::Prove),
        (Point3::new(0., 0., f64::from(1_u32 << 28)), Proofs::Sample),
    ] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let sides = (profile.iter().zip(profile.iter().cycle().skip(1)))
            .map(|(&a, &b)| Segment::line(a, b))
            .collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let frame = Frame::new(o, -Vec3::Y, Vec3::X).unwrap();
        let body = scx_make::revolve(&region, &frame, scx_make::Turn::Full, &mut cx);
        let body = body.unwrap().body;
        let is_wall = |s: &Surface| matches!(s, Surface::Cylinder(_));
        let is_bevel = |s: &Surface| matches!(s, Surface::Cone(_));
        let wall = body.faces().find(|f| is_wall(f.surface())).unwrap();
        for d in [1e-8, 1e-6, 4e-6, 5.5e-6, 7e-6, 1e-5] {
            for dir in [Vec3::X, -Vec3::X, Vec3::Y] {
                let what = format!("{o:?} {proofs:?} {d:e} {dir:?}");
                let shift = Affine::translation(dir * d);
                let target = wall.surface().transformed(&shift).unwrap().0;
                let done = replace_faces(&body, &[(wall.id(), target)], &mut cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let b = &done.body;
                assert!((vol(b) - (v0 - 5. * PI * d * d)).abs() < 1e-7, "{what}");
                // The Full check of a traced rim that far up takes minutes, whatever the move.
                if o.z < 1e8 || d < 4.5e-6 {
                    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
                    assert!(report.is_clean(), "{what}: {report:?}");
                }
                let rim = b.edges().find(|e| {
                    let on = |is: &dyn Fn(&Surface) -> bool| {
                        e.fins().any(|f| is(b.face(f.face).unwrap().surface()))
                    };
                    on(&is_wall) && on(&is_bevel)
                });
                let rim = rim.unwrap();
                let EdgeShape::Curve { curve, interval } = rim.shape() else {
                    panic!("{what}: a rim with no curve")
                };
                assert_eq!(matches!(curve, Curve::Circle(_)), d < 4.5e-6, "{what}");
                let mut off = 0.0_f64;
                for i in 0..=64 {
                    let p = curve.point(interval.min() + interval.length() * f64::from(i) / 64.);
                    let w = p - o;
                    let radius = |c: Vec3| Vec3::new(w.x - c.x, w.y - c.y, 0.).length();
                    let bevel = radius(Vec3::new(0., 0., 0.)) + w.z - 26.25;
                    off = off
                        .max((radius(dir * d) - 10.).abs())
                        .max(bevel.abs() * 0.5_f64.sqrt());
                }
                let said = rim.accuracy().map_or(0., |a| a.acc.length().mm());
                let approx = doc.resolution().approx().mm();
                // A traced rim that states nothing is a fit within half the resolution.
                let round = matches!(curve, Curve::Circle(_));
                let most = if round { said + 1e-9 } else { approx };
                assert!(off <= most, "{what}: {off:e} off, {said:e} stated");
                assert!(said <= approx, "{what}: {said:e}");
            }
        }
    }
}
