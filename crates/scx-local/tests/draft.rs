// Written for solidcorex. Apache-2.0.
//! `draft_faces` (research 78 LO11): a box side drafted about its bottom edge to the wedge, a
//! cylinder to the frustum, a pin that narrows and a hole that widens, each held to its
//! closed-form volume and surface and to the check, run twice for the same record bytes; the
//! hinge proof's refusals by name; and a draft whose wall meets a hole refused, naming both.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use common::{class, doc, mm, plain, with_cx, with_nurbs_image_over};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Done;
use scx_brep::op::{NotHonoured, Undrafted, Warning, WarningKind};
use scx_brep::{Brep, Entity, FaceId};
use scx_check::Class;
use scx_local::{DraftRefusal, Drafted, LocalError, LocalRefusal, ReplaceRefusal, draft_faces};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

const DEG: f64 = PI / 180.0;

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

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

/// The plane through `o` with normal `n`.
fn neutral(o: [f64; 3], n: [f64; 3]) -> Plane {
    let z = Vec3::new(n[0], n[1], n[2]);
    let hint = if n[0].abs() < 0.9 { Vec3::X } else { Vec3::Z };
    Plane::new(Frame::new(Point3::new(o[0], o[1], o[2]), z, hint).unwrap())
}

fn floor() -> Plane {
    neutral([0.0; 3], [0.0, 0.0, 1.0])
}

fn up() -> UnitVec3 {
    UnitVec3::Z
}

fn draft(
    b: &Brep,
    faces: &[FaceId],
    n: &Plane,
    pull: UnitVec3,
    angle: f64,
) -> Result<Done<Drafted>, LocalError> {
    with_cx(|cx| draft_faces(b, faces, n, pull, angle, cx))
}

/// The drafted face `f` in `done`: `f` itself, or the face made in its place (a whole round
/// wall contracting is rebuilt by a Boolean, its lineage `f`).
fn drafted_face(done: &Done<Drafted>, f: FaceId) -> scx_brep::Face<'_> {
    done.body.face(f).unwrap_or_else(|| {
        let made = done
            .changes
            .faces
            .created
            .iter()
            .find(|(_, os)| os.contains(scx_brep::Origin::Face(f)))
            .unwrap()
            .0;
        done.body.face(made).unwrap()
    })
}

/// Drafts, then holds the result to the check, its volume and a second run's bytes.
fn drafted(
    b: &Brep,
    faces: &[FaceId],
    n: &Plane,
    pull: UnitVec3,
    angle: f64,
    want: f64,
) -> Done<Drafted> {
    let done = draft(b, faces, n, pull, angle).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = draft(b, faces, n, pull, angle).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done
}

fn refusal(r: Result<Done<Drafted>, LocalError>) -> DraftRefusal {
    match r {
        Err(LocalError::Refused(LocalRefusal::Draft(d))) => d,
        other => panic!("not a draft refusal: {:?}", other.map(|d| d.report.work)),
    }
}

fn block_at(lo: [f64; 3], size: [f64; 3]) -> scx_make::Made<scx_make::BlockFaces> {
    let f = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(&f, size.map(mm), &mut PlainCx::new().cx(&doc())).unwrap()
}

fn cube() -> scx_make::Made<scx_make::BlockFaces> {
    block_at([0.0; 3], [10.0; 3])
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

/// A square `size` x `size` block `h` high with a hole of radius `r` at `at` through it.
fn holed(size: f64, h: f64, at: [f64; 2], r: f64) -> scx_make::Made<scx_make::ExtrudeFaces> {
    let outer = polygon(&[[0.0, 0.0], [size, 0.0], [size, size], [0.0, size]]);
    let hole = vec![Segment::circle(
        Point2::new(at[0], at[1]),
        r,
        Sense::Reversed,
    )];
    let region = Region::new(outer, vec![hole], doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

fn plane_of(b: &Brep, f: FaceId) -> Plane {
    match b.face(f).unwrap().surface() {
        Surface::Plane(p) => *p,
        s => panic!("not a plane: {s:?}"),
    }
}

/// The plane holds `q` and has the unit normal `n` up to sign.
fn plane_is(p: &Plane, q: Point3, n: Vec3) {
    let z = p.frame().z().as_vec();
    assert!(
        (z.dot(n).abs() - 1.0).abs() < 1e-14,
        "normal {z:?} not {n:?}"
    );
    let d = (q - p.frame().origin()).dot(z);
    assert!(d.abs() < 1e-12, "{q:?} {d} off the plane");
}

fn frustum(h: f64, r_lo: f64, r_hi: f64) -> f64 {
    PI * h / 3.0 * (r_lo * r_lo + r_lo * r_hi + r_hi * r_hi)
}

/// Truth: a box side drafted 5 degrees about its bottom edge, pulled up, is the wedge's plane
/// `x = 10 - z tan 5`, through (10, 0, 0) with normal (cos 5, 0, sin 5); the volume loses
/// the wedge `500 tan 5`.
#[test]
fn a_side_turns_about_its_line_on_the_neutral_plane() {
    let b = cube();
    let side = b.faces.sides[1];
    let t = 5.0 * DEG;
    let done = drafted(
        &b.body,
        &[side],
        &floor(),
        up(),
        t,
        1000.0 - 500.0 * fmath::tan(t),
    );
    let p = plane_of(&done.body, side);
    let (s, c) = fmath::sin_cos(t);
    plane_is(&p, Point3::new(10.0, 0.0, 0.0), Vec3::new(c, 0.0, s));
    plane_is(&p, Point3::new(10.0, 7.0, 0.0), Vec3::new(c, 0.0, s));
    // No face apart from the four neighbours stands near the new side: the break-through
    // check computes nothing beyond the replacement's own sections.
    let replaced =
        with_cx(|cx| scx_local::replace_faces(&b.body, &[(side, Surface::Plane(p))], cx)).unwrap();
    assert_eq!(done.report.work, replaced.report.work);
}

/// #96: a second draft sets the angle from the pull, keeping the hinge.
#[test]
fn an_already_tilted_side_takes_the_new_angle() {
    let b = cube();
    let side = b.faces.sides[1];
    let mut body = b.body;
    for t in [7.0 * DEG, 5.0 * DEG, -3.0 * DEG] {
        let done = drafted(
            &body,
            &[side],
            &floor(),
            up(),
            t,
            1000.0 - 500.0 * fmath::tan(t),
        );
        let p = plane_of(&done.body, side);
        let (s, c) = fmath::sin_cos(t);
        for y in [0.0, 10.0] {
            plane_is(&p, Point3::new(10.0, y, 0.0), Vec3::new(c, 0.0, s));
        }
        assert_eq!(done.body.faces().len(), 6);
        assert!(
            done.body
                .faces()
                .all(|f| matches!(f.surface(), Surface::Plane(_)))
        );
        body = done.body;
    }
    let wall = neutral([0.0; 3], [1.0, 0.0, 0.0]);
    assert_eq!(
        refusal(draft(&body, &[side], &wall, up(), 5.0 * DEG)),
        DraftRefusal::PullInNeutralPlane { face: side }
    );
    let reset = scx_local::draft_surfaces(&body, &[side], &floor(), up(), 0.0).unwrap();
    let done = drafted(&body, &[side], &floor(), up(), 0.0, 1000.0);
    let p = plane_of(&done.body, side);
    plane_is(&p, Point3::new(10.0, 0.0, 0.0), Vec3::X);
    assert_eq!(reset, [(side, Surface::Plane(p))]);
}

/// An oblique neutral plane `0.6 y + 0.8 z = 0`: the hinge is the side's trace on it, the
/// lean direction (0, 0.6, 0.8) at sin alpha = 0.8, so sin phi = sin 5 / 0.8 and the side
/// loses `tan phi * (0.6 * 500 + 0.8 * 500)`.
#[test]
fn an_oblique_neutral_plane_hinges_on_its_trace() {
    let b = cube();
    let side = b.faces.sides[1];
    let t = 5.0 * DEG;
    let sp = fmath::sin(t) / 0.8;
    let cp = (1.0 - sp * sp).sqrt();
    let want = 1000.0 - sp / cp * 700.0;
    let n = neutral([0.0; 3], [0.0, 0.6, 0.8]);
    let done = drafted(&b.body, &[side], &n, up(), t, want);
    let first = draft(&b.body, &[side], &n, up(), 7.0 * DEG).unwrap();
    let again = drafted(&first.body, &[side], &n, up(), t, want);
    let p = plane_of(&done.body, side);
    let normal = Vec3::new(cp, 0.6 * sp, 0.8 * sp);
    plane_is(
        &plane_of(&again.body, side),
        Point3::new(10.0, -8.0, 6.0),
        normal,
    );
    plane_is(&p, Point3::new(10.0, 0.0, 0.0), normal);
    // its trace on the neutral plane stays put
    plane_is(&p, Point3::new(10.0, -8.0, 6.0), normal);
    assert!((p.frame().z().dot(*up()).abs() - fmath::sin(t)).abs() < 1e-15);
}

#[test]
fn a_face_that_is_no_side_is_refused() {
    let b = cube();
    let (top, side) = (b.faces.top, b.faces.sides[1]);
    let t = 5.0 * DEG;
    assert_eq!(
        refusal(draft(&b.body, &[top], &floor(), up(), t)),
        DraftRefusal::PlaneAcrossPull { face: top }
    );
    let wall = neutral([0.0; 3], [1.0, 0.0, 0.0]);
    assert_eq!(
        refusal(draft(&b.body, &[side], &wall, up(), t)),
        DraftRefusal::PullInNeutralPlane { face: side }
    );
    // a side parallel to the neutral plane, the pull a hair off it: no hinge
    assert_eq!(
        refusal(draft(&b.body, &[side], &wall, unit(1e-7, 0.0, 1.0), t)),
        DraftRefusal::PlaneParallelToNeutral { face: side }
    );
    // the hinge along the pull: the side leans to neither side of it
    let along = neutral([0.0; 3], [0.6, 0.8, 0.0]);
    assert_eq!(
        refusal(draft(&b.body, &[side], &along, unit(1e-7, 0.0, 1.0), t)),
        DraftRefusal::HingeAlongPull { face: side }
    );
    let ball = scx_make::sphere(&plain(), mm(5.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let f = ball.faces.face;
    assert_eq!(
        refusal(draft(&ball.body, &[f], &floor(), up(), t)),
        DraftRefusal::NotPlaneOrCone { face: f }
    );
}

/// The warning on a face asked that has no draft of its own (row `PF3130`).
fn not_drafted(f: FaceId, why: Undrafted) -> Warning {
    Warning {
        entity: Entity::Face(f),
        kind: WarningKind::PickNotHonoured {
            why: NotHonoured::NotDrafted { why },
        },
    }
}

/// Row `PF3130` (07 §12 rule 4): a face asked with others that has no draft of its own is
/// left as it was and named, the rest drafted as if it had not been asked: the same body as
/// the rest drafted alone, to the record bytes. The cube's four sides with its top (across the
/// pull); a pin's wall with its top (the frustum); two sides about an oblique neutral plane at
/// 10 degrees, one too steep for its hinge. Each face left meets the faces drafted at a right
/// angle (a crease). Every face asked with no draft is refused as alone, the first named.
#[test]
fn a_face_with_no_draft_among_others_is_named_and_the_rest_drafted() {
    let b = cube();
    let (top, bottom) = (b.faces.top, b.faces.bottom);
    let t = 5.0 * DEG;
    let mut faces = b.faces.sides.to_vec();
    let alone = draft(&b.body, &faces, &floor(), up(), t).unwrap();
    faces.push(top);
    let done = draft(&b.body, &faces, &floor(), up(), t).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(
        done.report.warnings,
        [not_drafted(top, Undrafted::PlaneAcrossPull)]
    );
    assert!(alone.report.warnings.is_empty());
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&alone.body).unwrap()
    );
    // a zero angle gives the body back, the top still named
    let flat = draft(&b.body, &faces, &floor(), up(), 0.0).unwrap();
    assert_eq!(
        flat.report.warnings,
        [not_drafted(top, Undrafted::PlaneAcrossPull)]
    );
    close(vol(&flat.body), 1000.0);

    let pin =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let (wall, end) = (pin.faces.wall, pin.faces.top);
    let done = drafted(
        &pin.body,
        &[end, wall],
        &floor(),
        up(),
        t,
        frustum(10.0, 5.0, 5.0 - 10.0 * fmath::tan(t)),
    );
    assert_eq!(
        done.report.warnings,
        [not_drafted(end, Undrafted::PlaneAcrossPull)]
    );

    // about the hinge of `a_draft_steeper_than_its_hinge_is_refused`, side 1 cannot take 10
    // degrees; side 0 can
    let n = neutral([0.0; 3], [0.0, 0.99, 0.141]);
    let (s0, s1) = (b.faces.sides[0], b.faces.sides[1]);
    let alone = draft(&b.body, &[s0], &n, up(), 10.0 * DEG).unwrap();
    let done = draft(&b.body, &[s0, s1], &n, up(), 10.0 * DEG).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(
        done.report.warnings,
        [not_drafted(s1, Undrafted::AngleTooSteep)]
    );
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&alone.body).unwrap()
    );

    // none drafts: the first refused as alone
    assert_eq!(
        refusal(draft(&b.body, &[top, bottom], &floor(), up(), t)),
        DraftRefusal::PlaneAcrossPull { face: top }
    );
}

/// Row `PF3130`: a stadium 20 long along x (flat sides `y = +-5` from `z = 0` to 10, half
/// round ends about the x axis at `z = 0` and 10), its flat side asked with the round end
/// tangent to it. The round's axis is across the pull, so it has no draft; but it meets the
/// flat side smoothly (one wall), and drafting the flat side alone would change what the two
/// asked together mean: refused, naming the round, as alone.
#[test]
fn a_face_with_no_draft_smooth_to_a_face_asked_is_refused() {
    let along_x = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let p = |u: f64, v: f64| Point2::new(u, v);
    let outline = vec![
        Segment::line(p(5.0, 0.0), p(5.0, 10.0)),
        Segment::arc(p(0.0, 10.0), p(5.0, 10.0), p(-5.0, 10.0), Sense::Forward),
        Segment::line(p(-5.0, 10.0), p(-5.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(-5.0, 0.0), p(5.0, 0.0), Sense::Forward),
    ];
    let region = Region::new(outline, vec![], doc().resolution()).unwrap();
    let s = scx_make::extrude(
        &region,
        &along_x,
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let flat = s.faces.walls[0][0];
    let round = s.faces.walls[0][1];
    assert!(matches!(
        s.body.face(round).unwrap().surface(),
        Surface::Cylinder(_)
    ));
    let t = 5.0 * DEG;
    assert_eq!(
        refusal(draft(&s.body, &[flat, round], &floor(), up(), t)),
        DraftRefusal::AxisNotAlongPull { face: round }
    );
}

/// `body` with face `f` stored as a NURBS plane with a knot inserted at mid-span in each
/// direction, or its degree raised by 2 in each (`elevate`): the same plane, a Full-clean
/// body, as a STEP import may store a side.
fn knotted(body: &Brep, f: FaceId, elevate: bool) -> Brep {
    use scx_nurbs_surface::ParamAxis;
    let nb = with_nurbs_image_over(body, f, 0.0);
    let Surface::Nurbs(n) = nb.face(f).unwrap().surface().clone() else {
        panic!("not a NURBS image")
    };
    let mut m = (*n).clone();
    for ax in [ParamAxis::U, ParamAxis::V] {
        let ks = m.knots(ax);
        let mid = 0.5 * (ks[0] + ks[ks.len() - 1]);
        m = if elevate {
            m.elevate(ax, 2).unwrap()
        } else {
            m.insert_knot(ax, mid, 1).unwrap()
        };
    }
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let d0 = doc();
    let mut d = nb.edit();
    d.face_mut(f).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(m));
    d.write_pcurves_fitting(f, &d0, scx_brep::op::Proofs::Prove, &mut budget, &stop)
        .unwrap();
    d.finish(&d0).map_err(|u| u.cause).unwrap().0
}

/// Row `PF3130`, review: a cube side stored as a NURBS plane with a knot inserted, or its
/// degree raised, is not read as a sweep along the pull, so its wall is not built yet
/// (`NotSweptAlongPull`). That is a limit of the draft, not a face with no draft: asked with
/// the other three sides it is refused as alone, never left undrafted and named.
#[test]
fn a_knotted_or_raised_nurbs_side_among_others_is_refused_as_alone() {
    let b = cube();
    let t = 5.0 * DEG;
    let sides = b.faces.sides.to_vec();
    let s0 = sides[0];
    for elevate in [false, true] {
        let kb = knotted(&b.body, s0, elevate);
        assert_eq!(class(&kb), Class::Solid);
        assert_eq!(
            refusal(draft(&kb, &[s0], &floor(), up(), t)),
            DraftRefusal::NotSweptAlongPull { face: s0 }
        );
        assert_eq!(
            refusal(draft(&kb, &sides, &floor(), up(), t)),
            DraftRefusal::NotSweptAlongPull { face: s0 },
            "elevate {elevate}"
        );
    }
}

#[test]
fn bad_calls_are_refused() {
    let b = cube();
    let side = b.faces.sides[1];
    for a in [f64::INFINITY, f64::NAN, PI / 2.0, -PI / 2.0] {
        assert_eq!(
            refusal(draft(&b.body, &[side], &floor(), up(), a)),
            DraftRefusal::AngleOutOfRange
        );
    }
    assert!(matches!(
        draft(&b.body, &[], &floor(), up(), 0.1),
        Err(LocalError::Refused(LocalRefusal::NoFaces))
    ));
    assert!(matches!(
        draft(&b.body, &[side, side], &floor(), up(), 0.1),
        Err(LocalError::Refused(LocalRefusal::Replace(
            ReplaceRefusal::Repeated { face }
        ))) if face == side
    ));
    // angle 0: the faces are checked, the body comes back with no work
    let same = draft(&b.body, &[side], &floor(), up(), 0.0).unwrap();
    close(vol(&same.body), 1000.0);
    assert_eq!(same.report.work, 0);
}

/// Truth: a pin (cylinder r 5 about z, 10 high) drafted 5 degrees about its bottom narrows to
/// the frustum of radii 5 and 5 - 10 tan 5; a hole of radius 2 through a 10 cube widens to
/// the frustum of radii 2 and 2 + 10 tan 5.
#[test]
fn a_pin_narrows_and_a_hole_widens() {
    let t = 5.0 * DEG;
    let k = fmath::tan(t);
    let pin =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let wall = pin.faces.wall;
    let done = drafted(
        &pin.body,
        &[wall],
        &floor(),
        up(),
        t,
        frustum(10.0, 5.0, 5.0 - 10.0 * k),
    );
    let Surface::Cone(c) = drafted_face(&done, wall).surface() else {
        panic!("not a cone");
    };
    // the cone keeps the cylinder's axis, its radius 5 on the neutral plane
    assert_eq!(c.frame().z().as_vec().cross(Vec3::Z).length(), 0.0);
    assert!((c.half_angle().abs() - t).abs() < 1e-15);
    assert!((c.radius().mm() - 5.0).abs() < 1e-12);

    let h = holed(10.0, 10.0, [5.0, 5.0], 2.0);
    let hole = h.faces.walls[1][0];
    let want = 1000.0 - PI * (40.0 + 200.0 * k + 1000.0 * k * k / 3.0);
    drafted(&h.body, &[hole], &floor(), up(), t, want);
}

/// The pull against a pin's axis: pulled down it narrows going down, so drafted about its
/// bottom it widens going up, radius 5 + z tan 5.
#[test]
fn a_pin_pulled_against_its_axis() {
    let t = 5.0 * DEG;
    let pin =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let want = frustum(10.0, 5.0, 5.0 + 10.0 * fmath::tan(t));
    drafted(&pin.body, &[pin.faces.wall], &floor(), -up(), t, want);
}

/// A drafted cylinder keeps its source axis to the bit, about a neutral plane at its top
/// pulled either way.
#[test]
fn a_drafted_cylinder_keeps_its_source_axis() {
    let pin =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let wall = pin.faces.wall;
    let Surface::Cylinder(src) = pin.body.face(wall).unwrap().surface() else {
        panic!("not a cylinder");
    };
    let top = neutral([0.0, 0.0, 10.0], [0.0, 0.0, 1.0]);
    for (pull, deg) in [(up(), 3.0), (-up(), 5.0)] {
        let t = deg * DEG;
        // radius 5 at z = 10, slope -s tan t along +z for pull s z
        let s = pull.z;
        let want = frustum(10.0, 5.0 + 10.0 * s * fmath::tan(t), 5.0);
        let done = drafted(&pin.body, &[wall], &top, pull, t, want);
        let Surface::Cone(c) = drafted_face(&done, wall).surface() else {
            panic!("not a cone");
        };
        assert_eq!(c.frame().x(), src.frame().x());
        assert_eq!(
            c.frame()
                .z()
                .as_vec()
                .cross(src.frame().z().as_vec())
                .length(),
            0.0
        );
        assert_eq!(c.frame().origin(), Point3::new(0.0, 0.0, 10.0));
    }
}

/// A frustum r 10 to 8 over 20 drafted 5 degrees turns its generators from atan(-0.1) to
/// atan(-0.1) - 5 degrees; drafted by its own half-angle it becomes the cylinder r 10.
#[test]
fn a_cone_about_the_pull_turns_its_generators() {
    let made = scx_make::cone(
        &plain(),
        [mm(10.0), mm(8.0)],
        mm(20.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let wall = made.faces.wall;
    let t = 5.0 * DEG;
    let k = fmath::tan(fmath::atan(-0.1) - t);
    drafted(
        &made.body,
        &[wall],
        &floor(),
        up(),
        t,
        frustum(20.0, 10.0, 10.0 + 20.0 * k),
    );
    let Surface::Cone(c) = made.body.face(wall).unwrap().surface() else {
        panic!("not a cone");
    };
    let half = c.half_angle();
    // the angle that cancels the taper: half' = half - theta = 0 for a pin pulled along +z
    let s = c.sense().sign() * c.frame().z().z;
    let done = drafted(
        &made.body,
        &[wall],
        &floor(),
        up(),
        half * s,
        PI * 100.0 * 20.0,
    );
    let Surface::Cylinder(cyl) = drafted_face(&done, wall).surface() else {
        panic!("not a cylinder");
    };
    assert!((cyl.radius().mm() - 10.0).abs() < 1e-12);
}

/// A cone r 10 to 5 over 10 has its apex at z = 20: a neutral plane at 25 or 21 is past it,
/// at 15 (radius 2.5) the cone drafts about its circle there.
#[test]
fn a_cone_about_a_plane_at_or_past_its_apex_is_refused_as_such() {
    let made = scx_make::cone(
        &plain(),
        [mm(10.0), mm(5.0)],
        mm(10.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let wall = made.faces.wall;
    let t = 5.0 * DEG;
    for z in [25.0, 21.0, 20.0] {
        assert_eq!(
            refusal(draft(
                &made.body,
                &[wall],
                &neutral([0.0, 0.0, z], [0.0, 0.0, 1.0]),
                up(),
                t
            )),
            DraftRefusal::NeutralPlanePastApex { face: wall }
        );
    }
    let k = fmath::tan(fmath::atan(-0.5) - t);
    let want = frustum(10.0, 2.5 - 15.0 * k, 2.5 - 5.0 * k);
    let n = neutral([0.0, 0.0, 15.0], [0.0, 0.0, 1.0]);
    drafted(&made.body, &[wall], &n, up(), t, want);
}

#[test]
fn a_cylinder_off_the_pull_is_refused() {
    let pin =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let wall = pin.faces.wall;
    let t = 5.0 * DEG;
    let x = neutral([0.0; 3], [1.0, 0.0, 0.0]);
    assert_eq!(
        refusal(draft(&pin.body, &[wall], &x, UnitVec3::X, t)),
        DraftRefusal::AxisNotAlongPull { face: wall }
    );
    assert_eq!(
        refusal(draft(&pin.body, &[wall], &x, up(), t)),
        DraftRefusal::AxisInNeutralPlane { face: wall }
    );
}

/// The hinge `x = 10, 0.99 y + 0.141 z = 0` is at sin alpha = 0.141 / |(0.99, 0.141)| to
/// the pull: 10 degrees cannot be reached about it, and the refusal's bound is just under
/// asin(sin alpha); 5 degrees can, its new normal at sin 5 to the pull.
#[test]
fn a_draft_steeper_than_its_hinge_is_refused() {
    let b = cube();
    let side = b.faces.sides[1];
    let n = neutral([0.0; 3], [0.0, 0.99, 0.141]);
    let sin_alpha = 0.141 / fmath::hypot(0.99, 0.141);
    let DraftRefusal::AngleTooSteep { face, clear } =
        refusal(draft(&b.body, &[side], &n, up(), 10.0 * DEG))
    else {
        panic!("not too steep");
    };
    assert_eq!(face, side);
    let clear = clear.unwrap();
    let truth = fmath::asin(sin_alpha);
    assert!(clear <= truth && clear > truth - 1e-12, "{clear} {truth}");
    // the bound itself passes the hinge
    assert!(!matches!(
        draft(&b.body, &[side], &n, up(), clear),
        Err(LocalError::Refused(LocalRefusal::Draft(
            DraftRefusal::AngleTooSteep { .. }
        )))
    ));
    let t = 5.0 * DEG;
    let sp = fmath::sin(t) / sin_alpha;
    let tan_phi = sp / (1.0 - sp * sp).sqrt();
    let want = 1000.0 - tan_phi * (0.99 * 500.0 + 0.141 * 500.0) / fmath::hypot(0.99, 0.141);
    let done = drafted(&b.body, &[side], &n, up(), t, want);
    let p = plane_of(&done.body, side);
    assert!((p.frame().z().dot(*up()).abs() - fmath::sin(t)).abs() < 1e-15);
    plane_is(&p, Point3::new(10.0, 0.0, 0.0), p.frame().z().as_vec());
}

/// A face 1e-7 radians off parallel to a neutral plane that holds the pull to 1e-7: its
/// hinge is not proved to the condition, a typed refusal (never a NaN hinge); at 1e-170
/// radians `|n x N|^2` underflows and no hinge is proved either.
#[test]
fn an_ill_conditioned_hinge_is_refused() {
    let b = cube();
    let side = b.faces.sides[1];
    let pull = unit(1e-7, 0.0, 1.0);
    for n in [
        neutral([3.0, 0.0, 0.0], [1.0, 1e-7, 0.0]),
        neutral([0.0; 3], [1.0, 1e-170, 0.0]),
    ] {
        assert_eq!(
            refusal(draft(&b.body, &[side], &n, pull, 5.0 * DEG)),
            DraftRefusal::PlaneParallelToNeutral { face: side }
        );
    }
}

/// Truth: a 40 x 40 x 20 block with a hole r 1 at (37, 20); its side x = 40 drafted 30
/// degrees reaches the hole (the plane meets x = 38 at z = 20 from atan 0.1 on), refused
/// naming both faces with a bound just under atan 0.1; at 5 degrees it keeps clear and the
/// block loses the wedge `8000 tan 5`.
#[test]
fn a_draft_through_a_hole_near_the_side_is_refused() {
    let h = holed(40.0, 20.0, [37.0, 20.0], 1.0);
    let (side, hole) = (h.faces.walls[0][1], h.faces.walls[1][0]);
    let DraftRefusal::BreaksThrough {
        face,
        hole: g,
        clear,
        through,
    } = refusal(draft(&h.body, &[side], &floor(), up(), 30.0 * DEG))
    else {
        panic!("not a break-through");
    };
    assert_eq!((face, g), (side, hole));
    let clear = clear.unwrap();
    let truth = fmath::atan(0.1_f64);
    assert!(clear <= truth && clear > truth - 1e-6, "{clear} {truth}");
    // the pin's point of the hole in the band (`drafted_through`, #19686): on the hole's
    // wall, below the top (its foot on the side, off the side's edges), past the drafted
    // plane through (40, 0, 0) with outward normal (cos 30, 0, sin 30) by the depth given,
    // and no deeper than the wall reaches, at (38, 20, 20)
    let t = through.expect("a point of the hole in the band");
    let (c, sn) = (fmath::cos(30.0 * DEG), fmath::sin(30.0 * DEG));
    let past = (t.at.x - 40.0) * c + t.at.z * sn;
    assert!(
        (fmath::hypot(t.at.x - 37.0, t.at.y - 20.0) - 1.0).abs() < 1e-9 && t.at.z < 20.0,
        "{t:?}"
    );
    assert!(
        (t.depth - past).abs() < 1e-9 && t.depth > 0.0 && t.depth <= 20.0 * sn - 2.0 * c,
        "{t:?}"
    );
    let t = 5.0 * DEG;
    let want = 32000.0 - PI * 20.0 - 8000.0 * fmath::tan(t);
    let done = drafted(&h.body, &[side], &floor(), up(), t, want);
    // at 5 degrees the side's box (x from 40 - 20 tan 5) misses the hole's (x to 38), so
    // the check adds no section to the replacement's own work; no point sampling
    assert!(done.report.work > 0);
}

/// SolidCraft's `a_draft_that_would_cut_through_a_hole_near_the_side_is_refused_naming_it`
/// (the pin's #19686): a 2400 x 1600 x 1000 block centred on the z axis with a blind hole r 95
/// from the top, 500 deep, its wall `wall` from the side x = 1200, and the four sides drafted
/// 3 degrees about the base. The side leans in by 1000 tan 3 = 52.4 at the top, so for the
/// issue's 0.00002 wall and for a 10 one the hole is cut through: refused, naming the side,
/// a face of the hole and a point of it in the band with how far it reaches past the drafted
/// side (the app words its refusal by that point and depth). A 60 wall stays clear and builds
/// the drafted block less the whole hole: `h (a b - k h (a + b) + 4 k^2 h^2 / 3)` with
/// `k = tan 3`, less `pi 95^2 500`.
#[test]
fn a_draft_through_a_blind_hole_near_the_side_names_a_point_of_it() {
    let (a, b, h, r, depth) = (2400.0, 1600.0, 1000.0, 95.0, 500.0);
    let holed = |wall: f64| {
        let block = block_at([-a / 2.0, -b / 2.0, 0.0], [a, b, h]);
        let at = Frame::new(
            Point3::new(a / 2.0 - r - wall, 0.0, h - depth),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let pin =
            scx_make::cylinder(&at, mm(r), mm(depth), &mut PlainCx::new().cx(&doc())).unwrap();
        with_cx(|cx| boolean(&block.body, &pin.body, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    // the four sides, by their flat boxes; the +x one first
    let sides = |body: &Brep| -> Vec<FaceId> {
        let flat = |lo: f64, hi: f64, at: f64| (lo - at).abs() < 1e-3 && (hi - at).abs() < 1e-3;
        let mut out = Vec::new();
        for (axis, at) in [(0, a / 2.0), (0, -a / 2.0), (1, b / 2.0), (1, -b / 2.0)] {
            let f = body
                .faces()
                .find(|f| {
                    let bb = f.bounding_box().unwrap();
                    let c = |p: Point3| if axis == 0 { p.x } else { p.y };
                    flat(c(bb.min()), c(bb.max()), at)
                })
                .unwrap();
            out.push(f.id());
        }
        out
    };
    let t = 3.0 * DEG;
    let (sn, c) = fmath::sin_cos(t);
    for wall in [0.00002, 10.0] {
        let body = holed(wall);
        let faces = sides(&body);
        let DraftRefusal::BreaksThrough { face, through, .. } =
            refusal(draft(&body, &faces, &floor(), up(), t))
        else {
            panic!("wall {wall}: not a break-through");
        };
        assert_eq!(face, faces[0], "wall {wall}: the +x side");
        // a point of the hole (its wall r 95 or its floor z 500), its foot on the side off the
        // side's edges (below the top), past the drafted side through (1200, 0, 0) with
        // outward normal (cos 3, 0, sin 3) by the depth given
        let p = through.expect("a point of the hole in the band");
        let off_axis = fmath::hypot(p.at.x - (a / 2.0 - r - wall), p.at.y);
        assert!(
            ((off_axis - r).abs() < 1e-6 || (p.at.z - (h - depth)).abs() < 1e-6) && p.at.z < h,
            "wall {wall}: {p:?}"
        );
        let past = (p.at.x - a / 2.0) * c + p.at.z * sn;
        assert!(
            (p.depth - past).abs() < 1e-6 && p.depth > 0.0,
            "wall {wall}: {p:?}"
        );
    }
    let k = fmath::tan(t);
    let block = h * (a * b - k * h * (a + b) + 4.0 * k * k * h * h / 3.0);
    let body = holed(60.0);
    let faces = sides(&body);
    drafted(&body, &faces, &floor(), up(), t, block - PI * r * r * depth);
}

/// A pocket 5 deep into the side x = 40 (y 15..25, z 5..15): its faces share the side's
/// vertices, so the replacement judges them; at 5 degrees the side and the pocket close to
/// `31500 - 7000 tan 5`, at 30 degrees the pocket's ceiling would turn inside out and is no
/// break-through.
#[test]
fn a_draft_into_the_empty_space_of_a_pocket_is_not_a_break_through() {
    let block = block_at([0.0; 3], [40.0, 40.0, 20.0]);
    let cut = block_at([35.0, 15.0, 5.0], [6.0, 10.0, 10.0]);
    let body = with_cx(|cx| boolean(&block.body, &cut.body, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let side = body
        .faces()
        .find(|f| {
            let bb = f.bounding_box().unwrap();
            (bb.min().x - 40.0).abs() < 1e-3 && (bb.max().x - 40.0).abs() < 1e-3
        })
        .unwrap()
        .id();
    let t = 5.0 * DEG;
    drafted(
        &body,
        &[side],
        &floor(),
        up(),
        t,
        31500.0 - 7000.0 * fmath::tan(t),
    );
    let steep = draft(&body, &[side], &floor(), up(), 30.0 * DEG);
    assert!(!matches!(
        steep,
        Err(LocalError::Refused(LocalRefusal::Draft(
            DraftRefusal::BreaksThrough { .. }
        )))
    ));
}

/// `body` with each of `faces` given as the NURBS image of its surface over its edges' box
/// widened by `pad` (`LO11n`'s truth bodies).
fn with_nurbs_images(body: &Brep, faces: &[FaceId], pad: f64) -> Brep {
    faces
        .iter()
        .fold(body.clone(), |b, &f| with_nurbs_image_over(&b, f, pad))
}

/// `LO11n`: the cube's side x = 10 drafted 5 degrees with every other face the NURBS image of
/// its plane. The neighbours' sections are traced (`LO3n`), the far side's box misses the new
/// side's, and the closed form is the analytic cube's: the wedge plane through (10, 0, 0)
/// with normal (cos 5, 0, sin 5), V = 1000 - 500 tan 5. The NURBS side x = 0, a plane's
/// image swept along the pull, drafted the same way is the mirror wedge on its wall.
#[test]
fn a_side_drafted_among_nurbs_neighbours_is_the_wedge() {
    let b = cube();
    let side = b.faces.sides[1];
    let others = [
        b.faces.top,
        b.faces.bottom,
        b.faces.sides[0],
        b.faces.sides[2],
        b.faces.sides[3],
    ];
    // trimmed patches: a section ending exactly at a patch's domain corner (the hinge's end
    // on an untrimmed front image) is left Unresolved by the trace (Open in research 78)
    let body = with_nurbs_images(&b.body, &others, 2.0);
    assert!(
        others
            .iter()
            .all(|&f| matches!(body.face(f).unwrap().surface(), Surface::Nurbs(_)))
    );
    let t = 5.0 * DEG;
    let done = drafted(
        &body,
        &[side],
        &floor(),
        up(),
        t,
        1000.0 - 500.0 * fmath::tan(t),
    );
    let p = plane_of(&done.body, side);
    let (s, c) = fmath::sin_cos(t);
    plane_is(&p, Point3::new(10.0, 0.0, 0.0), Vec3::new(c, 0.0, s));
    // The NURBS side x = 0, swept straight along the pull, takes its drafted wall (`PF866`):
    // the same wedge on the other side.
    let west = b.faces.sides[3];
    let done = drafted(
        &body,
        &[west],
        &floor(),
        up(),
        t,
        1000.0 - 500.0 * fmath::tan(t),
    );
    assert!(matches!(
        done.body.face(west).unwrap().surface(),
        Surface::Nurbs(_)
    ));
}

/// `PF866`: a pin of radius 5 and height 10 made of two half-round sides, each given as its
/// NURBS image (rational quadratic round the axis, linear along it), so each is swept along
/// the pull and takes the drafted wall. Drafted 5 degrees about its bottom it is the frustum
/// of radii 5 and 5 - 10 tan 5, the cylinder's own cone, to the walls' certified nets; the two
/// walls are tangent along their edges, which are given (no section). At 30 degrees the
/// section shrinks to the axis 5 / tan 30 = 8.66 up, under the top: the wall folds. The NURBS
/// image of the top, across the pull, is not swept along it.
#[test]
fn a_nurbs_pin_takes_the_drafted_wall() {
    let c = Point2::new(0.0, 0.0);
    let (e, w) = (Point2::new(5.0, 0.0), Point2::new(-5.0, 0.0));
    let outline = vec![
        Segment::arc(c, e, w, Sense::Forward),
        Segment::arc(c, w, e, Sense::Forward),
    ];
    let region = Region::new(outline, vec![], doc().resolution()).unwrap();
    let pin = scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let sides = pin.faces.walls[0].clone();
    let body = with_nurbs_images(&pin.body, &sides, 0.0);
    let t = 5.0 * DEG;
    let done = draft(&body, &sides, &floor(), up(), t).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    let want = frustum(10.0, 5.0, 5.0 - 10.0 * fmath::tan(t));
    let got = vol(&done.body);
    assert!((got - want).abs() <= 1e-7 * want, "{got} != {want}");
    for &f in &sides {
        assert!(matches!(
            done.body.face(f).unwrap().surface(),
            Surface::Nurbs(_)
        ));
    }
    assert!(matches!(
        refusal(draft(&body, &sides, &floor(), up(), 30.0 * DEG)),
        DraftRefusal::WallFolds { face } if sides.contains(&face)
    ));
    let top = pin.faces.end;
    let flat = with_nurbs_image_over(&pin.body, top, 6.0);
    assert_eq!(
        refusal(draft(&flat, &[top], &floor(), up(), t)),
        DraftRefusal::NotSweptAlongPull { face: top }
    );
}

/// A cubic's part of `x dy` round a loop and its length, by 5-point Gauss on 64 pieces (`x y'`
/// is of degree 5: exact).
fn cubic_area_length(cubic: &[Point2; 4]) -> (f64, f64) {
    let nodes = [
        -0.906_179_845_938_664,
        -0.538_469_310_105_683,
        0.0,
        0.538_469_310_105_683,
        0.906_179_845_938_664,
    ];
    let weights = [
        0.236_926_885_056_189,
        0.478_628_670_499_366,
        0.568_888_888_888_889,
        0.478_628_670_499_366,
        0.236_926_885_056_189,
    ];
    let at = |t: f64| {
        let s = 1.0 - t;
        let b = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
        let db = [
            -3.0 * s * s,
            3.0 * s * (s - 2.0 * t),
            3.0 * t * (2.0 * s - t),
            3.0 * t * t,
        ];
        let (mut q, mut dq) = ([0.0; 2], [0.0; 2]);
        for k in 0..4 {
            let c = [cubic[k].x, cubic[k].y];
            for i in 0..2 {
                q[i] += b[k] * c[i];
                dq[i] += db[k] * c[i];
            }
        }
        (q, dq)
    };
    let (mut area, mut length) = (0.0, 0.0);
    for piece in 0..64 {
        let (a, w) = (f64::from(piece) / 64.0, 1.0 / 64.0);
        for (x, g) in nodes.iter().zip(weights) {
            let (q, dq) = at(a + 0.5 * w * (1.0 + x));
            area += 0.5 * w * g * q[0] * dq[1];
            length += 0.5 * w * g * fmath::hypot(dq[0], dq[1]);
        }
    }
    (area, length)
}

/// A D: the square's sides `y = 0` and `y = 10` and `x = 0`, and `round` running tangent from
/// (10, 0) to (10, 10) round the end, of area `area` and length `length` with the square's
/// sides, turning a half turn smoothly; 10 high, every side drafted about the bottom 3
/// degrees in and out. At height `z` the section is the outline moved in by
/// `d = z tan(theta)`: with its two square corners its area is
/// `area - length d + (2 + pi / 2) d^2`, so the solid is
/// `area h - length t h^2 / 2 + (2 + pi / 2) t^2 h^3 / 3`.
fn d_drafts(round: Vec<Segment>, area: f64, length: f64) {
    let pt = |x: f64, y: f64| Point2::new(x, y);
    let mut outline = vec![Segment::line(pt(0.0, 0.0), pt(10.0, 0.0))];
    outline.extend(round);
    outline.extend([
        Segment::line(pt(10.0, 10.0), pt(0.0, 10.0)),
        Segment::line(pt(0.0, 10.0), pt(0.0, 0.0)),
    ]);
    let region = Region::new(outline, vec![], doc().resolution()).unwrap();
    let h = 10.0;
    let d = scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let sides = d.faces.walls[0].clone();
    for sense in [1.0, -1.0] {
        let theta = sense * 3.0 * DEG;
        let t = fmath::tan(theta);
        let done = draft(&d.body, &sides, &floor(), up(), theta).unwrap();
        assert_eq!(class(&done.body), Class::Solid);
        let want = area * h - length * t * h * h / 2.0 + (2.0 + PI / 2.0) * t * t * h * h * h / 3.0;
        let got = vol(&done.body);
        assert!(
            (got - want).abs() <= 1e-7 * want,
            "{sense}: {got} != {want}"
        );
    }
}

/// `PF866` beside planes: the D's end is two cubics, the halves of (10, 0), (15, 0),
/// (15, 10), (10, 10) ([`d_drafts`]). The planes meet the cubics' walls, and the walls each
/// other, along given edges (tangent, no section).
#[test]
fn a_d_of_planes_and_a_cubic_drafts_with_tangent_edges_given() {
    let pt = |x: f64, y: f64| Point2::new(x, y);
    let cubics = [
        [pt(10.0, 0.0), pt(12.5, 0.0), pt(13.75, 2.5), pt(13.75, 5.0)],
        [
            pt(13.75, 5.0),
            pt(13.75, 7.5),
            pt(12.5, 10.0),
            pt(10.0, 10.0),
        ],
    ];
    let (mut area, mut length) = (0.0, 30.0);
    for c in &cubics {
        let (a, l) = cubic_area_length(c);
        area += a;
        length += l;
    }
    let round = cubics
        .iter()
        .map(|c| Segment::cubic(c[0], c[1], c[2], c[3]))
        .collect();
    d_drafts(round, area, length);
}

/// `PF866` beside a cone: the D's end is a quarter circle about (10, 5) of radius 5 to
/// (15, 5), then a cubic (15, 5), (15, 7.5), (12.5, 10), (10, 10) ([`d_drafts`]). The arc's
/// side drafts to a cone, which meets the cubic's wall along a given edge (tangent, no
/// section). The arc's `x dy` is `50 + 25 pi / 4` and its length `5 pi / 2`.
#[test]
fn a_d_of_planes_an_arc_and_a_cubic_drafts_with_tangent_edges_given() {
    let pt = |x: f64, y: f64| Point2::new(x, y);
    let cubic = [pt(15.0, 5.0), pt(15.0, 7.5), pt(12.5, 10.0), pt(10.0, 10.0)];
    let (a, l) = cubic_area_length(&cubic);
    let round = vec![
        Segment::arc(pt(10.0, 5.0), pt(10.0, 0.0), pt(15.0, 5.0), Sense::Forward),
        Segment::cubic(cubic[0], cubic[1], cubic[2], cubic[3]),
    ];
    d_drafts(round, a + 50.0 + 25.0 * PI / 4.0, l + 30.0 + 5.0 * PI / 2.0);
}

/// A 40 x 40 x 20 block with a square hole `[x0, x0 + 2] x [y0, y0 + 2]` through it, the
/// hole's four walls given as the NURBS images of their planes.
fn square_holed(x0: f64, y0: f64) -> (Brep, FaceId, Vec<FaceId>) {
    let outer = polygon(&[[0.0, 0.0], [40.0, 0.0], [40.0, 40.0], [0.0, 40.0]]);
    let hole = polygon(&[
        [x0, y0],
        [x0, y0 + 2.0],
        [x0 + 2.0, y0 + 2.0],
        [x0 + 2.0, y0],
    ]);
    let region = Region::new(outer, vec![hole], doc().resolution()).unwrap();
    let m = scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let side = m.faces.walls[0][1];
    let walls = m.faces.walls[1].clone();
    (with_nurbs_images(&m.body, &walls, 0.0), side, walls)
}

/// `LO11n` truth: the square hole `[36, 38] x [19, 21]` with NURBS walls. The side x = 40
/// drafted 30 degrees about z = 0 meets the wall x = 38 at z = 2 / tan 30 < 20: refused,
/// naming the side and a hole wall (the traced section, cut where it crosses the walls'
/// edges), with a bound just under the angle at which the side first reaches that wall's box
/// at z = 20 (atan 0.1 for the near wall and the y walls, atan 0.2 for the far wall). At 5
/// degrees the side keeps clear: V = 32000 - 80 - 8000 tan 5.
#[test]
fn a_draft_through_a_nurbs_walled_hole_is_refused_naming_both() {
    let (body, side, walls) = square_holed(36.0, 19.0);
    let DraftRefusal::BreaksThrough {
        face,
        hole: g,
        clear,
        through,
    } = refusal(draft(&body, &[side], &floor(), up(), 30.0 * DEG))
    else {
        panic!("not a break-through");
    };
    assert_eq!(face, side);
    assert!(walls.contains(&g), "{g:?}");
    // the wall's vertical edges reach past the drafted side below the top: a point named
    assert!(
        through.is_some_and(|t| t.depth > 0.0 && t.at.z < 20.0),
        "{through:?}"
    );
    assert!(matches!(body.face(g).unwrap().surface(), Surface::Nurbs(_)));
    // the bound is for the named wall's box: the side first reaches it at its largest x
    // (38 for the y walls and the near wall, 36 for the far one), z = 20
    let near_x = body
        .face(g)
        .unwrap()
        .bounding_box()
        .unwrap()
        .max()
        .x
        .round();
    let truth = fmath::atan((40.0 - near_x) / 20.0);
    let clear = clear.unwrap();
    assert!(clear <= truth && clear > truth - 1e-6, "{clear} {truth}");
    let t = 5.0 * DEG;
    drafted(
        &body,
        &[side],
        &floor(),
        up(),
        t,
        32000.0 - 80.0 - 8000.0 * fmath::tan(t),
    );
}

/// `LO11n` truth: the square hole `[36, 38] x [2, 4]` with NURBS walls, the side x = 40
/// drafted about the oblique neutral plane `0.6 y + 0.8 z = 0` until `tan phi = 0.08`
/// (`sin theta = 0.8 sin phi`). The side's box reaches x = 36.8, past the hole's, so each
/// wall's section is traced; but over the hole (y <= 4, z <= 20) the side stays at
/// x >= 40 - 0.08 (2.4 + 16) > 38, so none meets inside both faces:
/// V = 32000 - 80 - 0.08 (0.6 * 16000 + 0.8 * 8000) = 30640. At `tan phi = 0.15` the side
/// reaches x = 37.24 over the hole and opens it near the top: the pin refuses that
/// (`BreaksThrough`); scx builds it since its crossing loops resolve a face that comes apart
/// (ledger-offset-13 slice 1, #26597), the block less the side's wedge and less the hole's
/// part on the solid's side, `32000 - 80 - 0.15 (0.6 * 16000 + 0.8 * 8000)` plus the hole's
/// part past the side, `integral_2^4 0.06 ((0.4 + 0.09 y) / 0.12)^2 dy = 11.29 / 3` (Simpson,
/// exact for the quadratic).
#[test]
fn an_oblique_draft_past_a_nurbs_walled_hole_traces_and_keeps_clear() {
    let (body, side, _) = square_holed(36.0, 2.0);
    let n = neutral([0.0; 3], [0.0, 0.6, 0.8]);
    let theta = |tan_phi: f64| fmath::asin(0.8 * fmath::sin(fmath::atan(tan_phi)));
    let done = drafted(&body, &[side], &n, up(), theta(0.08), 30640.0);
    let p = plane_of(&done.body, side);
    let replaced =
        with_cx(|cx| scx_local::replace_faces(&body, &[(side, Surface::Plane(p))], cx)).unwrap();
    // a traced section for each wall whose box the side's reaches (x = 38 and both y walls;
    // the x = 36 wall lies past the side's box at x >= 36.8), beyond the replacement's own work
    assert!(
        done.report.work >= replaced.report.work + 3,
        "{} {}",
        done.report.work,
        replaced.report.work
    );
    drafted(
        &body,
        &[side],
        &n,
        up(),
        theta(0.15),
        32000.0 - 80.0 - 0.15 * (0.6 * 16000.0 + 0.8 * 8000.0) + 11.29 / 3.0,
    );
}

/// `LO11n` truth with a NURBS top: the square-holed block of the test above with its top also
/// a NURBS image. Drafted, the side's top edge is a traced NURBS curve, and a wall's section
/// crosses the top's surface: a NURBS curve against a NURBS surface both ways, searched since
/// 80 `BO23g`. The geometry is the test above's, so the answer is too: at 30 degrees the side
/// breaks through, naming the side and a wall with the bound for that wall's box; at 5
/// degrees it keeps clear, V = 32000 - 80 - 8000 tan 5.
#[test]
fn a_draft_through_a_nurbs_hole_under_a_nurbs_top_is_refused_naming_both() {
    let (body, side, walls) = square_holed(36.0, 19.0);
    let top = body
        .faces()
        .find(|f| {
            f.bounding_box()
                .is_some_and(|b| b.min().z > 19.0 && b.max().x > 39.0)
        })
        .unwrap()
        .id();
    let body = with_nurbs_images(&body, &[top], 2.0);
    let DraftRefusal::BreaksThrough {
        face,
        hole: g,
        clear,
        through,
    } = refusal(draft(&body, &[side], &floor(), up(), 30.0 * DEG))
    else {
        panic!("not a break-through");
    };
    assert_eq!(face, side);
    assert!(walls.contains(&g), "{g:?}");
    // the wall's vertical edges reach past the drafted side below the top: a point named
    assert!(
        through.is_some_and(|t| t.depth > 0.0 && t.at.z < 20.0),
        "{through:?}"
    );
    let near_x = body
        .face(g)
        .unwrap()
        .bounding_box()
        .unwrap()
        .max()
        .x
        .round();
    let truth = fmath::atan((40.0 - near_x) / 20.0);
    let clear = clear.unwrap();
    assert!(clear <= truth && clear > truth - 1e-6, "{clear} {truth}");
    let t = 5.0 * DEG;
    drafted(
        &body,
        &[side],
        &floor(),
        up(),
        t,
        32000.0 - 80.0 - 8000.0 * fmath::tan(t),
    );
}

/// solidcore#23001 (issue #22807, pin 750a307f11, `draft_surface`'s span test): an R 10, height 100
/// cylinder drafted 6 degrees about its base would close to a point at z = 10 / tan 6 (about
/// 95.1), inside the face, so it is refused (the pin: `ConeCloses`; scx: the replace step's
/// `ConePastApex`, the top's vertices past the apex); drafted 5 degrees its apex is at
/// about 114.3, past the top, and it builds the frustum of radii 10 and 10 - 100 tan 5.
#[test]
fn a_cylinder_that_closes_before_its_top_is_refused() {
    let tall = scx_make::cylinder(
        &plain(),
        mm(10.0),
        mm(100.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let wall = tall.faces.wall;
    // scx refuses it where its replace step finds the top's vertices past the new apex.
    assert!(matches!(
        draft(&tall.body, &[wall], &floor(), up(), 6.0 * DEG),
        Err(LocalError::Refused(LocalRefusal::Replace(
            ReplaceRefusal::ConePastApex { .. }
        )))
    ));
    let t = 5.0 * DEG;
    drafted(
        &tall.body,
        &[wall],
        &floor(),
        up(),
        t,
        frustum(100.0, 10.0, 10.0 - 100.0 * fmath::tan(t)),
    );
}

/// The faces of `b` that reach the floor and are not horizontal.
fn floor_sides(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            let low = f.bounding_box().unwrap().min().z.abs() < 1e-3;
            low && !matches!(f.surface(), Surface::Plane(p) if p.frame().z().z.abs() > 0.5)
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// Parts on z = 0 to 50 with a notch r 1.2, 10 deep, through the rim at (0, 10): a cylinder
/// r 10, a block 20 x 20 and a frustum r 25 to 10. Their sides drafted 3 degrees about the
/// floor pass the notch's wall at the top: leaning in to y 7.38 (frustum 7.14), short of the
/// wall's y 8.8, leaning out to 12.62 (12.79), past its 11.2. Leaning out, the side passes
/// outside the notch over its whole height (row `PF1764`, the pin's #18252 `covered_recess`):
/// the notch closes into a pocket, the drafted part less the notch's whole disc over its 10 of
/// height, the pin's 20138.347563289, 25653.301548989 and 58045.321477400, with the pin's
/// counts ([5, 6, 4] faces, edges and vertices; the block [8, 15, 10]). The block leaning in
/// is refused, naming the side, the wall and a corner of the notch on the rim (the pin's
/// `SideMissesFace`; scx-offset takes the notch off first, PF1748). A round side leaning in
/// builds (row `PF1446`: the notch lies inside the old wall, the body less the radial sweep,
/// [`a_round_side_drafted_in_past_a_notch_in_its_rim_builds_to_its_closed_form`]).
///
/// Truth for the bound: the side's radius (or y) `h0 - k z` is in the wall's 8.8 to 11.2 only
/// on one side of `z = zc`, so no common point is nearer than `|50 - zc|` to the corner
/// (+-1.2, 10, 50), and the one at y 8.8 or 11.2 is nearer than that and a step of 1.2 each
/// way across; the bound found is more than a third of that and no more than it.
#[test]
fn a_side_drafted_past_a_notch_in_its_rim_closes_it_or_is_refused_naming_the_wall() {
    let d = doc();
    let cyl = |at: Point3, r: f64, h: f64| {
        let f = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        scx_make::cylinder(&f, mm(r), mm(h), &mut PlainCx::new().cx(&d))
            .unwrap()
            .body
    };
    let frustum = scx_make::cone(
        &Frame::WORLD,
        [mm(25.0), mm(10.0)],
        mm(50.0),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let parts = [
        (cyl(Point3::new(0.0, 0.0, 0.0), 10.0, 50.0), 10.0, 0.0),
        (
            block_at([-10.0, -10.0, 0.0], [20.0, 20.0, 50.0]).body,
            10.0,
            0.0,
        ),
        (frustum, 25.0, 0.3),
    ];
    let notch = cyl(Point3::new(0.0, 10.0, 40.0), 1.2, 10.0);
    for (i, (part, h0, k0)) in parts.iter().enumerate() {
        let body = with_cx(|cx| boolean(part, &notch, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let sides = floor_sides(&body);
        // leaning out: the pocket (PF1764)
        let pocket = draft(&body, &sides, &floor(), up(), -3.0 * DEG)
            .unwrap_or_else(|e| panic!("part {i} out: {e:?}"));
        let want = [20_138.347_563_289, 25_653.301_548_989, 58_045.321_477_400][i];
        let got = vol(&pocket.body);
        assert!(
            (got - want).abs() < 1e-9 * want,
            "part {i} out: {got} vs {want}"
        );
        let counts = [
            pocket.body.faces().count(),
            pocket.body.edges().count(),
            pocket.body.vertices().count(),
        ];
        assert_eq!(
            counts,
            if i == 1 { [8, 15, 10] } else { [5, 6, 4] },
            "part {i}"
        );
        // a round side leaning in contracts past the notch (the test below)
        let angles: &[f64] = if *k0 > 0.0 || i == 0 {
            &[]
        } else {
            &[3.0 * DEG]
        };
        for &angle in angles {
            let DraftRefusal::MissesWall {
                face,
                wall,
                vertex,
                clear,
            } = refusal(draft(&body, &sides, &floor(), up(), angle))
            else {
                panic!("part {i} at {angle}: not a wall missed");
            };
            let p = body.vertex(vertex).unwrap().point();
            assert!((p.x.abs() - 1.2).abs() < 0.2 && (p.z - 50.0).abs() < 1e-9);
            assert!(p.y > 9.0, "{p:?}");
            let on = |f: FaceId| {
                body.face(f)
                    .unwrap()
                    .uses()
                    .any(|u| u.start().id() == vertex)
            };
            assert!(sides.contains(&face) && on(face) && on(wall));
            let Surface::Cylinder(c) = body.face(wall).unwrap().surface() else {
                panic!("the wall is the notch's cylinder");
            };
            assert!((c.radius().mm() - 1.2).abs() < 1e-12);
            let k = fmath::tan(fmath::atan(*k0) + angle);
            let reach = if angle > 0.0 { 8.8 } else { 11.2 };
            let along = (50.0 - (h0 - reach) / k).abs();
            let most = (along * along + 2.0 * 1.44).sqrt();
            assert!(
                clear <= most && clear > along / 3.0,
                "part {i} at {angle}: {clear} {along}"
            );
        }
    }
}

/// The area shared by circles of radii `big` and `r` whose centres are `d` apart.
fn lens(big: f64, r: f64, d: f64) -> f64 {
    if d >= big + r {
        return 0.0;
    }
    if d <= (big - r).abs() {
        return PI * big.min(r) * big.min(r);
    }
    let a = (d * d + r * r - big * big) / (2.0 * d * r);
    let b = (d * d + big * big - r * r) / (2.0 * d * big);
    let k = (-d + r + big) * (d + r - big) * (d - r + big) * (d + r + big);
    r * r * fmath::acos(a) + big * big * fmath::acos(b) - 0.5 * k.sqrt()
}

/// Row `PF1446` (SolidCraft #18252, the pin's
/// `a_cones_side_drafted_in_past_a_notch_in_its_rim_builds_to_its_closed_form`): the cylinder
/// r 10 and the frustum r 25 to 10, notched r 1.2 about (0, 10) from z 40 up through the rim,
/// their sides drafted 3 degrees in about the floor. The drafted side passes inside the notch
/// near the top, so the notch survives only as a bite in the side; the notch lies inside the
/// old wall, so the draft is the body less the radial sweep, as for a whole side.
///
/// Truth: the drafted side is `R(z) = h0 - k z`, `k = tan(atan(k0) + 3 deg)`, a frustum of
/// volume `pi 50/3 (R0^2 + R0 R1 + R1^2)`, less the notch's lens with each section,
/// `lens(R(z), 1.2, 10)` from z 40 up to where it empties (`R = 8.8`), integrated by Simpson's
/// rule in `u` with `z = z_end - u^2` (the lens vanishes as `(z_end - z)^1.5` there). The
/// frustum's is the rig case's 30-digit 44645.6729051.
#[test]
fn a_round_side_drafted_in_past_a_notch_in_its_rim_builds_to_its_closed_form() {
    notched_rounds_drafted_in(0.0);
}

/// The notch of
/// [`a_round_side_drafted_in_past_a_notch_in_its_rim_builds_to_its_closed_form`] turned about
/// the axis (the pin's #18252 `OldWall::holds_edge`): the arc where the notch's wall meets the
/// top plane then has a box whose far corner stands past the old wall, though the arc itself is
/// inside it; the pin proves it inside from its ends (`arc_peaks_at_its_ends`). Truth: the
/// parts are round, so the volume is the unturned one.
#[test]
fn a_round_side_drafted_in_past_a_turned_notch_in_its_rim_builds_to_its_closed_form() {
    for turn in [30.0, 45.0, 60.0, 135.0] {
        notched_rounds_drafted_in(turn * DEG);
    }
}

/// The cylinder and the frustum notched at `turn` about the axis from +y, drafted 3 degrees
/// in, held to their closed forms.
fn notched_rounds_drafted_in(turn: f64) {
    let d = doc();
    let cyl = |at: Point3, r: f64, h: f64| {
        let f = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        scx_make::cylinder(&f, mm(r), mm(h), &mut PlainCx::new().cx(&d))
            .unwrap()
            .body
    };
    let frustum = scx_make::cone(
        &Frame::WORLD,
        [mm(25.0), mm(10.0)],
        mm(50.0),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let notch = cyl(
        Point3::new(10.0 * fmath::sin(turn), 10.0 * fmath::cos(turn), 40.0),
        1.2,
        10.0,
    );
    for (part, h0, k0) in [
        (cyl(Point3::new(0.0, 0.0, 0.0), 10.0, 50.0), 10.0, 0.0),
        (frustum, 25.0, 0.3),
    ] {
        let body = with_cx(|cx| boolean(&part, &notch, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let sides = floor_sides(&body);
        let k = fmath::tan(fmath::atan(k0) + 3.0 * DEG);
        let radius = |z: f64| h0 - k * z;
        let (r0, r1) = (radius(0.0), radius(50.0));
        let whole = PI * 50.0 / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
        let end = ((h0 - 8.8) / k).min(50.0);
        let span = (end - 40.0).max(0.0).sqrt();
        let n: i32 = 20_000;
        let step = span / f64::from(n);
        let bite: f64 = (0..=n)
            .map(|i| {
                let u = step * f64::from(i);
                let w = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                w * lens(radius(end - u * u), 1.2, 10.0) * 2.0 * u
            })
            .sum::<f64>()
            * step
            / 3.0;
        let want = whole - bite;
        if k0 > 0.0 {
            assert!((want - 44_645.672_905_1).abs() < 1e-6, "{want}");
        }
        let done = draft(&body, &sides, &floor(), up(), 3.0 * DEG)
            .unwrap_or_else(|e| panic!("h0 {h0} turn {turn}: {e:?}"));
        let got = vol(&done.body);
        assert!(
            (got - want).abs() <= 1e-8 * want,
            "h0 {h0} turn {turn}: {got} vs {want}"
        );
        assert_eq!(class(&done.body), Class::Solid);
    }
}

/// Truth: the notched block's side x = 10 alone drafted meets no wall of the notch (which is
/// in the side y = 10), so the draft builds: the block and its notch less the side's wedge.
#[test]
fn a_draft_beside_a_notched_side_still_builds() {
    let d = doc();
    let block = block_at([-10.0, -10.0, 0.0], [20.0, 20.0, 50.0]).body;
    let f = Frame::new(Point3::new(0.0, 10.0, 40.0), Vec3::Z, Vec3::X).unwrap();
    let notch = scx_make::cylinder(&f, mm(1.2), mm(10.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&block, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let side = body
        .faces()
        .find(|f| f.bounding_box().unwrap().min().x > 9.99)
        .unwrap()
        .id();
    let t = fmath::tan(3.0 * DEG);
    let want = 20000.0 - PI * 1.44 * 0.5 * 10.0 - 0.5 * 50.0 * 50.0 * t * 20.0;
    drafted(&body, &[side], &floor(), up(), 3.0 * DEG, want);
}

/// The pin's `a_cylinder_whose_top_rounds_contracts_with_a_cap_on_its_rims_plane`
/// (`local_operation`, its `contract_complete_cone` route): a cylinder of radius 1 standing on
/// z = 0.3 to the height 0.7, drafted 1 in 10 about its bottom, its top rim's height
/// 0.3 + 0.7 not a double. The wall meets its end planes again as the frustum of radii 1 and
/// 0.93, `pi 0.7 (1 + 0.93 + 0.93^2) / 3`.
#[test]
fn a_cylinder_whose_top_rounds_drafts_to_its_frustum() {
    let o = Point3::new(0.1, 0.2, 0.3);
    let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
    let pin = scx_make::cylinder(&frame, mm(1.0), mm(0.7), &mut PlainCx::new().cx(&doc())).unwrap();
    let base = neutral([0.1, 0.2, 0.3], [0.0, 0.0, 1.0]);
    let t = fmath::atan(0.1);
    drafted(
        &pin.body,
        &[pin.faces.wall],
        &base,
        up(),
        t,
        frustum(0.7, 1.0, 1.0 - 0.7 * 0.1),
    );
}

/// The pin's `radial_sweeps_close_at_the_hinge_or_on_two_annular_caps` (`local_operation`):
/// a cylinder of radius 10 and height 20 drafted 1 in 10 about z = 0 (the hinge on the
/// bottom rim) and about z = -10 (below it, both rims moving in). The wall is the frustum of
/// radii `10 + 0.1 n` and `8 + 0.1 n` for the neutral height `n`.
#[test]
fn a_cylinder_drafted_about_its_rim_or_below_it_is_the_frustum() {
    let pin =
        scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc())).unwrap();
    for n in [0.0, -10.0] {
        let at = neutral([0.0, 0.0, n], [0.0, 0.0, 1.0]);
        let want = frustum(20.0, 10.0 + 0.1 * n, 8.0 + 0.1 * n);
        drafted(
            &pin.body,
            &[pin.faces.wall],
            &at,
            up(),
            fmath::atan(0.1),
            want,
        );
    }
}

/// The pin's `contract_complete_cone` route (`local_operation`, its radial sweep): a cylinder
/// of radius 10 and height 20 with a ball cavity of radius 0.3 at radius 9.5 and height 18,
/// inside the annulus the draft takes away, drafted 1 in 10 about its bottom. The body less
/// the sweep loses the cavity with the annulus: the frustum of radii 10 and 8,
/// `pi 20 (100 + 80 + 64) / 3 = 5110.32`, a Solid of one shell.
#[test]
fn a_cavity_inside_the_annulus_a_contracting_draft_takes_goes_with_it() {
    let pin =
        scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let at = Frame::new(Point3::new(9.5, 0.0, 18.0), Vec3::Z, Vec3::X).unwrap();
    let ball = scx_make::sphere(&at, mm(0.3), &mut PlainCx::new().cx(&doc())).unwrap();
    let b = with_cx(|cx| boolean(&pin.body, &ball.body, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let want = frustum(20.0, 10.0, 8.0);
    close(want, 5_110.324_049_839_397);
    let done = drafted(&b, &[wall], &floor(), up(), fmath::atan(0.1), want);
    assert_eq!(done.body.shells().count(), 2);
    assert!(
        done.body
            .faces()
            .all(|f| !matches!(f.surface(), Surface::Sphere(_)))
    );
}

/// The cylinder r 10 on z = 0, cut at the plane through (0, 0, 50) tilted `tilt` about x (so
/// its top is `z = 50 + y tan(tilt)`), and notched about (0, 10) from z = 40 up through the top
/// by a cylinder r 1.2, or by a countersunk cone from r 1.2 at z 40 to r 3.2 at z 60
/// (`r = 1.2 + 0.1 (z - 40)`).
fn notched_under_a_top(tilt: f64, cone: bool) -> Brep {
    let d = doc();
    let body = scx_make::cylinder(&plain(), mm(10.0), mm(60.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let (s, c) = (fmath::sin(tilt), fmath::cos(tilt));
    // the cutter is the slab above the tilted plane: its frame's y runs up the plane
    let f = Frame::new(
        Point3::new(-30.0, -30.0 * c, 50.0 - 30.0 * s),
        Vec3::new(0.0, -s, c),
        Vec3::X,
    )
    .unwrap();
    let cap = scx_make::block(
        &f,
        [mm(60.0), mm(60.0), mm(30.0)],
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&body, &cap, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let nf = Frame::new(Point3::new(0.0, 10.0, 40.0), Vec3::Z, Vec3::X).unwrap();
    let notch = if cone {
        scx_make::cone(
            &nf,
            [mm(1.2), mm(3.2)],
            mm(20.0),
            &mut PlainCx::new().cx(&d),
        )
        .unwrap()
        .body
    } else {
        scx_make::cylinder(&nf, mm(1.2), mm(20.0), &mut PlainCx::new().cx(&d))
            .unwrap()
            .body
    };
    with_cx(|cx| boolean(&body, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// Row `TG47` (the pin's #24982, `passed_wall`): the wall passed is a cone (a countersunk notch
/// through the rim), and the third face at the corner is a plane tilted 10 degrees to the floor.
/// A side drafted 3 degrees either way refuses, naming the side, the notch's wall and a corner
/// of the notch on the rim, as for a cylinder's wall: the cone's recess is not one the radial
/// sweep proves (the pin's `recesses_inside` takes planes and cylinders only), and a tilted top
/// makes the rims ellipses, which the sweep does not take; both are left to the replacement,
/// whose failed corner is the one named. A cylinder's wall under a level top still builds
/// leaning in (the comparison; PF1446).
///
/// Truth for the corner: it lies on the notch's wall (`hypot(x, y - 10) = 1.2 + 0.1 (z - 40)`
/// for the cone, 1.2 for the cylinder), on the top plane (`z = 50 + y tan(tilt)`), and on the
/// side's old cylinder (`hypot(x, y) = 10`), and the bound `clear` is positive and within the
/// part's height (60). (Leaning in, the new side lies wholly inside the notch's reach, so the
/// body the draft means is the frustum itself; the refusal is the pin's design, not the
/// closed form: it is not claimed to be right, only to name the wall. `scx_offset::draft_faces`
/// takes a cylinder notch passed whole off first and builds the closed form, PF1748,
/// `draft_passed.rs`.)
#[test]
fn a_side_drafted_past_a_cone_wall_or_under_a_tilted_top_is_refused_naming_the_wall() {
    let tilt = 10.0 * DEG;
    // (tilt, notch a cone, the corner on the notch's floor not the top): the cone notch under a
    // level top, and both notches under the tilted one (the cone's corner falls on its floor)
    for (tilt, cone, floor_corner) in [(0.0, true, false), (tilt, false, false), (tilt, true, true)]
    {
        let body = notched_under_a_top(tilt, cone);
        let sides = floor_sides(&body);
        assert_eq!(sides.len(), 1, "tilt {tilt} cone {cone}");
        for angle in [3.0 * DEG, -3.0 * DEG] {
            let case = format!("tilt {tilt} cone {cone} angle {angle}");
            let DraftRefusal::MissesWall {
                face,
                wall,
                vertex,
                clear,
            } = refusal(draft(&body, &sides, &floor(), up(), angle))
            else {
                panic!("{case}: not a wall missed");
            };
            assert_eq!(face, sides[0], "{case}");
            match (body.face(wall).unwrap().surface(), cone) {
                (Surface::Cone(_), true) => {}
                (Surface::Cylinder(c), false) => {
                    assert!((c.radius().mm() - 1.2).abs() < 1e-12, "{case}");
                }
                (other, _) => panic!("{case}: the wall is {other:?}"),
            }
            let on = |f: FaceId| {
                body.face(f)
                    .unwrap()
                    .uses()
                    .any(|u| u.start().id() == vertex)
            };
            assert!(on(face) && on(wall), "{case}");
            let p = body.vertex(vertex).unwrap().point();
            let notch_r = if cone { 1.2 + 0.1 * (p.z - 40.0) } else { 1.2 };
            // the third face at the corner: the notch's floor or the tilted top
            let on_floor = (p.z - 40.0).abs() < 1e-9;
            let on_top = (p.z - (50.0 + p.y * fmath::tan(tilt))).abs() < 1e-9;
            assert!(
                (fmath::hypot(p.x, p.y - 10.0) - notch_r).abs() < 1e-9
                    && (fmath::hypot(p.x, p.y) - 10.0).abs() < 1e-9
                    && on_floor != on_top,
                "{case}: {p:?}"
            );
            assert_eq!(on_floor, floor_corner, "{case}");
            assert!(clear > 0.0 && clear <= 60.0, "{case}: {clear}");
        }
    }
    // the comparison: the level top and a cylinder's wall leaning in builds
    let body = notched_under_a_top(0.0, false);
    let sides = floor_sides(&body);
    assert!(draft(&body, &sides, &floor(), up(), 3.0 * DEG).is_ok());
}

/// The pin's `contract_complete_cone` lineage (its pairs from `rims_by_end`): the cylinder r 10,
/// height 20, drafted 1 in 10 about its bottom (the hinge there, a cap on top) and about
/// z = -10 (caps at both ends). On a capped end the new rim, the drafted wall meeting the end
/// plane at the new radius, takes the old rim's place (`Origin::Edge` of it); at the hinge
/// the old rim stays; the seam is no rim and names nothing.
#[test]
fn a_contracted_walls_new_rims_take_the_old_rims_place() {
    let pin =
        scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let wall = pin.faces.wall;
    let rim_at = |z: f64| {
        pin.body
            .edges()
            .find(|e| e.fins().any(|f| f.face != wall) && (e.start().point().z - z).abs() < 1e-9)
            .unwrap()
            .id()
    };
    let rims = [rim_at(0.0), rim_at(20.0)];
    for (n, caps) in [(0.0, [false, true]), (-10.0, [true, true])] {
        let at = neutral([0.0, 0.0, n], [0.0, 0.0, 1.0]);
        let done = draft(&pin.body, &[wall], &at, up(), fmath::atan(0.1)).unwrap();
        let named: Vec<_> = done
            .changes
            .edges
            .created
            .iter()
            .filter(|(_, os)| os.iter().any(|o| matches!(o, scx_brep::Origin::Edge(_))))
            .collect();
        assert_eq!(named.len(), caps.iter().filter(|&&c| c).count(), "{n}");
        for (end, (&rim, cap)) in rims.iter().zip(caps).enumerate() {
            let z = 20.0 * end as f64;
            if !cap {
                assert!(done.body.edge(rim).is_some(), "the hinge rim stays");
                continue;
            }
            let (new, os) = named
                .iter()
                .find(|(_, os)| os.contains(scx_brep::Origin::Edge(rim)))
                .unwrap();
            assert_eq!(os.as_slice(), [scx_brep::Origin::Edge(rim)]);
            let p = done.body.edge(*new).unwrap().start().point();
            let r = (p.x * p.x + p.y * p.y).sqrt();
            assert!((p.z - z).abs() < 1e-9, "{n}: {p:?}");
            assert!((r - (10.0 + 0.1 * n - 0.1 * z)).abs() < 1e-9, "{n}: {r}");
        }
    }
}

/// The pin's `hostile_drafts_are_refused` drafts a side of the 30 x 20 x 10 block about the
/// floor by just under a right angle, and its `split_edges_at_step_corners_in` splits an
/// edge at a gap end before the draft is refused (ledger-offset-29 handoff). The drafted
/// side lies nearly on the floor, turned to face up across the top: scx refuses it as well,
/// the new side's orientation unsettled.
#[test]
fn a_side_drafted_just_under_a_right_angle_is_refused() {
    let b = block_at([0.0; 3], [30.0, 20.0, 10.0]);
    let side = b.faces.sides[0];
    assert!(matches!(
        draft(&b.body, &[side], &floor(), up(), 1.569_796_326_794_896),
        Err(LocalError::Unsupported(_))
    ));
}
