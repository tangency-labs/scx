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
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::Done;
use scx_brep::op::{NotHonoured, Undrafted, Warning, WarningKind};
use scx_brep::{Brep, EdgeShape, Entity, FaceId, FitCause, PcurveWriteError};
use scx_check::Class;
use scx_curve::{Curve, CurveError};
use scx_local::{
    DraftAngle, DraftRefusal, Drafted, LocalCause, LocalDefect, LocalError, LocalRefusal,
    MoveUnsupported, ReplaceRefusal, draft_faces, draft_picks,
};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface, SurfaceError};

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
    with_cx(|cx| draft_faces(b, faces, n, pull, DraftAngle::FromPull(angle), cx))
}

/// [`draft`] by `angle` from where each face stands.
fn turned(
    b: &Brep,
    faces: &[FaceId],
    n: &Plane,
    pull: UnitVec3,
    angle: f64,
) -> Result<Done<Drafted>, LocalError> {
    with_cx(|cx| draft_faces(b, faces, n, pull, DraftAngle::FromFace(angle), cx))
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

/// Drafts from the pull, then holds the result to the check, its volume and a second run's
/// bytes.
fn drafted(
    b: &Brep,
    faces: &[FaceId],
    n: &Plane,
    pull: UnitVec3,
    angle: f64,
    want: f64,
) -> Done<Drafted> {
    drafted_by(b, faces, n, pull, DraftAngle::FromPull(angle), want)
}

/// [`drafted`] by `angle`, wherever it is measured from.
fn drafted_by(
    b: &Brep,
    faces: &[FaceId],
    n: &Plane,
    pull: UnitVec3,
    angle: DraftAngle,
    want: f64,
) -> Done<Drafted> {
    let made = || with_cx(|cx| draft_faces(b, faces, n, pull, angle, cx)).unwrap();
    let done = made();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = made();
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
    // check computes nothing beyond the replacement's own sections. A cube is a prism, so whether
    // the side reaches its other end is read first: a unit for the loop, each of its 4 sides, the
    // 6 faces and the 4 corners of the other end. Whether it is a block's top on a plate is read
    // next, each edge of a face for its two: the 4 of the side and the 4 of each wall beside it, those
    // walls first only as far as their edge on the far face, which looks another way. That face is
    // read once for its plane, and its edge on each wall held against the side's.
    let replaced = |limit: u64| {
        let mut own = PlainCx::with_budget(limit);
        let with = [(side, Surface::Plane(p))];
        let made = scx_local::replace_faces(&b.body, &with, &mut own.cx(&doc()));
        (made.is_ok(), own.charged())
    };
    // What the sections took is the first limit that is enough for the replacement, whose report
    // says how many there were; the check of its faces' loops, on a budget of its own, is noted.
    let sections = (0..1000).find(|&limit| replaced(limit).0).unwrap();
    let loops = replaced(u64::MAX).1;
    let beside = |e: scx_brep::Edge<'_>| e.fins().any(|f| f.face == side);
    let walls: Vec<_> = b.body.faces().filter(|f| f.id() != side).collect();
    let far = walls.iter().find(|f| !f.uses().any(|u| beside(u.edge())));
    let far = far.unwrap().id();
    let to_far: usize = walls
        .iter()
        .filter(|f| f.id() != far)
        .map(|f| {
            let on_far = |u: scx_brep::Use<'_>| u.edge().fins().any(|x| x.face == far);
            1 + f.uses().position(on_far).unwrap()
        })
        .sum();
    let read = 2 * (4 + 4 * 4 + to_far as u64) + 1 + 4;
    assert_eq!(done.report.work, sections + loops + (1 + 4 + 6 + 4) + read);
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
        // Only a zero draft straightens.
        assert!(straightened(&done).is_empty(), "{t}");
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
    let reset =
        scx_local::draft_surfaces(&body, &[side], &floor(), up(), DraftAngle::FromPull(0.0))
            .unwrap();
    let done = drafted(&body, &[side], &floor(), up(), 0.0, 1000.0);
    let p = plane_of(&done.body, side);
    plane_is(&p, Point3::new(10.0, 0.0, 0.0), Vec3::X);
    assert_eq!(reset, [(side, Surface::Plane(p))]);
    // PF5888: the zero read as upright is named, with the side's -3 degrees before.
    let named = straightened(&done);
    assert_eq!(named.len(), 1, "{named:?}");
    assert_eq!(named[0].0, side);
    assert!((named[0].1 + 3.0 * DEG).abs() < 1e-12, "{named:?}");
}

/// The faces `done` names straightened by a zero draft, with their tilt before (row `PF5888`).
fn straightened(done: &Done<Drafted>) -> Vec<(FaceId, f64)> {
    done.report
        .warnings
        .iter()
        .filter_map(|w| match (w.entity, w.kind) {
            (Entity::Face(f), WarningKind::DraftStraightened { tilt }) => Some((f, tilt.rad())),
            _ => None,
        })
        .collect()
}

/// PF5888: a zero draft on two sides tilted opposite ways (+7 and -5 degrees about their feet)
/// and an upright third sets both tilted sides back parallel to the pull, the cube's 1000 mm3,
/// and names each once with its tilt before; the upright side is not named. A zero draft of
/// the upright side alone names nothing and gives the cube back.
#[test]
fn a_zero_draft_names_each_side_it_straightens() {
    let b = cube();
    let [front, right, _, left] = b.faces.sides;
    let tilted = drafted(
        &b.body,
        &[right],
        &floor(),
        up(),
        7.0 * DEG,
        1000.0 - 500.0 * fmath::tan(7.0 * DEG),
    );
    let tilted = drafted(
        &tilted.body,
        &[left],
        &floor(),
        up(),
        -5.0 * DEG,
        1000.0 - 500.0 * fmath::tan(7.0 * DEG) + 500.0 * fmath::tan(5.0 * DEG),
    );
    let done = drafted(
        &tilted.body,
        &[right, front, left],
        &floor(),
        up(),
        0.0,
        1000.0,
    );
    plane_is(
        &plane_of(&done.body, right),
        Point3::new(10.0, 0.0, 0.0),
        Vec3::X,
    );
    plane_is(
        &plane_of(&done.body, left),
        Point3::new(0.0, 0.0, 0.0),
        Vec3::X,
    );
    let mut named = straightened(&done);
    named.sort_by_key(|n| n.0);
    let mut want = [(right, 7.0 * DEG), (left, -5.0 * DEG)];
    want.sort_by_key(|n| n.0);
    assert_eq!(named.len(), 2, "{named:?}");
    for ((f, t), (g, u)) in named.iter().zip(want) {
        assert_eq!(*f, g);
        assert!((t - u).abs() < 1e-12, "{named:?}");
    }
    assert_eq!(done.report.warnings.len(), 2, "{:?}", done.report.warnings);

    let upright = drafted(&b.body, &[front], &floor(), up(), 0.0, 1000.0);
    assert!(
        upright.report.warnings.is_empty(),
        "{:?}",
        upright.report.warnings
    );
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
    // PF5888: a zero draft stands the side back up about the same trace, named once with its
    // draft before, 5 degrees (not its 6.25 degree turn about the oblique hinge). Drafting the
    // upright side by the angle named gives the tilted plane back; a second zero names nothing.
    let reset = drafted(&done.body, &[side], &n, up(), 0.0, 1000.0);
    plane_is(
        &plane_of(&reset.body, side),
        Point3::new(10.0, -8.0, 6.0),
        Vec3::X,
    );
    let named = straightened(&reset);
    assert_eq!(named.len(), 1, "{named:?}");
    assert_eq!(named[0].0, side);
    assert!((named[0].1 - t).abs() < 1e-12, "{named:?}");
    assert_eq!(
        reset.report.warnings.len(),
        1,
        "{:?}",
        reset.report.warnings
    );
    let redone = drafted(&reset.body, &[side], &n, up(), named[0].1, want);
    let q = plane_of(&redone.body, side);
    plane_is(&q, Point3::new(10.0, 0.0, 0.0), normal);
    plane_is(&q, Point3::new(10.0, -8.0, 6.0), normal);
    let twice = drafted(&reset.body, &[side], &n, up(), 0.0, 1000.0);
    assert!(
        twice.report.warnings.is_empty(),
        "{:?}",
        twice.report.warnings
    );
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

/// A budget that ends in the proof whether the top meets a side at a crease says nothing of the
/// top: the draft is `Exhausted` at the limit given, not refused as the top alone. The cube's
/// sides drafted with the top, at each limit from 0 to the first that is enough: every one before
/// it is `Exhausted`, and there the body is that of a run without a limit. [`draft_picks`] reads
/// the same proofs: `Exhausted` at each limit short of them, the picks at their work.
#[test]
fn a_budget_spent_on_the_picks_is_exhausted_and_no_refusal() {
    let b = cube();
    let (doc, n, angle) = (doc(), floor(), DraftAngle::FromPull(5.0 * DEG));
    let mut faces = b.faces.sides.to_vec();
    faces.push(b.faces.top);
    let picks = |limit: u64| {
        let mut own = PlainCx::with_budget(limit);
        let read = draft_picks(&b.body, &faces, &n, up(), angle, &mut own.cx(&doc));
        (read, own.charged())
    };
    let run = |limit: u64| {
        let mut own = PlainCx::with_budget(limit);
        let made = draft_faces(&b.body, &faces, &n, up(), angle, &mut own.cx(&doc));
        (made, own.charged())
    };
    let spent_at = |e: &LocalError| match e {
        LocalError::Defect(LocalDefect::Curve(CurveError::Exhausted(x))) => Some(x.limit),
        _ => None,
    };

    let (free, proofs) = picks(u64::MAX);
    assert!(proofs > 0);
    for limit in 0..proofs {
        let (read, told) = picks(limit);
        let short = read.unwrap_err();
        assert_eq!(spent_at(&short), Some(limit), "{limit}: {short:?}");
        let (made, charged) = run(limit);
        let short = made.unwrap_err();
        assert_eq!(spent_at(&short), Some(limit), "{limit}: {short:?}");
        // what was done is told, the charge that ran out with it
        assert!(told > limit && charged > limit, "{limit}: {told} {charged}");
    }
    assert_eq!(picks(proofs).0, free);

    let free = run(u64::MAX).0.unwrap();
    let most = 10 * free.report.work;
    let made = (0..most).find_map(|limit| match run(limit).0 {
        Ok(done) => Some(done),
        Err(short) => {
            let spent = scx_base::error::ErrorKind::Exhausted;
            assert_eq!(short.kind(), spent, "{limit}: {short:?}");
            None
        }
    });
    let made = made.unwrap();
    assert_eq!(made.report, free.report);
    assert_eq!(
        scx_record::encode(&made.body).unwrap(),
        scx_record::encode(&free.body).unwrap()
    );
}

/// A draft's limit is the work it reports: with just that it builds the body of a run without a
/// limit, and at every limit below it is `Exhausted`, naming the limit given and not what was left
/// of it for a later step. The cube's sides with its top, one side of it, whose reading of the
/// block's other end names the face and no limit; a block with a bore, its sides and the bore's
/// wall, and that wall alone; a pin narrowing (a Boolean), widening and closing in a point; the
/// cube's sides closing in a roof; and a side leant past the end of its boss, whose wall's loop then
/// crosses itself, with the boss's seam down and up.
#[test]
fn a_draft_needs_the_work_it_reports_and_names_the_limit_given() {
    let (cube, block) = (cube(), holed(20.0, 10.0, [10.0, 10.0], 3.0));
    let pin = with_cx(|cx| scx_make::cylinder(&plain(), mm(5.0), mm(10.0), cx)).unwrap();
    let mut all = cube.faces.sides.to_vec();
    all.push(cube.faces.top);
    let upright = floor_sides(&block.body);
    let round = |f: &&FaceId| {
        matches!(
            block.body.face(**f).unwrap().surface(),
            Surface::Cylinder(_)
        )
    };
    let bore = [*upright.iter().find(round).unwrap()];
    let wall = [pin.faces.wall];
    let point = fmath::atan(0.5) / DEG;
    let bosses = [-1.0, 1.0].map(side_boss);
    let leant = bosses.each_ref().map(at_twenty);
    let cases = [
        ("cube", &cube.body, &all[..], 5.0),
        ("cube, steeper", &cube.body, &all[..], 12.0),
        ("one side", &cube.body, &all[1..2], 5.0),
        ("bored block", &block.body, &upright[..], 3.0),
        ("bore alone", &block.body, &bore[..], 3.0),
        ("pin in", &pin.body, &wall[..], 5.0),
        ("pin out", &pin.body, &wall[..], -5.0),
        ("pin to a point", &pin.body, &wall[..], point),
        ("roof", &cube.body, &all[..4], 60.0),
        ("past a boss", &bosses[0], &leant[..1], -20.0),
        ("past a boss, seam up", &bosses[1], &leant[1..], -20.0),
    ];
    for (name, b, faces, degrees) in cases {
        let run = |limit: u64| {
            let mut own = PlainCx::with_budget(limit);
            let angle = DraftAngle::FromPull(degrees * DEG);
            let made = draft_faces(b, faces, &floor(), up(), angle, &mut own.cx(&doc()));
            (made, own.charged())
        };
        let (free, charged) = run(u64::MAX);
        let free = free.unwrap();
        let work = free.report.work;
        assert_eq!(charged, work, "{name}");
        let made = run(work).0.unwrap();
        assert_eq!(made.report, free.report, "{name}");
        assert_eq!(
            scx_record::encode(&made.body).unwrap(),
            scx_record::encode(&free.body).unwrap(),
            "{name}"
        );
        for limit in 0..work {
            let short = run(limit).0.unwrap_err();
            let spent = scx_base::error::ErrorKind::Exhausted;
            assert_eq!(short.kind(), spent, "{name}, {limit} of {work}: {short:?}");
            let named = match short {
                LocalError::Defect(
                    LocalDefect::Curve(CurveError::Exhausted(x))
                    | LocalDefect::Surface(SurfaceError::Exhausted(x)),
                ) => x.limit,
                LocalError::Boolean(BooleanError::Exhausted { limit }) => limit,
                LocalError::Unsupported(LocalCause::Move(MoveUnsupported::ClipBudget { face })) => {
                    assert_eq!([face], faces, "{name}, {limit} of {work}");
                    limit
                }
                other => panic!("{name}, {limit} of {work}: {other:?}"),
            };
            assert_eq!(named, limit, "{name}, of {work}");
        }
    }
}

/// A block 20 x 20 x 10 with a boss of radius 4 along x, 3 high, on its side x = 20 about
/// (20, 10, 5), the boss's seam up or down by the sign of `seam`.
fn side_boss(seam: f64) -> Brep {
    let to = Vec3::new(0.0, 0.0, seam);
    let along_x = Frame::new(Point3::new(20.0, 10.0, 5.0), Vec3::X, to).unwrap();
    let boss = with_cx(|cx| scx_make::cylinder(&along_x, mm(4.0), mm(3.0), cx)).unwrap();
    let block = block_at([0.0; 3], [20.0, 20.0, 10.0]);
    let joined = with_cx(|cx| boolean(&block.body, &boss.body, BooleanOp::Union, cx));
    joined.unwrap().body
}

/// The flat face of `b` on x = 20.
fn at_twenty(b: &Brep) -> FaceId {
    let on = |x: f64| (x - 20.0).abs() < 1e-3;
    let side = b.faces().find(|f| {
        let reach = f.bounding_box().unwrap();
        matches!(f.surface(), Surface::Plane(_)) && on(reach.min().x) && on(reach.max().x)
    });
    side.unwrap().id()
}

/// A side leant past the end of its boss, so that the boss wall's loop crosses itself: what its
/// rebuild took is told, and where the wall is of a kind not rebuilt (a boss with a step in its end,
/// in the stretch to cut off) too. A replacement's report has its calls alone, as before, and
/// the scratch has the rest.
#[test]
fn a_rebuild_of_a_wall_crossing_itself_tells_what_it_took() {
    let angle = DraftAngle::FromPull(-20.0 * DEG);
    for seam in [-1.0, 1.0] {
        let b = side_boss(seam);
        let side = [at_twenty(&b)];
        let mut own = PlainCx::new();
        let made = draft_faces(&b, &side, &floor(), up(), angle, &mut own.cx(&doc()));
        // 16 for the rebuild, one of them its section.
        let work = made.unwrap().report.work;
        assert_eq!((work, own.charged()), (210 + 16, 210 + 16), "{seam}");

        let (sin, cos) = fmath::sin_cos(20.0 * DEG);
        let x = Vec3::new(cos, 0.0, -sin);
        let leant = Plane::new(Frame::new(Point3::new(20.0, 0.0, 0.0), x, Vec3::Y).unwrap());
        let with = [(side[0], Surface::Plane(leant))];
        let mut own = PlainCx::new();
        let made = scx_local::replace_faces(&b, &with, &mut own.cx(&doc()));
        let work = made.unwrap().report.work;
        assert_eq!((work, own.charged()), (11, 59 + 15), "{seam}");
    }

    let step = block_at([22.5, 10.0, 0.0], [5.0, 20.0, 10.0]);
    let b = side_boss(-1.0);
    let b = with_cx(|cx| boolean(&b, &step.body, BooleanOp::Subtract, cx));
    let b = b.unwrap().body;
    let mut own = PlainCx::new();
    let made = draft_faces(
        &b,
        &[at_twenty(&b)],
        &floor(),
        up(),
        angle,
        &mut own.cx(&doc()),
    );
    assert!(matches!(refusal(made), DraftRefusal::BreaksThrough { .. }));
    assert_eq!(own.charged(), 65 + 37);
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

/// Row `PF12574`: a cube side stored as a NURBS plane with a knot inserted, or its degree raised, is
/// drafted as the plane is, alone and with the other three sides (`draft_net_wall.rs` has the other
/// ways to write it). By hand: a side takes the wedge `10 * 10^2 tan 5 / 2`, all four leave the frustum
/// between the squares of side 10 and `10 - 20 tan 5`.
#[test]
fn a_knotted_or_raised_nurbs_side_drafts_alone_and_among_others() {
    let b = cube();
    let t = 5.0 * DEG;
    let sides = b.faces.sides.to_vec();
    let s0 = sides[0];
    let one = 1000.0 - 500.0 * fmath::tan(t);
    let top = 10.0 - 20.0 * fmath::tan(t);
    let all = 10.0 / 3.0 * (100.0 + 10.0 * top + top * top);
    for elevate in [false, true] {
        let kb = knotted(&b.body, s0, elevate);
        assert_eq!(class(&kb), Class::Solid);
        for (picks, want) in [(&sides[..1], one), (&sides[..], all)] {
            let done = draft(&kb, picks, &floor(), up(), t).unwrap();
            let got = vol(&done.body);
            assert!(
                (got - want).abs() <= 1e-7 * want,
                "{elevate}: {got} != {want}"
            );
            assert!(
                done.report.warnings.is_empty(),
                "{:?}",
                done.report.warnings
            );
        }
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

/// A frustum r 10 to 8 over 20 drafted 5 degrees from where it stands turns its generators from atan(-0.1) to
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
    drafted_by(
        &made.body,
        &[wall],
        &floor(),
        up(),
        DraftAngle::FromFace(t),
        frustum(20.0, 10.0, 10.0 + 20.0 * k),
    );
    let Surface::Cone(c) = made.body.face(wall).unwrap().surface() else {
        panic!("not a cone");
    };
    let half = c.half_angle();
    // the angle that cancels the taper: half' = half - theta = 0 for a pin pulled along +z
    let s = c.sense().sign() * c.frame().z().z;
    let done = drafted_by(
        &made.body,
        &[wall],
        &floor(),
        up(),
        DraftAngle::FromFace(half * s),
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
    drafted_by(&made.body, &[wall], &n, up(), DraftAngle::FromFace(t), want);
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

/// The draft of the test above that is refused, after the loops of the block's two holed faces were
/// read: that reading is work no report carries, and the scratch says it.
#[test]
fn a_draft_refused_past_the_reading_of_its_loops_tells_it() {
    let h = holed(40.0, 20.0, [37.0, 20.0], 1.0);
    let (side, doc) = (h.faces.walls[0][1], doc());
    let mut own = PlainCx::new();
    let mut cx = own.cx(&doc);
    let angle = DraftAngle::FromPull(30.0 * DEG);
    let made = draft_faces(&h.body, &[side], &floor(), up(), angle, &mut cx);
    let (charged, lost) = (cx.scratch.charged(), cx.scratch.unreported());
    assert!(matches!(refusal(made), DraftRefusal::BreaksThrough { .. }));
    // 75 were charged before the faces were put in place, and 98 are the loops' reading.
    assert_eq!((charged, lost), (75, 75 + 98));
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

/// A pin of two nets widened by 5 degrees fits its rims' pcurves, on what the steps before left: a
/// budget that ends in such a fit names the limit given too.
#[test]
fn a_budget_that_ends_in_a_fit_names_the_limit_given() {
    let c = Point2::new(0.0, 0.0);
    let (e, w) = (Point2::new(5.0, 0.0), Point2::new(-5.0, 0.0));
    let outline = vec![
        Segment::arc(c, e, w, Sense::Forward),
        Segment::arc(c, w, e, Sense::Forward),
    ];
    let region = Region::new(outline, vec![], doc().resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(10.0));
    let pin = with_cx(|cx| scx_make::extrude(&region, &plain(), span, cx)).unwrap();
    let walls = &pin.faces.walls[0];
    let pin = with_nurbs_images(&pin.body, walls, 0.0);
    let run = |limit: u64| {
        let mut own = PlainCx::with_budget(limit);
        let angle = DraftAngle::FromPull(-5.0 * DEG);
        draft_faces(&pin, walls, &floor(), up(), angle, &mut own.cx(&doc()))
    };
    let work = run(u64::MAX).unwrap().report.work;
    let mut fits = 0;
    for part in 1..4 {
        let limit = work * part / 4;
        let named = match run(limit).unwrap_err() {
            LocalError::Defect(LocalDefect::Pcurves(PcurveWriteError::Fit {
                cause: FitCause::Exhausted(x),
                ..
            })) => {
                fits += 1;
                x.limit
            }
            LocalError::Defect(LocalDefect::Curve(CurveError::Exhausted(x))) => x.limit,
            other => panic!("{limit} of {work}: {other:?}"),
        };
        assert_eq!(named, limit, "of {work}");
    }
    assert!(fits > 0);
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

/// A D of planes, an arc and a cubic, extruded along (1, 1, 0) and drafted about x + y = 1, a
/// little above its foot. Every kind of side is measured from the neutral plane itself: the plane's
/// point 2^40 along it either way, on it to the last digit, changes nothing.
#[test]
fn a_slide_of_the_neutral_plane_in_itself_moves_no_side() {
    let pt = |x: f64, y: f64| Point2::new(x, y);
    let outline = vec![
        Segment::line(pt(0.0, 0.0), pt(10.0, 0.0)),
        Segment::arc(pt(10.0, 5.0), pt(10.0, 0.0), pt(15.0, 5.0), Sense::Forward),
        Segment::cubic(pt(15.0, 5.0), pt(15.0, 7.5), pt(12.5, 10.0), pt(10.0, 10.0)),
        Segment::line(pt(10.0, 10.0), pt(0.0, 10.0)),
        Segment::line(pt(0.0, 10.0), pt(0.0, 0.0)),
    ];
    let region = Region::new(outline, vec![], doc().resolution()).unwrap();
    let foot = neutral([0.0; 3], [1.0, 1.0, 0.0]);
    let d = scx_make::extrude(
        &region,
        foot.frame(),
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let sides = d.faces.walls[0].clone();
    let made = |w: f64| {
        let n = neutral([1.0 + w, -w, 0.0], [1.0, 1.0, 0.0]);
        let done = draft(&d.body, &sides, &n, unit(1.0, 1.0, 0.0), 3.0 * DEG).unwrap();
        assert_eq!(class(&done.body), Class::Solid);
        vol(&done.body)
    };
    let want = made(0.0);
    let far = f64::from(1 << 20) * f64::from(1 << 20);
    for w in [far, -far] {
        close(made(w), want);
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
        let pocket = turned(&body, &sides, &floor(), up(), -3.0 * DEG)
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
            } = refusal(turned(&body, &sides, &floor(), up(), angle))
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
        let done = turned(&body, &sides, &floor(), up(), 3.0 * DEG)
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

/// What the radial sweep's Boolean says reaches the caller (row `PF3482`): a square hollow whose
/// one corner lies on the drafted wall, 9 from the axis at height 10, touches it there alone.
#[test]
fn a_contracting_draft_that_comes_to_touch_a_hollow_says_so() {
    let pin =
        scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let turned = Vec3::new(-1.0, 1.0, 0.0);
    let f = Frame::new(Point3::new(9.0, 0.0, 8.0), Vec3::Z, turned).unwrap();
    let hollow = scx_make::block(&f, [mm(2.0); 3], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&pin.body, &hollow, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let wall = |b: &Brep| {
        b.faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id()
    };
    let lean = |b: &Brep| draft(b, &[wall(b)], &floor(), up(), fmath::atan(0.1)).unwrap();
    common::pinched_at(&lean(&b), [9.0, 0.0, 10.0]);
    assert!(common::pinches(&lean(&pin.body)).is_empty());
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

/// All four sides of a block 20 x 20 x 10 drafted by 45 degrees meet in the tip (10, 10, 10). Its
/// one round upright, of radius 5, touches the two walls beside it there half a turn on: the
/// top's arc has gone to its circle's far side and the top is wound the wrong way round, though no
/// edge of it crosses another. The top is named, with a bore through it too. A hair less and the
/// arc's ends have passed each other: the arc is named, never the bore's rim. A hair more and the
/// walls do not close.
#[test]
fn a_top_wound_the_wrong_way_round_by_its_arc_is_refused() {
    let p = Point2::new;
    let outline = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 15.0)),
        Segment::arc(p(15.0, 15.0), p(20.0, 15.0), p(15.0, 20.0), Sense::Forward),
        Segment::line(p(15.0, 20.0), p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    // The same block with its round at the origin, and the bore.
    let turned = vec![
        Segment::arc(p(5.0, 5.0), p(0.0, 5.0), p(5.0, 0.0), Sense::Forward),
        Segment::line(p(5.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 20.0)),
        Segment::line(p(20.0, 20.0), p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 5.0)),
    ];
    let bore = vec![Segment::circle(p(9.6, 9.6), 0.1, Sense::Reversed)];
    let span = Span::new(mm(0.0), mm(10.0));
    let ways = [Vec3::X, Vec3::Y, -Vec3::X, -Vec3::Y];
    let ceiling = neutral([0.0, 0.0, 10.0], [0.0, 0.0, 1.0]);
    for (outline, holes) in [(outline, vec![]), (turned, vec![bore])] {
        let region = Region::new(outline, holes, doc().resolution()).unwrap();
        let b = with_cx(|cx| scx_make::extrude(&region, &Frame::WORLD, span, cx))
            .unwrap()
            .body;
        let side = |n: Vec3| {
            let on = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n) > 0.999);
            b.faces().find(on).unwrap()
        };
        let faces = ways.map(|n| side(n).id());
        let arc_of = |n: Vec3| {
            let round = |u: &scx_brep::Use<'_>| matches!(&u.edge().geometry().shape, EdgeShape::Curve { curve: Curve::Circle(c), .. } if c.radius().mm() == 5.0);
            side(n).uses().find(round).unwrap().edge().id()
        };
        let leaned = |lean: f64| {
            let to = |n: Vec3| {
                let at = Point3::new(10.0, 10.0, 0.0) + n * 10.0;
                let frame = Frame::new(at, n + Vec3::Z * lean, Vec3::Z.cross(n)).unwrap();
                Surface::Plane(Plane::new(frame))
            };
            let with: Vec<_> = faces.into_iter().zip(ways.map(to)).collect();
            with_cx(|cx| scx_local::replace_faces(&b, &with, cx)).err()
        };
        let asked = |by: f64| {
            let deg = 45.0 + by;
            [
                draft(&b, &faces, &floor(), up(), deg * DEG).err(),
                leaned(fmath::tan(deg * DEG)),
                draft(&b, &faces, &ceiling, up(), -deg * DEG).err(),
            ]
        };
        let (top, foot) = (side(Vec3::Z).id(), side(-Vec3::Z).id());
        let replaced = |r| Some(LocalError::Refused(LocalRefusal::Replace(r)));
        let named = |face| replaced(ReplaceRefusal::TurnedOver { face });
        assert_eq!(asked(0.0), [named(top), named(top), named(foot)]);
        let passed = |n| replaced(ReplaceRefusal::EndsPassed { edge: arc_of(n) });
        let less = [passed(Vec3::Z), passed(Vec3::Z), passed(-Vec3::Z)];
        assert_eq!(asked(-1e-3), less);
        for e in asked(1e-3) {
            let open = matches!(
                e,
                Some(LocalError::Refused(LocalRefusal::Replace(
                    ReplaceRefusal::GapDoesNotClose { .. }
                )))
            );
            assert!(open, "{e:?}");
        }
    }
}

/// #646. Integrate the shrinking circular sectors separately from the strips.
mod closing_arcs {
    use super::*;
    use scx_brep::EdgeShape;
    use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
    use scx_check::Scope;
    use scx_curve::Curve;
    use std::collections::BTreeSet;

    fn run(body: &Brep, z: f64, slope: f64, proofs: Proofs) -> Result<Done<Drafted>, LocalError> {
        let picked: Vec<_> = body
            .faces()
            .filter(|f| match f.surface() {
                Surface::Cylinder(_) => true,
                Surface::Plane(p) => z == 0.0 && p.frame().z().z.abs() < 1e-12,
                _ => false,
            })
            .map(scx_brep::Face::id)
            .collect();
        let plane = neutral([0.0, 0.0, z], [0.0, 0.0, 1.0]);
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let doc = doc();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        draft_faces(
            body,
            &picked,
            &plane,
            up(),
            DraftAngle::FromPull(fmath::atan(slope)),
            &mut cx,
        )
    }

    /// A solid in which the Full check finds nothing, and leaves nothing open but, under Prove,
    /// two walls of one cone that share its tip and nothing else (row PF10746).
    fn sound(body: &Brep, proofs: Proofs) {
        let settings = Settings::new().with_proofs(proofs);
        let (doc, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let report = scx_check::check(body, &mut cx, Scope::Full).unwrap();
        let cone = |id: FaceId| {
            let face = body.faces().find(|f| f.id() == id).unwrap();
            let Surface::Cone(c) = face.surface() else {
                panic!("{report:?}");
            };
            let rim: BTreeSet<_> = face.uses().map(|u| u.edge().id()).collect();
            let at: BTreeSet<_> = face.uses().map(|u| u.start().id()).collect();
            (c.pole().point, *c.frame().z(), c.half_angle(), rim, at)
        };
        for open in &report.undecided {
            let scx_check::Undecided::SsiRefused { a, b, .. } = open else {
                panic!("{report:?}");
            };
            let (p, z, half, rim, at) = cone(*a);
            let (q, y, other, rest, to) = cone(*b);
            let one = (p - q).length() < 1e-9
                && z.cross(y).length() < 1e-12
                && (half - other).abs() < 1e-12;
            let shared: Vec<_> = at.intersection(&to).collect();
            let tip = matches!(shared.as_slice(), [v]
                if (body.vertex(**v).unwrap().point() - p).length() < 1e-9);
            assert!(proofs == Proofs::Prove && one && tip && rim.is_disjoint(&rest));
        }
        assert!(
            report.class == Class::Solid && report.list.is_empty(),
            "{report:?}"
        );
    }

    fn check(body: &Brep, z: f64, slope: f64, want: f64, faces: usize) {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let b = run(body, z, slope, proofs).unwrap().body;
            assert_eq!(b.faces().len(), faces);
            close(vol(&b), want);
            sound(&b, proofs);
        }
    }

    fn post(x: f64, seam: f64) -> Brep {
        let (s, c) = fmath::sin_cos(seam * DEG);
        let frame = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        with_cx(|cx| scx_make::cylinder(&frame, mm(5.0), mm(10.0), cx))
            .unwrap()
            .body
    }

    #[test]
    fn post_and_stadium_end_at_a_point_and_a_ridge() {
        check(&cube().body, 0.0, 0.5, 1000.0 / 3.0, 5);
        check(
            &block_at([0.0; 3], [16.0, 10.0, 10.0]).body,
            0.0,
            0.5,
            1900.0 / 3.0,
            5,
        );
        for seam in [0.0, 37.0, 90.0, 180.0] {
            let pin = post(0.0, seam);
            let mut slot = block_at([-10.0, -5.0, 0.0], [20.0, 10.0, 10.0]).body;
            for x in [10.0, -10.0] {
                slot = with_cx(|cx| boolean(&slot, &post(x, seam), BooleanOp::Union, cx))
                    .unwrap()
                    .body;
            }
            let cone = PI * 250.0 / 3.0;
            check(&pin, 0.0, 0.5, cone, 2);
            check(&slot, 0.0, 0.5, 1000.0 + cone, 5);
            let r = 0.0001;
            check(
                &pin,
                0.0,
                0.49999,
                PI * 10.0 * (25.0 + 5.0 * r + r * r) / 3.0,
                3,
            );
            for b in [&pin, &slot] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    assert!(matches!(
                        run(b, 0.0, 0.51, proofs),
                        Err(LocalError::Refused(LocalRefusal::Replace(
                            ReplaceRefusal::ConePastApex { .. }
                        )))
                    ));
                }
            }
        }
    }

    #[test]
    fn a_shrinking_hole_and_four_round_corners() {
        let stock = block_at([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]);
        let (s, c) = fmath::sin_cos(37.0 * DEG);
        let frame = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let tool = with_cx(|cx| scx_make::cylinder(&frame, mm(2.0), mm(12.0), cx)).unwrap();
        let hole = with_cx(|cx| boolean(&stock.body, &tool.body, BooleanOp::Subtract, cx)).unwrap();
        let cone = 40.0 * PI / 3.0;
        check(&hole.body, 10.0, 0.2, 4000.0 - cone, 7);
        let p = Point2::new;
        let mut outline = Vec::new();
        for (c, a, b, q) in [
            (p(18.0, 2.0), p(18.0, 0.0), p(20.0, 2.0), p(20.0, 18.0)),
            (p(18.0, 18.0), p(20.0, 18.0), p(18.0, 20.0), p(2.0, 20.0)),
            (p(2.0, 18.0), p(2.0, 20.0), p(0.0, 18.0), p(0.0, 2.0)),
            (p(2.0, 2.0), p(0.0, 2.0), p(2.0, 0.0), p(18.0, 0.0)),
        ] {
            outline.extend([Segment::arc(c, a, b, Sense::Forward), Segment::line(b, q)]);
        }
        let region = Region::new(outline, vec![], doc().resolution()).unwrap();
        let block =
            with_cx(|cx| scx_make::extrude(&region, &plain(), Span::new(mm(0.0), mm(10.0)), cx))
                .unwrap();
        check(
            &block.body,
            0.0,
            0.2,
            16.0 * 16.0 * 10.0 + 4.0 * 16.0 * 10.0 + cone,
            10,
        );
    }

    /// The warnings of a draft within the resolution of the closing one: one on each cone.
    /// Whether `e` says by name that the ordinary draft makes no such top: never a spent budget or
    /// a stop.
    fn small(e: &LocalError) -> bool {
        !e.spent()
            && matches!(
                e,
                LocalError::Refused(LocalRefusal::Replace(
                    ReplaceRefusal::ClosesBand { .. } | ReplaceRefusal::GapDoesNotClose { .. }
                ))
            )
    }

    fn collapsed(done: &Done<Drafted>) -> usize {
        let how = scx_brep::op::Removal::Collapsed;
        let left = |w: &&Warning| w.kind == WarningKind::FeatureRemoved { how };
        done.report.warnings.iter().filter(left).count()
    }

    /// `n` equal arcs a corner, about the corners `at`, radius 5, extruded by 10 on `frame`.
    fn round_cornered(at: &[[f64; 2]], n: u32, frame: &Frame) -> Brep {
        let p = Point2::new;
        let count = at.len();
        let mut outline = Vec::new();
        for (i, &[x, y]) in at.iter().enumerate() {
            let [px, py] = at[(i + count - 1) % count];
            let [qx, qy] = at[(i + 1) % count];
            let from = fmath::atan2(px - x, y - py);
            let mut to = fmath::atan2(x - qx, qy - y);
            while to <= from {
                to += 2.0 * PI;
            }
            let on = |x: f64, y: f64, a: f64| {
                let (s, c) = fmath::sin_cos(a);
                p(x + 5.0 * c, y + 5.0 * s)
            };
            let arc = |k: u32| on(x, y, from + (to - from) * f64::from(k) / f64::from(n));
            for k in 0..n {
                outline.push(Segment::arc(p(x, y), arc(k), arc(k + 1), Sense::Forward));
            }
            outline.push(Segment::line(arc(n), on(qx, qy, to)));
        }
        let region = Region::new(outline, vec![], doc().resolution()).unwrap();
        with_cx(|cx| scx_make::extrude(&region, frame, Span::new(mm(0.0), mm(10.0)), cx))
            .unwrap()
            .body
    }

    /// The angle a user types is not the closing one to the last bit. The top left is narrower
    /// than the resolution, or the walls meet less than it under the top: closed, and named.
    #[test]
    fn a_top_within_the_resolution_of_a_point_closes_with_a_warning() {
        let cone = PI * 250.0 / 3.0;
        let square = [[-8.0, -8.0], [8.0, -8.0], [8.0, 8.0], [-8.0, 8.0]];
        let square = round_cornered(&square, 1, &plain());
        let slot = round_cornered(&[[-10.0, 0.0], [10.0, 0.0]], 1, &plain());
        // the angle in degrees with six decimals, and slopes to each side
        let typed = fmath::tan(26.565_051 * DEG);
        for slope in [typed, 0.5 - 4e-7, 0.5 - 1e-12, 0.5 + 1e-12, 0.5 + 4e-7] {
            for (body, want, faces, cones) in [
                (&post(0.0, 37.0), cone, 2, 1),
                (&slot, 1000.0 + cone, 5, 2),
                (&square, 2560.0 + 1600.0 + cone, 10, 4),
            ] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let done = run(body, 0.0, slope, proofs).unwrap();
                    assert_eq!(done.body.faces().len(), faces);
                    close(vol(&done.body), want);
                    sound(&done.body, proofs);
                    assert_eq!(collapsed(&done), cones, "{slope}");
                    let [gone] = done.body.removed() else {
                        panic!("one record of what was left out");
                    };
                    // at least what the post's frustum, its top of radius `e`, holds past the cone
                    let e = (5.0 - 10.0 * slope).abs();
                    let more = PI * 10.0 / 3.0 * 5.0 * e;
                    assert!(gone.bound >= more && gone.bound < 0.01, "{gone:?}");
                }
            }
        }
        // A top as wide as the resolution is not taken out (D190): at this slope no replacement
        // makes so small a one, and the draft is refused.
        for (left, closes) in [(4.999e-6, true), (5e-6, false), (5.001e-6, false)] {
            for (body, cones) in [(&post(0.0, 37.0), 1), (&slot, 2), (&square, 4)] {
                match run(body, 0.0, (5.0 - left) / 10.0, Proofs::Prove) {
                    Ok(done) => assert!(closes && collapsed(&done) == cones, "{left}"),
                    Err(e) => assert!(!closes && small(&e), "{e:?}"),
                }
            }
        }
        // Exact to rounding: nothing is left out. Past the resolution: refused by name.
        let exact = run(&slot, 0.0, 0.5, Proofs::Prove).unwrap();
        assert_eq!((collapsed(&exact), exact.body.removed().len()), (0, 0));
        assert!(run(&slot, 0.0, 0.500_002, Proofs::Prove).is_err());
        // The top is gone; its two sides are the ridge, and its four corners the two tips.
        let top = |p: Point3| (p.z - 10.0).abs() < 1e-9;
        let cap = slot
            .faces()
            .find(|f| f.uses().all(|u| top(u.start().point())))
            .unwrap();
        assert!(exact.changes.faces.kept(cap.id()).is_empty());
        let sides = cap.uses().map(scx_brep::Use::edge);
        let sides = sides.filter(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        });
        let ridge: BTreeSet<_> = sides
            .flat_map(|e| exact.changes.edges.kept(e.id()))
            .collect();
        assert_eq!(ridge.len(), 1);
        let corners = slot.vertices().filter(|v| top(v.point()));
        let tips: Vec<_> = corners
            .map(|v| exact.changes.vertices.kept(v.id()))
            .collect();
        assert_eq!(tips.len(), 4);
        assert!(tips.iter().all(|t| t.len() == 1));
        assert_eq!(tips.iter().collect::<BTreeSet<_>>().len(), 2);
    }

    #[test]
    fn walls_in_several_pieces_and_far_from_the_origin_close() {
        let cone = PI * 250.0 / 3.0;
        for n in [1, 2, 3] {
            let slot = round_cornered(&[[-10.0, 0.0], [10.0, 0.0]], n, &plain());
            check(&slot, 0.0, 0.5, 1000.0 + cone, 3 + 2 * n as usize);
        }
        // turned, 1e5 from the origin
        let z = Vec3::new(0.3, -0.5, 0.8);
        let o = Point3::new(1e5, -7e4, 4e4);
        let far = Frame::new(o, z, Vec3::new(0.2, 1.0, 0.1)).unwrap();
        let slot = round_cornered(&[[-10.0, 0.0], [10.0, 0.0]], 1, &far);
        let up = far.z();
        let across = |p: &Plane| p.frame().z().dot(*up).abs() > 0.5;
        let walls: Vec<FaceId> = slot
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Plane(p) if across(p)))
            .map(scx_brep::Face::id)
            .collect();
        let done = with_cx(|cx| {
            draft_faces(
                &slot,
                &walls,
                &Plane::new(far),
                up,
                DraftAngle::FromPull(fmath::atan(0.5)),
                cx,
            )
        })
        .unwrap();
        assert_eq!(done.body.faces().len(), 5);
        assert!((vol(&done.body) - 1000.0 - cone).abs() < 1e-6);
        assert_eq!(collapsed(&done), 0);
    }

    /// A post of radius 5 and height 100 at `x`, drafted to leave a rim of `left` on its cap,
    /// about the plane of its foot with its origin at `o`.
    fn tall(x: f64, left: f64, o: [f64; 2], proofs: Proofs) -> Result<Done<Drafted>, LocalError> {
        let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let post = with_cx(|cx| scx_make::cylinder(&at, mm(5.0), mm(100.0), cx)).unwrap();
        let wall = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
        let wall = post.body.faces().find(wall).unwrap().id();
        let plane = neutral([o[0], o[1], 0.0], [0.0, 0.0, 1.0]);
        let settings = Settings::new().with_proofs(proofs);
        let (doc, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let angle = fmath::atan((5.0 - left) / 100.0);
        draft_faces(
            &post.body,
            &[wall],
            &plane,
            up(),
            DraftAngle::FromPull(angle),
            &mut cx,
        )
    }

    /// Where on the neutral plane its origin lies says nothing of the draft, nor does where the
    /// part stands: a top as wide as the resolution is not taken out (D190), a wider one stays, a pole further short of the cap than
    /// it is refused, and between the two the tip is on the cap and named.
    #[test]
    fn the_origin_of_the_neutral_plane_does_not_decide_what_closes() {
        let far = f64::from(1_u32 << 30);
        for x in [0.0, -65_536.0] {
            for o in [[0.0, 0.0], [far, 0.0], [-far, far]] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let run = |left| tall(x, left, o, proofs);
                    let peak = |b: &Brep| {
                        let z = b.vertices().map(|v| v.point().z);
                        z.fold(f64::NEG_INFINITY, f64::max)
                    };
                    for left in [0.0, 1e-6, 4e-6, 4.999e-6, -1e-7, -4e-7] {
                        let done = run(left).unwrap();
                        let faces = done.body.faces().len();
                        assert_eq!(faces, 2, "{x} {o:?} {left}");
                        assert!((peak(&done.body) - 100.0).abs() < 1e-9);
                        assert_eq!(collapsed(&done), usize::from(left != 0.0));
                        sound(&done.body, proofs);
                    }
                    for left in [5.1e-6, 7e-6] {
                        let done = run(left).unwrap();
                        assert_eq!(done.body.faces().len(), 3, "{x} {o:?} {left}");
                        assert!((peak(&done.body) - 100.0).abs() < 1e-9);
                        assert_eq!(collapsed(&done), 0);
                    }
                    // as wide as the resolution: left as it is, or refused until the replacement
                    // makes so small a one (row PF10945), but never taken for a point
                    for left in [5e-6, 5.001e-6] {
                        match run(left) {
                            Ok(done) => assert_eq!(
                                (done.body.faces().len(), collapsed(&done)),
                                (3, 0),
                                "{x} {o:?} {left}"
                            ),
                            Err(LocalError::Refused(LocalRefusal::Replace(_))) => {}
                            Err(e) => panic!("{x} {o:?} {left}: {e:?}"),
                        }
                    }
                    for left in [-7e-6, -1e-6] {
                        let got = run(left);
                        assert!(
                            matches!(got, Err(LocalError::Refused(LocalRefusal::Replace(_)))),
                            "{x} {o:?} {left}: {got:?}"
                        );
                    }
                }
            }
        }
    }

    /// Two arcs about axes `gap` apart that share their ends close at one tip only where the body
    /// stores one centre for both, wherever the part stands along the pull, along the gap or
    /// square to both, and whichever wall comes first. Where it stores two, a step of a
    /// coordinate apart or more, they are refused before anything is written.
    #[test]
    fn a_lens_is_no_cone() {
        let p = Point2::new;
        let lens = |gap: f64, at: Point3, turned: bool| {
            let (a, b) = (p(0.0, -5.0), p(0.0, 5.0));
            let mut outline = vec![
                Segment::arc(p(-gap / 2.0, 0.0), a, b, Sense::Forward),
                Segment::arc(p(gap / 2.0, 0.0), b, a, Sense::Forward),
            ];
            if turned {
                outline.reverse();
            }
            let region = Region::new(outline, vec![], doc().resolution()).unwrap();
            let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            let span = Span::new(mm(0.0), mm(10.0));
            with_cx(|cx| scx_make::extrude(&region, &frame, span, cx))
                .unwrap()
                .body
        };
        let centres = |b: &Brep| -> Vec<(f64, f64)> {
            let round = b.faces().filter_map(|f| match f.surface() {
                Surface::Cylinder(c) => Some(c.frame().origin()),
                _ => None,
            });
            round.map(|o| (o.x, o.y)).collect()
        };
        let [y22, y24, y29, y30] = [22, 24, 29, 30].map(|n| f64::from(1_u32 << n));
        let mut lost = 0;
        for at in [
            [0.0; 3],
            [0.0, 1e5, 0.0],
            [0.0, y22, 0.0],
            [0.0, y24, 0.0],
            [0.0, y29, 0.0],
            [0.0, 0.0, y29],
            [y24, 0.0, 0.0],
            [y29, 0.0, 0.0],
            [y30, 0.0, 0.0],
            [y29, -y29, y29],
        ] {
            let at = Point3::new(at[0], at[1], at[2]);
            for (turned, proofs) in [
                (false, Proofs::Prove),
                (true, Proofs::Prove),
                (false, Proofs::Sample),
                (true, Proofs::Sample),
            ] {
                for gap in [
                    0.0, 1e-7, 4e-7, 5e-7, 1e-6, 7e-6, 1.1e-5, 1.5e-5, 2.1e-5, 6.0,
                ] {
                    let body = lens(gap, at, turned);
                    let stored = centres(&body);
                    assert_eq!(stored.len(), 2);
                    let got = run(&body, at.z, 0.5, proofs);
                    let tag = format!("{at:?} {turned} {gap}: {stored:?}");
                    if stored[0] != stored[1] {
                        assert!(
                            matches!(got, Err(ref e) if !matches!(e, LocalError::Defect(_)) && !e.spent()),
                            "{tag}: {got:?}"
                        );
                        continue;
                    }
                    // the gap is in no number of the body
                    lost += usize::from(gap != 0.0);
                    assert!(gap == 0.0 || at.x != 0.0, "{tag}");
                    let one = got.unwrap();
                    let top = one.body.vertices().map(scx_brep::Vertex::point);
                    let top: Vec<_> = top.filter(|p| p.z > at.z + 5.0).collect();
                    let poles = one.body.faces().filter_map(|f| match f.surface() {
                        Surface::Cone(c) => Some(c.pole().point),
                        _ => None,
                    });
                    let poles: Vec<_> = poles.collect();
                    assert_eq!((one.body.faces().len(), top.len()), (3, 1), "{tag}");
                    assert_eq!(poles, [top[0]; 2], "{tag}");
                    assert_eq!((top[0].x, top[0].y), stored[0], "{tag}");
                    assert!((top[0].z - at.z - 10.0).abs() < 1e-6, "{tag}: {top:?}");
                    assert_eq!(collapsed(&one), 0, "{tag}");
                }
            }
        }
        assert!(lost > 0);
    }

    /// A slot shape 10 high on `frame` whose ends differ by `d` in radius, its sides their common
    /// tangents.
    fn slot(d: f64, frame: &Frame) -> Brep {
        let p = Point2::new;
        // the sides' outward normals are (-d / 20, +-n)
        let (m, n) = (-d / 20.0, (1.0 - (d / 20.0) * (d / 20.0)).sqrt());
        let on = |x: f64, r: f64, s: f64| p(x + r * m, s * r * n);
        let (a, b) = (5.0, 5.0 + d);
        let outline = vec![
            Segment::line(on(-10.0, a, -1.0), on(10.0, b, -1.0)),
            Segment::arc(
                p(10.0, 0.0),
                on(10.0, b, -1.0),
                on(10.0, b, 1.0),
                Sense::Forward,
            ),
            Segment::line(on(10.0, b, 1.0), on(-10.0, a, 1.0)),
            Segment::arc(
                p(-10.0, 0.0),
                on(-10.0, a, 1.0),
                on(-10.0, a, -1.0),
                Sense::Forward,
            ),
        ];
        let region = Region::new(outline, vec![], doc().resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(10.0));
        with_cx(|cx| scx_make::extrude(&region, frame, span, cx))
            .unwrap()
            .body
    }

    /// `picked` of `body` drafted about the foot of `frame` along it.
    fn drafted(
        body: &Brep,
        picked: &[FaceId],
        frame: &Frame,
        angle: f64,
        proofs: Proofs,
    ) -> Result<Done<Drafted>, LocalError> {
        let settings = Settings::new().with_proofs(proofs);
        let (doc, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        draft_faces(
            body,
            picked,
            &Plane::new(*frame),
            frame.z(),
            DraftAngle::FromPull(angle),
            &mut cx,
        )
    }

    /// [`slot`] drafted by `slope` with the wider end named first or last.
    fn uneven(
        d: f64,
        slope: f64,
        wide_first: bool,
        proofs: Proofs,
    ) -> Result<Done<Drafted>, LocalError> {
        let body = slot(d, &plain());
        let key = |f: &scx_brep::Face<'_>| match f.surface() {
            Surface::Cylinder(c) => c.frame().origin().x,
            _ => 0.0,
        };
        let side = |f: &scx_brep::Face<'_>| !matches!(f.surface(), Surface::Plane(p) if p.frame().z().z.abs() > 0.5);
        let mut picked: Vec<_> = body
            .faces()
            .filter(side)
            .map(|f| (key(&f), f.id()))
            .collect();
        assert_eq!(picked.len(), 4);
        picked.sort_by(|a, b| a.0.total_cmp(&b.0));
        if wide_first {
            picked.reverse();
        }
        let picked: Vec<_> = picked.into_iter().map(|x| x.1).collect();
        drafted(&body, &picked, &plain(), fmath::atan(slope), proofs)
    }

    /// A leaning slot at the very angle where a rounding decides whether its cap is told from one
    /// as wide as the resolution (t2 1362V): the walls in any order give one answer, to the bit
    /// where it closes. A little to either side the answer is plain, and one too.
    #[test]
    fn the_order_of_the_walls_does_not_decide_at_the_limit() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::new(7.0, 3.0, 7.0), Vec3::X).unwrap();
        let body = slot(0.0, &frame);
        let (z, mut sides) = (frame.z().as_vec(), Vec::new());
        for f in body.faces() {
            if !matches!(f.surface(), Surface::Plane(p) if p.frame().z().dot(z).abs() > 0.5) {
                sides.push(f.id());
            }
        }
        assert_eq!(sides.len(), 4);
        // each of the 24 orders
        let mut orders = vec![vec![]];
        for _ in 0..4 {
            orders = orders
                .iter()
                .flat_map(|o: &Vec<FaceId>| {
                    let more = |f| o.iter().copied().chain([f]).collect::<Vec<_>>();
                    let left = sides.iter().filter(|f| !o.contains(f));
                    left.map(|f| more(*f)).collect::<Vec<_>>()
                })
                .collect();
        }
        assert_eq!(orders.len(), 24);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (angle, closes) in [
                (0.463_647_209_000_727_76, None),
                (fmath::atan((5.0 - 4.99e-6) / 10.0), Some(true)),
                (fmath::atan((5.0 - 5.01e-6) / 10.0), Some(false)),
            ] {
                let mut answers = orders.iter().map(|picked| {
                    let done = match drafted(&body, picked, &frame, angle, proofs) {
                        Ok(done) => done,
                        Err(e) => {
                            assert!(small(&e), "{angle} {picked:?}: {e:?}");
                            return None;
                        }
                    };
                    assert_eq!(done.body.faces().len(), 5);
                    let [gone] = done.body.removed() else {
                        panic!("one record of what was left out");
                    };
                    let at = done.body.vertices().map(scx_brep::Vertex::point);
                    let bits = [gone.bound, gone.area, vol(&done.body)].map(f64::to_bits);
                    Some((at.collect::<Vec<_>>(), bits, done.report.warnings))
                });
                let one = answers.next().unwrap();
                assert!(closes.is_none_or(|c| c == one.is_some()), "{angle}");
                assert!(answers.all(|other| other == one), "{angle}");
            }
        }
    }

    /// Every end is held to the resolution by its own radius: where one of two would leave a top
    /// that wide the draft does not close, whichever wall is named first (t2 1362B), and where a
    /// pole is further short of the cap likewise. With both ends inside, both orders close alike.
    #[test]
    fn the_wall_named_first_does_not_speak_for_the_others() {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for d in [1e-10, 1e-9, 3e-9, 4e-9] {
                // across the limit: tops of T - d and T + d; poles d and more to each side of T
                let wide = (5.0 - 5e-6 + d / 2.0) / 10.0;
                let short = (5.0 + d / 2.0) / (10.0 - 1e-5);
                for slope in [wide, short] {
                    for first in [false, true] {
                        let got = uneven(d, slope, first, proofs);
                        let named = |e: &LocalError| {
                            small(e) || matches!(e, LocalError::Unsupported(_)) && !e.spent()
                        };
                        assert!(
                            got.as_ref().is_err_and(named),
                            "{d} {slope} {first}: {got:?}"
                        );
                    }
                }
                // wholly inside on either side
                for left in [4.99e-6, 1e-6, -1e-6] {
                    let slope = (5.0 + d / 2.0 - left) / 10.0;
                    let [one, two] = [false, true].map(|first| {
                        let done = uneven(d, slope, first, proofs).unwrap();
                        assert_eq!(done.body.faces().len(), 5, "{d} {left} {first}");
                        assert_eq!(collapsed(&done), 2);
                        sound(&done.body, proofs);
                        let [gone] = done.body.removed() else {
                            panic!("one record of what was left out");
                        };
                        // the wider end's own film
                        let more = 5.0 * PI * 5.0 * (left.abs() + d / 2.0);
                        assert!(gone.bound >= more, "{gone:?}");
                        let at = done
                            .body
                            .vertices()
                            .map(scx_brep::Vertex::point)
                            .collect::<Vec<_>>();
                        (at, gone.bound, vol(&done.body))
                    });
                    assert_eq!(one.0, two.0, "{d} {left}");
                    assert_eq!(one.1.to_bits(), two.1.to_bits());
                    assert_eq!(one.2.to_bits(), two.2.to_bits());
                }
            }
        }
    }

    /// The lens turned: its walls' stored centres decide on a leaning axis too, up the pull,
    /// along the gap and along the chord, whichever wall comes first. A single wall in two
    /// pieces (gap 0) closes everywhere.
    #[test]
    fn a_leaning_lens_is_no_cone() {
        let p = Point2::new;
        let lens = |gap: f64, frame: &Frame, turned: bool| {
            let (a, b) = (p(0.0, -5.0), p(0.0, 5.0));
            let mut outline = vec![
                Segment::arc(p(-gap / 2.0, 0.0), a, b, Sense::Forward),
                Segment::arc(p(gap / 2.0, 0.0), b, a, Sense::Forward),
            ];
            if turned {
                outline.reverse();
            }
            let region = Region::new(outline, vec![], doc().resolution()).unwrap();
            let span = Span::new(mm(0.0), mm(10.0));
            with_cx(|cx| scx_make::extrude(&region, frame, span, cx))
                .unwrap()
                .body
        };
        let mut one_stored = 0;
        for (z, x) in [
            (Vec3::new(0.6, 0.0, 0.8), Vec3::Y),
            (Vec3::new(0.3, -0.5, 0.8), Vec3::new(0.2, 1.0, 0.1)),
        ] {
            let axes = Frame::new(Point3::ORIGIN, z, x).unwrap();
            for n in [0, 23, 29, 30] {
                let far = if n == 0 { 0.0 } else { f64::from(1_u32 << n) };
                for along in [axes.z(), axes.x(), axes.y()] {
                    let o = Point3::ORIGIN + along.as_vec() * far;
                    let frame = Frame::new(o, z, x).unwrap();
                    for gap in [0.0, 1e-7, 4e-7, 1e-6, 2.1e-5] {
                        for turned in [false, true] {
                            let body = lens(gap, &frame, turned);
                            let walls: Vec<_> = body
                                .faces()
                                .filter_map(|f| match f.surface() {
                                    Surface::Cylinder(c) => {
                                        let c = c.frame();
                                        Some((f.id(), c.origin(), c.z().as_vec()))
                                    }
                                    _ => None,
                                })
                                .collect();
                            assert_eq!(walls.len(), 2);
                            let picked = [walls[0].0, walls[1].0];
                            let (plane, slope) = (Plane::new(frame), fmath::atan(0.5));
                            let got = draft(&body, &picked, &plane, frame.z(), slope);
                            let tag = format!("{n} {along:?} {gap} {turned}: {walls:?}");
                            assert_eq!(walls[0].2, walls[1].2, "{tag}");
                            if walls[0].1 != walls[1].1 {
                                assert!(
                                    matches!(got, Err(ref e) if !matches!(e, LocalError::Defect(_)) && !e.spent()),
                                    "{tag}: {got:?}"
                                );
                                continue;
                            }
                            // the gap is in no number of the body
                            one_stored += usize::from(gap != 0.0);
                            assert!(gap == 0.0 || n == 30, "{tag}");
                            let body = got.unwrap_or_else(|e| panic!("{tag}: {e:?}")).body;
                            assert_eq!(body.faces().len(), 3, "{tag}");
                            assert_eq!(over_the_foot(&body, &frame), 1, "{tag}");
                        }
                    }
                }
            }
        }
        assert!(one_stored > 0);
    }

    /// How many vertices of `body` stand over its foot in the plane of `frame`.
    fn over_the_foot(body: &Brep, frame: &Frame) -> usize {
        let up = |p: Point3| (p - frame.origin()).dot(frame.z().as_vec());
        body.vertices().filter(|v| up(v.point()) > 5.0).count()
    }

    /// A boss closes on its plate and a post round a void its cone clears; the walls of a hole
    /// do not close over a pin that stands in it, nor a post over a void in its shoulder.
    #[test]
    fn what_the_closing_walls_sweep_over_refuses_them() {
        let plate = block_at([-30.0, -30.0, 0.0], [60.0, 60.0, 10.0]).body;
        let rod = |r: f64, z: f64, h: f64| {
            let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            with_cx(|cx| scx_make::cylinder(&frame, mm(r), mm(h), cx))
                .unwrap()
                .body
        };
        let join = |a: &Brep, b: &Brep, op| with_cx(|cx| boolean(a, b, op, cx)).unwrap().body;
        let holed = join(&plate, &rod(5.0, -1.0, 12.0), BooleanOp::Subtract);
        let pinned = join(&holed, &rod(1.0, 0.0, 10.0), BooleanOp::Union);
        let boss = join(&plate, &rod(5.0, 9.0, 11.0), BooleanOp::Union);
        let post =
            |r: f64, z: f64| join(&rod(5.0, 0.0, 10.0), &rod(r, z, 1.0), BooleanOp::Subtract);
        let cone = PI * 250.0 / 3.0;
        for (body, base, want) in [
            (&boss, 10.0, Some(36_000.0 + cone)),
            (&post(2.0, 3.0), 0.0, Some(cone - 4.0 * PI)),
            (&post(2.0, -0.5), 0.0, Some(cone - 2.0 * PI)),
            (&post(3.0, 6.0), 0.0, None),
            (&pinned, 10.0, None),
        ] {
            let wall: Vec<FaceId> = body
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() > 4.0))
                .map(scx_brep::Face::id)
                .collect();
            let plane = neutral([0.0, 0.0, base], [0.0, 0.0, 1.0]);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let settings = Settings::new().with_proofs(proofs);
                let (doc, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = draft_faces(
                    body,
                    &wall,
                    &plane,
                    up(),
                    DraftAngle::FromPull(fmath::atan(0.5)),
                    &mut cx,
                );
                if let Some(want) = want {
                    let made = got.unwrap().body;
                    close(vol(&made), want);
                    sound(&made, proofs);
                    continue;
                }
                assert!(
                    matches!(
                        got,
                        Err(LocalError::Refused(LocalRefusal::Draft(
                            DraftRefusal::BreaksThrough { .. }
                        )))
                    ),
                    "{got:?}"
                );
            }
        }
    }
}

/// Drafting a bar's flat past its far rim beside another lump (`draft::rim`).
mod rim_beside_lumps {
    use super::*;
    use scx_brep::op::{Removal, Removed};
    use scx_brep::{EdgeId, LinePiece};

    fn at(p: [f64; 3]) -> Frame {
        Frame::new(Point3::new(p[0], p[1], p[2]), Vec3::Z, Vec3::X).unwrap()
    }

    fn join(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
        with_cx(|cx| boolean(a, b, op, cx)).unwrap().body
    }

    /// A cylinder of radius 5 and height 20 on `z = 0`, cut flat at `x = 3`.
    fn flat_bar() -> Brep {
        let rod = with_cx(|cx| scx_make::cylinder(&at([0.0; 3]), mm(5.0), mm(20.0), cx))
            .unwrap()
            .body;
        let away = block_at([3.0, -9.0, -1.0], [9.0, 18.0, 40.0]).body;
        join(&rod, &away, BooleanOp::Subtract)
    }

    /// The flat face on `x = 3`.
    fn flat_face(b: &Brep) -> FaceId {
        b.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p) if p.frame().z().z.abs() < 1e-9)
                    && f.uses().all(|u| (u.start().point().x - 3.0).abs() < 1e-6)
            })
            .unwrap()
            .id()
    }

    /// A straight edge on the block at `x = 50..55` (`y = 0..5, z = 0..5`).
    fn block_edge(b: &Brep) -> (EdgeId, LinePiece) {
        let e = b
            .edges()
            .find(|e| {
                let (p, q) = (e.start().point(), e.end().point());
                p.x > 49.0 && q.x > 49.0 && (p.y - q.y).abs() < 1e-9 && (p.z - q.z).abs() < 1e-9
            })
            .unwrap();
        let piece = LinePiece::new([e.start().point(), e.end().point()]).unwrap();
        (e.id(), piece)
    }

    /// The bottom chord of the flat on `x = 3, z = 0`.
    fn bar_chord(b: &Brep) -> (EdgeId, LinePiece) {
        let e = b
            .edges()
            .find(|e| {
                let EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } = e.shape()
                else {
                    return false;
                };
                let (p, q) = (e.start().point(), e.end().point());
                (p.x - 3.0).abs() < 1e-6
                    && (q.x - 3.0).abs() < 1e-6
                    && p.z.abs() < 1e-6
                    && q.z.abs() < 1e-6
            })
            .unwrap();
        let piece = LinePiece::new([e.start().point(), e.end().point()]).unwrap();
        (e.id(), piece)
    }

    /// A collapsed-feature contact (`removed_on` / `removed_along`) recorded on an untouched lump
    /// beside a bar drafted past its far rim must survive the part-and-union round trip and follow
    /// the lump's edge lineage: alone alongside a plain removal, when both lumps carry contacts,
    /// and with a plain removal alone (each listed once).
    #[test]
    fn a_bars_rim_draft_keeps_a_removed_contact_on_another_lump() {
        let small = block_at([50.0, 0.0, 0.0], [5.0; 3]).body;
        let both = join(&flat_bar(), &small, BooleanOp::Union);
        let (edge, piece) = block_edge(&both);
        let (chord, chord_piece) = bar_chord(&both);
        let plain_removed = Removed {
            how: Removal::Collapsed,
            area: 1.5,
            bound: 2e-6,
            owed: None,
        };
        let contact_removed = Removed {
            how: Removal::Collapsed,
            area: 2.0,
            bound: 3e-6,
            owed: None,
        };

        // Case 1: plain removal + contact on the untouched lump -> exact order and contact kept.
        let mut d = both.edit();
        d.note_removed(plain_removed);
        d.note_removed_along(contact_removed, piece, [edge]);
        let body = d.finish(&doc()).unwrap().0;
        assert_eq!(body.removed(), [plain_removed, contact_removed]);
        assert_eq!(body.removed_on(1), Some(piece));
        assert_eq!(body.removed_along(1).collect::<Vec<_>>(), [edge]);

        let flat = flat_face(&body);
        let done = draft(&body, &[flat], &floor(), up(), -0.3).unwrap();
        assert_eq!(class(&done.body), Class::Solid);
        assert_eq!(done.body.removed(), [plain_removed, contact_removed]);
        assert_eq!(done.body.removed_on(0), None);
        assert_eq!(done.body.removed_on(1), Some(piece));
        let kept = done.changes.edges.kept(edge);
        assert_eq!(kept.len(), 1);
        assert_eq!(done.body.removed_along(1).collect::<Vec<_>>(), kept);

        // Case 2: contacts on both the bar and the untouched lump -> each listed once and the
        // untouched lump's contact kept.
        let mut d = both.edit();
        d.note_removed_along(plain_removed, chord_piece, [chord]);
        d.note_removed_along(contact_removed, piece, [edge]);
        let body = d.finish(&doc()).unwrap().0;
        assert_eq!(body.removed_on(0), Some(chord_piece));
        assert_eq!(body.removed_on(1), Some(piece));

        let done = draft(&body, &[flat_face(&body)], &floor(), up(), -0.3).unwrap();
        assert_eq!(class(&done.body), Class::Solid);
        assert_eq!(done.body.removed(), [plain_removed, contact_removed]);
        assert_eq!(done.body.removed_on(1), Some(piece));
        let kept = done.changes.edges.kept(edge);
        assert_eq!(kept.len(), 1);
        assert_eq!(done.body.removed_along(1).collect::<Vec<_>>(), kept);

        // Case 3: plain removal only (no contacts on the other lump) -> still listed once.
        let mut d = both.edit();
        d.note_removed(plain_removed);
        let body = d.finish(&doc()).unwrap().0;
        let done = draft(&body, &[flat_face(&body)], &floor(), up(), -0.3).unwrap();
        assert_eq!(class(&done.body), Class::Solid);
        assert_eq!(done.body.removed(), [plain_removed]);
        assert_eq!(done.body.removed_on(0), None);
    }

    /// Two rods of radius 5 and height 10 that stand 5e-6 into each other beside the bar: the
    /// neck between them is left out, its record on the line they keep. The bar's draft leaves
    /// the record its line, so a block laid over the line afterwards takes the record away: the
    /// neck is in the solid, and nothing of the body is missing. Without the line the
    /// record would stay for good. The block covers `x` from 102 to 108, `|y| <= 2`, and runs 1
    /// past the rods at both ends; it shares `2 sqrt 21 + 25 asin 0.4 - 8` with each circle.
    #[test]
    fn a_neck_beside_a_drafted_bar_is_still_filled_by_a_later_block() {
        let rod = |x: f64| {
            with_cx(|cx| scx_make::cylinder(&at([x, 0.0, 0.0]), mm(5.0), mm(10.0), cx))
                .unwrap()
                .body
        };
        let rods = join(&rod(100.0), &rod(110.0 - 5e-6), BooleanOp::Union);
        assert!(rods.removed_on(0).is_some(), "{:?}", rods.removed());
        let block = block_at([102.0, -2.0, -1.0], [6.0, 4.0, 12.0]).body;
        let covered = 2.0 * 21.0_f64.sqrt() + 25.0 * fmath::asin(0.4) - 8.0;
        let pair = 500.0 * PI;
        let filled = pair + 288.0 - 20.0 * covered;
        for (body, order) in [
            (join(&flat_bar(), &rods, BooleanOp::Union), "bar first"),
            (join(&rods, &flat_bar(), BooleanOp::Union), "rods first"),
        ] {
            assert_eq!(body.removed().len(), 1, "{order}");
            let drafted = draft(&body, &[flat_face(&body)], &floor(), up(), -0.3).unwrap();
            let drafted = drafted.body;
            assert_eq!(drafted.removed(), body.removed(), "{order}");
            assert_eq!(drafted.removed_on(0), body.removed_on(0), "{order}");
            let want = drafted_bar_volume() + pair;
            assert!((vol(&drafted) - want).abs() < 1e-7 * want, "{order}");
            let got = join(&drafted, &block, BooleanOp::Union);
            assert!(got.removed().is_empty(), "{order}: {:?}", got.removed());
            assert_eq!(class(&got), Class::Solid, "{order}");
            let want = drafted_bar_volume() + filled;
            assert!((vol(&got) - want).abs() < 1e-7 * want, "{order}");
        }
    }

    /// The bar and a block with 3,000 features left out: by turns one that names no contact, one
    /// on the block and one on the bar's chord. Each goes to one part once, in the body's order,
    /// for work that grows with the list and not with its square, and an end of the work at any
    /// payment ends the call. Where only the block names contacts it takes the whole list. The
    /// draft itself pays for its reading of the list, and hears a stop.
    #[test]
    fn a_long_list_of_removed_features_is_parted_for_work_that_can_be_stopped() {
        const LONG: usize = 3000;
        let small = block_at([50.0, 0.0, 0.0], [5.0; 3]).body;
        let both = join(&flat_bar(), &small, BooleanOp::Union);
        let (edge, piece) = block_edge(&both);
        let (chord, chord_piece) = bar_chord(&both);
        let nth = |i: usize| Removed {
            how: Removal::Collapsed,
            area: f64::from(u32::try_from(i).unwrap()),
            bound: 1e-6,
            owed: None,
        };
        let noted = |count: usize, bar_too: bool| {
            let mut d = both.edit();
            for i in 0..count {
                match i % 3 {
                    1 => d.note_removed_along(nth(i), piece, [edge]),
                    2 if bar_too => d.note_removed_along(nth(i), chord_piece, [chord]),
                    _ => d.note_removed(nth(i)),
                }
            }
            d.finish(&doc()).unwrap().0
        };
        // the bar's part, the rest, and what was asked for, ending at payment `end`
        let parted = |body: &Brep, end: usize| {
            let on_bar = |l: &scx_brep::RegionId| {
                let bar = body.part(&[*l], &doc()).unwrap().0;
                bar.edge(chord).is_some()
            };
            let (bar, rest): (Vec<_>, Vec<_>) = body.lumps().partition(on_bar);
            let parts = [bar, rest].map(|l| body.part(&l, &doc()).unwrap().0);
            let mut paid = Vec::new();
            let mut pay = |n: usize| {
                if paid.len() == end {
                    return Err("ended");
                }
                paid.push(n);
                Ok(())
            };
            let got = body.removed_once(parts, &doc(), &mut pay, |_| "unfinished");
            (got, paid)
        };
        let areas = |b: &Brep| b.removed().iter().map(|r| r.area).collect::<Vec<_>>();
        let list = |keep: &dyn Fn(usize) -> bool| {
            let kept = (0..LONG).filter(|&i| keep(i));
            kept.map(|i| nth(i).area).collect::<Vec<_>>()
        };

        let body = noted(LONG, true);
        let (got, paid) = parted(&body, usize::MAX);
        let [bar, rest] = got.unwrap();
        assert_eq!(areas(&bar), list(&|i| i % 3 != 1));
        assert_eq!(areas(&rest), list(&|i| i % 3 == 1));
        assert!((0..bar.removed().len()).all(|i| bar.removed_on(i).is_some() == (i % 2 == 1)));
        assert!((0..rest.removed().len()).all(|i| rest.removed_on(i) == Some(piece)));
        let all: usize = paid.iter().sum();
        assert!((LONG..8 * LONG).contains(&all), "{all}");
        for end in 0..paid.len() {
            let (stopped, until) = parted(&body, end);
            assert_eq!(stopped.unwrap_err(), "ended");
            assert_eq!(until, paid[..end]);
        }

        // the bar names none: the block has the whole list, and the bar no more of it
        let one_sided = noted(LONG, false);
        let [bar, rest] = parted(&one_sided, usize::MAX).0.unwrap();
        assert!(bar.removed().is_empty());
        assert_eq!(areas(&rest), list(&|_| true));
        // no part names any: the first has the list
        let mut d = both.edit();
        (0..LONG).for_each(|i| d.note_removed(nth(i)));
        let nameless = d.finish(&doc()).unwrap().0;
        let [bar, rest] = parted(&nameless, usize::MAX).0.unwrap();
        assert_eq!(areas(&bar), list(&|_| true));
        assert!(rest.removed().is_empty());

        // the draft of the whole body: its report holds the reading, a budget short of it is spent
        let run = |body: &Brep, limit: u64, stop: &Stop| {
            let mut own = PlainCx::with_budget(limit);
            let doc = doc();
            let angle = DraftAngle::FromPull(-0.3);
            let mut cx = own.cx_stopping(&doc, stop);
            draft_faces(body, &[flat_face(body)], &floor(), up(), angle, &mut cx)
        };
        let go = Stop::new();
        let work = |b: &Brep| run(b, u64::MAX, &go).unwrap().report.work;
        assert!(work(&body) >= work(&both) + all as u64);
        let short = run(&body, all as u64 - 1, &go).unwrap_err();
        assert_eq!(
            short.kind(),
            scx_num::error::ErrorKind::Exhausted,
            "{short:?}"
        );
        go.set();
        assert!(matches!(
            run(&body, u64::MAX, &go),
            Err(LocalError::Stopped)
        ));
    }

    /// Closed-form volume of `flat_bar()` drafted `-0.3` rad about `z = 0`.
    fn drafted_bar_volume() -> f64 {
        let (r, tan) = (5.0_f64, fmath::tan(0.3));
        let h = (r * r - 9.0).sqrt();
        let area = r * r * fmath::acos(3.0 / r) - 3.0 * h;
        PI * r * r * 20.0 - (2.0 / 3.0 * h * h * h - 3.0 * area) / tan
    }

    /// A cylinder of radius 5 and height 20 on `z = 0` with seam started at `seam` radians, cut
    /// flat at `x = 3`.
    fn framed_flat_bar(seam: f64) -> Brep {
        let x = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        let rod = with_cx(|cx| scx_make::cylinder(&frame, mm(5.0), mm(20.0), cx))
            .unwrap()
            .body;
        let away = block_at([3.0, -9.0, -1.0], [9.0, 18.0, 40.0]).body;
        join(&rod, &away, BooleanOp::Subtract)
    }

    /// Direct `scx_local::draft_faces` coverage of `rim::build`'s multi-lump path: closed-form
    /// volume, `Class::Solid`, preserved lump count, determinism, and full face/edge/vertex
    /// lineage for untouched lumps (aside, in front of the leaning plane, multiple lumps including
    /// a hollow block with a cavity, and a bored bar beside a block) plus the bar's flat and chord.
    #[test]
    fn a_bars_rim_draft_beside_other_lumps_keeps_lineage_and_volume() {
        let bar = flat_bar();
        let bore_cyl =
            with_cx(|cx| scx_make::cylinder(&at([-2.0, 0.0, -1.0]), mm(1.0), mm(22.0), cx))
                .unwrap()
                .body;
        let bored_bar = join(&bar, &bore_cyl, BooleanOp::Subtract);
        let aside = block_at([50.0, 0.0, 0.0], [5.0; 3]).body;
        let front = block_at([20.0, 0.0, 0.0], [5.0; 3]).body;
        let hollow = join(
            &block_at([50.0, 0.0, 0.0], [10.0; 3]).body,
            &block_at([53.0, 3.0, 3.0], [4.0; 3]).body,
            BooleanOp::Subtract,
        );
        let two_others = join(&front, &hollow, BooleanOp::Union);
        let bar_vol = drafted_bar_volume();

        for (label, body, want_vol, want_lumps) in [
            (
                "aside",
                join(&bar, &aside, BooleanOp::Union),
                bar_vol + 125.0,
                2,
            ),
            (
                "front",
                join(&bar, &front, BooleanOp::Union),
                bar_vol + 125.0,
                2,
            ),
            (
                "two lumps with cavity",
                join(&bar, &two_others, BooleanOp::Union),
                bar_vol + 125.0 + 936.0,
                3,
            ),
            (
                "bored bar beside block",
                join(&bored_bar, &aside, BooleanOp::Union),
                bar_vol - 20.0 * PI + 125.0,
                2,
            ),
        ] {
            let flat = flat_face(&body);
            let (chord, _) = bar_chord(&body);
            let done = draft(&body, &[flat], &floor(), up(), -0.3)
                .unwrap_or_else(|e| panic!("{label}: {e:?}"));
            let got = vol(&done.body);
            assert!(
                (got - want_vol).abs() < 1e-7 * want_vol,
                "{label}: {got} vs {want_vol}"
            );
            assert_eq!(class(&done.body), Class::Solid, "{label}");
            assert_eq!(done.body.lumps().count(), want_lumps, "{label}");
            // Determinism: a second run encodes to the same bytes.
            let again = draft(&body, &[flat], &floor(), up(), -0.3).unwrap();
            assert_eq!(
                scx_record::encode(&done.body).unwrap(),
                scx_record::encode(&again.body).unwrap(),
                "{label}"
            );
            // The drafted flat and neutral-cap chord each map to a single live entity.
            assert_eq!(done.changes.faces.kept(flat).len(), 1, "{label}: flat");
            assert_eq!(done.changes.edges.kept(chord).len(), 1, "{label}: chord");
            // Every face, edge, and vertex of the untouched lumps (`x > 10`) maps 1-to-1.
            for f in body
                .faces()
                .filter(|f| f.uses().all(|u| u.start().point().x > 10.0))
            {
                let kept = done.changes.faces.kept(f.id());
                assert_eq!(kept.len(), 1, "{label}: face {:?}", f.id());
                assert!(done.body.face(kept[0]).is_some(), "{label}");
            }
            for e in body
                .edges()
                .filter(|e| e.start().point().x > 10.0 && e.end().point().x > 10.0)
            {
                let kept = done.changes.edges.kept(e.id());
                assert_eq!(kept.len(), 1, "{label}: edge {:?}", e.id());
                assert!(done.body.edge(kept[0]).is_some(), "{label}");
            }
            for v in body.vertices().filter(|v| v.point().x > 10.0) {
                let kept = done.changes.vertices.kept(v.id());
                assert_eq!(kept.len(), 1, "{label}: vertex {:?}", v.id());
                let q = done.body.vertex(kept[0]).unwrap().point();
                assert!((q - v.point()).length() < 1e-12, "{label}: {q:?}");
            }
        }
    }

    /// Multi-lump rim drafts work regardless of where the bar's cylinder seam starts, and
    /// respect cancellation via `Stop`.
    #[test]
    fn a_bars_rim_draft_beside_a_lump_handles_rotated_seam_and_stop() {
        let aside = block_at([50.0, 0.0, 0.0], [5.0; 3]).body;
        let want = drafted_bar_volume() + 125.0;
        for seam in [0.0, 90.0 * DEG, 180.0 * DEG, 270.0 * DEG] {
            let body = join(&framed_flat_bar(seam), &aside, BooleanOp::Union);
            let flat = flat_face(&body);
            let done = draft(&body, &[flat], &floor(), up(), -0.3)
                .unwrap_or_else(|e| panic!("seam {seam}: {e:?}"));
            let got = vol(&done.body);
            assert!(
                (got - want).abs() < 1e-7 * want,
                "seam {seam}: {got} vs {want}"
            );
            assert_eq!(class(&done.body), Class::Solid, "seam {seam}");
            assert_eq!(done.body.lumps().count(), 2, "seam {seam}");
        }
        // Cancellation via `Stop` returns `LocalError::Stopped`.
        let body = join(&flat_bar(), &aside, BooleanOp::Union);
        let flat = flat_face(&body);
        let d = doc();
        let (settings, mut scratch, stop) = (
            scx_brep::op::Settings::new(),
            scx_brep::op::Scratch::new(),
            Stop::new(),
        );
        stop.set();
        let mut cx =
            scx_brep::op::Cx::new(&d, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let stopped = draft_faces(
            &body,
            &[flat],
            &floor(),
            up(),
            DraftAngle::FromPull(-0.3),
            &mut cx,
        );
        assert!(matches!(stopped, Err(LocalError::Stopped)), "{stopped:?}");
    }
}
