// Written for solidcorex. Apache-2.0.
//! `move_faces` (research 78 LO4): box faces translated, offset and turned about an edge or a
//! mid line, a cylinder's and a frustum's wall offset, each held to its closed-form volume, to
//! the check and to equal record bytes on a second run; the pin's two tangent-edge volumes
//! (a round moved out, a side moved into its round) proved through the moved surfaces; a move
//! that would tear a blend refused by name; and the refusals of the call.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;
use scx_brep::op::{Cx, PlainCx};

use common::move_in_plane as move_faces;
use common::{class, doc, mm, plain, with_cx, with_nurbs_image};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Done, Mm, WarningKind};
use scx_brep::{Brep, Entity, FaceId};
use scx_check::Class;
use scx_local::{
    LocalError, LocalRefusal, Motion, MoveRefusal, Moved, ReplaceRefusal, remove_faces,
    replace_faces,
};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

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

fn mv(b: &Brep, faces: &[FaceId], by: Motion) -> Result<Done<Moved>, LocalError> {
    with_cx(|cx| move_faces(b, faces, by, cx))
}

/// Moves, then holds the result to the check, its volume and a second run's bytes.
/// Whether `body` owes the answer of a search left undecided, `CrossingUndecided`.
fn owes_a_crossing(body: &Brep) -> bool {
    let owed = scx_num::cert::Owed::CrossingUndecided;
    let owing = scx_num::cert::Basis::Sampled { owed };
    body.noted().contains(&owing)
}

fn moved(b: &Brep, faces: &[FaceId], by: Motion, want: f64) -> Done<Moved> {
    let done = mv(b, faces, by).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = mv(b, faces, by).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done
}

fn refused(r: Result<Done<Moved>, LocalError>) -> MoveRefusal {
    match r {
        Err(LocalError::Refused(LocalRefusal::Move(m))) => m,
        other => panic!("not a move refusal: {:?}", other.map(|d| d.report.work)),
    }
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

fn t(x: f64, y: f64, z: f64) -> Motion {
    Motion::Translate(Vec3::new(x, y, z))
}

fn cube() -> scx_make::Made<scx_make::BlockFaces> {
    scx_make::block(&plain(), [mm(10.0); 3], &mut PlainCx::new().cx(&doc())).unwrap()
}

fn cylinder() -> scx_make::Made<scx_make::CylinderFaces> {
    scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap()
}

/// The cube's x = 10 side, at index 1 of its sides.
fn east(m: &scx_make::Made<scx_make::BlockFaces>) -> FaceId {
    m.faces.sides[1]
}

/// Two faces moved together, first on a clean box and then with a
/// whole-body note. Both reports agree with reading the result afresh.
#[test]
fn the_move_keeps_the_marks_of_the_replacement() {
    use scx_brep::op::{Scratch, marked, note_owed};
    use scx_num::cert::Owed;

    let mut m = cube();
    let faces = [east(&m), m.faces.top];
    let by = t(2.0, 0.0, 1.0);
    let clean = mv(&m.body, &faces, by).unwrap();
    assert!(clean.report.is_clean());
    assert!(marked(Vec::new(), &clean.body).is_empty());

    let mut scratch = Scratch::new();
    let mark = scratch.owed_mark();
    scratch.owe(Owed::PinRetry, None);
    assert!(
        note_owed(&mut m.body, &mut scratch, mark)
            .unwrap()
            .is_empty()
    );
    let done = mv(&m.body, &faces, by).unwrap();
    assert_eq!(done.report.work, clean.report.work);
    assert_eq!(done.report.warnings.len(), 1);
    assert_eq!(done.report.warnings, marked(Vec::new(), &done.body));
}

#[test]
fn a_box_face_translated() {
    let m = cube();
    moved(&m.body, &[m.faces.top], t(0.0, 0.0, 2.0), 1200.0);
    moved(&m.body, &[m.faces.top], t(0.0, 0.0, -3.0), 700.0);
    moved(&m.body, &[east(&m)], t(2.0, 0.0, 0.0), 1200.0);
    // The face's own plane: sliding it within itself changes nothing.
    moved(&m.body, &[east(&m)], t(0.0, 3.0, 4.0), 1000.0);
}

#[test]
fn only_the_normal_step_counts_at_the_resolution() {
    let m = cube();
    let zone = m.body.resolution().zone().mm();
    // At z = 10 the heights just round the resolution round to the same coordinate. The
    // translation along the face is much larger and cannot decide whether the plane moves.
    for (dz, moves) in [
        (0.99 * zone, false),
        (zone.next_down(), true),
        (zone, true),
        (zone.next_up(), true),
    ] {
        let rise = if moves { dz } else { 0.0 };
        let shift = Vec3::new(1.0, 0.0, dz);
        let by = Motion::TurnThenShift {
            point: Point3::ORIGIN,
            axis: unit(0.0, 1.0, 0.0),
            angle: 0.0,
            shift,
        };
        for motion in [Motion::Translate(shift), by] {
            moved(&m.body, &[m.faces.top], motion, 1000.0 + 100.0 * rise);
        }
    }
}

/// A step of exactly the resolution along a leaning normal comes to a last digit under or over it, as
/// the numbers round. It is the same step on every one of these blocks; 0.99 of it is none.
#[test]
fn a_step_of_the_resolution_is_made_however_the_face_leans() {
    use scx_num::fmath::{cos, sin};
    let cx = &mut PlainCx::new();
    let d = doc();
    let zone = d.resolution().zone().mm();
    let mut under = 0;
    for i in 1..=40 {
        let i = f64::from(i);
        let z = Vec3::new(sin(7.0 * i), cos(11.0 * i), 0.3 + sin(3.0 * i));
        let at = Point3::new(17.0 * sin(i), -23.0 * cos(i), 3.0 * i);
        let frame = Frame::new(at, z, Vec3::new(0.3, 0.9, -0.2)).unwrap();
        let m = scx_make::block(&frame, [mm(10.0); 3], &mut cx.cx(&d)).unwrap();
        let n = m.body.face(m.faces.top).unwrap().outward_flat().unwrap().1;
        under += usize::from((n * zone).dot(n) < zone);
        for (step, rise) in [(zone, zone), (-zone, -zone), (0.99 * zone, 0.0)] {
            let by = Motion::Translate(n * step);
            moved(&m.body, &[m.faces.top], by, 1000.0 + 100.0 * rise);
        }
    }
    assert!(under > 0, "no step rounds to under the resolution");
}

/// Whether a step counts is told by the step alone and not by where the body stands: far out, the places
/// the body is stored at round by more than what tells the two apart. In both directions.
#[test]
fn a_step_counts_the_same_far_from_the_origin() {
    use scx_num::fmath::{cos, sin};
    let cx = &mut PlainCx::new();
    let d = doc();
    let zone = d.resolution().zone().mm();
    let leaning = |o: Point3| {
        let z = Vec3::new(sin(224.0), cos(352.0), 0.3 + sin(96.0));
        Frame::new(o, z, Vec3::new(0.3, 0.9, -0.2)).unwrap()
    };
    let upright = |o: Point3| Frame::new(o, Vec3::Z, Vec3::X).unwrap();
    let far = Point3::new(1e8, 1e8, 1e8);
    let up = |z: f64| Point3::new(0.0, 0.0, z);
    // Where a coordinate is stored to about 1e-8, a height along the normal is read to a few of that.
    for (at, step, moves) in [
        (upright(up(3e7)), 0.99 * zone, false),
        (upright(up(3e7)), zone, true),
        (upright(up(0.0)), 0.99 * zone, false),
        (upright(far), 0.99 * zone, false),
        (leaning(Point3::ORIGIN), zone, true),
        (leaning(Point3::ORIGIN), 0.99 * zone, false),
        (leaning(far), zone, true),
        (leaning(far), 0.99 * zone, false),
    ] {
        let m = scx_make::block(&at, [mm(10.0); 3], &mut cx.cx(&d)).unwrap();
        let n = m.body.face(m.faces.top).unwrap().outward_flat().unwrap().1;
        let high = |b: &Brep| {
            let up = b.vertices().map(|v| (v.point() - at.origin()).dot(n));
            up.fold(f64::NEG_INFINITY, f64::max)
        };
        for step in [step, -step] {
            let made = mv(&m.body, &[m.faces.top], Motion::Translate(n * step)).unwrap();
            let went = high(&made.body) - high(&m.body);
            let what = format!("{at:?} by {step}: {went}");
            if moves {
                assert!((went - step).abs() < 1e-7, "{what}");
                assert!(!made.changes.is_empty(), "{what}");
            } else {
                assert!(went == 0.0 && made.changes.is_empty(), "{what}");
            }
        }
    }
}

/// The part of a translation that counts: along a plane's normal, square to a cylinder's axis, all of it
/// for a sphere. A slide beside it of any length does not hide a step or make one.
#[test]
fn the_part_of_a_step_that_moves_the_surface_counts() {
    use scx_num::fmath::{cos, sin};
    use scx_surface::{Cylinder, Plane, Sphere};
    let res = doc().resolution();
    let zone = res.zone().mm();
    let cylinder = |f: Frame| Surface::Cylinder(Cylinder::new(f, mm(2.0), Sense::Forward).unwrap());
    let parts = [
        (1.1e-5, true),
        (zone, true),
        (zone.next_down(), true),
        (9.99999e-6, false),
        (9.9e-6, false),
    ];
    for o in [Point3::ORIGIN, Point3::new(1e9, -1e9, 1e9)] {
        let f = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        let plane = Surface::Plane(Plane::new(f));
        let hole = cylinder(f);
        let ball = Surface::Sphere(Sphere::new(f, mm(2.0), Sense::Forward).unwrap());
        for (part, counts) in parts {
            for slide in [0.0, 1e4, 2e7, 1e8, 1e15] {
                let what = format!("{part} beside {slide}");
                let up = Motion::Translate(Vec3::new(slide, 0.0, part));
                assert_eq!(up.steps_off(&plane, res), Some(counts), "{what}");
                let across = Motion::Translate(Vec3::new(part, 0.0, slide));
                assert_eq!(across.steps_off(&hole, res), Some(counts), "{what}");
            }
            let by = Motion::Translate(Vec3::new(0.6 * part, 0.8 * part, 0.0));
            assert_eq!(by.steps_off(&ball, res), Some(counts), "{part}");
        }
        assert_eq!(Motion::Offset(mm(1.0)).steps_off(&plane, res), None);
        let lost = Motion::Translate(Vec3::new(f64::NAN, 0.0, 0.0));
        assert_eq!(lost.steps_off(&plane, res), None);
    }
    // A leaning direction times the resolution comes out a rounding under it, and counts as it.
    let mut under = 0;
    for i in 0..400 {
        let i = f64::from(i);
        let z = Vec3::new(sin(7.0 * i), cos(11.0 * i), 0.3 + sin(3.0 * i));
        let f = Frame::new(Point3::ORIGIN, z, Vec3::new(0.3, 0.9, -0.2)).unwrap();
        let (plane, hole) = (Surface::Plane(Plane::new(f)), cylinder(f));
        let (n, x) = (f.z().as_vec(), f.x().as_vec());
        under += usize::from((n * zone).dot(n) < zone);
        for (part, counts) in [(zone, true), (9.99999e-6, false)] {
            for part in [part, -part] {
                let [along, across] = [n, x].map(|d| Motion::Translate(d * part));
                assert_eq!(along.steps_off(&plane, res), Some(counts), "{i} {part}");
                assert_eq!(across.steps_off(&hole, res), Some(counts), "{i} {part}");
            }
        }
    }
    assert!(under > 0, "no step rounds to under the resolution");
    // Beside a slide exactly square to it, whose digits are coarser than the step's.
    for i in 1..400 {
        let i = f64::from(i);
        let z = Vec3::new(cos(i), sin(i), 0.0);
        let f = Frame::new(Point3::ORIGIN, z, Vec3::Z).unwrap();
        let (plane, hole) = (Surface::Plane(Plane::new(f)), cylinder(f));
        let n = f.z().as_vec();
        let x = Vec3::new(n.y, -n.x, 0.0);
        for (part, counts) in [(zone, true), (9.99999e-6, false)] {
            for slide in [0.0037, 0.37, 370.0, -370.0] {
                let along = Motion::Translate(n * part + x * slide);
                let across = Motion::Translate(x * part + n * slide);
                let what = format!("{i} {part} {slide}");
                assert_eq!(along.steps_off(&plane, res), Some(counts), "{what}");
                assert_eq!(across.steps_off(&hole, res), Some(counts), "{what}");
            }
        }
    }
}

/// The same on the move itself: a hole across its axis and a leaning top, both with a long slide in the
/// surface beside the step.
#[test]
fn a_long_slide_makes_no_step() {
    let d = doc();
    let cx = &mut PlainCx::new();
    let cube = scx_make::block(&Frame::WORLD, [mm(10.0); 3], &mut cx.cx(&d)).unwrap();
    let at = Frame::new(Point3::new(4.0, 5.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let rod = scx_make::cylinder(&at, mm(2.0), mm(12.0), &mut cx.cx(&d)).unwrap();
    let bored = boolean(&cube.body, &rod.body, BooleanOp::Subtract, &mut cx.cx(&d));
    let bored = bored.unwrap().body;
    let axis = |b: &Brep| {
        let on = b.faces().find_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some((f.id(), c.frame().origin().x)),
            _ => None,
        });
        on.unwrap()
    };
    let (wall, from) = axis(&bored);
    for slide in [0.0, 1e4, 2e7, 1e8] {
        for (part, moves) in [(1e-5, true), (9.99999e-6, false), (9.9e-6, false)] {
            let made = mv(
                &bored,
                &[wall],
                Motion::Translate(Vec3::new(part, 0.0, slide)),
            );
            let went = axis(&made.unwrap().body).1 - from;
            let want = if moves { part } else { 0.0 };
            assert!((went - want).abs() < 1e-14, "{part} beside {slide}: {went}");
        }
    }
    let lean = Frame::new(Point3::ORIGIN, Vec3::new(3.0, 4.0, 0.0), Vec3::Z).unwrap();
    let m = scx_make::block(&lean, [mm(10.0); 3], &mut cx.cx(&d)).unwrap();
    let n = m.body.face(m.faces.top).unwrap().outward_flat().unwrap().1;
    for (step, slide, moves) in [
        (9.9e-6, 0.0, false),
        (9.9e-6, 2e7, false),
        (9.99999e-6, 0.0, false),
        (9.99999e-6, 0.0037, false),
        (1e-5, 0.0037, true),
        (1e-5, 0.0, true),
        (1.1e-5, 2e7, true),
    ] {
        let by = n * step + Vec3::new(0.8, -0.6, 0.0) * slide;
        let made = mv(&m.body, &[m.faces.top], Motion::Translate(by)).unwrap();
        assert_eq!(!made.changes.is_empty(), moves, "{step} beside {slide}");
    }
}

/// The wall of a drilled hole goes by the resolution square to its axis, and not by less, nor by a
/// slide along it: the same limit as a flat face's.
#[test]
fn a_hole_moves_by_exactly_the_resolution() {
    let d = doc();
    let zone = d.resolution().zone().mm();
    let block = cube();
    let at = Frame::new(Point3::new(4.0, 5.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let cx = &mut PlainCx::new();
    let rod = scx_make::cylinder(&at, mm(2.0), mm(12.0), &mut cx.cx(&d)).unwrap();
    let body = boolean(&block.body, &rod.body, BooleanOp::Subtract, &mut cx.cx(&d))
        .unwrap()
        .body;
    let axis = |b: &Brep| {
        let on = b.faces().find_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some((f.id(), c.frame().origin())),
            _ => None,
        });
        on.unwrap()
    };
    let (wall, from) = axis(&body);
    let across = Vec3::new(0.6, 0.8, 0.0);
    for (step, goes) in [(zone, true), (0.99 * zone, false)] {
        let by = Motion::Translate(across * step + Vec3::Z * 0.5);
        let made = mv(&body, &[wall], by).unwrap().body;
        let went = (axis(&made).1 - from).dot(across);
        let want = if goes { step } else { 0.0 };
        assert!((went - want).abs() < 1e-12, "{step}: {went}");
    }
}

#[test]
fn a_box_face_turned_about_its_edge_is_the_wedge() {
    // x = 10 about the y axis through (10, 0, 0): the plane x = 10 + z tan(a).
    let m = cube();
    for a in [5.0_f64, -5.0, 20.0] {
        let by = Motion::Rotate {
            point: Point3::new(10.0, 0.0, 0.0),
            axis: unit(0.0, 1.0, 0.0),
            angle: a * DEG,
        };
        moved(
            &m.body,
            &[east(&m)],
            by,
            1000.0 + 500.0 * scx_num::fmath::tan(a * DEG),
        );
    }
}

#[test]
fn a_top_turned_about_its_mid_line_gains_what_it_loses() {
    let m = cube();
    let by = Motion::Rotate {
        point: Point3::new(5.0, 5.0, 10.0),
        axis: unit(0.0, 1.0, 0.0),
        angle: 7.0 * DEG,
    };
    moved(&m.body, &[m.faces.top], by, 1000.0);
}

#[test]
fn a_top_turned_then_lifted_is_the_pins_face_motion() {
    // The pin's `transform_face` (rig shell/transform-face-tilt): the top turned 45 degrees
    // about the x line through (0, 0, 10), then lifted 2: the roof z = 12 + y over the
    // 10 x 10 base, mean height 17, 1700.
    let m = cube();
    let by = Motion::TurnThenShift {
        point: Point3::new(0.0, 0.0, 10.0),
        axis: unit(1.0, 0.0, 0.0),
        angle: 45.0 * DEG,
        shift: Vec3::new(0.0, 0.0, 2.0),
    };
    moved(&m.body, &[m.faces.top], by, 1700.0);
    // The turn comes first: lifted first and then turned about the same line, the roof (2
    // from the line) is z = 10 + 2 sqrt(2) + y, mean height 15 + 2 sqrt(2).
    let turned = Motion::Rotate {
        point: Point3::new(0.0, 0.0, 10.0),
        axis: unit(1.0, 0.0, 0.0),
        angle: 45.0 * DEG,
    };
    let lifted = mv(&m.body, &[m.faces.top], t(0.0, 0.0, 2.0)).unwrap().body;
    assert!(lifted.face(m.faces.top).is_some());
    moved(
        &lifted,
        &[m.faces.top],
        turned,
        100.0 * (15.0 + 2.0 * 2.0_f64.sqrt()),
    );
    // No turn is the translation; no shift the rotation.
    let no_turn = Motion::TurnThenShift {
        point: Point3::new(0.0, 0.0, 10.0),
        axis: unit(1.0, 0.0, 0.0),
        angle: 0.0,
        shift: Vec3::new(0.0, 0.0, 2.0),
    };
    moved(&m.body, &[m.faces.top], no_turn, 1200.0);
    let no_shift = Motion::TurnThenShift {
        point: Point3::new(0.0, 0.0, 10.0),
        axis: unit(1.0, 0.0, 0.0),
        angle: 45.0 * DEG,
        shift: Vec3::ZERO,
    };
    moved(&m.body, &[m.faces.top], no_shift, 1500.0);
    let bad = Motion::TurnThenShift {
        point: Point3::new(0.0, 0.0, 10.0),
        axis: unit(1.0, 0.0, 0.0),
        angle: 0.1,
        shift: Vec3::new(f64::NAN, 0.0, 0.0),
    };
    assert!(matches!(
        mv(&m.body, &[m.faces.top], bad),
        Err(LocalError::Refused(LocalRefusal::Move(
            MoveRefusal::NotFinite
        )))
    ));
}

#[test]
fn offsets_go_along_the_outward_normal() {
    let m = cube();
    moved(&m.body, &[m.faces.top], Motion::Offset(mm(2.0)), 1200.0);
    moved(&m.body, &[m.faces.top], Motion::Offset(mm(-3.0)), 700.0);
    // Bottom and east together.
    moved(
        &m.body,
        &[m.faces.bottom, east(&m)],
        Motion::Offset(mm(2.0)),
        12.0 * 10.0 * 12.0,
    );
    // Every face: a cube of 12 and one of 2.
    let all: Vec<FaceId> = m.body.faces().map(scx_brep::Face::id).collect();
    moved(&m.body, &all, Motion::Offset(mm(1.0)), 1728.0);
    moved(&m.body, &all, Motion::Offset(mm(-4.0)), 8.0);
}

#[test]
fn a_cylinder_wall_offset_and_moved() {
    let m = cylinder();
    let wall = m.faces.wall;
    for d in [1.0, -1.0, 2.5] {
        let r = 5.0 + d;
        moved(&m.body, &[wall], Motion::Offset(mm(d)), PI * r * r * 10.0);
    }
    moved(
        &m.body,
        &[m.faces.top],
        Motion::Offset(mm(3.0)),
        PI * 25.0 * 13.0,
    );
    // Sideways: the caps' rims follow, the volume does not change.
    moved(&m.body, &[wall], t(1.0, 0.0, 0.0), PI * 25.0 * 10.0);
    // Along its axis the wall is the same surface.
    moved(&m.body, &[wall], t(0.0, 0.0, 3.0), PI * 25.0 * 10.0);
    // The wall collapses at the radius.
    let MoveRefusal::OffsetCollapses { face, at } =
        refused(mv(&m.body, &[wall], Motion::Offset(mm(-5.0))))
    else {
        panic!()
    };
    assert_eq!(face, wall);
    assert!((at + 5.0).abs() < 1e-12, "{at}");
}

#[test]
fn a_cylinder_wall_turned_is_a_slanted_cylinder() {
    // About the y axis through the origin by a: the section by a horizontal plane is an
    // ellipse of area pi r^2 / cos a, so the slice is pi r^2 h / cos a.
    let m = cylinder();
    let a = 20.0 * DEG;
    let by = Motion::Rotate {
        point: Point3::ORIGIN,
        axis: unit(0.0, 1.0, 0.0),
        angle: a,
    };
    moved(
        &m.body,
        &[m.faces.wall],
        by,
        PI * 25.0 * 10.0 / scx_num::fmath::cos(a),
    );
}

#[test]
fn a_frustum_wall_offset_is_a_radial_shift_of_d_over_cosine() {
    // radius 5 at z = 0 to 3 at z = 10: half angle atan(-0.2), 1 / cos = sqrt(1.04).
    let m = scx_make::cone(
        &plain(),
        [mm(5.0), mm(3.0)],
        mm(10.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let k = 1.04_f64.sqrt();
    for d in [1.0, -0.5] {
        let (r0, r1) = (5.0 + d * k, 3.0 + d * k);
        let want = PI * 10.0 / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
        moved(&m.body, &[m.faces.wall], Motion::Offset(mm(d)), want);
    }
}

/// `F(u) = integral of sqrt(r^2 - x^2) from 0 to u`.
fn quarter_disc(r: f64, u: f64) -> f64 {
    0.5 * (u * (r * r - u * u).sqrt() + r * r * scx_num::fmath::asin(u / r))
}

/// A 20 x 20 x 20 block whose edge at (20, 20) is rounded by a radius 5 about (15, 15): its
/// faces `[bottom wall y=0, east x=20, round, north y=20, west x=0]` by segment, and its
/// caps.
fn rounded() -> scx_make::Made<scx_make::ExtrudeFaces> {
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 15.0)),
        Segment::arc(p(15.0, 15.0), p(20.0, 15.0), p(15.0, 20.0), Sense::Forward),
        Segment::line(p(15.0, 20.0), p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

fn replace(b: &Brep, with: &[(FaceId, Surface)]) -> Done<scx_local::Replaced> {
    let done = with_cx(|cx| replace_faces(b, with, cx)).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    done
}

#[test]
fn a_round_moved_out_has_its_closed_form_volume() {
    // The pin's `local_operation.rs:4017`: the round on r 5.1 about the same axis; the sides,
    // tangent to the round before, cut it at 15 + w, w = sqrt(5.1^2 - 25).
    let m = rounded();
    let round = m.faces.walls[0][2];
    // `move_faces` does not reblend: the round, and the same move of its side, are refused.
    let torn = refused(mv(&m.body, &[round], Motion::Offset(mm(0.1))));
    assert_eq!(torn, MoveRefusal::TouchesBlend { faces: vec![round] });
    // The surface the offset gives, put on the face by the core.
    let Surface::Cylinder(c) = m.body.face(round).unwrap().surface() else {
        panic!()
    };
    let (wider, _) = c.offset(mm(0.1)).unwrap();
    let r = 5.1_f64;
    let w = (r * r - 25.0).sqrt();
    let done = replace(&m.body, &[(round, Surface::Cylinder(wider))]);
    let inside = 5.0 * w + quarter_disc(r, 5.0) - quarter_disc(r, w);
    close(vol(&done.body), 20.0 * (375.0 + inside));
    // The tangent edges are met on the sides, at (20, 15 + w) and (15 + w, 20).
    let at = |x: f64, y: f64| {
        done.body
            .vertices()
            .any(|v| v.point().distance(Point3::new(x, y, 0.0)) <= 1e-9)
    };
    assert!(at(20.0, 15.0 + w) && at(15.0 + w, 20.0));
}

#[test]
fn a_side_moved_into_its_round_has_its_closed_form_volume() {
    // The pin's `local_operation.rs:4042`: x = 20 moved to 19.9 cuts the round at
    // y = 15 + sqrt(0.99).
    let m = rounded();
    let side = m.faces.walls[0][1];
    // `move_faces` meets the moved side with the round that stays (PF1430): the same body.
    let want = 20.0 * (19.9 * 20.0 - 4.9 * 5.0 + quarter_disc(5.0, 4.9));
    moved(&m.body, &[side], t(-0.1, 0.0, 0.0), want);
    let by = Affine::translation(Vec3::new(-0.1, 0.0, 0.0));
    let (plane, _) = m
        .body
        .face(side)
        .unwrap()
        .surface()
        .transformed(&by)
        .unwrap();
    let done = replace(&m.body, &[(side, plane)]);
    close(vol(&done.body), want);
    let y = 15.0 + 0.99_f64.sqrt();
    assert!(
        done.body
            .vertices()
            .any(|v| v.point().distance(Point3::new(19.9, y, 0.0)) <= 1e-9)
    );
}

#[test]
fn a_side_far_from_the_round_moves_freely() {
    // The west side meets nothing tangent: only the round's tangent edges count.
    let m = rounded();
    let west = m.faces.walls[0][4];
    let done = moved(
        &m.body,
        &[west],
        t(2.0, 0.0, 0.0),
        20.0 * (18.0 * 20.0 - 25.0 + 25.0 * PI / 4.0),
    );
    assert!(done.report.work > 0);
}

#[test]
fn a_blend_offset_with_its_tangent_sides_is_the_offset_section() {
    // Offsetting the round and both its sides together keeps the tangency, so none is torn;
    // the new edges are tangent meets (LO3n). The section becomes the 21 x 21 square less
    // its corner square of side 6, plus the quarter disc of radius 6.
    let m = rounded();
    let [_, east, round, north, _] = m.faces.walls[0][..] else {
        panic!()
    };
    moved(
        &m.body,
        &[east, round, north],
        Motion::Offset(mm(1.0)),
        20.0 * (441.0 - 36.0 + 9.0 * PI),
    );
}

#[test]
fn a_round_moved_with_its_tangent_sides_by_a_translation_is_carried() {
    // One rigid map moves the round and both its sides: the edges between them are carried
    // by the map, not met again, so their tangency is no meet at all (research 78 LO3s).
    let m = rounded();
    let [_, east, round, north, _] = m.faces.walls[0][..] else {
        panic!()
    };
    let shift = Vec3::new(1.0, 1.0, 0.0);
    let map = Affine::translation(shift);
    let d = moved(
        &m.body,
        &[east, round, north],
        Motion::Translate(shift),
        20.0 * (441.0 - 25.0 + 25.0 * PI / 4.0),
    );
    // The round is the old one moved, and so are the curves of its two tangent edges.
    let old_round = m.body.face(round).unwrap().surface().clone();
    let (want, _) = old_round.transformed(&map).unwrap();
    assert_eq!(d.body.face(round).unwrap().surface(), &want);
    let mut tangent = 0;
    for e in m.body.edges() {
        let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        if !(fins.contains(&round) && (fins.contains(&east) || fins.contains(&north))) {
            continue;
        }
        let scx_brep::EdgeShape::Curve { curve, .. } = &e.geometry().shape else {
            panic!()
        };
        let (image, _) = curve.transformed(&map).unwrap();
        let scx_brep::EdgeShape::Curve { curve: got, .. } =
            &d.body.edge(e.id()).unwrap().geometry().shape
        else {
            panic!()
        };
        assert_eq!(got, &image);
        tangent += 1;
    }
    assert_eq!(tangent, 2);
}

/// The body's geometry, record by record: each vertex's point, each edge's shape and each
/// face's surface.
fn geometry(b: &Brep) -> (Vec<Point3>, Vec<scx_brep::EdgeShape>, Vec<Surface>) {
    (
        b.vertices().map(scx_brep::Vertex::point).collect(),
        b.edges().map(|e| e.geometry().shape.clone()).collect(),
        b.faces().map(|f| f.surface().clone()).collect(),
    )
}

#[test]
fn every_face_moved_rigidly_is_the_moved_body() {
    // Every face of the rounded block under one map: every edge and vertex is carried, no
    // intersection is made, and the result is `Draft::transform`'s to the bit.
    let m = rounded();
    let mut all = vec![m.faces.start, m.faces.end];
    all.extend(m.faces.walls[0].iter().copied());
    let shift = Vec3::new(3.0, -2.0, 1.5);
    let (point, axis, angle) = (Point3::new(1.0, 2.0, 0.0), unit(1.0, 1.0, 2.0), 0.4);
    let want = vol(&m.body);
    for (by, map) in [
        (Motion::Translate(shift), Affine::translation(shift)),
        (
            Motion::Rotate { point, axis, angle },
            Affine::rotation(point, axis.as_vec(), angle).unwrap(),
        ),
    ] {
        let d = moved(&m.body, &all, by, want);
        // A unit for each pick, to look whether an end is passed.
        assert_eq!(d.report.work, all.len() as u64);
        let mut draft = m.body.edit();
        draft.transform(&map, &doc()).unwrap();
        let (moved_body, _) = draft.finish(&doc()).unwrap();
        assert_eq!(geometry(&d.body), geometry(&moved_body));
    }
}

#[test]
fn a_box_top_and_side_translated_together_carry_their_edge() {
    // The top and the east side moved by one map: their shared edge goes by the map; the
    // block grows by the shift in x and z.
    let m = cube();
    moved(
        &m.body,
        &[m.faces.top, east(&m)],
        t(2.0, 0.0, 3.0),
        12.0 * 10.0 * 13.0,
    );
    let mut all = vec![m.faces.top, m.faces.bottom];
    all.extend(m.faces.sides);
    let d = moved(&m.body, &all, t(2.0, -1.0, 3.0), 1000.0);
    // A unit for each pick, to look whether an end is passed.
    assert_eq!(d.report.work, 6);
}

#[test]
fn nothing_moved_is_no_change() {
    let m = cube();
    let before = scx_record::encode(&m.body).unwrap();
    for by in [
        t(0.0, 0.0, 0.0),
        Motion::Offset(mm(0.0)),
        Motion::Rotate {
            point: Point3::ORIGIN,
            axis: UnitVec3::Z,
            angle: 0.0,
        },
    ] {
        let done = mv(&m.body, &[m.faces.top], by).unwrap();
        // The pick is looked at.
        assert_eq!(done.report.work, 1);
        assert_eq!(scx_record::encode(&done.body).unwrap(), before);
    }
}

#[test]
fn a_sheet_has_no_outward_normal_to_offset_along() {
    let m = cube();
    let sheet = with_cx(|cx| remove_faces(&m.body, &[m.faces.top], cx)).unwrap();
    let side = m.faces.sides[0];
    assert_eq!(
        refused(mv(&sheet.done.body, &[side], Motion::Offset(mm(1.0)))),
        MoveRefusal::NoMaterialSide { face: side }
    );
    // A rigid move needs no side: the side's open edge is carried with it, and its
    // neighbours' open edges run on to it. The open box is one deeper: its bottom and the
    // two sides beside the moved one grow by a tenth, so the area grows by 30.
    let done = mv(&sheet.done.body, &[side], t(0.0, -1.0, 0.0)).unwrap();
    let area = scx_mass::area(
        &done.body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    close(area, 530.0);
    let low = done.body.vertices().filter(|v| v.point().y == -1.0).count();
    assert_eq!(low, 4);
}

#[test]
fn bad_calls_are_refused() {
    let m = cube();
    let top = m.faces.top;
    assert_eq!(
        mv(&m.body, &[], t(0.0, 0.0, 1.0)).unwrap_err(),
        LocalError::Refused(LocalRefusal::NoFaces)
    );
    let none = FaceId::from_raw(999);
    assert_eq!(
        mv(&m.body, &[none], t(0.0, 0.0, 1.0)).unwrap_err(),
        LocalError::Refused(LocalRefusal::NoFace(none))
    );
    assert!(matches!(
        mv(&m.body, &[top, top], t(0.0, 0.0, 1.0)).unwrap_err(),
        LocalError::Refused(LocalRefusal::Replace(_))
    ));
    for by in [
        t(f64::NAN, 0.0, 0.0),
        Motion::Offset(mm(f64::INFINITY)),
        Motion::Rotate {
            point: Point3::ORIGIN,
            axis: UnitVec3::Z,
            angle: f64::NAN,
        },
    ] {
        assert_eq!(refused(mv(&m.body, &[top], by)), MoveRefusal::NotFinite);
    }
}

#[test]
fn a_nurbs_plane_offset_is_the_parallel_block() {
    // The cube's top and east side as NURBS images of their planes: an offset by d is the
    // plane's parallel copy, so the block grows by 100 d (ruling LO4n: PK2's certified net).
    let m = cube();
    let b = with_nurbs_image(&m.body, m.faces.top);
    assert!(matches!(
        b.face(m.faces.top).unwrap().surface(),
        Surface::Nurbs(_)
    ));
    for d in [2.0, -3.0] {
        moved(
            &b,
            &[m.faces.top],
            Motion::Offset(mm(d)),
            100.0 * (10.0 + d),
        );
    }
    let b = with_nurbs_image(&m.body, east(&m));
    moved(&b, &[east(&m)], Motion::Offset(mm(1.5)), 1150.0);
}

/// A half disc of radius 1 about the origin (the flat side on y = 0, the round above it)
/// extruded 2: its faces by segment `[flat, round]`.
fn half_cylinder() -> scx_make::Made<scx_make::ExtrudeFaces> {
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(-1.0, 0.0), p(1.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(1.0, 0.0), p(-1.0, 0.0), Sense::Forward),
    ];
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(2.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

#[test]
fn a_nurbs_cylinder_wall_offset_is_the_cylinder_of_the_larger_radius() {
    // The round of a half cylinder as the NURBS image of its cylinder. Offset by d it is the
    // radius 1 + d: the volume is pi (1 + d)^2 / 2 times the height 2, the flat side and the
    // caps meeting it where they cross.
    let m = half_cylinder();
    let round = m.faces.walls[0][1];
    let b = with_nurbs_image(&m.body, round);
    assert!(matches!(
        b.face(round).unwrap().surface(),
        Surface::Nurbs(_)
    ));
    let d = 0.5;
    let done = mv(&b, &[round], Motion::Offset(mm(d))).unwrap();
    let (v, want) = (vol(&done.body), PI * (1.0 + d) * (1.0 + d));
    assert!((v - want).abs() <= 1e-5 * want, "{v} != {want}");
    assert_eq!(class(&done.body), Class::Solid);
}

/// A flat net, a net round and a revolved spline wall moved on every budget up to the first that is enough: each
/// below it says that it ran out, in the fit of the moved wall too, and none that the wall has no offset.
#[test]
fn a_curved_wall_moved_short_of_budget_says_so() {
    let (c, h) = (cube(), half_cylinder());
    let round = h.faces.walls[0][1];
    let (parabola, wall) = revolved_parabola();
    for (what, b, face, d) in [
        (
            "flat",
            with_nurbs_image(&c.body, c.faces.top),
            c.faces.top,
            2.0,
        ),
        ("round", with_nurbs_image(&h.body, round), round, 0.5),
        ("parabola", parabola, wall, 0.25),
    ] {
        let (doc, mut limit, mut wrong) = (doc(), 0, Vec::new());
        let made = loop {
            let mut short = PlainCx::with_budget(limit);
            match move_faces(&b, &[face], Motion::Offset(mm(d)), &mut short.cx(&doc)) {
                Ok(done) => break done.body,
                Err(e) if e.kind() == ErrorKind::Exhausted => {}
                Err(e) => wrong.push((limit, e)),
            }
            limit += 1 + limit / 25;
            assert!(limit < 10_000_000, "{what}");
        };
        let (first, last) = (wrong.first(), wrong.last());
        assert!(
            wrong.is_empty(),
            "{what}: {} below {limit}, {first:?} to {last:?}",
            wrong.len()
        );
        let ample = mv(&b, &[face], Motion::Offset(mm(d))).unwrap().body;
        assert_eq!(vol(&made).to_bits(), vol(&ample).to_bits(), "{what}");
    }
}

/// A move stopped while the wall is fitted is stopped, on a net and on a revolution.
#[test]
fn a_curved_wall_moved_and_stopped_says_so() {
    let h = half_cylinder();
    let round = h.faces.walls[0][1];
    let (parabola, wall) = revolved_parabola();
    for (b, face) in [(with_nurbs_image(&h.body, round), round), (parabola, wall)] {
        let (doc, stop) = (doc(), Stop::new());
        stop.set();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx_stopping(&doc, &stop);
        let stopped = move_faces(&b, &[face], Motion::Offset(mm(0.25)), cx);
        assert_eq!(stopped.unwrap_err(), LocalError::Stopped);
    }
}

/// The half cylinder of height `h` with its round the NURBS wall over `v` in `[-1, 3]` with a
/// knot at `v = 0`, where the lower cap runs: of radius 1 above it and `1 + a v^2` below.
/// Where `a` is not 0 the knot is a joint, at which the second derivative steps.
fn jointed_wall(h: f64, a: f64) -> (Brep, FaceId) {
    let outer = vec![
        Segment::line(Point2::new(-1.0, 0.0), Point2::new(1.0, 0.0)),
        Segment::arc(
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(-1.0, 0.0),
            Sense::Forward,
        ),
    ];
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(h));
    let m = scx_make::extrude(&region, &plain(), span, &mut PlainCx::new().cx(&doc())).unwrap();
    let round = m.faces.walls[0][1];
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let arc = [
        ([1.0, 0.0], 1.0),
        ([1.0, 1.0], w),
        ([0.0, 1.0], 1.0),
        ([-1.0, 1.0], w),
        ([-1.0, 0.0], 1.0),
    ];
    // The radius and the height of each row of control points.
    let rows = [(1.0 + a, -1.0), (1.0, -0.5), (1.0, 1.5), (1.0, 3.0)];
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for ([x, y], w) in arc {
        for (r, z) in rows {
            points.push([r * x, r * y, z]);
            weights.push(w);
        }
    }
    let wall = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
        KnotVector::new(2, vec![-1.0, -1.0, -1.0, 0.0, 3.0, 3.0, 3.0]).unwrap(),
        Net::new(5, 4, points).unwrap(),
        Some(Net::new(5, 4, weights).unwrap()),
    )
    .unwrap();
    let mut d = m.body.edit();
    d.face_mut(round).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(wall));
    d.write_pcurves_fitting(
        round,
        &doc(),
        scx_brep::op::Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (d.finish(&doc()).map_err(|u| u.cause).unwrap().0, round)
}

/// The round of `b` offset by `d`: the half cylinder of radius `1 + d` and height `h`.
fn offset_wall(b: &Brep, round: FaceId, h: f64, d: f64, name: &str) {
    let done = mv(b, &[round], Motion::Offset(mm(d))).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let (v, want) = (vol(&done.body), 0.5 * PI * (1.0 + d) * (1.0 + d) * h);
    assert!((v - want).abs() <= 1e-6 * want, "{name}: {v} != {want}");
    assert_eq!(class(&done.body), Class::Solid, "{name}");
}

// The fitted net of these walls' offsets has a knot line at many of these caps' heights, and
// the cap's plane is zero along it to rounding (PF817).

#[test]
fn a_smooth_walls_caps_may_run_along_its_fitted_nets_knots() {
    for h in [0.3, 1.0, 1.75, 2.0, 2.25, 2.3, 2.5] {
        let (b, round) = jointed_wall(h, 0.0);
        offset_wall(&b, round, h, 0.5, &format!("cap {h}"));
    }
}

#[test]
fn a_jointed_walls_caps_may_run_along_its_fitted_nets_knots() {
    for h in [0.3, 1.0, 1.5, 2.3, 2.5] {
        let (b, round) = jointed_wall(h, 1e-6);
        offset_wall(&b, round, h, 0.5, &format!("cap {h}"));
    }
}

#[test]
fn a_cap_may_run_along_a_joint_of_any_size() {
    let (b, round) = jointed_wall(2.0, 1e-6);
    offset_wall(&b, round, 2.0, 0.2, "offset 0.2");
    for a in [1e-5, 1e-6, 1e-8, -1e-8, 1e-9] {
        let (b, round) = jointed_wall(2.0, a);
        offset_wall(&b, round, 2.0, 0.5, &format!("joint {a}"));
    }
    // Past rounding, where the fit's own error puts the line off the cap.
    for h in [1.0, 2.0] {
        let (b, round) = jointed_wall(h, 1e-4);
        offset_wall(&b, round, h, 0.5, &format!("joint 1e-4, cap {h}"));
    }
}

#[test]
fn a_turned_and_shifted_bodys_cap_may_run_along_a_knot_line() {
    let turn = Affine::rotation(Point3::new(3.7, -1.9, 2.3), Vec3::new(1.0, 2.0, 3.0), 0.7);
    let map = turn.unwrap();
    for (h, a) in [(1.0, 0.0), (2.5, 0.0), (2.0, 1e-6)] {
        let (b, round) = jointed_wall(h, a);
        let mut d = b.edit();
        d.transform(&map, &doc()).unwrap();
        let b = d.finish(&doc()).map_err(|u| u.cause).unwrap().0;
        offset_wall(&b, round, h, 0.5, &format!("turned, joint {a}, cap {h}"));
    }
}

#[test]
fn a_nurbs_offset_past_the_radius_of_curvature_is_refused_by_name() {
    let m = half_cylinder();
    let round = m.faces.walls[0][1];
    let b = with_nurbs_image(&m.body, round);
    // Inward past the radius 1: the cylinder's offset folds (a closed-form one collapses).
    let e = mv(&b, &[round], Motion::Offset(mm(-1.2))).unwrap_err();
    assert!(
        matches!(
            e,
            LocalError::Refused(LocalRefusal::Move(MoveRefusal::OffsetFolds { face, .. })) if face == round
        ),
        "{e:?}"
    );
}

#[test]
fn a_procedural_extrusion_offsets_by_its_definition() {
    // The cube's top as an extruded line: a procedural face, offset as a NURBS face is (row
    // PF2964; it was `NurbsOffset` before), to the block one taller.
    let m = cube();
    let line = scx_curve::Line::new(Point3::new(0.0, 0.0, 10.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let ex = scx_surface::Extrusion::new(
        &scx_curve::Curve::Line(line),
        scx_num::extent1d::Extent1d::new(0.0, 10.0).unwrap(),
        Vec3::new(0.0, 1.0, 0.0),
        scx_num::extent1d::Extent1d::new(0.0, 10.0).unwrap(),
    )
    .unwrap();
    let p = Surface::Procedural(std::sync::Arc::new(
        scx_surface::Procedural::new(ex).unwrap(),
    ));
    let mut draft = m.body.edit();
    draft.face_mut(m.faces.top).unwrap().surface = p;
    let (body, _) = draft.finish(&doc()).unwrap();
    moved(&body, &[m.faces.top], Motion::Offset(mm(1.0)), 1100.0);
}

/// The quadratic Bezier (2,0) (4,2) (2,4), the parabola `x = 2 + y - y^2/4`, closed by lines at
/// `x = 1`, revolved a full turn about `y`: the wall is a procedural revolution (row PF2964,
/// umbrella-scan-1's case), and the solid 77.911497809 (Pappus).
fn revolved_parabola() -> (Brep, FaceId) {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let third =
        |a: Point2, b: Point2| p(a.x + 2.0 / 3.0 * (b.x - a.x), a.y + 2.0 / 3.0 * (b.y - a.y));
    let (a, m, c) = (p(2.0, 0.0), p(4.0, 2.0), p(2.0, 4.0));
    let segs = vec![
        Segment::cubic(a, third(a, m), third(c, m), c),
        Segment::line(c, p(1.0, 4.0)),
        Segment::line(p(1.0, 4.0), p(1.0, 0.0)),
        Segment::line(p(1.0, 0.0), a),
    ];
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let made = scx_make::revolve(
        &region,
        &plain(),
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let scx_make::Wall::Face(wall) = made.faces.walls[0][0] else {
        panic!("the parabola's wall is one face")
    };
    assert!(
        made.body
            .face(wall)
            .unwrap()
            .surface()
            .offsets_as_revolution()
    );
    close(vol(&made.body), 77.911_497_809_027);
    (made.body, wall)
}

#[test]
fn a_revolved_parabola_wall_offsets_out_to_pappus() {
    // Truth: pi times the integral of (x^2 - 1) dy over the parabola offset 0.25 along its
    // outward normal, Q(t) = P(t) + 0.25 n(t), between its crossings of y = 0 and y = 4
    // (Gauss-Legendre, 500 and 2000 panels agree to every digit). The pin builds
    // 97.737589012 (6e-9 low).
    // The wall's offset is a fit within the approximation tolerance, so the volume is held to
    // 1e-8 relative (the fit's error times the wall's area is under that): scx comes 1.8e-9
    // low, the pin 6.2e-9.
    let (b, wall) = revolved_parabola();
    let done = mv(&b, &[wall], Motion::Offset(mm(0.25))).unwrap();
    let (got, want) = (vol(&done.body), 97.737_589_613_253);
    assert!((got - want).abs() <= 1e-8 * want, "{got} != {want}");
    assert_eq!(class(&done.body), Class::Solid);
    let again = mv(&b, &[wall], Motion::Offset(mm(0.25))).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
}

#[test]
fn a_revolved_parabola_wall_offset_in_runs_on_past_its_ends() {
    // Truth 59.769971152334 (as above, offset -0.25: the offset meridian runs from t = -0.184
    // to 4.184, past the profile's ends). The pin answers NoEffect, which is wrong
    // (bug:offset-in-past-profile-no-effect).
    // The offset meridian of the profile's own span stops short of both end planes (at
    // y = 0.177 and 3.823); the revolution continued along its generator first reaches them.
    let (b, wall) = revolved_parabola();
    let done = mv(&b, &[wall], Motion::Offset(mm(-0.25))).unwrap();
    let (got, want) = (vol(&done.body), 59.769_971_152_334);
    assert!((got - want).abs() <= 1e-8 * want, "{got} != {want}");
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn errors_name_the_remedy() {
    let m = rounded();
    let round = m.faces.walls[0][2];
    let e = mv(&m.body, &[round], Motion::Offset(mm(0.1))).unwrap_err();
    let text = e.to_string();
    assert!(
        text.contains("fillets") && text.contains("reblend"),
        "{text}"
    );
}

/// A 40 x 30 x 8 plate with two r 3 holes 10 apart (CO29).
fn two_holes() -> scx_make::Made<scx_make::ExtrudeFaces> {
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(40.0, 0.0)),
        Segment::line(p(40.0, 0.0), p(40.0, 30.0)),
        Segment::line(p(40.0, 30.0), p(0.0, 30.0)),
        Segment::line(p(0.0, 30.0), p(0.0, 0.0)),
    ];
    let holes = vec![
        vec![Segment::circle(p(15.0, 15.0), 3.0, Sense::Reversed)],
        vec![Segment::circle(p(25.0, 15.0), 3.0, Sense::Reversed)],
    ];
    let region = Region::new(outer, holes, doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(8.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

/// Moving either bore leaves the other one in place. Moving both cuts
/// three patches from the side. The two rims on each bore have a seam
/// at +x. Only a seam still inside the plate divides the remaining wall.
#[test]
fn through_bores_moved_out_through_a_side_open_on_both_lids() {
    let m = two_holes();
    let [a, b] = [m.faces.walls[1][0], m.faces.walls[2][0]];
    // Area beyond a line 1.5 from the centre of a disc of radius 3.
    let disc = 9.0 * PI;
    let cap = disc / 3.0 - 1.5 * (9.0_f64 - 1.5 * 1.5).sqrt();
    for (walls, by, cut, count) in [
        (vec![a], t(-13.5, 0.0, 0.0), 2.0 * disc - cap, 10),
        (vec![b], t(13.5, 0.0, 0.0), 2.0 * disc - cap, 9),
        (vec![a, b], t(0.0, -13.5, 0.0), 2.0 * (disc - cap), 12),
        (vec![b, a], t(0.0, 16.5, 0.0), 2.0 * cap, 10),
    ] {
        let done = moved(&m.body, &walls, by, 8.0 * (1200.0 - cut));
        if walls.len() == 2 {
            let reversed = mv(&m.body, &[walls[1], walls[0]], by).unwrap();
            assert_eq!(
                scx_record::encode(&done.body).unwrap(),
                scx_record::encode(&reversed.body).unwrap()
            );
        }
        // Out through the side the bore passes the end of both lids, which is not decided beforehand.
        let warnings = &done.report.warnings;
        assert!(
            warnings
                .iter()
                .all(|w| w.kind == WarningKind::EndNotDecided),
            "{warnings:?}"
        );
        let body = &done.body;
        assert_eq!(body.faces().len(), count);
        let full = with_cx(|cx| scx_check::check(body, cx, scx_check::Scope::Full).unwrap());
        assert!(full.is_clean() && full.class == Class::Solid);
        for id in [a, b] {
            let face = body.face(id).unwrap();
            if !walls.contains(&id) {
                assert_eq!(face.record(), m.body.face(id).unwrap().record());
            }
        }
        for f in body.faces().filter(|f| m.body.face(f.id()).is_none()) {
            let origins = done.changes.faces.origins(f.id()).unwrap();
            let [scx_brep::Origin::Face(parent)] = origins.as_slice() else {
                panic!("{origins:?}");
            };
            assert!(m.body.face(*parent).is_some());
        }
    }
}

/// Tilt both caps of the perforated plate about the same line. At 60
/// degrees some rim points end up closer to the far side of the new
/// ellipse. Both rims must still wind the same way as before.
#[test]
fn two_caps_turn_together_across_the_same_bore_walls() {
    let m = two_holes();
    let caps = [m.faces.start, m.faces.end];
    for angle in [60.0 * DEG, -60.0 * DEG] {
        let by = Motion::Rotate {
            point: Point3::new(20.0, 15.0, 4.0),
            axis: unit(0.0, 1.0, 0.0),
            angle,
        };
        // At every point of the footprint the two parallel planes
        // are now 8 / cos(60 degrees) apart along a vertical line.
        let done = moved(&m.body, &caps, by, 16.0 * (40.0 * 30.0 - 18.0 * PI));
        let full = with_cx(|cx| scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap());
        assert!(full.is_clean() && full.class == Class::Solid);
        let reverse = mv(&m.body, &[caps[1], caps[0]], by).unwrap();
        assert_eq!(
            scx_record::encode(&done.body).unwrap(),
            scx_record::encode(&reverse.body).unwrap()
        );
    }
}

/// Caps already tilted 50 degrees, turned back through level to -50: the old and new rims'
/// planes are 100 degrees apart, so their normals point against each other, yet both rims
/// still run the same way round each bore's axis. Each turn keeps the planes 8 apart, so the
/// plate is 8 / cos(50 degrees) tall along every vertical line of its footprint.
#[test]
fn tilted_caps_turned_back_past_square_keep_their_winding() {
    let m = two_holes();
    let caps = [m.faces.start, m.faces.end];
    let turn = |angle: f64| Motion::Rotate {
        point: Point3::new(20.0, 15.0, 4.0),
        axis: unit(0.0, 1.0, 0.0),
        angle,
    };
    let want = 8.0 / scx_num::fmath::cos(50.0 * DEG) * (40.0 * 30.0 - 18.0 * PI);
    for (first, then) in [(50.0, -100.0), (-50.0, 100.0)] {
        let tilted = moved(&m.body, &caps, turn(first * DEG), want);
        let done = moved(&tilted.body, &caps, turn(then * DEG), want);
        let full = with_cx(|cx| scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap());
        assert!(full.is_clean() && full.class == Class::Solid);
        let reverse = mv(&tilted.body, &[caps[1], caps[0]], turn(then * DEG)).unwrap();
        assert_eq!(
            scx_record::encode(&done.body).unwrap(),
            scx_record::encode(&reverse.body).unwrap()
        );
    }
}

#[test]
fn holes_widened_until_they_overlap_merge_into_one_hole() {
    // Each hole's wall offset 3 into the plate is an r 6 bore; 10 apart, they overlap in a
    // lens. The truth (brep-bench `edit/holes-widened-until-merged`, CO29) trims each wall
    // inside the other hole: the caps' crossing loops are resolved after the move, as the
    // pin's local operation resolves them, and one hole is left, the union of the two discs:
    // 2 pi 36 less the lens 72 acos(5/6) - 5 sqrt(44), through the 8 of the plate.
    let m = two_holes();
    let walls = [m.faces.walls[1][0], m.faces.walls[2][0]];
    let lens = 72.0 * scx_num::fmath::acos(5.0 / 6.0) - 5.0 * 44.0_f64.sqrt();
    let want = 40.0 * 30.0 * 8.0 - (2.0 * PI * 36.0 - lens) * 8.0;
    moved(&m.body, &walls, Motion::Offset(mm(-3.0)), want);
    // Short of meeting (r 4.9 each, 10 apart) both bores are cut whole.
    let want = 40.0 * 30.0 * 8.0 - 2.0 * PI * 4.9 * 4.9 * 8.0;
    moved(&m.body, &walls, Motion::Offset(mm(-1.9)), want);
}

/// A 40 x 30 x 8 plate with a slot 10 wide cut 20 deep from its y = 30 side: the slot floor
/// is outer segment 4, on y = 10 (`CO32d`).
fn slotted() -> scx_make::Made<scx_make::ExtrudeFaces> {
    let p = Point2::new;
    let corners = [
        p(0.0, 0.0),
        p(40.0, 0.0),
        p(40.0, 30.0),
        p(25.0, 30.0),
        p(25.0, 10.0),
        p(15.0, 10.0),
        p(15.0, 30.0),
        p(0.0, 30.0),
    ];
    let outer = (0..corners.len())
        .map(|i| Segment::line(corners[i], corners[(i + 1) % corners.len()]))
        .collect();
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(8.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

#[test]
fn a_slot_floor_moved_out_through_the_far_wall_is_refused_not_built_inside_out() {
    // The floor moved 15 down lies at y = -5, past the plate's y = 0 side: the true body is
    // the plate cut in two. It refuses by name, as SolidCraft does (#36456).
    let m = slotted();
    let floor = m.faces.walls[0][4];
    match mv(&m.body, &[floor], t(0.0, -15.0, 0.0)) {
        Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::Separates { faces }))) => {
            assert_eq!(faces, [floor]);
        }
        other => panic!("{:?}", other.map(|d| d.report.work)),
    }
    // Moved 6 down (the floor on y = 4) it is the deeper slot, and its caps are clear.
    let want = 40.0 * 30.0 * 8.0 - 10.0 * 26.0 * 8.0;
    moved(&m.body, &[floor], t(0.0, -6.0, 0.0), want);
}

/// The drum of radius 50 and height 120 about z with two pockets cut into its wall at the
/// -x side: each 20 deep in x from -60, 10 wide in y, the first from z 50 to `top` and the
/// second from 62 to 70. Their rims on the drum's wall are straight lines in its uv
/// (`CO29b`). Gives the body and the first pocket's top wall.
fn drum_two_pockets(top: f64) -> (Brep, FaceId) {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::frame::Frame;
    let d = doc();
    let mut body = scx_make::cylinder(&plain(), mm(50.0), mm(120.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    for (z, h) in [(50.0, top - 50.0), (62.0, 8.0)] {
        let frame = Frame::new(Point3::new(-60.0, -5.0, z), Vec3::Z, Vec3::X).unwrap();
        let cut = scx_make::block(
            &frame,
            [mm(20.0), mm(10.0), mm(h)],
            &mut PlainCx::new().cx(&d),
        )
        .unwrap();
        body = with_cx(|cx| boolean(&body, &cut.body, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    let wall = body
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - top).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .unwrap();
    (body, wall)
}

#[test]
fn pockets_raised_until_they_overlap_on_a_curved_wall_become_one() {
    // Raising the first pocket's top from 58 to 64 runs it into the second pocket (62 to 70),
    // which has the same section: the drum less the two run together (#36456). By the pocket's
    // side alone the two rims crossed on the drum's wall, a refusal until PF7149.
    let (body, wall) = drum_two_pockets(58.0);
    // Raised by 3 it takes three slices of its section; to the second pocket's foot, four.
    let slices = vol(&body) - vol(&drum_two_pockets(61.0).0);
    let want = vol(&body) - slices * 4.0 / 3.0;
    let made = mv(&body, &[wall], t(0.0, 0.0, 6.0)).unwrap().body;
    assert!((vol(&made) - want).abs() < 1e-9 * want);
    let report = with_cx(|cx| scx_check::check(&made, cx, scx_check::Scope::Full).unwrap());
    assert!(report.is_clean(), "{report:?}");
    // Raised by 3 (to 61) the pockets stay apart: the body is the one cut that way.
    let (want, _) = drum_two_pockets(61.0);
    moved(&body, &[wall], t(0.0, 0.0, 3.0), vol(&want));
}

/// The drum of radius 50 and height 120 about z drilled from the -x side with two holes of
/// radius `r` along x, 20 deep from x = -60 and 10 apart (centres at z 55 and 65). Their
/// rims on the drum's wall are exact pcurves (`OnChart`) in its uv (`CO29d`). Gives the
/// body and the two hole walls.
fn drum_two_holes(r: f64) -> (Brep, Vec<FaceId>) {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::frame::Frame;
    let d = doc();
    let mut body = scx_make::cylinder(&plain(), mm(50.0), mm(120.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    for z in [55.0, 65.0] {
        let frame = Frame::new(Point3::new(-60.0, 0.0, z), Vec3::X, Vec3::Y).unwrap();
        let cut = scx_make::cylinder(&frame, mm(r), mm(20.0), &mut PlainCx::new().cx(&d)).unwrap();
        body = with_cx(|cx| boolean(&body, &cut.body, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    let walls = body
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9),
        )
        .map(scx_brep::Face::id)
        .collect();
    (body, walls)
}

#[test]
fn drilled_holes_widened_until_they_overlap_on_a_drum_are_refused() {
    // Each hole's wall offset 3 out is an r 6 bore; 10 apart, the two rims cross on the
    // drum's wall, read through their exact pcurves. Unchecked this built a solid whose hole
    // walls cross each other (the check's `faces_cross`).
    let (body, walls) = drum_two_holes(3.0);
    assert_eq!(walls.len(), 2);
    match mv(&body, &walls, Motion::Offset(mm(-3.0))) {
        Err(LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::LoopsCross { face }))) => {
            assert!(
                matches!(body.face(face).unwrap().surface(), Surface::Cylinder(c) if c.radius().mm() == 50.0),
                "{face:?}"
            );
        }
        other => panic!("{:?}", other.map(|d| d.report.work)),
    }
    // Widened 1.9 (r 4.9, 10 apart) both bores stay apart: the body is the drum drilled so.
    let (want, _) = drum_two_holes(4.9);
    let done = moved(&body, &walls, Motion::Offset(mm(-1.9)), vol(&want));
    let crossed = with_cx(|cx| scx_check::faces_cross(&done.body, cx)).unwrap();
    assert!(crossed.list.is_empty(), "{:?}", crossed.list);
}

/// The ring torus of major radius 60 and minor 25 about z drilled along -x from x = 100,
/// 25 deep, with holes of radius `r` at z = 8 and the given `ys`: a hole at y = 0.5 straddles
/// the meridian seam through the x axis, holes at y = +6 and -6 stand either side of it.
/// Their rims on the torus are exact pcurves (`OnChart`). Gives the body and the hole walls.
fn torus_holes(r: f64, ys: &[f64]) -> (Brep, Vec<FaceId>) {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::frame::Frame;
    let d = doc();
    let mut body = scx_make::torus(&plain(), mm(60.0), mm(25.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    for &y in ys {
        let frame = Frame::new(Point3::new(100.0, y, 8.0), -Vec3::X, Vec3::Y).unwrap();
        let cut = scx_make::cylinder(&frame, mm(r), mm(25.0), &mut PlainCx::new().cx(&d)).unwrap();
        body = with_cx(|cx| boolean(&body, &cut.body, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    let walls = body
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9),
        )
        .map(scx_brep::Face::id)
        .collect();
    (body, walls)
}

#[test]
fn holes_at_a_torus_seam_widened_are_told_apart_across_it() {
    // Task `CO29e`: the torus face's loops are read through their exact pcurves, lifted
    // across the seam. Widened 3.5 (r 6.5, 12 apart) the two bores either side of the seam
    // overlap across it: refused, not built.
    let (body, walls) = torus_holes(3.0, &[6.0, -6.0]);
    assert_eq!(walls.len(), 2);
    match mv(&body, &walls, Motion::Offset(mm(-3.5))) {
        Err(LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::LoopsCross { face }))) => {
            assert!(
                matches!(body.face(face).unwrap().surface(), Surface::Torus(_)),
                "{face:?}"
            );
        }
        other => panic!("{:?}", other.map(|d| d.report.work)),
    }
    // Widened 1.5 (r 4.5) they stay apart: the body is the torus drilled so.
    let (want, _) = torus_holes(4.5, &[6.0, -6.0]);
    moved(&body, &walls, Motion::Offset(mm(-1.5)), vol(&want));
    // One bore across the seam, widened 1: its rim runs on across the seam as one loop.
    let (body, walls) = torus_holes(3.0, &[0.5]);
    let (want, _) = torus_holes(4.0, &[0.5]);
    let done = moved(&body, &walls, Motion::Offset(mm(-1.0)), vol(&want));
    let crossed = with_cx(|cx| scx_check::faces_cross(&done.body, cx)).unwrap();
    assert!(crossed.list.is_empty(), "{:?}", crossed.list);
}

/// A cone frustum (radii 50 and 40, 120 tall, its axis z) drilled along -x from x = 60,
/// 25 deep, with holes of radius `r` at z = 60 and the given `ys`: a hole at y = 0.5
/// straddles the seam ruling through the x axis. The cone's `u` counts turns. Gives the
/// body and the hole walls.
fn cone_holes(r: f64, ys: &[f64]) -> (Brep, Vec<FaceId>) {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::frame::Frame;
    let d = doc();
    let mut body = scx_make::cone(
        &plain(),
        [mm(50.0), mm(40.0)],
        mm(120.0),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    for &y in ys {
        let frame = Frame::new(Point3::new(60.0, y, 60.0), -Vec3::X, Vec3::Y).unwrap();
        let cut = scx_make::cylinder(&frame, mm(r), mm(25.0), &mut PlainCx::new().cx(&d)).unwrap();
        body = with_cx(|cx| boolean(&body, &cut.body, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    let walls = body
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9),
        )
        .map(scx_brep::Face::id)
        .collect();
    (body, walls)
}

#[test]
fn a_hole_across_a_cone_seam_widened_builds() {
    // Task `CO29e`: the rim leaves the seam ruling at a steep angle in the model, but the
    // cone's `u` counts turns, so in raw uv the corner is a hairpin of a few degrees. The
    // loop check reads uv scaled to the surface's speeds and tells the corner's two sides
    // apart: built as the cone drilled so, not refused as a loop crossing itself.
    let (body, walls) = cone_holes(3.0, &[0.5]);
    assert_eq!(walls.len(), 1);
    let (want, _) = cone_holes(4.0, &[0.5]);
    let done = moved(&body, &walls, Motion::Offset(mm(-1.0)), vol(&want));
    let crossed = with_cx(|cx| scx_check::faces_cross(&done.body, cx)).unwrap();
    assert!(crossed.list.is_empty(), "{:?}", crossed.list);
}

/// A face turned about a point the user picks, then slid: the pin's Transform Face (#22400) is
/// a turn about a picked point followed by a move, one support at a time, its neighbours met on
/// their own supports. In scx that is `move_faces` twice, and each step holds its closed form:
/// the east side of the box turned `a` about the line along `y` through its own centre
/// `(10, 5, 5)` keeps the volume (the plane `x = 10 + (z - 5) tan a` takes as much as it gives),
/// and sliding it `d` along `x` then adds `d` times the section.
#[test]
fn a_face_turned_about_a_picked_point_then_slid_keeps_its_closed_forms() {
    let m = cube();
    for a in [5.0_f64, -12.0] {
        let turn = Motion::Rotate {
            point: Point3::new(10.0, 5.0, 5.0),
            axis: unit(0.0, 1.0, 0.0),
            angle: a * DEG,
        };
        let turned = moved(&m.body, &[east(&m)], turn, 1000.0);
        // The face keeps its place in the record, so the second step names it again.
        let slid = moved(&turned.body, &[east(&m)], t(2.0, 0.0, 0.0), 1200.0);
        assert_eq!(class(&slid.body), Class::Solid);
    }
}

/// The pin's `transform_face` on the north wall of [`rounded`] (PF1430): its local operation
/// keeps the round's cylinder and meets the moved plane again, or steps it, or refuses. Each
/// volume is the pin's (303f928276, `ops::offset::transform_face`, the same block rounded by
/// `blend`), and the closed form where there is one.
#[test]
fn a_wall_moved_rigidly_beside_its_round_follows_the_pins_local_operation() {
    let m = rounded();
    let north = m.faces.walls[0][3];
    let round = m.faces.walls[0][2];
    let before = 8000.0 - 20.0 * (25.0 - 25.0 * PI / 4.0);
    close(vol(&m.body), before);
    let checked = |by: Motion| {
        let done = mv(&m.body, &[north], by).unwrap();
        assert_eq!(class(&done.body), Class::Solid);
        done
    };
    // Lifted 2 and 0.5 off the round: a step wall from the round's ruling, over x in [0, 15].
    // The pin: 8492.699081699 and 8042.699081699, 8 faces.
    for d in [2.0, 0.5] {
        let done = moved(&m.body, &[north], t(0.0, d, 0.0), before + 20.0 * 15.0 * d);
        assert_eq!(done.body.faces().len(), 8);
    }
    // Lowered 1 into the round: y = 19 cuts it at x = 15 + 3. The pin: 7551.823804500.
    let want = 20.0 * (20.0 * 19.0 - 4.0 * 5.0 + quarter_disc(5.0, 4.0));
    close(want, 7_551.823_804_5);
    moved(&m.body, &[north], t(0.0, -1.0, 0.0), want);
    // Turned 5 degrees down about the west edge (x = 0, y = 20): it cuts the round. The pin:
    // 7624.060105397.
    let about = |deg: f64| Motion::Rotate {
        point: Point3::new(0.0, 20.0, 0.0),
        axis: unit(0.0, 0.0, 1.0),
        angle: deg * DEG,
    };
    let down = checked(about(-5.0));
    assert!((vol(&down.body) - 7_624.060_105_397).abs() <= 1e-6);
    // Turned 5 degrees up: off the round and turned, nothing closes the gap. The pin refuses
    // `LooseTangentEdge`, 15 sin 5° apart.
    let MoveRefusal::LooseTangentEdge { gap, .. } = refused(mv(&m.body, &[north], about(5.0)))
    else {
        panic!("not a loose tangent edge")
    };
    close(gap, 15.0 * scx_num::fmath::sin(5.0 * DEG));
    // Slid along its own plane: no change, the body as it was.
    let same = mv(&m.body, &[north], t(0.0, 0.0, 1.0)).unwrap();
    close(vol(&same.body), before);
    // An offset of the wall still tears the round (ruling F): the pin's offset reblends.
    let torn = refused(mv(&m.body, &[north], Motion::Offset(mm(1.0))));
    assert_eq!(torn, MoveRefusal::TouchesBlend { faces: vec![round] });
}

/// The two long sides border every tooth. Neither side closes when the tops
/// come down. The risers close together and all the tops join the same plane.
#[test]
fn the_teeth_of_a_comb_land_together() {
    let n = 12;
    let width = 4.0 * f64::from(n);
    let p = Point2::new;
    let mut pts = vec![p(0.0, 0.0), p(width, 0.0), p(width, 5.0)];
    for j in (0..n).rev() {
        let x = 4.0 * f64::from(j) + 1.0;
        pts.extend([p(x + 2.0, 5.0), p(x + 2.0, 6.0), p(x, 6.0), p(x, 5.0)]);
    }
    pts.push(p(0.0, 5.0));
    let outer = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    let b = with_cx(|cx| scx_make::extrude(&region, &plain(), Span::new(mm(0.0), mm(2.0)), cx))
        .unwrap()
        .body;
    let tops: Vec<_> = b
        .faces()
        .filter(|f| f.bounding_box().unwrap().min().y > 5.5)
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(tops.len(), 12);
    let short = moved(&b, &tops, Motion::Offset(mm(-0.75)), 10.25 * width);
    assert_eq!(short.body.faces().len(), b.faces().len());
    let flush = moved(&b, &tops, Motion::Offset(mm(-1.0)), 10.0 * width);
    assert_eq!(flush.body.faces().len(), 6);
}

/// Both ends turn as one. Even where either would cut through the
/// other if turned first, the distance between the planes stays eight.
/// Each ruling therefore grows by the reciprocal of the cosine.
#[test]
fn both_ends_turn_together_on_every_wall_of_a_bored_plate() {
    let m = two_holes();
    let ids = [m.faces.start, m.faces.end];
    let point = Point3::new(20., 15., 4.);
    let axis = unit(1., -2., 0.);
    let turn = |angle| Motion::Rotate { point, axis, angle };
    let angle = PI / 3.;
    let v = 8. * (1200. - 18. * PI);
    let forward = moved(&m.body, &ids, turn(angle), 2. * v);
    let reversed = mv(&m.body, &[ids[1], ids[0]], turn(angle)).unwrap();
    assert_eq!(
        scx_record::encode(&forward.body).unwrap(),
        scx_record::encode(&reversed.body).unwrap()
    );
    for face in m.body.faces().filter(|f| !ids.contains(&f.id())) {
        assert_eq!(
            forward.body.face(face.id()).unwrap().surface(),
            face.surface()
        );
    }
    for id in ids {
        assert_eq!(forward.changes.faces.kept(id), [id]);
    }
    let restored = moved(&forward.body, &ids, turn(-angle), v);
    for vertex in m.body.vertices() {
        assert!(
            restored
                .body
                .vertex(vertex.id())
                .unwrap()
                .point()
                .distance(vertex.point())
                < 1e-8
        );
    }
}

/// A turn around a remote pivot can also be given as a turn
/// around the origin followed by a translation. Both descriptions
/// carry the shared walls once and put each end in the same place.
#[test]
fn the_shift_in_a_turn_carries_both_parallel_ends() {
    let m = two_holes();
    let ids = [m.faces.start, m.faces.end];
    let point = Point3::new(20., 15., 4.);
    let axis = unit(1., -2., 0.);
    let angle = PI / 3.;
    let turn = Motion::Rotate { point, axis, angle };
    let map = Affine::rotation(point, axis.as_vec(), angle).unwrap();
    let by = Motion::TurnThenShift {
        point: Point3::ORIGIN,
        axis,
        angle,
        shift: map.apply(Point3::ORIGIN) - Point3::ORIGIN,
    };
    let expected = mv(&m.body, &ids, turn).unwrap();
    let got = moved(&m.body, &ids, by, 16. * (1200. - 18. * PI));
    let reverse = mv(&m.body, &[ids[1], ids[0]], by).unwrap();
    assert!(reverse.body.same_content(&got.body));
    assert_eq!(reverse.changes, got.changes);
    assert_eq!(got.report.work, expected.report.work);
    for v in expected.body.vertices() {
        let q = got.body.vertex(v.id()).unwrap().point();
        assert!(q.distance(v.point()) < 1e-8);
    }
}

/// The seam is a short line between points with large coordinates.
/// Take the cylinder's axis for the direction in which it extends.
#[test]
fn a_short_seam_follows_both_ends_of_an_oblique_cylinder() {
    let frame = Frame::new(
        Point3::new(1000., -700., 300.),
        Vec3::new(1., 2., 3.),
        Vec3::new(1., 1., -1.),
    )
    .unwrap();
    let m = scx_make::cylinder(&frame, mm(5.), mm(0.2), &mut PlainCx::new().cx(&doc())).unwrap();
    let faces = [m.faces.bottom, m.faces.top];
    let angle = -86. * DEG;
    let turn = Motion::Rotate {
        point: frame.origin() + frame.z().as_vec() * 0.1,
        axis: frame.y(),
        angle,
    };
    moved(&m.body, &faces, turn, 5. * PI / scx_num::fmath::cos(angle));
}

/// A turn followed by a zero shift uses ordinary replacement. The
/// common turn must still fit its budget on planar and curved stock.
#[test]
fn the_parallel_ends_use_the_replacement_budget() {
    use scx_base::error::ErrorKind;
    use scx_local::{LocalCause, MoveUnsupported};
    // As before there was a choice past an end: nothing is read first.
    let move_faces = |b: &Brep, ids: &[FaceId], by: Motion, cx: &mut Cx<'_>| {
        scx_local::move_faces_with(b, ids, by, scx_local::PastEnd::AsBefore, cx)
    };
    let check = |b: &Brep, ids: [FaceId; 2], work: u64, initial: f64| {
        let d = doc();
        let point = Point3::new(5., 5., 5.);
        let axis = unit(1., -2., 0.);
        for angle in [PI / 12., PI / 3.] {
            let by = Motion::Rotate { point, axis, angle };
            let general = Motion::TurnThenShift {
                point,
                axis,
                angle,
                shift: Vec3::new(0., 0., 0.),
            };
            let ordinary = move_faces(b, &ids, general, &mut PlainCx::with_budget(work).cx(&d));
            assert_eq!(ordinary.unwrap().report.work, work);
            let mut exact = PlainCx::with_budget(work);
            let done = move_faces(b, &ids, by, &mut exact.cx(&d)).unwrap();
            assert_eq!(done.report.work, work);
            assert_eq!(exact.charged(), work);
            // The distance along each ruling grows by the reciprocal of the cosine.
            close(vol(&done.body), initial / scx_num::fmath::cos(angle));
            let full =
                with_cx(|cx| scx_check::check(&done.body, cx, scx_check::Scope::Full)).unwrap();
            assert!(full.is_clean(), "{full:?}");

            let mut pc = PlainCx::new();
            let mut cx = pc.cx(&d);
            let mut budget = Budget::new(work - 1);
            let err = cx
                .metered(&mut budget, |cx| move_faces(b, &ids, by, cx))
                .unwrap_err();
            // The cylinder's two circular rims already need four units to check tangency.
            if work == 4 {
                assert!(matches!(
                    err,
                    LocalError::Unsupported(LocalCause::Move(
                        MoveUnsupported::TangencyUndecided { .. }
                    ))
                ));
            } else {
                assert_eq!(err, LocalError::from(MoveUnsupported::CarryExhausted));
                assert_eq!(err.kind(), ErrorKind::Exhausted);
                assert!(err.spent());
                assert_eq!(budget.used(), work);
                assert_eq!(cx.scratch.unreported(), work);
                // The budget of the turn and that of the move around it.
                assert_eq!(cx.scratch.overruns(), 2);
            }
            for limit in 0..work {
                let short = move_faces(b, &ids, by, &mut PlainCx::with_budget(limit).cx(&d));
                let short = short.unwrap_err();
                assert_eq!(short.kind(), ErrorKind::Exhausted, "{limit}: {short:?}");
            }
            let mut pc = PlainCx::with_budget(work);
            let mut cx = pc.cx(&d);
            cx.stop.set();
            assert!(matches!(
                move_faces(b, &ids, by, &mut cx),
                Err(LocalError::Stopped)
            ));
        }
    };
    let m = cube();
    check(&m.body, [m.faces.bottom, m.faces.top], 16, 1000.);
    let m = cylinder();
    check(&m.body, [m.faces.bottom, m.faces.top], 4, 250. * PI);
    let m = two_holes();
    check(
        &m.body,
        [m.faces.start, m.faces.end],
        24,
        8. * (1200. - 18. * PI),
    );
}

/// Carrying the end planes must not accept a reversed solid made by
/// a builder that deferred its orientation check.
#[test]
fn turning_parallel_ends_checks_an_unoriented_solid() {
    let m = cube();
    let ids = [m.faces.bottom, m.faces.top];
    let by = Motion::Rotate {
        point: Point3::new(5., 5., 5.),
        axis: unit(1., -2., 0.),
        angle: PI / 6.,
    };
    let mut reversed = m.body.edit();
    for f in m.body.faces() {
        reversed.face_mut(f.id()).unwrap().sides.swap(0, 1);
    }
    let inside_out = reversed.finish_unoriented(&doc()).unwrap().0;
    assert!(matches!(
        mv(&inside_out, &ids, by),
        Err(LocalError::Defect(scx_local::LocalDefect::Finish(
            scx_brep::FinishCause::Orientation(_)
        )))
    ));
    let unchecked = m.body.edit().finish_unoriented(&doc()).unwrap().0;
    assert!(mv(&unchecked, &ids, by).is_ok());
}

/// The profile `pts` in the frame `at`, extruded `depth`.
fn prism(pts: &[[f64; 2]], at: &Frame, depth: f64) -> Brep {
    let p = |i: usize| {
        let [x, y] = pts[i % pts.len()];
        Point2::new(x, y)
    };
    let outer = (0..pts.len())
        .map(|i| Segment::line(p(i), p(i + 1)))
        .collect();
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    with_cx(|cx| scx_make::extrude(&region, at, Span::new(mm(0.0), mm(depth)), cx))
        .unwrap()
        .body
}

/// The one face of `b` that lies in the plane `y = h`.
fn level(b: &Brep, h: f64) -> FaceId {
    let mut on = b.faces().filter(|f| {
        let e = f.bounding_box().unwrap();
        e.min().y > h - 0.1 && e.max().y < h + 0.1
    });
    let f = on.next().unwrap().id();
    assert!(on.next().is_none());
    f
}

/// What `done` says was used up: the place, after, clear, others. Each names a face of `b`
/// that is not in the result.
fn used_up(b: &Brep, done: &Done<Moved>) -> Vec<([f64; 3], f64, f64, usize)> {
    assert_eq!(done.report.closed, []);
    done.report
        .warnings
        .iter()
        .map(|w| {
            let (
                Entity::Face(f),
                WarningKind::FaceUsedUp {
                    at,
                    after,
                    clear,
                    others,
                },
            ) = (w.entity, &w.kind)
            else {
                panic!("{w:?}")
            };
            assert!(b.face(f).is_some() && done.body.face(f).is_none());
            let mm = |x: Option<Mm>| x.unwrap().mm();
            (at.map(Mm::mm), mm(*after), mm(*clear), *others)
        })
        .collect()
}

fn near(got: ([f64; 3], f64, f64, usize), want: ([f64; 3], f64, f64, usize)) {
    for (g, w) in got.0.iter().zip(want.0) {
        assert!((g - w).abs() < 1e-9, "{got:?} is not {want:?}");
    }
    assert!((got.1 - want.1).abs() < 1e-9, "{got:?} is not {want:?}");
    assert!((got.2 - want.2).abs() < 1e-9, "{got:?} is not {want:?}");
    assert_eq!(got.3, want.3);
}

/// A 30 x 20 x 20 block, 20 high along `y`, with 5 mm chamfers on two opposite edges of its
/// top. The top moved down 10 uses both up after 5: two events, as they do not touch. Each is
/// shown on the edge the top and the side now share, 10 high, which stands 5 / sqrt 2 off the
/// chamfer's plane. Moved down 4 it uses up neither.
#[test]
fn chamfers_a_top_moves_past_are_said_one_by_one() {
    let house = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 15.0],
        [25.0, 20.0],
        [5.0, 20.0],
        [0.0, 15.0],
    ];
    let b = prism(&house, &plain(), 20.0);
    let top = level(&b, 20.0);
    let done = moved(&b, &[top], Motion::Offset(mm(-10.0)), 6000.0);
    let mut got = used_up(&b, &done);
    got.sort_by(|p, q| p.0[0].total_cmp(&q.0[0]));
    let clear = 5.0 / 2f64.sqrt();
    assert_eq!(got.len(), 2);
    near(got[0], ([0.0, 10.0, 10.0], 5.0, clear, 0));
    near(got[1], ([30.0, 10.0, 10.0], 5.0, clear, 0));
    // sections 30 x 15 and, over 15, a trapezium from 30 to 28 wide, 1 high
    let short = moved(&b, &[top], Motion::Offset(mm(-4.0)), 20.0 * (450.0 + 29.0));
    assert_eq!(used_up(&b, &short), []);
}

/// The same block chamfered on all four edges of its top: the chamfers meet at the corners,
/// so the top moved down past them uses them up as one event, one face named and three more.
#[test]
fn four_chamfers_round_a_top_are_one_event() {
    let house = |w: f64| {
        [
            [0.0, 0.0],
            [w, 0.0],
            [w, 15.0],
            [w - 5.0, 20.0],
            [5.0, 20.0],
            [0.0, 15.0],
        ]
    };
    let across = Frame::new(
        Point3::new(30.0, 0.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::Z,
    )
    .unwrap();
    let long = prism(&house(30.0), &plain(), 20.0);
    let wide = prism(&house(20.0), &across, 30.0);
    let b = with_cx(|cx| boolean(&long, &wide, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    let top = level(&b, 20.0);
    let done = moved(&b, &[top], Motion::Offset(mm(-10.0)), 6000.0);
    let got = used_up(&b, &done);
    assert_eq!(got.len(), 1);
    let (at, after, clear, others) = got[0];
    assert!((at[1] - 10.0).abs() < 1e-9, "{at:?}");
    assert!((after - 5.0).abs() < 1e-9 && (clear - 5.0 / 2f64.sqrt()).abs() < 1e-9);
    assert_eq!(others, 3);
}

/// A step 10 high raised exactly to the upper top: the riser is used up, clear 0, shown on
/// the line it closed to. The tread is not named: it goes on in the top it joins.
#[test]
fn a_step_raised_flush_uses_up_its_riser_alone() {
    let step = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [10.0, 10.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ];
    let b = prism(&step, &plain(), 20.0);
    let done = moved(&b, &[level(&b, 10.0)], Motion::Offset(mm(10.0)), 12000.0);
    let got = used_up(&b, &done);
    assert_eq!(got.len(), 1);
    near(got[0], ([10.0, 20.0, 10.0], 10.0, 0.0, 0));
}

/// A cylinder of radius 11 and length `len` about `z`, its middle at the origin, cut by the
/// planes `x = flat` and `y = 9.5`.
fn cut_rod(len: f64, flat: f64) -> Brep {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::frame::Frame;

    let at = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx| {
        let stock = scx_make::cylinder(&at(0., 0., -len / 2.), mm(11.), mm(len), cx)
            .unwrap()
            .body;
        let size = [mm(15. - flat), mm(24.5), mm(2. * len)];
        let cutter = scx_make::block(&at(flat, -15., -len), size, cx).unwrap();
        boolean(&stock, &cutter.body, BooleanOp::Intersect, cx)
            .unwrap()
            .body
    })
}

/// [`cut_rod`] at `x = -9.5` with its round walls as rational nets, turned by `turn` about
/// `(1, 2, 3)` and then moved by `by`; and its flat at `x = -9.5`.
fn far_rod_on_nets(len: f64, turn: f64, by: Vec3) -> (Brep, FaceId) {
    let source = cut_rod(len, -9.5);
    let flat = source
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(s) if s.frame().z().as_vec().x.abs() > 0.99))
        .unwrap()
        .id();
    let mut draft = source.edit();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    for face in source
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
    {
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        draft.face_mut(face.id()).unwrap().surface =
            Surface::Nurbs(std::sync::Arc::new(net).with_smooth_periods());
        draft
            .write_pcurves_fitting(
                face.id(),
                &doc(),
                scx_brep::op::Proofs::Prove,
                &mut budget,
                &stop,
            )
            .unwrap();
    }
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), turn).unwrap();
    draft.transform(&turn, &doc()).unwrap();
    draft.transform(&Affine::translation(by), &doc()).unwrap();
    (draft.finish(&doc()).unwrap().0, flat)
}

/// A straight crossing close to tangency. At a distant placement
/// the field supplies fewer points to the proof of the same run.
#[test]
fn a_sparse_crossing_still_proves_the_shifted_flat_on_a_nurbs_wall() {
    let (part, flat) = far_rod_on_nets(17., 0.23, Vec3::new(630000., -220500., 693000.));
    for distance in [1.49, 1.499] {
        let expected = cut_rod(17., -9.5 - distance);
        let result = moved(&part, &[flat], Motion::Offset(mm(distance)), vol(&expected));
        // whether an edge closes on the way is not decided (PF9162), and nothing else is open
        assert!(owes_a_crossing(&result.body));
        assert_eq!(result.body.noted().len(), 1, "{:?}", result.body.noted());
        assert_eq!(result.changes.faces.kept(flat).len(), 1);
        assert_eq!(result.body.faces().len(), expected.faces().len());
        assert_eq!(result.body.edges().len(), expected.edges().len());
        assert_eq!(result.body.vertices().len(), expected.vertices().len());
    }
}

/// A replacement settles what it owes on its own result, inside the move. A caller that settles
/// the notes since its own start again, as an operation about this one does, adds nothing: the
/// debt is on the body once and warned of once.
#[test]
fn a_debt_of_the_replacement_is_settled_once() {
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::cert::{Basis, Owed};

    let (part, flat) = far_rod_on_nets(17., 0.23, Vec3::ZERO);
    let (d, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
    let settings = Settings::new();
    let mark = scratch.owed_mark();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let mut done = move_faces(&part, &[flat], Motion::Offset(mm(1.49)), &mut cx).unwrap();
    let owed = Owed::CrossingUndecided;
    let count = |done: &Done<Moved>| {
        let noted = done.body.noted().iter();
        let warned = done.report.warnings.iter();
        (
            noted.filter(|n| **n == Basis::Sampled { owed }).count(),
            warned
                .filter(|w| w.kind == WarningKind::Sampled { owed })
                .count(),
        )
    };
    assert_eq!(count(&done), (1, 1), "{:?}", done.report.warnings);
    done.settle(&mut scratch, mark);
    assert_eq!(count(&done), (1, 1), "{:?}", done.report.warnings);
}

/// The same crossing on walls up to a hundred times longer, at home and far out, in both
/// proof modes. A straight run thins to one span however long the wall is, so the proof of
/// that span may not cost more, or fail, for its length.
#[test]
fn a_long_net_wall_proves_the_shifted_flat_as_a_short_one_does() {
    use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};

    for len in [60., 1700.] {
        for by in [Vec3::ZERO, Vec3::new(630000., -220500., 693000.)] {
            let (part, flat) = far_rod_on_nets(len, 0.23, by);
            for distance in [1.49, 1.4999] {
                let expected = cut_rod(len, -9.5 - distance);
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let (d, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
                    let mut settings = Settings::new();
                    settings.proofs = proofs;
                    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
                    let by = Motion::Offset(mm(distance));
                    let done = move_faces(&part, &[flat], by, &mut cx)
                        .unwrap_or_else(|e| panic!("{len} {distance} {proofs:?}: {e:?}"));
                    close(vol(&done.body), vol(&expected));
                    assert!(owes_a_crossing(&done.body));
                    if proofs == Proofs::Prove {
                        assert_eq!(done.body.noted().len(), 1, "{:?}", done.body.noted());
                    }
                    assert_eq!(class(&done.body), Class::Solid);
                    assert_eq!(done.body.faces().len(), expected.faces().len());
                    assert_eq!(done.body.edges().len(), expected.edges().len());
                    assert_eq!(done.body.vertices().len(), expected.vertices().len());
                }
            }
        }
    }
}

/// Carry the wall and a toroidal recess together. Their common edge
/// ends on the fixed top. Moving down exposes more of that section
/// than the original bounded intersection curve contains.
#[test]
fn a_carried_section_can_grow_past_its_old_end() {
    let cut = |d: Vec3| {
        with_cx(|cx| {
            let base = Frame::new(Point3::new(-12., -12., -10.), Vec3::Z, Vec3::X).unwrap();
            let at = Frame::new(Point3::new(0., 0., 9.) + d, Vec3::Z, Vec3::X).unwrap();
            let block = scx_make::block(&base, [20.7 + d.x, 24., 20.].map(mm), cx)
                .unwrap()
                .body;
            let tool = scx_make::torus(&at, mm(7.), mm(2.), cx).unwrap().body;
            boolean(&block, &tool, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        })
    };
    let stock = cut(Vec3::new(0., 0., 0.));
    let mut faces = stock
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => p.frame().z().as_vec().x > 0.99,
            Surface::Torus(_) => true,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect::<Vec<_>>();
    assert_eq!(faces.len(), 2);
    for z in [-0.03, 0.2] {
        let d = Vec3::new(0.1, 0.15, z);
        let want = cut(d);
        for _ in 0..2 {
            let done = mv(&stock, &faces, Motion::Translate(d)).unwrap();
            let b = &done.body;
            let check = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
            assert!(check.is_clean() && check.class == Class::Solid);
            close(vol(b), vol(&want));
            assert_eq!(b.vertices().len(), want.vertices().len());
            for v in want.vertices() {
                assert!(b.vertices().any(|w| w.point().distance(v.point()) < 1e-6));
            }
            faces.reverse();
        }
    }
}

/// A wall across the whole ring meets the recess in two separate edges. Both outgrow their
/// sections when the ring sinks, in one pair of faces. The volumes are integrated by slices
/// outside the kernel.
#[test]
fn both_carried_sections_of_a_wall_across_a_ring_grow() {
    let stock = with_cx(|cx| {
        let base = Frame::new(Point3::new(-12., -12., -10.), Vec3::Z, Vec3::X).unwrap();
        let at = Frame::new(Point3::new(0., 0., 9.), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&base, [15., 24., 20.].map(mm), cx)
            .unwrap()
            .body;
        let tool = scx_make::torus(&at, mm(7.), mm(2.), cx).unwrap().body;
        boolean(&block, &tool, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let picks = |b: &Brep| {
        b.faces()
            .filter(|f| match f.surface() {
                Surface::Plane(p) => p.frame().z().as_vec().x > 0.99,
                Surface::Torus(_) => true,
                _ => false,
            })
            .map(scx_brep::Face::id)
            .collect::<Vec<_>>()
    };
    let faces = picks(&stock);
    let whole = vol(&stock);
    for (z, want) in [(-0.5, 6_871.082_370_947), (0.5, 6_966.923_530_115)] {
        let there = mv(&stock, &faces, Motion::Translate(Vec3::Z * z))
            .unwrap()
            .body;
        close(vol(&there), want);
        assert_eq!(class(&there), Class::Solid);
        let back = mv(&there, &picks(&there), Motion::Translate(Vec3::Z * -z))
            .unwrap()
            .body;
        close(vol(&back), whole);
        assert_eq!(class(&back), Class::Solid);
    }
}

/// The notch of #1014, its bevel in the inside corner x + y = 20.25: a wall and an end, both walls,
/// or all three, moved to where the bevel closes or past it. This entry has no step in between. It
/// refuses some of these moves by the gap that does not close, and for a wall and an end that turns
/// on the order they are given in. `scx_offset::direct::move_faces` builds them all (scx-offset
/// `closes_on_the_way`).
#[test]
fn an_inside_bevel_closing_between_moved_faces_is_refused_here() {
    let section = [
        (0., 0.),
        (20., 0.),
        (20., 10.),
        (10.25, 10.),
        (10., 10.25),
        (10., 20.),
        (0., 20.),
    ];
    let points: Vec<Point3> = [0., 20.]
        .iter()
        .flat_map(|&z| section.map(|(x, y)| Point3::new(x, y, z)))
        .collect();
    let mut loops = vec![(0..7).rev().collect(), (7..14).collect()];
    loops.extend((0..7).map(|i| vec![i, (i + 1) % 7, (i + 1) % 7 + 7, i + 7]));
    let b = with_cx(|cx| scx_make::polyhedron(&points, &loops, cx).unwrap().body);
    let at = |i| b.faces().nth(i).unwrap().id();
    let (wall, other, end) = (at(6), at(4), at(0));
    for (picks, d) in [
        (vec![wall, end], 0.5),
        (vec![wall, other], 0.125),
        (vec![wall, other, end], 0.5),
    ] {
        let got = mv(&b, &picks, Motion::Offset(mm(d)));
        assert!(
            matches!(
                got,
                Err(LocalError::Refused(LocalRefusal::Replace(
                    ReplaceRefusal::GapDoesNotClose { .. }
                )))
            ),
            "{picks:?}: {:?}",
            got.err()
        );
    }
    let by = Motion::Offset(mm(0.5));
    moved(&b, &[end, wall], by, (400. - 9.5 * 10.) * 20.5);
    moved(&b, &[wall, other], by, (400. - 9.5 * 9.5) * 20.);
}

/// A slide exactly in a leaning top or along a leaning hole is no step, however long it is: also where its
/// last digit is coarser than the resolution. What is not exactly nothing beside such a slide counts.
#[test]
fn a_slide_of_any_length_is_no_step() {
    use scx_surface::{Cylinder, Plane};
    let d = doc();
    let res = d.resolution();
    let f = Frame::new(Point3::ORIGIN, Vec3::new(1.0, 1.0, 0.0), Vec3::Z).unwrap();
    let plane = Surface::Plane(Plane::new(f));
    let hole = Surface::Cylinder(Cylinder::new(f, mm(2.0), Sense::Forward).unwrap());
    let cx = &mut PlainCx::new();
    let cube = scx_make::block(&f, [mm(10.0); 3], &mut cx.cx(&d)).unwrap();
    let axis = f.origin() + f.x().as_vec() * 5.0 + f.y().as_vec() * 5.0 - f.z().as_vec();
    let axis = Frame::new(axis, Vec3::new(1.0, 1.0, 0.0), Vec3::Z).unwrap();
    let rod = scx_make::cylinder(&axis, mm(2.0), mm(12.0), &mut cx.cx(&d)).unwrap();
    let bored = boolean(&cube.body, &rod.body, BooleanOp::Subtract, &mut cx.cx(&d));
    let bored = bored.unwrap().body;
    let wall = bored
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
    let wall = wall.unwrap().id();
    for s in [1e8, 1e10, 1e11, 1e12, 1e153, 1e155, -1e12] {
        let (over, along) = (Vec3::new(s, -s, 0.0), Vec3::new(s, s, 0.0));
        let (over, along) = (Motion::Translate(over), Motion::Translate(along));
        assert_eq!(over.steps_off(&plane, res), Some(false), "{s}");
        assert_eq!(along.steps_off(&hole, res), Some(false), "{s}");
        let made = mv(&cube.body, &[cube.faces.top], over).unwrap();
        assert!(made.changes.is_empty(), "{s}");
        let made = mv(&bored, &[wall], along).unwrap();
        assert!(made.changes.is_empty(), "{s}");
    }
    for s in [1e8, 1e11, 1e12] {
        let over = Motion::Translate(Vec3::new(s + 0.5, 0.5 - s, 0.0));
        let along = Motion::Translate(Vec3::new(s + 0.5, s - 0.5, 0.0));
        assert_eq!(over.steps_off(&plane, res), Some(true), "{s}");
        assert_eq!(along.steps_off(&hole, res), Some(true), "{s}");
    }
    // A step of about 0.7 is made beside a slide of 1e8.
    let by = Motion::Translate(Vec3::new(1e8 + 0.5, 0.5 - 1e8, 0.0));
    let made = mv(&cube.body, &[cube.faces.top], by).unwrap();
    assert!(!made.changes.is_empty());
}

/// The same beside the largest slide there is, straight in the surface or a hair off it: a step under the
/// resolution does not count, one over it does.
#[test]
fn a_step_beside_the_largest_slide_counts_from_the_resolution() {
    use scx_surface::{Cylinder, Plane};
    let res = doc().resolution();
    for lean in [0.0, 1e-320] {
        let f = Frame::new(Point3::ORIGIN, Vec3::new(lean, 0.0, 1.0), Vec3::Y).unwrap();
        assert_eq!(f.z().as_vec().x > 0.0, lean > 0.0);
        let plane = Surface::Plane(Plane::new(f));
        let hole = Surface::Cylinder(Cylinder::new(f, mm(2.0), Sense::Forward).unwrap());
        for most in [f64::MAX, f64::MAX.next_down()] {
            for slide in [most, -most] {
                for (step, counts) in [(1e-6, false), (9.9e-6, false), (1.1e-5, true)] {
                    for step in [step, -step] {
                        let over = Motion::Translate(Vec3::new(slide, 0.0, step));
                        let along = Motion::Translate(Vec3::new(step, 0.0, slide));
                        let what = format!("{lean} {slide} {step}");
                        assert_eq!(over.steps_off(&plane, res), Some(counts), "{what}");
                        assert_eq!(along.steps_off(&hole, res), Some(counts), "{what}");
                    }
                }
            }
        }
    }
}
