// Written for solidcorex. Apache-2.0.
//! `project_and_trim` (the pin's `SmBrep::ProjectAndTrim`, research 88 PT310) judged against
//! closed forms on a 10 mm cube `[0, 10]^3`:
//!
//! - a line across the top at `y = 4` swept along `-z` splits the top, bottom and both `x`
//!   faces; keeping the reference's side (`y < 4`) leaves area 260, deleting it leaves 340,
//!   and a split keeps every face (area 600, ten faces);
//! - a whole circle of radius 3 about the cube's middle, swept along `-z`, cuts a disk from
//!   the top and the bottom; with the reference over the middle the two disks are kept
//!   (area `18 pi`) or taken away (area `600 - 18 pi`);
//! - the refusals: a direction of no length, a line along the direction, a reference point
//!   on the curve as the direction sees it;
//! - a tie face the line through the reference point misses, judged by its point nearest
//!   that line (the pin's minimised distance), read on a fold of its surface: a cylinder's
//!   and a cone's wall (votes one each way, the cut ending inside), and a sphere's half (no
//!   vote: all its boundary lies under the curve), and a ring torus slit in its middle plane
//!   (PF2965), whose nearest point is on a meridian fold.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::{PI, TAU};

use common::{doc, mm, plain, rel, total_area, with_cx};
use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_curve::{Circle, Curve, Line};
use scx_local::{
    ProjectTrim, ProjectTrimError, ProjectTrimRefusal, ProjectTrimmed, project_and_trim,
};
use scx_make::{block, cone, cylinder, sphere, torus};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};

fn cube() -> Brep {
    block(
        &plain(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn across() -> (Curve, Extent1d) {
    let l = Line::through(Point3::new(-1.0, 4.0, 20.0), Point3::new(11.0, 4.0, 20.0)).unwrap();
    (Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap())
}

fn ring() -> (Curve, Extent1d) {
    let f = Frame::new(Point3::new(5.0, 5.0, 20.0), Vec3::Z, Vec3::X).unwrap();
    let c = Circle::new(f, mm(3.0), Sense::Forward).unwrap();
    (Curve::Circle(c), Extent1d::new(0.0, TAU).unwrap())
}

fn run(
    (curve, extent): (Curve, Extent1d),
    along: Vec3,
    reference: Point3,
    trim: ProjectTrim,
) -> Result<ProjectTrimmed, ProjectTrimError> {
    let b = cube();
    with_cx(|cx| project_and_trim(&b, &curve, extent, along, reference, trim, cx))
}

#[track_caller]
fn area_is(r: &ProjectTrimmed, want: f64) {
    let got = total_area(&r.done.body);
    assert!(rel(got, want) < 1e-9, "area {got} vs {want}");
}

const DOWN: Vec3 = Vec3::new(0.0, 0.0, -1.0);

#[test]
fn a_line_split_cuts_four_faces_and_keeps_them_all() {
    let r = run(
        across(),
        DOWN,
        Point3::new(5.0, 2.0, 15.0),
        ProjectTrim::Split,
    )
    .unwrap();
    assert_eq!(r.done.body.faces().len(), 10);
    assert!(r.removed.is_empty());
    area_is(&r, 600.0);
}

#[test]
fn a_line_keeps_the_reference_side() {
    let r = run(
        across(),
        DOWN,
        Point3::new(5.0, 2.0, 15.0),
        ProjectTrim::KeepPoint,
    )
    .unwrap();
    assert_eq!(r.done.body.faces().len(), 5);
    area_is(&r, 260.0);
    // Every face left lies at y <= 4.
    for v in r.done.body.vertices() {
        assert!(v.point().y <= 4.0 + 1e-9, "{:?}", v.point());
    }
}

#[test]
fn a_line_deletes_the_reference_side() {
    let r = run(
        across(),
        DOWN,
        Point3::new(5.0, 2.0, 15.0),
        ProjectTrim::DeletePoint,
    )
    .unwrap();
    assert_eq!(r.done.body.faces().len(), 5);
    area_is(&r, 340.0);
    for v in r.done.body.vertices() {
        assert!(v.point().y >= 4.0 - 1e-9, "{:?}", v.point());
    }
}

#[test]
fn the_side_follows_the_reference_not_the_curve_direction() {
    // The same line run the other way: the reference still picks y < 4.
    let l = Line::through(Point3::new(11.0, 4.0, 20.0), Point3::new(-1.0, 4.0, 20.0)).unwrap();
    let c = (Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap());
    let r = run(c, DOWN, Point3::new(5.0, 2.0, 15.0), ProjectTrim::KeepPoint).unwrap();
    area_is(&r, 260.0);
}

#[test]
fn a_circle_keeps_the_two_disks_under_it() {
    let r = run(
        ring(),
        DOWN,
        Point3::new(5.0, 5.0, 15.0),
        ProjectTrim::KeepPoint,
    )
    .unwrap();
    assert_eq!(r.done.body.faces().len(), 2);
    area_is(&r, 18.0 * PI);
}

#[test]
fn a_circle_deletes_the_two_disks_under_it() {
    let r = run(
        ring(),
        DOWN,
        Point3::new(5.0, 5.0, 15.0),
        ProjectTrim::DeletePoint,
    )
    .unwrap();
    assert_eq!(r.done.body.faces().len(), 6);
    area_is(&r, 600.0 - 18.0 * PI);
}

#[test]
fn the_refusals() {
    let at = Point3::new(5.0, 2.0, 15.0);
    let refused = |r: Result<ProjectTrimmed, ProjectTrimError>| match r {
        Err(ProjectTrimError::Refused(why)) => why,
        other => panic!("{other:?}"),
    };
    assert_eq!(
        refused(run(across(), Vec3::ZERO, at, ProjectTrim::KeepPoint)),
        ProjectTrimRefusal::Direction
    );
    let up = Line::through(Point3::new(5.0, 5.0, 20.0), Point3::new(5.0, 5.0, 30.0)).unwrap();
    assert_eq!(
        refused(run(
            (Curve::Line(up), Extent1d::new(0.0, 1.0).unwrap()),
            DOWN,
            at,
            ProjectTrim::KeepPoint
        )),
        ProjectTrimRefusal::AlongDirection
    );
    // Over the line as the direction sees it.
    assert_eq!(
        refused(run(
            across(),
            DOWN,
            Point3::new(5.0, 4.0, 15.0),
            ProjectTrim::KeepPoint
        )),
        ProjectTrimRefusal::ReferenceOpen
    );
}

/// A line along `x` at height 5 from `x = -20` to `x = 0`, swept along `-y` both ways.
fn half_across() -> (Curve, Extent1d) {
    let l = Line::through(Point3::new(-20.0, 0.0, 5.0), Point3::new(0.0, 0.0, 5.0)).unwrap();
    (Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap())
}

const BACK: Vec3 = Vec3::new(0.0, -1.0, 0.0);

fn trim_of(
    b: &Brep,
    (curve, extent): (Curve, Extent1d),
    reference: Point3,
    trim: ProjectTrim,
) -> Result<ProjectTrimmed, ProjectTrimError> {
    with_cx(|cx| project_and_trim(b, &curve, extent, BACK, reference, trim, cx))
}

#[test]
fn a_wall_the_line_misses_goes_by_its_nearest_fold() {
    // A cylinder of radius 5 on z from 0 to 10, its seam at +x (off the curve's end). The cut
    // ends inside the wall at x = 0, so the wall is judged by the line along y through the
    // reference, which misses it (|x| = 12 > 5): its nearest point is on the ruling at x = -5,
    // at the reference's height 8, above the curve. Kept with the top; the bottom goes.
    let b = cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let at = Point3::new(-12.0, 20.0, 8.0);
    let r = trim_of(&b, half_across(), at, ProjectTrim::KeepPoint).unwrap();
    area_is(&r, 125.0 * PI);
    let r = trim_of(&b, half_across(), at, ProjectTrim::DeletePoint).unwrap();
    area_is(&r, 25.0 * PI);
}

#[test]
fn a_cone_walls_nearest_fold_point_can_lie_across_the_curve() {
    // A frustum on z from 0 (radius 10) to 10 (radius 2). The reference (-12, 6) as y sees
    // it is above the curve at z = 5, but the wall's nearest point to its line is on the
    // ruling from (-10, 0) to (-2, 10): the foot at t = (-2, 6) . (8, 10) / 164 = 44/164
    // along it, z = 440/164 < 5, below the curve, at 5.31 (nearer than the rims' images,
    // 6.32 and 10.8).
    // Keeping the reference's side keeps the top alone.
    let b = cone(
        &plain(),
        [mm(10.0), mm(2.0)],
        mm(10.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let at = Point3::new(-12.0, 20.0, 6.0);
    let r = trim_of(&b, half_across(), at, ProjectTrim::KeepPoint).unwrap();
    assert_eq!(r.done.body.faces().len(), 1);
    area_is(&r, 4.0 * PI);
}

#[test]
fn a_spheres_half_with_no_vote_goes_by_its_silhouette() {
    // A ball of radius 5 about the origin, its poles on y and its seam through -z: cut at
    // z = 0 by a line along x swept along y. The upper half has no vote (its boundary is
    // under the curve) and the line through the reference misses it; its nearest point is
    // on the great circle square to y, 5 (12, 0, 3) / sqrt 153, above the curve when the
    // reference is. Each reference keeps its own half (area 50 pi, every vertex on its side):
    // the upper one face, the lower two (the seam splits it).
    let f = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::new(0.0, 0.0, -1.0)).unwrap();
    let b = sphere(&f, mm(5.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let l = Line::through(Point3::new(-20.0, 0.0, 0.0), Point3::new(20.0, 0.0, 0.0)).unwrap();
    let c = (Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap());
    for (z, faces) in [(3.0, 1), (-3.0, 2)] {
        let r = trim_of(
            &b,
            c.clone(),
            Point3::new(12.0, 20.0, z),
            ProjectTrim::KeepPoint,
        )
        .unwrap();
        assert_eq!(r.done.body.faces().len(), faces);
        area_is(&r, 50.0 * PI);
        for v in r.done.body.vertices() {
            assert!(v.point().z * z >= -1e-9, "{:?}", v.point());
        }
    }
}

#[test]
fn a_slit_torus_the_line_misses_goes_by_its_nearest_meridian() {
    // The ring torus of radii 5 and 2 about z, its seam at +x, slit by the line z = 0 from
    // x = -20 to x = 0 swept along -y: the cut runs along the inner and outer equators on the
    // -x half and bounds nothing, so the one face ties. The line along y through (-12, ., +-1)
    // misses it; seen along y its nearest point is on the meridian fold about x = -5, at
    // z = +-2 / sqrt 50 = +-0.283, on the reference's side, so either reference keeps the whole
    // slit torus, 4 pi^2 R r = 40 pi^2, one face (the pin's answer, umbrella-scan-1).
    let b = torus(&plain(), mm(5.0), mm(2.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let l = Line::through(Point3::new(-20.0, 0.0, 0.0), Point3::new(0.0, 0.0, 0.0)).unwrap();
    let c = (Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap());
    for z in [1.0, -1.0] {
        let r = trim_of(
            &b,
            c.clone(),
            Point3::new(-12.0, 20.0, z),
            ProjectTrim::KeepPoint,
        )
        .unwrap();
        assert_eq!(r.done.body.faces().len(), 1, "z {z}");
        area_is(&r, 40.0 * PI * PI);
    }
}
