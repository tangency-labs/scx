// Written for solidcorex. Apache-2.0.
//! `replace_faces` and `move_faces` on sphere and torus walls (research 78 LO3s): whole
//! spheres and tori, a hemisphere and a half torus given new surfaces or moved, each held to
//! its closed-form volume (a ball, a cap, Pappus for a torus or a tube's segment), to the
//! check and to equal record bytes on a second run; a spiric section refused by name.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use common::{class, doc, mm, with_cx};
use scx_brep::op::{Done, Scratch};
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_check::Class;
use scx_local::{Motion, move_faces, replace_faces};
use scx_make::{Turn, Wall};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Sphere, Surface, Torus};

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

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// A frame at `o` whose z is the world's.
fn at(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

/// The revolve's frame: its region's `y` (the axis) along the world's z.
fn upright() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn sphere_at(o: Point3, r: f64) -> Surface {
    Surface::Sphere(Sphere::new(at(o), mm(r), Sense::Forward).unwrap())
}

fn torus_at(o: Point3, big: f64, small: f64) -> Surface {
    Surface::Torus(Torus::new(at(o), mm(big), mm(small), Sense::Forward).unwrap())
}

fn plane_z(z: f64) -> Surface {
    Surface::Plane(Plane::new(at(Point3::new(0.0, 0.0, z))))
}

/// Replaces, then holds the result to the check, its volume and a second run's bytes.
fn replaced(b: &Brep, with: &[(FaceId, Surface)], want: f64) -> Done<scx_local::Replaced> {
    let done = with_cx(|cx| replace_faces(b, with, cx)).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = with_cx(|cx| replace_faces(b, with, cx)).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done
}

fn moved(b: &Brep, faces: &[FaceId], by: Motion, want: f64) -> Done<scx_local::Moved> {
    let done = with_cx(|cx| move_faces(b, faces, by, cx)).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = with_cx(|cx| move_faces(b, faces, by, cx)).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done
}

fn ball(r: f64) -> scx_make::Made<scx_make::SphereFaces> {
    scx_make::sphere(&at(Point3::ORIGIN), mm(r), &mut PlainCx::new().cx(&doc())).unwrap()
}

fn ring(big: f64, small: f64) -> scx_make::Made<scx_make::TorusFaces> {
    scx_make::torus(
        &at(Point3::ORIGIN),
        mm(big),
        mm(small),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

fn wall(w: &Wall) -> FaceId {
    match *w {
        Wall::Face(f) => f,
        _ => panic!("{w:?}"),
    }
}

/// The ball of radius `r` above `z = 0` about the origin: `(disc, sphere)`.
fn hemisphere(r: f64) -> (Brep, FaceId, FaceId) {
    let p = Point2::new;
    let region = Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(r, 0.0)),
            Segment::arc(p(0.0, 0.0), p(r, 0.0), p(0.0, r), Sense::Forward),
            Segment::line(p(0.0, r), p(0.0, 0.0)),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let m = scx_make::revolve(
        &region,
        &upright(),
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let w = &m.faces.walls[0];
    (m.body, wall(&w[0]), wall(&w[1]))
}

/// The upper half of the ring torus of radii `big`, `small` about the z axis: `(annulus,
/// torus)`.
fn half_ring(big: f64, small: f64) -> (Brep, FaceId, FaceId) {
    let p = Point2::new;
    let region = Region::new(
        vec![
            Segment::line(p(big - small, 0.0), p(big + small, 0.0)),
            Segment::arc(
                p(big, 0.0),
                p(big + small, 0.0),
                p(big - small, 0.0),
                Sense::Forward,
            ),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let m = scx_make::revolve(
        &region,
        &upright(),
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let w = &m.faces.walls[0];
    (m.body, wall(&w[0]), wall(&w[1]))
}

/// The cap of a ball of radius `r` above the plane `h` from its centre.
fn cap(r: f64, h: f64) -> f64 {
    PI * (r - h) * (r - h) * (2.0 * r + h) / 3.0
}

/// The part of a disc of radius `r` above the chord `h` from its centre.
fn segment(r: f64, h: f64) -> f64 {
    r * r * scx_num::fmath::acos(h / r) - h * (r * r - h * h).sqrt()
}

#[test]
fn a_ball_given_a_new_sphere() {
    let m = ball(5.0);
    let f = m.faces.face;
    let d = replaced(
        &m.body,
        &[(f, sphere_at(Point3::ORIGIN, 7.0))],
        4.0 / 3.0 * PI * 343.0,
    );
    // The poles go to the new sphere's poles; no intersection is needed for a lone face, whose
    // loop is read.
    assert!(
        d.body
            .vertices()
            .any(|v| v.point().distance(Point3::new(0.0, 0.0, 7.0)) <= 1e-12)
    );
    assert_eq!(d.report.work, 27);
    replaced(
        &m.body,
        &[(f, sphere_at(Point3::new(1.0, -2.0, 3.0), 4.0))],
        4.0 / 3.0 * PI * 64.0,
    );
}

#[test]
fn a_ring_given_a_new_torus() {
    let m = ring(10.0, 2.0);
    let f = m.faces.face;
    let d = replaced(
        &m.body,
        &[(f, torus_at(Point3::ORIGIN, 12.0, 3.0))],
        2.0 * PI * PI * 12.0 * 9.0,
    );
    assert!(
        d.body
            .vertices()
            .any(|v| v.point().distance(Point3::new(15.0, 0.0, 0.0)) <= 1e-12)
    );
    replaced(
        &m.body,
        &[(f, torus_at(Point3::new(3.0, 4.0, -5.0), 10.0, 2.0))],
        2.0 * PI * PI * 10.0 * 4.0,
    );
}

#[test]
fn a_hemisphere_cut_by_a_new_plane_is_a_cap() {
    let (b, disc, _) = hemisphere(5.0);
    for (h, rest) in [(2.0, 87), (-2.0, 87), (4.5, 93)] {
        let d = replaced(&b, &[(disc, plane_z(h))], cap(5.0, h));
        // The rim moves along the unchanged seam: one section, one hit. The rest is what they took
        // past their number, and the reading of the new loops.
        assert_eq!(d.report.work, 2 + rest, "{h}");
    }
}

#[test]
fn a_hemisphere_given_a_new_sphere() {
    let (b, disc, dome) = hemisphere(5.0);
    replaced(
        &b,
        &[(dome, sphere_at(Point3::ORIGIN, 6.0))],
        2.0 / 3.0 * PI * 216.0,
    );
    // The centre raised by 1: the cap of a radius 5 ball 1 below its centre.
    replaced(
        &b,
        &[(dome, sphere_at(Point3::new(0.0, 0.0, 1.0), 5.0))],
        cap(5.0, -1.0),
    );
    // Both at once: the cap of radius 6 about (0, 0, -1), cut at 2.
    replaced(
        &b,
        &[
            (dome, sphere_at(Point3::new(0.0, 0.0, -1.0), 6.0)),
            (disc, plane_z(2.0)),
        ],
        cap(6.0, 3.0),
    );
}

#[test]
fn a_half_ring_cut_by_a_new_plane_by_pappus() {
    let (b, flat, _) = half_ring(10.0, 2.0);
    for h in [1.0, -1.0, 1.9] {
        replaced(&b, &[(flat, plane_z(h))], 2.0 * PI * 10.0 * segment(2.0, h));
    }
}

#[test]
fn a_half_ring_given_a_new_torus() {
    let (b, flat, tube) = half_ring(10.0, 2.0);
    replaced(
        &b,
        &[(tube, torus_at(Point3::ORIGIN, 10.0, 3.0))],
        PI * PI * 10.0 * 9.0,
    );
    // Lowered by 1: the tube's part above the chord 1 above its centre.
    replaced(
        &b,
        &[(tube, torus_at(Point3::new(0.0, 0.0, -1.0), 11.0, 2.0))],
        2.0 * PI * 11.0 * segment(2.0, 1.0),
    );
    let _ = flat;
}

#[test]
fn a_tilted_plane_cuts_a_torus_in_a_closed_traced_loop() {
    // A plane neither across nor along the axis, nor a Villarceau plane: a spiric section,
    // no closed form. It is traced (research 80 `OF3n`) and comes in pieces cut at the torus's
    // seams; each of its two branches is the loop of its pieces.
    let (b, flat, _) = half_ring(10.0, 2.0);
    let tilted = Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(0.0, 0.0, 0.5),
            Vec3::new(0.0, 0.05, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    // Above the plane, by hand: at the angle `p` about z it cuts the tube's disc in the line
    // `k rho + z = 0.5`, `k = 0.05 sin p`, at the distance `d` from the disc's centre. The piece
    // above weighs its area times 10 and its moment about the centre, `2/3 (4 - d^2)^(3/2)` along
    // the line's normal. The integrand is smooth and periodic, so the even sum is as good as exact.
    let n = 256_u32;
    let want: f64 = (0..n)
        .map(|i| {
            let k = 0.05 * scx_num::fmath::sin(2.0 * PI * f64::from(i) / f64::from(n));
            let q = (1.0 + k * k).sqrt();
            let d = (0.5 - 10.0 * k) / q;
            let half = (4.0 - d * d).sqrt();
            10.0 * segment(2.0, d) + k / q * 2.0 / 3.0 * half * half * half
        })
        .sum::<f64>()
        * 2.0
        * PI
        / f64::from(n);
    let done = with_cx(|cx| replace_faces(&b, &[(flat, tilted)], cx)).unwrap();
    let got = vol(&done.body);
    assert!((got - want).abs() <= 1e-8 * want, "{got} != {want}");
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(done.body.faces().count(), 2);
}

#[test]
fn sphere_and_torus_walls_offset() {
    let m = ball(5.0);
    moved(
        &m.body,
        &[m.faces.face],
        Motion::Offset(mm(1.5)),
        4.0 / 3.0 * PI * (6.5 * 6.5 * 6.5),
    );
    let (b, _, dome) = hemisphere(5.0);
    moved(&b, &[dome], Motion::Offset(mm(-1.0)), 2.0 / 3.0 * PI * 64.0);
    let r = ring(10.0, 2.0);
    moved(
        &r.body,
        &[r.faces.face],
        Motion::Offset(mm(0.5)),
        2.0 * PI * PI * 10.0 * 6.25,
    );
    let (b, _, tube) = half_ring(10.0, 2.0);
    moved(&b, &[tube], Motion::Offset(mm(-0.5)), PI * PI * 10.0 * 2.25);
}

#[test]
fn a_dome_turned_about_its_centre_keeps_its_volume() {
    // The sphere about a tilted axis through its centre is the same set: the seam and the
    // pole are carried, the rim met again on the disc.
    let (b, _, dome) = hemisphere(5.0);
    let axis = Vec3::new(1.0, 2.0, 2.0).normalized().unwrap();
    let d = moved(
        &b,
        &[dome],
        Motion::Rotate {
            point: Point3::ORIGIN,
            axis,
            angle: 0.3,
        },
        2.0 / 3.0 * PI * 125.0,
    );
    // Two for the move, six to read that the dome passes no end.
    assert!(d.report.work <= 8, "{}", d.report.work);
}

/// The body's geometry, record by record: each vertex's point, each edge's shape and each
/// face's surface.
fn geometry(b: &Brep) -> (Vec<Point3>, Vec<EdgeShape>, Vec<Surface>) {
    (
        b.vertices().map(scx_brep::Vertex::point).collect(),
        b.edges().map(|e| e.geometry().shape.clone()).collect(),
        b.faces().map(|f| f.surface().clone()).collect(),
    )
}

fn transformed(b: &Brep, a: &Affine) -> Brep {
    let mut d = b.edit();
    d.transform(a, &doc()).unwrap();
    d.finish(&doc()).unwrap().0
}

#[test]
fn whole_balls_and_rings_moved_rigidly_are_the_moved_bodies() {
    let turn = Motion::Rotate {
        point: Point3::new(1.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 1.0, 1.0).normalized().unwrap(),
        angle: 0.7,
    };
    let turn_map = Affine::rotation(
        Point3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 1.0).normalized().unwrap().as_vec(),
        0.7,
    )
    .unwrap();
    let shift = Vec3::new(3.0, -1.0, 2.0);
    let m = ball(5.0);
    let r = ring(10.0, 2.0);
    for (body, face, want, read) in [
        (&m.body, m.faces.face, 4.0 / 3.0 * PI * 125.0, 27),
        (&r.body, r.faces.face, 2.0 * PI * PI * 40.0, 0),
    ] {
        for (by, map) in [
            (Motion::Translate(shift), Affine::translation(shift)),
            (turn, turn_map),
        ] {
            let d = moved(body, &[face], by, want);
            // Everything is carried: no intersection, and the geometry is the map's.
            // One unit looks at the pick, the rest reads the ball's loop over its seam.
            assert_eq!(d.report.work, 1 + read);
            assert_eq!(geometry(&d.body), geometry(&transformed(body, &map)));
        }
    }
}

#[test]
fn a_new_sphere_square_to_nothing_keeps_its_seam_on_the_new_frame() {
    // The new sphere's frame is turned: its seam meridian and poles are its own, not the
    // old ones', and the ball is whole.
    let m = ball(5.0);
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 1.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let s = Surface::Sphere(Sphere::new(f, Length::from_mm(5.5), Sense::Forward).unwrap());
    replaced(
        &m.body,
        &[(m.faces.face, s)],
        4.0 / 3.0 * PI * (5.5 * 5.5 * 5.5),
    );
}
