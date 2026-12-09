// Written for solidcorex. Apache-2.0.
//! `nearest_in_plane` and `faces_nearest_in_section` (PF2093, the pin's `math::nearest_in_plane`
//! tests and kernel-solidcore's `Body::nearest_in_section` tests, #27176): two surfaces' nearest
//! points held to a section plane settle where the section's nearest points are, close in on
//! slow steady joints (a pipe over a plate, a narrow vee), and refuse what they cannot
//! establish (sections that never reach the plane, a shallow meeting far off, a corner then a
//! drift, inputs that are not finite).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use crate::common;

use scx_bodyq::{
    BodyqError, BodyqRefusal, SectionNearest, SurfacePair, faces_nearest_in_section,
    nearest_in_plane,
};
use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::vector3d::{Point3, Vec3};

/// Two surfaces given by closures: `nearest(k, p)` and `normal(k, p)`.
struct Pair<N, M>(N, M);

impl<N, M> SurfacePair for Pair<N, M>
where
    N: FnMut(usize, Point3) -> Option<Point3>,
    M: FnMut(usize, Point3) -> Option<Vec3>,
{
    fn nearest(&mut self, k: usize, p: Point3) -> Result<Option<Point3>, BodyqError> {
        Ok((self.0)(k, p))
    }

    fn normal(&mut self, k: usize, p: Point3) -> Result<Option<Vec3>, BodyqError> {
        Ok((self.1)(k, p))
    }
}

fn found(r: Result<SectionNearest, BodyqError>) -> ([Point3; 2], f64) {
    match r {
        Ok(SectionNearest::Found { points, gap, .. }) => (points, gap),
        other => panic!("not found: {other:?}"),
    }
}

/// The point at `z` with `p`'s x and y.
fn flat(z: f64) -> impl Fn(Point3) -> Point3 {
    move |p| Point3::new(p.x, p.y, z)
}

/// `p` dropped onto the plane through `on` with unit normal `m`.
fn onto(p: Point3, on: Point3, m: Vec3) -> Point3 {
    p - m * p.distance_along(on, m)
}

/// z = 0 and z = 8 + x / 4, held to x = 0: (0, 0, 0) and (0, 0, 8), not the free pair that
/// drifts to negative x; `along` of any length but zero is the same plane.
/// Two parallel planes cut by a square-on section plane: a found answer is sampled, owing `Owed::SectionSettled`, never certified.
#[test]
fn a_found_answer_is_sampled_owing_its_section_proof() {
    let nearest = |k: usize, p: Point3| Some(flat(if k == 0 { 0.0 } else { 3.0 })(p));
    let r = nearest_in_plane(
        Point3::new(0.0, 0.0, 1.0),
        Vec3::X,
        1e-9,
        &mut Pair(nearest, |_: usize, _: Point3| Some(Vec3::Z)),
    );
    let Ok(SectionNearest::Found { basis, .. }) = r else {
        panic!("not found: {r:?}");
    };
    assert_eq!(
        basis,
        Basis::Sampled {
            owed: Owed::SectionSettled
        }
    );
}

#[test]
fn nearest_points_held_to_a_plane_stay_in_it_where_a_face_slopes() {
    let m = Vec3::new(-0.25, 0.0, 1.0) * (1.0 / 1.0625_f64.sqrt());
    let on_one = Point3::new(0.0, 0.0, 8.0);
    let nearest = |k: usize, p: Point3| {
        Some(if k == 0 {
            flat(0.0)(p)
        } else {
            onto(p, on_one, m)
        })
    };
    let normal = |k: usize, _: Point3| Some(if k == 0 { Vec3::Z } else { m });
    let origin = Point3::new(0.0, 0.0, 4.0);
    let subnormal = Vec3::new(f64::from_bits(1), 0.0, 0.0);
    for along in [Vec3::X, Vec3::X * 1e-12, Vec3::X * 1e12, subnormal] {
        let ([a, b], gap) = found(nearest_in_plane(
            origin,
            along,
            1e-9,
            &mut Pair(nearest, normal),
        ));
        assert!(a.distance(Point3::ORIGIN) < 1e-9, "{along:?}: {a:?}");
        assert!(b.distance(on_one) < 1e-9, "{along:?}: {b:?}");
        assert!((gap - 8.0).abs() < 1e-9, "{along:?}: {gap}");
    }
    // no normal where one is needed: no answer
    assert_eq!(
        nearest_in_plane(origin, Vec3::X, 1e-9, &mut Pair(nearest, |_, _| None)),
        Ok(SectionNearest::NoAnswer)
    );
}

#[test]
fn nearest_points_held_to_a_plane_close_in_on_slow_steady_joints() {
    // an R10 pipe along x under the plane z = 10.5, from y = 1: closing in by 10 / 10.5 a
    // turn, its points settle at the top of the pipe, 0.5 under the plane
    let pipe = |k: usize, p: Point3| {
        let r = Vec3::new(0.0, p.y, p.z).length();
        match k {
            0 if r > 0.0 => Some(Point3::new(p.x, 10.0 * p.y / r, 10.0 * p.z / r)),
            0 => None,
            _ => Some(flat(10.5)(p)),
        }
    };
    let radial = |k: usize, p: Point3| {
        Some(if k == 0 {
            Vec3::new(0.0, p.y / 10.0, p.z / 10.0)
        } else {
            -Vec3::Z
        })
    };
    let ([a, b], gap) = found(nearest_in_plane(
        Point3::new(0.0, 1.0, 10.25),
        Vec3::X,
        1e-6,
        &mut Pair(pipe, radial),
    ));
    assert!((gap - 0.5).abs() < 1e-6, "{gap}");
    assert!(a.distance(Point3::new(0.0, 0.0, 10.0)) < 1e-5, "{a:?}");
    assert!(b.distance(Point3::new(0.0, 0.0, 10.5)) < 1e-5, "{b:?}");
    // a 10 degree vee (z = 0 and z = y tan 10), from 0.5 off its root: closing in by
    // cos^2 10 a turn, its points settle at the root
    let m = Vec3::new(0.0, -0.173_648_177_666_930_3, 0.984_807_753_012_208);
    let vee = |k: usize, p: Point3| {
        Some(if k == 0 {
            flat(0.0)(p)
        } else {
            onto(p, Point3::ORIGIN, m)
        })
    };
    let up = |k: usize, _: Point3| Some(if k == 0 { Vec3::Z } else { m });
    let ([a, b], gap) = found(nearest_in_plane(
        Point3::new(0.0, 0.5, 0.0),
        Vec3::X,
        1e-6,
        &mut Pair(vee, up),
    ));
    assert!(gap < 1e-5, "{gap}");
    assert!(a.distance(Point3::ORIGIN) < 1e-5 && b.distance(Point3::ORIGIN) < 1e-5);
    // z = 0 and z = 1 + y / 4, from the origin: closing in by 16 / 17 a turn, they settle
    // where they meet, (0, -4, 0)
    let m = Vec3::new(0.0, -0.25, 1.0) * (1.0 / 1.0625_f64.sqrt());
    let on_one = Point3::new(0.0, 0.0, 1.0);
    let meeting = |k: usize, p: Point3| {
        Some(if k == 0 {
            flat(0.0)(p)
        } else {
            onto(p, on_one, m)
        })
    };
    let up = |k: usize, _: Point3| Some(if k == 0 { Vec3::Z } else { m });
    let ([a, _], gap) = found(nearest_in_plane(
        Point3::ORIGIN,
        Vec3::X,
        1e-9,
        &mut Pair(meeting, up),
    ));
    assert!(gap < 1e-8, "{gap}");
    assert!(a.distance(Point3::new(0.0, -4.0, 0.0)) < 1e-8, "{a:?}");
}

#[test]
fn nearest_points_held_to_a_plane_refuse_what_they_cannot_establish() {
    // surfaces parallel to the plane x = 0 and off it (x = 1, x = 2): neither reaches it
    let parallel =
        |k: usize, p: Point3| Some(Point3::new(if k == 0 { 1.0 } else { 2.0 }, p.y, p.z));
    let across = |k: usize, _: Point3| Some(Vec3::new(if k == 0 { 1.0 } else { -1.0 }, 0.0, 0.0));
    assert_eq!(
        nearest_in_plane(Point3::ORIGIN, Vec3::X, 1e-9, &mut Pair(parallel, across)),
        Ok(SectionNearest::OffSection)
    );
    // z = 0 and z = 1 + y / 100000 meet at (0, -100000, 0); each turn shrinks the distance
    // by about 1e-10 only, less than `tol`, yet the sections close to nothing far off: no
    // distance rather than about 1
    let on_one = Point3::new(0.0, 0.0, 1.0);
    let s = Vec3::new(0.0, -1e-5, 1.0);
    let m = s * (1.0 / s.length());
    let shallow = |k: usize, p: Point3| {
        Some(if k == 0 {
            flat(0.0)(p)
        } else {
            onto(p, on_one, m)
        })
    };
    let up = |k: usize, _: Point3| Some(if k == 0 { Vec3::Z } else { m });
    assert_eq!(
        nearest_in_plane(Point3::ORIGIN, Vec3::X, 1e-9, &mut Pair(shallow, up)),
        Ok(SectionNearest::Unsettled)
    );
    // the pin's #27176 review corner: z = 0 and z = f(y), steep for y > 0 and shallow for
    // y < 0, rounded over 1e-9 at (0, 0.001); they meet near y = -1. From (0, 0.011, 100) the
    // points jump onto the corner, then drift along the shallow side by about 1e-6 a turn:
    // read from those two turns alone, the rate (about 0.1) would settle a gap of 0.001
    let f = |y: f64| 0.001 + 0.001 * y + 4.9995 * (y + (y * y + 1e-18).sqrt());
    let df = |y: f64| 0.001 + 4.9995 * (1.0 + y / (y * y + 1e-18).sqrt());
    let cornered = |k: usize, p: Point3| {
        if k == 0 {
            return Some(flat(0.0)(p));
        }
        // f is convex: below it, the distance's slope along y rises through one zero
        let (mut lo, mut hi) = (-10.0, 10.0);
        for _ in 0..200 {
            let y = 0.5 * (lo + hi);
            if (y - p.y) + (f(y) - p.z) * df(y) > 0.0 {
                hi = y;
            } else {
                lo = y;
            }
        }
        let y = 0.5 * (lo + hi);
        Some(Point3::new(p.x, y, f(y)))
    };
    let normal = |k: usize, p: Point3| {
        Some(if k == 0 {
            Vec3::Z
        } else {
            Vec3::new(0.0, -df(p.y), 1.0) * (1.0 / (1.0 + df(p.y) * df(p.y)).sqrt())
        })
    };
    let got = nearest_in_plane(
        Point3::new(0.0, 0.011, 100.0),
        Vec3::X,
        1e-6,
        &mut Pair(cornered, normal),
    );
    assert!(
        !matches!(got, Ok(SectionNearest::Found { gap, .. }) if gap > 1e-4),
        "{got:?}"
    );
    // inputs it cannot take are refused before any surface is read
    let unread = |_: usize, _: Point3| -> Option<Point3> { panic!("read") };
    let no_normal = |_: usize, _: Point3| -> Option<Vec3> { panic!("read") };
    for (origin, along, tol, why) in [
        (Point3::ORIGIN, Vec3::ZERO, 1e-9, BodyqRefusal::NoDirection),
        (
            Point3::ORIGIN,
            Vec3::new(f64::NAN, 0.0, 0.0),
            1e-9,
            BodyqRefusal::NotFinite,
        ),
        (
            Point3::ORIGIN,
            Vec3::new(f64::INFINITY, 0.0, 0.0),
            1e-9,
            BodyqRefusal::NotFinite,
        ),
        (
            Point3::new(0.0, f64::NAN, 0.0),
            Vec3::X,
            1e-9,
            BodyqRefusal::NotFinite,
        ),
        (
            Point3::ORIGIN,
            Vec3::X,
            f64::INFINITY,
            BodyqRefusal::Tolerance,
        ),
        (Point3::ORIGIN, Vec3::X, f64::NAN, BodyqRefusal::Tolerance),
        (Point3::ORIGIN, Vec3::X, 0.0, BodyqRefusal::Tolerance),
        (Point3::ORIGIN, Vec3::X, -1e-9, BodyqRefusal::Tolerance),
    ] {
        assert_eq!(
            nearest_in_plane(origin, along, tol, &mut Pair(unread, no_normal)),
            Err(BodyqError::Refused(why)),
            "{origin:?} {along:?} {tol}"
        );
    }
}

/// The box from `lo` to `hi`.
fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let ([x0, y0, z0], [x1, y1, z1]) = (lo, hi);
    common::polyhedron(
        &[
            [x0, y0, z0],
            [x1, y0, z0],
            [x1, y1, z0],
            [x0, y1, z0],
            [x0, y0, z1],
            [x1, y0, z1],
            [x1, y1, z1],
            [x0, y1, z1],
        ],
        &[
            &[0, 3, 2, 1],
            &[4, 5, 6, 7],
            &[0, 1, 5, 4],
            &[1, 2, 6, 5],
            &[2, 3, 7, 6],
            &[3, 0, 4, 7],
        ],
    )
}

/// The face of `b` flat at `x`.
fn face_at_x(b: &Brep, x: f64) -> FaceId {
    b.faces()
        .find(|f| {
            let bb = f.bounding_box().unwrap();
            (bb.x_min() - x).abs() < 1e-3 && (bb.x_max() - x).abs() < 1e-3
        })
        .unwrap()
        .id()
}

/// Two boxes' facing sides, 1 apart: parallel to the section x = -1 and off it, they do not
/// reach it; across the gap (the section y = 0) their points are 1 apart; inputs it cannot take
/// are refused.
#[test]
fn faces_of_two_boxes_meet_a_section_across_their_gap_and_not_one_parallel_to_them() {
    let a = cuboid([0.0, -5.0, -5.0], [1.0, 5.0, 5.0]);
    let b = cuboid([2.0, -5.0, -5.0], [3.0, 5.0, 5.0]);
    let faces = [(&a, face_at_x(&a, 1.0)), (&b, face_at_x(&b, 2.0))];
    let section = |origin: [f64; 3], along: [f64; 3], tol: f64| {
        faces_nearest_in_section(
            faces,
            Point3::from(origin),
            Vec3::new(along[0], along[1], along[2]),
            tol,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    assert_eq!(
        section([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], 1e-9),
        Ok(SectionNearest::OffSection)
    );
    let ([p, q], gap) = found(section([1.5, 0.0, 0.0], [0.0, 1.0, 0.0], 1e-9));
    assert!((gap - 1.0).abs() < 1e-9, "{gap}");
    assert!(
        (p.x - 1.0).abs() < 1e-9 && (q.x - 2.0).abs() < 1e-9,
        "{p:?} {q:?}"
    );
    assert!(p.y.abs() < 1e-9 && q.y.abs() < 1e-9, "{p:?} {q:?}");
    for (along, tol) in [
        ([0.0; 3], 1e-9),
        ([f64::NAN, 0.0, 0.0], 1e-9),
        ([1.0, 0.0, 0.0], f64::INFINITY),
        ([1.0, 0.0, 0.0], 0.0),
    ] {
        assert!(
            matches!(
                section([1.5, 0.0, 0.0], along, tol),
                Err(BodyqError::Refused(_))
            ),
            "{along:?} {tol}"
        );
    }
}
