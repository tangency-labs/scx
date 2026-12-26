// Written for solidcorex. Apache-2.0.
//! What the search for the faces behind an end's corners costs on a face of many sides (review
//! 1325G): the faces at each corner are taken first, so it grows with the sides, not with the pairs of
//! them.

use scx_brep::op::PlainCx;
use scx_brep::{Document, FaceId};
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin};
use scx_num::vector3d::Vec3;

use super::*;

const SIDES: u32 = 1000;

/// A prism of [`SIDES`] sides about a circle of radius 100, 10 high, and its top.
fn many_sided() -> (Brep, FaceId) {
    let turn = std::f64::consts::TAU / f64::from(SIDES);
    let ring = |z: f64| {
        (0..SIDES).map(move |k| {
            let a = turn * f64::from(k);
            Point3::new(100. * cos(a), 100. * sin(a), z)
        })
    };
    let at: Vec<Point3> = ring(0.).chain(ring(10.)).collect();
    let n = SIDES as usize;
    let mut rings: Vec<Vec<usize>> = (0..n)
        .map(|k| vec![k, (k + 1) % n, (k + 1) % n + n, k + n])
        .collect();
    rings.push((0..n).rev().collect());
    rings.push((n..2 * n).collect());
    let d = Document::default();
    let body = scx_make::polyhedron(&at, &rings, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let top = body
        .faces()
        .find(|f| f.outward_flat().is_some_and(|(_, m)| m.z > 0.5))
        .unwrap()
        .id();
    (body, top)
}

/// The search for the top moved `by`, on `limit` units: whether it names a post, and its cost.
fn search(
    (body, top): &(Brep, FaceId),
    by: f64,
    limit: u64,
    stop: &Stop,
) -> (Result<bool, LocalError>, u64) {
    let end = body.face(*top).unwrap();
    let (q, z) = end.outward_flat().unwrap();
    let on = scx_num::frame::Frame::new(q + z * by, z, Vec3::X).unwrap();
    let mut budget = Budget::new(limit);
    let meter = &mut Meter::new(&mut budget, stop);
    let found = passed_post(body, end, &Plane::new(on), |f| f == *top, meter);
    (found.map(|p| p.is_some()), budget.used())
}

#[test]
fn a_thousand_sided_cap_is_searched_corner_by_corner() {
    let prism = many_sided();
    for by in [-1., 1.] {
        let (found, used) = search(&prism, by, u64::MAX, &Stop::new());
        assert!(matches!(found, Ok(false)));
        assert!(used < 20 * u64::from(SIDES), "{used} units");
    }
}

#[test]
fn the_search_ends_at_a_small_allowance_and_at_a_stop() {
    let prism = many_sided();
    let (found, used) = search(&prism, -1., 100, &Stop::new());
    assert_eq!(found.unwrap_err().kind(), ErrorKind::Exhausted);
    assert!(used < 200, "{used} units");
    let stop = Stop::new();
    stop.set();
    let (found, used) = search(&prism, -1., u64::MAX, &stop);
    assert!(matches!(found, Err(LocalError::Stopped)));
    assert_eq!(used, 0);
}

/// The same through the replacement: the search is on its budget and its stop.
#[test]
fn a_replaced_thousand_sided_cap_ends_at_its_allowance_and_at_a_stop() {
    let (body, top) = many_sided();
    let end = body.face(top).unwrap();
    let up = scx_num::math::Affine::translation(Vec3::Z);
    let to = end.surface().transformed(&up).unwrap().0;
    let d = Document::default();
    let run = |limit: u64, stop: &Stop| {
        let settings = scx_brep::op::Settings::new().with_budget(limit);
        let mut scratch = scx_brep::op::Scratch::new();
        let trace = scx_brep::op::NoTrace;
        let cx = &mut scx_brep::op::Cx::new(&d, &settings, &mut scratch, stop, &trace);
        crate::replace_faces(&body, &[(top, to.clone())], cx)
            .map(|_| ())
            .unwrap_err()
    };
    assert_eq!(run(100, &Stop::new()).kind(), ErrorKind::Exhausted);
    let stop = Stop::new();
    stop.set();
    assert!(matches!(run(u64::MAX, &stop), LocalError::Stopped));
}
