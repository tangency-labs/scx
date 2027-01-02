// Written for solidcorex. Apache-2.0.
//! PF8764: two walls are read as copies of one plane only where that is proved of the whole of
//! each: with the rounding of their stored numbers far from the origin, and on a net's own
//! parameters, past which its control points say nothing.

use std::sync::Arc;

use scx_brep::{
    Draft, EdgeGeom, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, RegionId, ShellRecord,
    UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::unit;
use crate::error::BooleanError;
use crate::geom::Operands;
use crate::points::{flat, flat_by, in_plane};

const REACH: f64 = 1e-5;

/// A face on `surface` over the box from `lo` to `hi` in uv.
pub(crate) fn sheet(surface: Surface, lo: [f64; 2], hi: [f64; 2]) -> (Draft, FaceId) {
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let ring = [lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]].map(|[u, v]| Point2::new(u, v));
    let at = ring.map(|p| surface.point(p));
    let v = at.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let interval = Extent1d::new(0.0, 1.0).unwrap();
    let uses = (0..4)
        .map(|i| {
            let j = (i + 1) % 4;
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(at[i], at[j] - at[i]).unwrap()),
                interval,
            };
            let e = d.add_edge(EdgeGeom::new(shape, [v[i], v[j]])).unwrap();
            let curve = Curve2::Line(Line2::new(ring[i], ring[j] - ring[i]).unwrap());
            EdgeUse::new(e, Sense::Forward, UseGeom::Pcurve { curve, interval })
        })
        .collect();
    let record = FaceRecord::new(surface, [outside, outside], vec![LoopRecord::new(uses)]);
    let f = d.add_face(record).unwrap();
    (d, f)
}

/// An upright rectangle from `(0, 8e-6)` to `(8, -8 + 3e-5)`, against the upright plane
/// `x + y = 0`: its ends stand `5.7e-6` and `2.1e-5` off it. With the plane's origin at
/// `(2^40, -2^40)` the differences of the coordinates round both to nothing.
#[test]
fn a_wall_off_a_plane_kept_far_away_is_no_copy_of_it() {
    let far = f64::from(1_u32 << 20) * f64::from(1_u32 << 20);
    let wall = |ends: [[f64; 2]; 2]| {
        let [p, q] = ends.map(|[x, y]| Point3::new(x, y, 0.0));
        let along = q - p;
        let frame = Frame::new(p, along.cross(Vec3::Z), along).unwrap();
        let v = [0.0, frame.y().z * 3.0];
        let (low, high) = (v[0].min(v[1]), v[0].max(v[1]));
        let surface = Surface::Plane(Plane::new(frame));
        sheet(surface, [0.0, low], [along.length(), high])
    };
    let off = wall([[0.0, 8e-6], [8.0, -8.0 + 3e-5]]);
    let near = wall([[0.0, 8e-6], [8.0, -8.0 + 8e-6]]);
    let on = |at: f64| {
        let o = Point3::new(at, -at, 0.0);
        Plane::new(Frame::new(o, Vec3::new(1.0, 1.0, 0.0), Vec3::Z).unwrap())
    };
    let one = |(d, f): &(Draft, FaceId), at: f64| in_plane(d.face(*f).unwrap(), &on(at), REACH);
    assert!(one(&near, 0.0), "a copy 5.7e-6 off");
    assert!(one(&near, 1000.0), "a copy 5.7e-6 off, a metre away");
    assert!(!one(&off, 0.0), "2.1e-5 off");
    assert!(!one(&off, far), "2.1e-5 off a plane kept far away");
}

/// A net level in `x` whose heights run from 1, bowed `0.04 ((z - 1) (4 - z) / 2.25)^2` along `y`
/// and stored over `z` to `1 + 2^-24` alone: its control points stand within `3e-16` of `y = 0`.
/// A face that runs on to `z = 4` is `0.04` off it halfway.
#[test]
fn a_net_that_runs_on_past_its_knots_is_no_plane() {
    let tall = 1.0 / f64::from(1_u32 << 24);
    // with w = z - 1: k (9 w^2 - 6 w^3 + w^4)
    let k = 0.04 / (2.25 * 2.25);
    let [a, b, c] = [
        9.0 * tall * tall,
        -6.0 * tall * tall * tall,
        tall * tall * tall * tall,
    ]
    .map(|x| x * k);
    let y = [0.0, 0.0, a / 6.0, a / 2.0 + b / 4.0, a + b + c];
    let net = [0.0, 10.0]
        .iter()
        .flat_map(|&x| {
            let z = |i: u8| 1.0 + tall * f64::from(i) / 4.0;
            (0..5_u8).map(move |i| [x, y[usize::from(i)], z(i)])
        })
        .collect();
    let level = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let up = KnotVector::new(4, [[1.0; 5], [1.0 + tall; 5]].concat()).unwrap();
    let net = NurbsSurface::new(level, up, Net::new(2, 5, net).unwrap(), None).unwrap();
    let surface = Surface::Nurbs(Arc::new(net));
    let on = Plane::new(Frame::new(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0), Vec3::X).unwrap());
    let body = unit(scx_brep::Document::default());
    let ops = Operands { a: &body, b: &body };
    let read = |top: f64| {
        let (d, f) = sheet(surface.clone(), [0.0, 1.0], [1.0, top]);
        let f = d.face(f).unwrap();
        (flat(ops, f).is_some(), in_plane(f, &on, REACH))
    };
    assert_eq!(read(1.0 + tall), (true, true), "on its own knots");
    assert_eq!(read(4.0), (false, false), "run on to z = 4");
}

/// An upright rectangle at `x = 1.0001`, `y` and `z` from 0 to 1, every weight `w`. A rational net
/// is the quotient of its stored products: at `w = 2^-1064` they keep ten bits, and the rectangle
/// stands at `x = 1`, `1e-4` off the plane all its points are on. A power of two in the normal
/// range keeps them exactly.
#[test]
fn a_net_whose_products_leave_its_points_is_no_copy_of_their_plane() {
    let x = 1.0001;
    let read = |w: f64| {
        let points = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]];
        let net = Net::new(2, 2, points.map(|[y, z]| [x, y, z]).to_vec()).unwrap();
        let level = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let weights = Net::new(2, 2, vec![w; 4]).unwrap();
        let net = NurbsSurface::new(level(), level(), net, Some(weights)).unwrap();
        let surface = Surface::Nurbs(Arc::new(net));
        let at = surface.point(Point2::new(0.5, 0.5)).x;
        let on = Plane::new(Frame::new(Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Z).unwrap());
        let body = unit(scx_brep::Document::default());
        let ops = Operands { a: &body, b: &body };
        let (d, f) = sheet(surface, [0.0; 2], [1.0; 2]);
        let f = d.face(f).unwrap();
        (
            (at - x).abs() < REACH,
            flat(ops, f).is_some(),
            in_plane(f, &on, REACH),
        )
    };
    assert_eq!(read(0.125), (true, true, true), "weights 1/8");
    assert_eq!(
        read(f64::from_bits(1 << 10)),
        (false, false, false),
        "weights 2^-1064"
    );
}

/// Whether a flat net's face lies in its plane is read from each use's pcurve: a line from its two ends, a
/// spline from all its points, here 4 and 4000 on one side of the square. Every use is told before it is
/// read and a long spline some hundreds at a time, so a stop set inside that read ends it there.
#[test]
fn a_long_trim_of_a_flat_net_is_paid_and_stopped_as_it_is_read() {
    let points = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]];
    let net = Net::new(2, 2, points.map(|[x, y]| [x, y, 0.0]).to_vec()).unwrap();
    let level = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let surface = Surface::Nurbs(Arc::new(
        NurbsSurface::new(level(), level(), net, None).unwrap(),
    ));
    let body = unit(scx_brep::Document::default());
    let ops = Operands { a: &body, b: &body };
    let (mut d, f) = sheet(surface, [0.0; 2], [1.0; 2]);
    let mut told = Vec::new();
    for count in [4_u32, 4000] {
        let at = |i: u32| f64::from(i) / f64::from(count - 1);
        let knots = [0.0].into_iter().chain((0..count).map(at)).chain([1.0]);
        let along = NurbsCurve::<2>::new(
            KnotVector::new(1, knots.collect()).unwrap(),
            (0..count).map(|i| [at(i), 0.0]).collect(),
            None,
        );
        d.face_mut(f).unwrap().loops[0].uses[0].geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(along.unwrap())),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let face = d.face(f).unwrap();
        // what it says, what it told, and in how many calls, with a stop set before the call `at`
        let read = |at: usize| {
            let (stop, mut spent, mut calls) = (Stop::new(), 0, 0);
            let plane = flat_by(ops, face, &mut |n| {
                calls += 1;
                if calls == at {
                    stop.set();
                }
                stop.check()?;
                spent += n;
                Ok::<_, BooleanError>(())
            });
            (plane.map(|p| p.is_some()), spent, calls)
        };
        let (plane, spent, calls) = read(usize::MAX);
        assert!(matches!(plane, Ok(true)), "{count}");
        // each of the four uses at four sides, and the spline's points at each
        assert_eq!(spent, 16 + 4 * u64::from(count), "{count}");
        for at in 1..=calls {
            let (plane, before, polled) = read(at);
            assert!(
                matches!(plane, Err(BooleanError::Cancelled)),
                "{count} {at}"
            );
            assert!(before < spent && polled == at, "{count} {at}");
        }
        told.push(calls);
    }
    // 4000 points in sixteen parts, at each of the four sides
    assert_eq!(told, [20, 16 + 4 * 16]);
}
