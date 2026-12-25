// Written for solidcorex. Apache-2.0.
//! [`match_side`]: the pin's `match_side_prefers_aligned_side_and_refuses_ambiguous_or_perpendicular`
//! (solidcore #35139, issue #34799), each case on the plane and on the plane's own net, whose
//! parameters run a different way along each side.
#![allow(clippy::unwrap_used)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use scx_num::extent2d::Extent2d;
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Boundary, Net, NurbsSurface};
use scx_surface::{Cylinder, MatchSideError, Plane, Surface, match_side};

fn frame() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The plate [0, x] x [0, y] in z = 0: as a plane, as a bilinear net whose parameters are far
/// smaller than its size, and as one of degree 2 with uneven poles along `u`.
fn plates(x: f64, y: f64) -> [(Surface, Extent2d); 3] {
    let kv = |p: usize, top: f64| {
        KnotVector::new(p, [vec![0.0; p + 1], vec![top; p + 1]].concat()).unwrap()
    };
    let net = |us: &[f64], top: [f64; 2]| {
        let points = us
            .iter()
            .flat_map(|&u| [[u, 0.0, 0.0], [u, y, 0.0]])
            .collect();
        let s = NurbsSurface::new(
            kv(us.len() - 1, top[0]),
            kv(1, top[1]),
            Net::new(us.len(), 2, points).unwrap(),
            None,
        )
        .unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, top[0], top[1]).unwrap();
        (Surface::Nurbs(Arc::new(s)), over)
    };
    [
        (
            Surface::Plane(Plane::new(frame())),
            Extent2d::from_bounds(0.0, 0.0, x, y).unwrap(),
        ),
        net(&[0.0, x], [1e-6, 2e6]),
        net(&[0.0, 0.7 * x, x], [1.0, 1.0]),
    ]
}

#[track_caller]
fn sides(what: &str, size: [f64; 2], chain: &[[f64; 3]], want: Result<Boundary, MatchSideError>) {
    let chain: Vec<Point3> = chain
        .iter()
        .map(|&[x, y, z]| Point3::new(x, y, z))
        .collect();
    let back: Vec<Point3> = chain.iter().rev().copied().collect();
    for (k, (surface, over)) in plates(size[0], size[1]).iter().enumerate() {
        assert_eq!(match_side(surface, *over, &chain), want, "{what}, form {k}");
        assert_eq!(
            match_side(surface, *over, &back),
            want,
            "{what}, form {k}, back"
        );
    }
}

/// A line along y over a 20 x 20 plate moves the nearer side along y, never the sides it
/// crosses; midway it names none, nor does a diagonal through the middle, nor a line square to
/// the plate.
#[test]
fn a_line_across_a_plate_moves_the_nearer_side_along_it() {
    let line = |x: f64| [[x, -5.0, 3.0], [x, 25.0, 3.0]];
    let plate = [20.0; 2];
    for (x, want) in [
        (14.0, Ok(Boundary::UMax)),
        (12.0, Ok(Boundary::UMax)),
        (10.0, Err(MatchSideError::Ambiguous)),
        (8.0, Ok(Boundary::UMin)),
        (6.0, Ok(Boundary::UMin)),
    ] {
        sides(&format!("x = {x}"), plate, &line(x), want);
    }
    let diagonal = [[-5.0, -5.0, 3.0], [25.0, 25.0, 3.0]];
    sides("diagonal", plate, &diagonal, Err(MatchSideError::Ambiguous));
    let upright = [[12.0, 10.0, 0.0], [12.0, 10.0, 10.0]];
    sides("upright", plate, &upright, Err(MatchSideError::NoneAlong));
    let point = [[1.0, 2.0, 3.0]; 2];
    sides("a point", plate, &point, Err(MatchSideError::NoLength));
    let lost = [[1.0, 2.0, 3.0], [f64::NAN, 0.0, 0.0]];
    sides("no number", plate, &lost, Err(MatchSideError::NoLength));
    // Long and narrow: the side's own length does not blur which of the two is nearer.
    let edge = [[20.0, 0.0, 0.0], [20.0, 3000.0, 0.0]];
    sides("on a long side", [20.0, 3000.0], &edge, Ok(Boundary::UMax));
}

/// Curved chains along the side y = 0 move that side: a half circle standing on it, lying in the
/// plate, either of them 5 up, and a wave along it.
#[test]
fn a_curved_chain_moves_the_side_it_runs_along() {
    let bow = |lift: f64, flat: bool| -> Vec<[f64; 3]> {
        (0..=32)
            .map(|i| {
                let a = PI * f64::from(i) / 32.0;
                let (x, h) = (10.0 - 10.0 * cos(a), 10.0 * sin(a));
                if flat {
                    [x, h, lift]
                } else {
                    [x, 0.0, h + lift]
                }
            })
            .collect()
    };
    for lift in [0.0, 5.0] {
        for flat in [false, true] {
            let what = format!("bow {lift} {flat}");
            sides(&what, [20.0; 2], &bow(lift, flat), Ok(Boundary::VMin));
        }
    }
    let wave: Vec<[f64; 3]> = (0..=32)
        .map(|i| {
            let t = f64::from(i) / 32.0;
            [20.0 * t, 6.0 * sin(2.0 * PI * t), 0.0]
        })
        .collect();
    sides("wave", [20.0; 2], &wave, Ok(Boundary::VMin));
}

/// A chain far longer than the side: beside a 100 x 2 strip the nearer long side moves, and the
/// middle names none; round a whole circle over a quarter cylinder its near rim moves.
#[test]
fn a_chain_longer_than_the_side_moves_the_nearer_one() {
    for (y, want) in [
        (-1.0, Ok(Boundary::VMin)),
        (3.0, Ok(Boundary::VMax)),
        (1.0, Err(MatchSideError::Ambiguous)),
    ] {
        let chain = [[-100.0, y, 3.0], [200.0, y, 3.0]];
        sides(&format!("strip, y = {y}"), [100.0, 2.0], &chain, want);
    }
    let wall = Cylinder::new(frame(), Length::from_mm(10.0), Sense::Forward).unwrap();
    let over = Extent2d::from_bounds(0.0, 0.0, FRAC_PI_2, 20.0).unwrap();
    for (z, want) in [(25.0, Boundary::VMax), (-5.0, Boundary::VMin)] {
        let rim: Vec<Point3> = (0..=64)
            .map(|i| {
                let a = 2.0 * PI * f64::from(i % 64) / 64.0;
                Point3::new(12.0 * cos(a), 12.0 * sin(a), z)
            })
            .collect();
        assert_eq!(match_side(&Surface::Cylinder(wall), over, &rim), Ok(want));
    }
}

/// The pin's `a_foot_is_where_the_point_lies_off_the_surface_along_its_normal` (#34649): 3 out
/// from the wall of a cylinder of radius 2, or half in, along the normal, has its foot where it
/// left; half a millimetre along the wall as well has not. The same on the end of a plate's net,
/// where the point nearest one past the end is no foot.
#[test]
fn a_foot_is_where_a_point_stands_off_along_the_normal() {
    let wall = Cylinder::new(frame(), Length::from_mm(2.0), Sense::Forward).unwrap();
    let wall = Surface::Cylinder(wall);
    // The wall's `u` is no angle (it runs the quarter arcs' own parameter): the way out is read
    // from where the point is about the axis.
    let (uv, z) = (Point2::new(1.4, 1.3), 1.3);
    let q = wall.point(uv);
    let (c, s) = (q.x / 2.0, q.y / 2.0);
    assert!((c * c + s * s - 1.0).abs() < 1e-12 && c > 0.1 && s > 0.1 && (q.z - z).abs() < 1e-12);
    let (out, round) = (Vec3::new(c, s, 0.0), Vec3::new(-s, c, 0.0));
    let at = |r: f64| Point3::new(0.0, 0.0, z) + out * r;
    assert_eq!(wall.is_foot(uv, at(5.0), 1e-9), Some(true));
    assert_eq!(wall.is_foot(uv, at(1.5), 1e-9), Some(true));
    assert_eq!(wall.is_foot(uv, at(5.0) + round * 0.5, 1e-9), Some(false));
    assert_eq!(wall.is_foot(uv, at(5.0) + round * 0.5, 0.6), Some(true));
    let [_, (net, over), _] = plates(20.0, 10.0);
    let end = Point2::new(over.max().x, 0.5 * (over.min().y + over.max().y));
    let foot = |x: f64| net.is_foot(end, Point3::new(x, 5.0, 1.0), 1e-9);
    assert_eq!((foot(20.0), foot(20.5)), (Some(true), Some(false)));
}
