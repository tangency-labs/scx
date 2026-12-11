// Written for solidcorex. Apache-2.0.
//! Where the largest size on a blend's faces is bound (#24997).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::{FitKind, largest_size_on_its_faces};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The wall `[0, 30] x [0, 2] x [0, 10]`.
fn wall() -> Brep {
    let doc = Document::default();
    let c = [[0.0, 0.0], [30.0, 0.0], [30.0, 2.0], [0.0, 2.0]];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// A round 3 on one top edge of the 2-wide wall: its rail on the top runs off at the far top
/// edge (y = 0) at radius 2, and the fit names the top face and a point of that edge.
#[test]
fn the_fit_names_the_face_and_the_boundary_point_its_rail_reaches() {
    let b = wall();
    let e = edge_at(&b, Point3::new(15.0, 2.0, 10.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (ball, _) = crate::insert::edge_ball(&b, e, 3.0, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let (fit, site) = largest_size_on_its_faces(
        &b,
        e,
        &ball,
        FitKind::Radius,
        3.0,
        [1.0, 1.0],
        None,
        None,
        &mut budget,
        &stop,
    )
    .unwrap()
    .unwrap();
    assert!((fit - 2.0).abs() < 1e-6, "{fit}");
    let top = b.edge(edge_at(&b, Point3::new(15.0, 0.0, 10.0))).unwrap();
    assert!(top.fins().any(|f| f.face == site.face));
    assert!(b.edge(e).unwrap().fins().any(|f| f.face == site.face));
    let at = site.at.unwrap();
    assert!(at.y.abs() < 1e-9 && (at.z - 10.0).abs() < 1e-9, "{at:?}");
    assert!((0.0..=30.0).contains(&at.x), "{at:?}");
}

/// The pin's `only` (`LargestSizeOnItsFaces(pOnly)`): sized on the top alone, the round 3 on
/// the wall's top back edge is bound at 2 as on both faces; on the side alone, whose far edge
/// (z = 0) lies past twice the round, nothing bounds it.
#[test]
fn only_one_face_sizes_only_the_rail_on_it() {
    let b = wall();
    let e = edge_at(&b, Point3::new(15.0, 2.0, 10.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (ball, _) = crate::insert::edge_ball(&b, e, 3.0, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let top = b
        .edge(edge_at(&b, Point3::new(15.0, 0.0, 10.0)))
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| ball.faces.contains(f))
        .unwrap();
    let side = *ball.faces.iter().find(|f| **f != top).unwrap();
    let mut sized = |only| {
        largest_size_on_its_faces(
            &b,
            e,
            &ball,
            FitKind::Radius,
            3.0,
            [1.0, 1.0],
            None,
            Some(only),
            &mut budget,
            &stop,
        )
        .unwrap()
    };
    let (fit, site) = sized(top).unwrap();
    assert!((fit - 2.0).abs() < 1e-6, "{fit}");
    assert_eq!(site.face, top);
    assert!(sized(side).is_none());
}

/// Row PF2896: a plate 0.975 thick on y in `[0, 0.975]` less a ball of radius 0.974 whose pole
/// is turned 0.1 rad off the plate's face into the plate, its seam over the top in the plane
/// x = 0, then drilled by a hole of radius 0.05 along y through the top, which cuts the seam
/// in two: the piece from the hole to the pole lies inside the band a round 0.3 on the rim
/// takes off. The seam is no boundary of the sphere face: nothing bounds the round below
/// its own size (the piece read as a boundary bound it at 0, at the pole).
#[test]
fn a_seam_cut_by_a_hole_bounds_nothing() {
    use scx_boolean::{BooleanOp, boolean};
    let doc = Document::default();
    let made = |f: &dyn Fn(&mut scx_brep::op::Cx<'_>) -> Brep| f(&mut PlainCx::new().cx(&doc));
    let (s, c) = scx_num::fmath::sin_cos(0.1);
    let frame = |o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            scx_num::vector3d::Vec3::new(z[0], z[1], z[2]),
            scx_num::vector3d::Vec3::new(x[0], x[1], x[2]),
        )
        .unwrap()
    };
    let plate = made(&|cx| {
        let f = frame([-2.4375, 0.0, -2.4375], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::block(&f, [mm(4.875), mm(0.975), mm(4.875)], cx)
            .unwrap()
            .body
    });
    let ball = made(&|cx| {
        let f = frame([0.0; 3], [0.0, s, c], [0.0, c, -s]);
        scx_make::sphere(&f, mm(0.974), cx).unwrap().body
    });
    let drill = made(&|cx| {
        let f = frame([0.0, 0.5, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::cylinder(&f, mm(0.05), mm(1.0), cx).unwrap().body
    });
    let op = |a: &Brep, b: &Brep| made(&|cx| boolean(a, b, BooleanOp::Subtract, cx).unwrap().body);
    let b = op(&op(&plate, &ball), &drill);
    let e = b
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                p.y.abs() < 1e-9 && (scx_num::fmath::hypot(p.x, p.z) - 0.974).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (ball, _) = crate::insert::edge_ball(&b, e, 0.3, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let fit = largest_size_on_its_faces(
        &b,
        e,
        &ball,
        FitKind::Radius,
        0.3,
        [1.0, 1.0],
        None,
        None,
        &mut budget,
        &stop,
    )
    .unwrap();
    assert!(fit.as_ref().is_none_or(|(f, _)| *f >= 0.3), "{fit:?}");
}
