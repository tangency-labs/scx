// Written for solidcorex. Apache-2.0.
//! Row KC-6: [`scx_bodyq::iso_pieces`], [`scx_bodyq::iso_through`], [`scx_bodyq::iso_grid`]
//! and [`scx_bodyq::face_sketch_plane`] on bodies whose answers are known in closed form
//! (SolidCraft's `iso_line_across_a_round_hole_stops_at_both_sides` and the sketch-plane tests
//! `a_curved_revolution_face_is_not_a_sketch_plane` and
//! `a_disc_written_as_a_flat_revolution_takes_its_sense_from_forward`, carried over).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::sync::Arc;

use scx_bodyq::{
    BodyqError, BodyqRefusal, IsoPiece, MAX_ISO_COUNT, Running, face_sketch_plane, iso_grid,
    iso_pieces, iso_through,
};
use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Procedural, Revolution, Surface};
use scx_testkit::bodies::made::{Hole, block, cone, cylinder, plate, sphere, torus};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn budget() -> Budget {
    Budget::unlimited()
}

/// Every piece's curve runs on the face's surface: its ends are the surface's points at the
/// span's ends, and points between lie on the surface.
fn assert_on_surface(body: &Brep, face: FaceId, running: Running, fixed: f64, piece: &IsoPiece) {
    let s = body.face(face).unwrap().surface();
    let at = |t: f64| match running {
        Running::U => Point2::new(t, fixed),
        Running::V => Point2::new(fixed, t),
    };
    let (i, sp) = (piece.interval, piece.span);
    for k in 0..=8 {
        let f = f64::from(k) / 8.0;
        let on_curve = piece.curve.point(i.min() + f * (i.max() - i.min()));
        let foot = s
            .invert(on_curve, None, None, &mut budget(), &Stop::new())
            .unwrap()
            .into_foot();
        assert!(foot.distance < 1e-9, "off the surface by {}", foot.distance);
    }
    for (t, end) in [(i.min(), sp.min()), (i.max(), sp.max())] {
        let d = piece.curve.point(t).distance(s.point(at(end)));
        assert!(d < 1e-9, "an end {d} from the surface's point");
    }
}

#[test]
fn an_iso_line_across_a_round_hole_stops_at_both_sides() {
    let made = plate(
        &Frame::WORLD,
        [40.0, 30.0],
        mm(5.0),
        &[Hole {
            centre: [20.0, 15.0],
            radius: 5.0,
        }],
        &Document::default(),
    )
    .unwrap();
    let body = &made.body;
    let top = made.faces.end;
    let centre = Point3::new(20.0, 15.0, 5.0);
    // The line through a point 8 from the hole's centre along the surface's u, both ways.
    for running in [Running::U, Running::V] {
        let s = body.face(top).unwrap().surface();
        let uv = s
            .invert(centre, None, None, &mut budget(), &Stop::new())
            .unwrap()
            .into_foot()
            .at;
        let step = match running {
            Running::U => s.point(Point2::new(uv.x + 1.0, uv.y)) - s.point(uv),
            Running::V => s.point(Point2::new(uv.x, uv.y + 1.0)) - s.point(uv),
        };
        let dir = step.normalized().unwrap().as_vec();
        let pieces = iso_through(
            body,
            top,
            centre + dir * 8.0,
            running,
            &mut budget(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(pieces.len(), 2, "{running:?}");
        // The first piece ends at the hole, the second starts there.
        for (piece, end) in pieces.iter().zip([1, 0]) {
            assert!(matches!(piece.curve, Curve::Line(_)));
            let t = if end == 1 {
                piece.interval.max()
            } else {
                piece.interval.min()
            };
            assert!((piece.curve.point(t).distance(centre) - 5.0).abs() < 1e-7);
        }
    }
}

#[test]
fn a_point_on_the_boundary_gives_the_boundary_line_and_a_point_off_the_face_is_refused() {
    let made = block(
        &Frame::WORLD,
        [mm(10.0), mm(6.0), mm(4.0)],
        &Document::default(),
    )
    .unwrap();
    let body = &made.body;
    let top = made.faces.top;
    // On the top's edge y = 0: the line along it is the face's (SolidCraft's `lies_on`).
    for running in [Running::U, Running::V] {
        let pieces = iso_through(
            body,
            top,
            Point3::new(4.0, 0.0, 4.0),
            running,
            &mut budget(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(pieces.len(), 1);
        let p = &pieces[0];
        let (a, b) = (
            p.curve.point(p.interval.min()),
            p.curve.point(p.interval.max()),
        );
        let len = a.distance(b);
        assert!(
            (len - 10.0).abs() < 1e-9 || (len - 6.0).abs() < 1e-9,
            "{len}"
        );
    }
    let off = iso_through(
        body,
        top,
        Point3::new(4.0, 3.0, 6.0),
        Running::U,
        &mut budget(),
        &Stop::new(),
    );
    assert_eq!(
        off,
        Err(BodyqError::Refused(BodyqRefusal::OffFace { face: top }))
    );
    // A line of the top's plane past the face is outside it.
    let outside = iso_pieces(body, top, Running::U, 1e3, &mut budget(), &Stop::new()).unwrap();
    assert!(outside.is_empty());
}

#[test]
fn iso_curves_of_a_cylinder_cone_sphere_and_torus_are_their_lines_and_circles() {
    let doc = Document::default();
    let cyl = cylinder(&Frame::WORLD, mm(3.0), mm(5.0), &doc).unwrap();
    let con = cone(&Frame::WORLD, [mm(4.0), mm(1.0)], mm(6.0), &doc).unwrap();
    let sph = sphere(&Frame::WORLD, mm(2.5), &doc).unwrap();
    let tor = torus(&Frame::WORLD, mm(5.0), mm(1.5), &doc).unwrap();
    let cases = [
        (&cyl.body, cyl.faces.wall),
        (&con.body, con.faces.wall),
        (&sph.body, sph.faces.face),
        (&tor.body, tor.faces.face),
    ];
    for (body, face) in cases {
        let lines = iso_grid(body, face, 3, &mut budget(), &Stop::new()).unwrap();
        assert!(lines.len() >= 6, "{} lines", lines.len());
        for l in &lines {
            assert!(
                matches!(l.piece.curve, Curve::Line(_) | Curve::Circle(_)),
                "{:?}",
                l.piece.curve
            );
            assert_on_surface(body, face, l.running, l.fixed, &l.piece);
        }
    }
}

#[test]
fn an_iso_grid_spaces_count_lines_each_way_inside_the_extent() {
    let made = block(
        &Frame::WORLD,
        [mm(10.0), mm(6.0), mm(4.0)],
        &Document::default(),
    )
    .unwrap();
    let body = &made.body;
    let top = made.faces.top;
    let lines = iso_grid(body, top, 3, &mut budget(), &Stop::new()).unwrap();
    assert_eq!(lines.len(), 6);
    let us = lines.iter().filter(|l| l.running == Running::U).count();
    assert_eq!(us, 3);
    for l in &lines {
        assert_on_surface(body, top, l.running, l.fixed, &l.piece);
    }
    for count in [0, MAX_ISO_COUNT + 1] {
        assert_eq!(
            iso_grid(body, top, count, &mut budget(), &Stop::new()),
            Err(BodyqError::Refused(BodyqRefusal::IsoCount { given: count }))
        );
    }
}

/// One face on a revolution of the line `a` to `b` about the z axis through `(0, 0, 3)`, half a
/// turn of it.
fn revolution_sheet(a: Point3, b: Point3) -> (Brep, FaceId) {
    let g = Curve::Line(Line::through(a, b).unwrap());
    let r = Revolution::new(
        &g,
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::new(0.0, 0.0, 3.0),
        Vec3::Z,
    )
    .unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(r).unwrap()));
    let over = Extent2d::from_bounds(0.0, 0.0, 0.5, 1.0).unwrap();
    let net = s.to_nurbs(&over).unwrap();
    iso_sheet(
        &s,
        &net,
        box_loops(&over).unwrap(),
        true,
        &mut Budget::unlimited(),
        Document::default(),
    )
    .unwrap()
}

#[test]
fn a_flat_revolution_is_a_sketch_plane_and_a_curved_one_is_not() {
    let (flat, face) = revolution_sheet(Point3::new(1.0, 0.0, 3.0), Point3::new(3.0, 0.0, 3.0));
    let plane = face_sketch_plane(&flat, face, &mut budget(), &Stop::new())
        .unwrap()
        .expect("a disc revolved about its axis is flat");
    assert!((plane.point.z - 3.0).abs() < 1e-9, "{:?}", plane.point);
    assert!(plane.outward.cross(Vec3::Z).length() < 1e-9);
    assert!((plane.outward.length() - 1.0).abs() < 1e-12);
    // Its iso lines are its net's rows, on the surface.
    for l in iso_grid(&flat, face, 2, &mut budget(), &Stop::new()).unwrap() {
        assert!(matches!(l.piece.curve, Curve::Nurbs(_)));
        assert_on_surface(&flat, face, l.running, l.fixed, &l.piece);
    }
    let (curved, face) = revolution_sheet(Point3::new(2.0, 0.0, 3.0), Point3::new(2.0, 0.0, 4.0));
    assert_eq!(
        face_sketch_plane(&curved, face, &mut budget(), &Stop::new()).unwrap(),
        None
    );
}

#[test]
fn a_plane_face_is_its_sketch_plane_and_a_cylinder_wall_is_not() {
    let doc = Document::default();
    let made = block(&Frame::WORLD, [mm(10.0), mm(6.0), mm(4.0)], &doc).unwrap();
    let plane = face_sketch_plane(&made.body, made.faces.top, &mut budget(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!((plane.point.z - 4.0).abs() < 1e-12);
    assert!(plane.outward.dot(Vec3::Z) > 1.0 - 1e-12);
    let cyl = cylinder(&Frame::WORLD, mm(3.0), mm(5.0), &doc).unwrap();
    assert_eq!(
        face_sketch_plane(&cyl.body, cyl.faces.wall, &mut budget(), &Stop::new()).unwrap(),
        None
    );
}
