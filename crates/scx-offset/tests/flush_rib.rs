// Written for solidcorex. Apache-2.0.
//! The mid-surface of a plate with a rib that starts at the plate's edge (issue #1378), step by
//! step as SolidCraft joins flat walls: each wall's sheet has its sides moved onto the line where
//! the two halfway planes meet ([`move_edge_onto_line`]), and the sheets are sewn.
//!
//! A rib flush with the edge along it moves one side of the plate's sheet. A rib that runs in from
//! the edge leaves a notch in the plate's sheet, and both long sides of it are moved onto one line:
//! the outline runs out along the line and back, which no region is. [`outline_region`] reads it as
//! the plate with a line drawn on it. The plate is 100 x 60 x 2, the rib 2 thick and 20 high.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_bodyq::{Line3, Moved, move_edge_onto_line};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_make::sheet_with_lines;
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::outline_region;
use scx_stitch::{Want, stitch};

/// `corners` with each of `sides` moved onto the line through `at` along `way`.
fn moved(
    corners: &[[f64; 3]],
    sides: &[usize],
    (at, way): ([f64; 3], Vec3),
    to: &Affine,
) -> Vec<Point3> {
    let place = |[x, y, z]: [f64; 3]| to.apply(Point3::new(x, y, z));
    let line = Line3 {
        point: place(at),
        direction: to.apply_vec(way),
    };
    let mut c: Vec<Point3> = corners.iter().map(|&q| place(q)).collect();
    for &side in sides {
        let n = c.len();
        match move_edge_onto_line(&c, side, &line, Length::from_mm(1e-5)).unwrap() {
            Moved::Polygon(m) => c = m,
            other => panic!("side {side}: {other:?}"),
        }
        assert_eq!(c.len(), n);
    }
    c
}

/// The sheet of `corners`, in the plane of the first and the ways to the second and the last.
fn sheet(corners: &[Point3]) -> Brep {
    let doc = Document::default();
    let (o, x) = (corners[0], corners[1] - corners[0]);
    let frame = Frame::new(o, x.cross(corners[corners.len() - 1] - o), x).unwrap();
    let flat: Vec<Point2> = corners
        .iter()
        .map(|&q| frame.to_local(q))
        .map(|q| Point2::new(q.x, q.y))
        .collect();
    let (region, lines) = outline_region(&flat, &[], doc.resolution()).unwrap();
    let cx = &mut PlainCx::new();
    sheet_with_lines(&region, &lines, &frame, &mut cx.cx(&doc))
        .unwrap()
        .body
}

/// The two sheets sewn: a face each, one clean shell, the area `want`.
fn sewn(what: &str, plate: &[Point3], rib: &[Point3], want: f64) {
    let doc = Document::default();
    let (plate, rib) = (sheet(plate), sheet(rib));
    for parts in [[&plate, &rib], [&rib, &plate]] {
        let cx = &mut PlainCx::new();
        let body = stitch(&parts, Want::Sheets, &mut cx.cx(&doc))
            .unwrap()
            .done
            .body;
        assert_eq!((body.faces().len(), body.shells().len()), (2, 1), "{what}");
        let found = check(&body, &mut cx.cx(&doc), Scope::Full).unwrap().list;
        assert!(found.is_empty(), "{what}: {found:?}");
        let (accuracy, stop) = (RelAccuracy::new(1e-10).unwrap(), Stop::new());
        let got = area(
            &body,
            accuracy,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &stop,
        );
        let got = got.unwrap().value;
        assert!((got - want).abs() < 1e-5, "{what}: {got}");
    }
}

#[test]
fn a_rib_that_starts_at_the_plates_edge_is_joined() {
    let far = Affine::translation(Vec3::new(5000., -3000., 7000.));
    let turn = Affine::rotation(Point3::new(1., 2., 3.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    for to in [Affine::IDENTITY, far * turn] {
        // along the whole side x = 100, flush: the plate ends at the rib
        let plate = [[0., 0., 1.], [98., 0., 1.], [98., 60., 1.], [0., 60., 1.]];
        let rib = [
            [99., 0., 2.],
            [99., 60., 2.],
            [99., 60., 22.],
            [99., 0., 22.],
        ];
        let line = ([99., 0., 1.], Vec3::Y);
        let (plate, rib) = (moved(&plate, &[1], line, &to), moved(&rib, &[0], line, &to));
        sewn("whole side", &plate, &rib, 99. * 60. + 60. * 21.);

        // along part of that side, flush
        let plate = [
            [0., 0., 1.],
            [100., 0., 1.],
            [100., 20., 1.],
            [98., 20., 1.],
            [98., 40., 1.],
            [100., 40., 1.],
            [100., 60., 1.],
            [0., 60., 1.],
        ];
        let rib = [
            [99., 20., 2.],
            [99., 40., 2.],
            [99., 40., 22.],
            [99., 20., 22.],
        ];
        let (plate, rib) = (moved(&plate, &[3], line, &to), moved(&rib, &[0], line, &to));
        sewn("part of a side", &plate, &rib, 6000. - 20. + 20. * 21.);

        // from the side x = 0 inwards, about y = 30
        let plate = [
            [0., 0., 1.],
            [100., 0., 1.],
            [100., 60., 1.],
            [0., 60., 1.],
            [0., 31., 1.],
            [50., 31., 1.],
            [50., 29., 1.],
            [0., 29., 1.],
        ];
        let rib = [
            [0., 30., 2.],
            [50., 30., 2.],
            [50., 30., 22.],
            [0., 30., 22.],
        ];
        let line = ([0., 30., 1.], Vec3::X);
        for sides in [[4, 6], [6, 4]] {
            let (plate, rib) = (
                moved(&plate, &sides, line, &to),
                moved(&rib, &[0], line, &to),
            );
            sewn("from the side inwards", &plate, &rib, 6000. + 50. * 21.);
        }
    }
}
