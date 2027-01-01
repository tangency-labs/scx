// Written for solidcorex. Apache-2.0.
//! Straight spline walls out of a STEP file whose coordinates are written with six decimals: a loft
//! end still follows them (#4048).
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_bodyq::{Draft, nurbs_twin, walls_draft};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};
use scx_surface::Surface;

/// The two ends of the prism along `n`.
fn ends(body: &Brep, n: Vec3) -> Vec<FaceId> {
    let level = |s: &Surface| match s {
        Surface::Plane(p) => p.frame().z().as_vec().cross(n).length() < 1e-5,
        _ => false,
    };
    let faces = body.faces().filter(|f| level(f.surface()));
    faces.map(scx_brep::Face::id).collect()
}

/// `text` with the coordinates of every point at six decimals.
fn six_decimals(text: &str) -> String {
    let point = |line: &str| {
        let (head, tail) = line.split_once("CARTESIAN_POINT(")?;
        let (name, tail) = tail.split_once('(')?;
        let (numbers, rest) = tail.split_once(')')?;
        let numbers = numbers.split(',');
        let numbers: Vec<String> = numbers
            .map(|x| format!("{:.6}", x.trim().parse::<f64>().unwrap()))
            .collect();
        let numbers = numbers.join(",");
        Some(format!("{head}CARTESIAN_POINT({name}({numbers}){rest}"))
    };
    let parts = text.split_inclusive(';');
    parts
        .map(|l| point(l).unwrap_or_else(|| l.to_owned()))
        .collect()
}

#[test]
fn walls_of_a_file_with_six_decimals_are_straight() {
    let doc = Document::default();
    // a rectangle of 4 x 2.8 with every side curved out
    let c = [[0.0, 0.0], [4.0, 0.0], [4.0, 2.8], [0.0, 2.8]];
    let sides = c.iter().zip(c.iter().cycle().skip(1)).map(|(a, b)| {
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let at = |t: f64| Point2::new(a[0] + t * dx + 0.2 * dy, a[1] + t * dy - 0.2 * dx);
        Segment::Cubic {
            start: Point2::new(a[0], a[1]),
            c1: at(0.3),
            c2: at(0.7),
            end: Point2::new(b[0], b[1]),
        }
    });
    let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
    for far in [0.0, 1e3, 1e5] {
        let at = Point3::new(0.123_456_789, 0.2, -0.7) + Vec3::new(-0.6, 0.48, 0.64) * far;
        let f = Frame::new(at, Vec3::new(0.3, -0.5, 0.81), Vec3::new(1.0, 0.2, 0.0)).unwrap();
        let n = f.z().as_vec();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let solid = scx_make::extrude(&region, &f, span, &mut PlainCx::new().cx(&doc)).unwrap();
        let twin = nurbs_twin(&solid.body, &ends(&solid.body, n)).unwrap().body;
        let parts = [Body::new("part", &twin)];
        let written = write_bodies(
            "p",
            &parts,
            &WriteOptions::default(),
            &mut PlainCx::new().cx(&doc),
        );
        let text = six_decimals(&written.unwrap().into_parts().0.text);
        let ex = scx_p21::parse(&text).unwrap_or_else(|e| panic!("{}", e.one_line()));
        let read = import(
            &ex.exchange,
            &ReadOptions::default(),
            &mut PlainCx::new().cx(&doc),
        );
        let read = read.unwrap();
        let body = &read.built.first().unwrap().body;
        let nets = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_)));
        assert_eq!(nets.count(), 4, "at {far:e}");
        let ends = ends(body, n);
        assert_eq!(ends.len(), 2, "at {far:e}");
        for end in ends {
            let told = walls_draft(body, end, &mut Budget::unlimited(), &Stop::new());
            assert_eq!(told, Ok(Draft::Along { angle: 0.0 }), "at {far:e}");
        }
    }
}
