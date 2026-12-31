// Written for solidcorex. Apache-2.0.
//! Row `PF4739` (SolidCraft action matrix, `typical/loft`): a 40 x 30 rectangle lofted to a
//! circle r 6 35 above it, joined to the 60 x 50 x 6 plate it stands on. The loft's bottom
//! edges on the plate's top are the rectangle's sides: straight, so `edge.axis` reads each as
//! its line.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_algo::geom::datum::Tolerances;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Document, EdgeShape};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{Span, extrude};
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn rect(hx: f64, hy: f64) -> Vec<Segment> {
    let p = [[-hx, -hy], [hx, -hy], [hx, hy], [-hx, hy]];
    (0..4)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

#[test]
fn a_lofts_bottom_edges_on_the_plate_are_lines() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let region = Region::new(rect(30.0, 25.0), Vec::new(), doc.resolution()).unwrap();
    let span = Span {
        start: Length::from_mm(0.0),
        end: Length::from_mm(6.0),
    };
    let plate = extrude(&region, &at(0.0), span, &mut cx).unwrap().body;
    let sections = vec![
        Section::new(at(6.0), rect(20.0, 15.0)),
        Section::new(
            at(41.0),
            vec![Segment::circle(Point2::new(0.0, 0.0), 6.0, Sense::Forward)],
        ),
    ];
    let lofted = loft(&sections, &Loft::new(LoftRules::as_saved()), &mut cx)
        .unwrap()
        .body;
    let tol = Tolerances::of_model(
        Resolution::DEFAULT,
        Length::from_mm(scx_num::tol::MODEL_SIZE_ESTIMATE),
    );
    let report = |b: &scx_brep::Brep| {
        let mut bad = Vec::new();
        for e in b.edges() {
            let (a, z) = (e.start().point(), e.end().point());
            if (a.z - 6.0).abs() > 1e-9 || (z.z - 6.0).abs() > 1e-9 {
                continue;
            }
            let on_side = (a.x.abs() - 20.0).abs() < 1e-6 || (a.y.abs() - 15.0).abs() < 1e-6;
            let on_side =
                on_side && ((z.x.abs() - 20.0).abs() < 1e-6 || (z.y.abs() - 15.0).abs() < 1e-6);
            if !on_side {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let got = scx_curve::datum::line_of(curve, *interval, &tol);
            if got.is_err() {
                bad.push(format!("{a:?} -> {z:?}"));
            }
        }
        bad
    };
    let mut bad = report(&lofted);
    let joined = boolean(&plate, &lofted, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    bad.extend(report(&joined));
    assert!(bad.is_empty(), "{bad:#?}");
}
