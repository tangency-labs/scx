// Written for solidcorex. Apache-2.0.
//! SolidCraft's `a_spline_wall_of_several_spans_meets_a_crossing_wall` (`crates/kernel-solidcore/
//! src/intersection_curve_tests.rs`, #11687 and solidcore#3563, batch B22 of row PF3018) as an
//! scx library test: a solid extruded from a profile whose top is a spline of three spans,
//! the spans one wall ([`scx_make::extrude_joined`]), meets a sheet swept up from another
//! spline crossing it ([`scx_make::extrude_sheet_joined`]). The sheet stops inside the wall,
//! so it cuts no face; the curve where they meet is still found, and runs the
//! whole way across, from where the sheet's spline starts to where it ends. SolidCraft's
//! `meeting_edges` (the app's intersection-curve feature) is the wire of [`intersect`] here:
//! the sheet meets no other face of the solid, so every edge of the wire is on the wall.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::intersect;
use scx_brep::op::PlainCx;
use scx_brep::{Document, EdgeShape};
use scx_make::Span;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Region, Segment};
use scx_surface::Surface;

/// The cubic pieces of the C1 spline through `fit`, each point's tangent half the chord of its
/// neighbours, as a sketch's fit spline gives them (SolidCraft's `c1_pieces`).
fn c1_pieces(fit: &[[f64; 2]]) -> Vec<Segment> {
    let p: Vec<Point2> = fit.iter().map(|q| Point2::new(q[0], q[1])).collect();
    let n = p.len();
    let t: Vec<[f64; 2]> = (0..n)
        .map(|i| {
            let (a, b) = (p[i.saturating_sub(1)], p[(i + 1).min(n - 1)]);
            [(b.x - a.x) * 0.5, (b.y - a.y) * 0.5]
        })
        .collect();
    (0..n - 1)
        .map(|i| {
            Segment::cubic(
                p[i],
                Point2::new(p[i].x + t[i][0] / 3.0, p[i].y + t[i][1] / 3.0),
                Point2::new(
                    p[i + 1].x - t[i + 1][0] / 3.0,
                    p[i + 1].y - t[i + 1][1] / 3.0,
                ),
                p[i + 1],
            )
        })
        .collect()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

#[test]
fn a_spline_wall_of_several_spans_meets_a_crossing_wall() {
    let doc = Document::default();
    let mut outer = c1_pieces(&[[-2.0, 15.0], [15.0, 3.0], [35.0, 17.0], [55.0, 5.0]]);
    outer.extend([
        Segment::line(Point2::new(55.0, 5.0), Point2::new(55.0, -10.0)),
        Segment::line(Point2::new(55.0, -10.0), Point2::new(-2.0, -10.0)),
        Segment::line(Point2::new(-2.0, -10.0), Point2::new(-2.0, 15.0)),
    ]);
    // The spline's second and third spans go on its first's curve.
    let joins = vec![
        (0..outer.len())
            .map(|i| i == 1 || i == 2)
            .collect::<Vec<bool>>(),
    ];
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    // The profile in the x, z plane, swept across y from -30 to 30.
    let xz = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let solid = scx_make::extrude_joined(
        &region,
        &joins,
        &xz,
        Span::new(mm(-30.0), mm(30.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let free_form = |s: &Surface| !matches!(s, Surface::Plane(_) | Surface::Cylinder(_));
    assert_eq!(
        solid.faces().filter(|f| free_form(f.surface())).count(),
        1,
        "one wall over the spline"
    );
    let top = c1_pieces(&[[0.0, 0.0], [9.5, 12.0], [30.5, 7.0], [52.0, 15.0]]);
    let profile = Polycurve::new(top, doc.resolution()).unwrap();
    let wall = scx_make::extrude_sheet_joined(
        &profile,
        &[false, true, true],
        &Frame::WORLD,
        Span::new(mm(-1.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let done =
        intersect(&solid, &wall, &mut PlainCx::new().cx(&doc)).unwrap_or_else(|e| panic!("{e:?}"));
    let met = &done.body;
    assert!(
        met.edges().count() > 0,
        "the spline wall meets the crossing wall"
    );
    // The curve runs the whole way across, from where the top spline starts to where it ends.
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for e in met.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a collapsed section")
        };
        for k in 0..=32 {
            let q = curve.point(interval.min() + interval.length() * f64::from(k) / 32.0);
            lo = lo.min(q.x);
            hi = hi.max(q.x);
        }
    }
    assert!(lo < 0.5 && hi > 51.5, "x {lo}..{hi}");
}
