// Written for solidcorex. Apache-2.0.
//! Row `PF3223`, stall-review-1 F1: the band along an edge where both walls stall reads the
//! walls' second partial across (`scx_check` band module doc, "Stalled sides"), a form that
//! needs the first partial across continuous over the band. Here wall B stalls at the tip
//! edge but its generator has a knot of multiplicity the degree at `u = 0.01` (G1 there, C0 in
//! its parameter: slow, then fast), and past the knot it curls up across the straight wall A
//! (leaving the tip at 14 degrees) within both bands. Such a band is not read as stalled, and
//! the crossing is found. The same span alone (no knot, B stays on its side of A) crosses
//! nothing and leaves nothing undecided.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, Given, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_check::{Finding, faces_cross};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Extrusion, Procedural, Surface};

/// The cubic spline on `pts` (in the plane `z`) over `knots`.
fn spline(pts: &[[f64; 2]], knots: &[f64], z: f64) -> Curve {
    let knots = KnotVector::new(3, knots.to_vec()).unwrap();
    let pts = pts.iter().map(|q| [q[0], q[1], z]).collect();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// Two walls raised 3 on the plane curves `ga`, `gb` (each from the tip at the origin, ending
/// at `ea`, `eb`), sharing the tip upright: a sheet of two faces.
fn sheet(ga: &dyn Fn(f64) -> Curve, gb: &dyn Fn(f64) -> Curve, ea: [f64; 2], eb: [f64; 2]) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let p = |x: [f64; 2], z: f64| Point3::new(x[0], x[1], z);
    let v = |d: &mut Draft, q: Point3| -> VertexId { d.add_vertex(VertexRecord::new(q)).unwrap() };
    let edge = |d: &mut Draft, curve: Curve, ends: [VertexId; 2]| -> EdgeId {
        let shape = EdgeShape::Curve {
            curve,
            interval: ext(0.0, 1.0),
        };
        d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
    };
    let upright =
        |x: [f64; 2]| Curve::Line(Line::new(p(x, 0.0), Vec3::new(0.0, 0.0, 3.0)).unwrap());
    let (t0, t3) = (v(&mut d, p([0.0, 0.0], 0.0)), v(&mut d, p([0.0, 0.0], 3.0)));
    let tip = edge(&mut d, upright([0.0, 0.0]), [t0, t3]);
    let l2 = |o: (f64, f64), dir: (f64, f64)| {
        Curve2::Line(Line2::new(Point2::new(o.0, o.1), Vec2::new(dir.0, dir.1)).unwrap())
    };
    let given = |edge: EdgeId, sense: Sense, pcurve: Curve2| Given {
        edge,
        sense,
        pcurve,
        interval: ext(0.0, 1.0),
        bound: None,
    };
    for (g, e, flip) in [(ga, ea, false), (gb, eb, true)] {
        let (b0, b3) = (v(&mut d, p(e, 0.0)), v(&mut d, p(e, 3.0)));
        let bot = edge(&mut d, g(0.0), [t0, b0]);
        let top = edge(&mut d, g(3.0), [t3, b3]);
        let far = edge(&mut d, upright(e), [b0, b3]);
        let (x, uses, gv) = if flip {
            (
                Extrusion::new(
                    &g(3.0),
                    ext(0.0, 1.0),
                    Vec3::new(0.0, 0.0, -3.0),
                    ext(0.0, 1.0),
                ),
                vec![
                    (top, Sense::Forward),
                    (far, Sense::Reversed),
                    (bot, Sense::Reversed),
                    (tip, Sense::Forward),
                ],
                vec![
                    given(top, Sense::Forward, l2((0.0, 0.0), (1.0, 0.0))),
                    given(far, Sense::Reversed, l2((1.0, 1.0), (0.0, -1.0))),
                    given(bot, Sense::Reversed, l2((0.0, 1.0), (1.0, 0.0))),
                    given(tip, Sense::Forward, l2((0.0, 1.0), (0.0, -1.0))),
                ],
            )
        } else {
            (
                Extrusion::new(
                    &g(0.0),
                    ext(0.0, 1.0),
                    Vec3::new(0.0, 0.0, 3.0),
                    ext(0.0, 1.0),
                ),
                vec![
                    (bot, Sense::Forward),
                    (far, Sense::Forward),
                    (top, Sense::Reversed),
                    (tip, Sense::Reversed),
                ],
                vec![
                    given(bot, Sense::Forward, l2((0.0, 0.0), (1.0, 0.0))),
                    given(far, Sense::Forward, l2((1.0, 0.0), (0.0, 1.0))),
                    given(top, Sense::Reversed, l2((0.0, 1.0), (1.0, 0.0))),
                    given(tip, Sense::Reversed, l2((0.0, 0.0), (0.0, 1.0))),
                ],
            )
        };
        let surface = Surface::Procedural(Arc::new(Procedural::new(x.unwrap()).unwrap()));
        let (loops, _) = d
            .fitted_loops(
                &surface,
                &[uses],
                &gv,
                &doc,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
        d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
    }
    d.finish(&doc).unwrap().0
}

#[test]
fn a_crossing_past_a_c0_knot_by_a_stalled_tip_is_found() {
    // Wall A: straight from the tip along (4, 1), its handles evenly spaced (no stall). Wall
    // B: its start handle collapsed on the tip (stalled there), slow up to the C0 knot at `d`.
    let dir = [4.0 / 17f64.sqrt(), 1.0 / 17f64.sqrt()];
    let third = |k: f64| [k * dir[0] / 3.0, k * dir[1] / 3.0];
    let a = move |z: f64| {
        spline(
            &[[0.0, 0.0], third(1.0), third(2.0), dir],
            &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            z,
        )
    };
    let (d, q) = (1e-2, 1e-5);
    for top in [0.1, 0.15, 0.2] {
        let end = [0.06, top];
        let knotted = move |z: f64| {
            spline(
                &[
                    [0.0, 0.0],
                    [0.0, 0.0],
                    [q, 0.0],
                    [2.0 * q, 0.0],
                    [0.03, 0.0],
                    [0.06, 0.02],
                    end,
                ],
                &[0.0, 0.0, 0.0, 0.0, d, d, d, 1.0, 1.0, 1.0, 1.0],
                z,
            )
        };
        let plain = move |z: f64| {
            spline(
                &[[0.0, 0.0], [0.0, 0.0], [0.06, 0.02], end],
                &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
                z,
            )
        };
        for (knot, b) in [
            (true, sheet(&a, &knotted, dir, end)),
            (false, sheet(&a, &plain, dir, end)),
        ] {
            let doc = Document::with_resolution(b.resolution());
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let f = faces_cross(&b, &mut cx).unwrap();
            assert!(
                f.undecided.is_empty(),
                "top {top} knot {knot}: {:?}",
                f.undecided
            );
            if knot {
                assert!(
                    matches!(f.list.as_slice(), [Finding::FacesCross { .. }]),
                    "top {top}: {:?}",
                    f.list
                );
            } else {
                assert!(f.list.is_empty(), "top {top}: {:?}", f.list);
            }
        }
    }
}
