// Written for solidcorex. Apache-2.0.
//! A trim that passes a knot line of its surface between two samples of it (PF9549). The inner
//! integrals are cut at the lines inside the trims' range, and that range was read at sixteen
//! samples of each trim: where a trim ran over a line and back between two of them, the line was
//! not known, the inner rule read both spans as one, and the outer integrand jumped from sample
//! to sample. The measure was refused with `StepControl` at one accuracy and given at a finer
//! and a coarser one, and where given it was off by more than it said.
//!
//! The face here lies in a plane. Its net's rows are spaced so that the parameter runs three
//! times as fast on the far side of one knot line, and its one curved trim is a parabola whose
//! top passes the line by 4e-4. The area is a closed form.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

/// The knot line, and how much faster the surface runs past it.
const LINE: f64 = 0.75;
const FASTER: f64 = 2.0;
/// The parabola's top: where, and how far past the line. It is past it over `0.02` to either side.
const TOP: f64 = 0.53;
const PAST: f64 = 4e-4;

/// The trim's height at `x`.
fn height(x: f64) -> f64 {
    LINE + PAST - (x - TOP) * (x - TOP)
}

/// Where the surface has the height `h`.
fn mapped(h: f64) -> f64 {
    h + FASTER * (h - LINE).max(0.0)
}

/// The quadratic B-spline through `f` over the spans between `knots`, each with its own three
/// points: exact for an `f` that is a parabola in each span.
fn parabolas<const D: usize>(knots: &[f64], f: impl Fn(f64) -> [f64; D]) -> NurbsCurve<D> {
    let mut points = vec![f(knots[0])];
    let mut k = vec![knots[0]; 3];
    for w in knots.windows(2) {
        let (a, m, b) = (f(w[0]), f(0.5 * (w[0] + w[1])), f(w[1]));
        points.push(core::array::from_fn(|i| 2.0 * m[i] - 0.5 * (a[i] + b[i])));
        points.push(b);
        k.extend([w[1]; 2]);
    }
    k.push(knots[knots.len() - 1]);
    NurbsCurve::new(KnotVector::new(2, k).unwrap(), points, None).unwrap()
}

/// The face under the parabola over `[0, 1]`, the trim there of `spans` equal spans, the line one
/// of constant `v`, or of constant `u` where `swapped`.
fn face(spans: usize, swapped: bool) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let turned = |p: [f64; 2]| if swapped { [p[1], p[0]] } else { p };
    let at = |x: f64, h: f64| {
        let [x, y] = turned([x, mapped(h)]);
        [x, y, 0.0]
    };
    let across = [0.0, LINE, 1.0].map(mapped);
    let line = KnotVector::new(1, vec![0.0, 0.0, LINE, 1.0, 1.0]).unwrap();
    let plain = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = if swapped {
        let rows = across.iter().flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]]);
        NurbsSurface::new(line, plain, Net::new(3, 2, rows.collect()).unwrap(), None)
    } else {
        let rows = [0.0, 1.0].iter().flat_map(|&x| across.map(|y| [x, y, 0.0]));
        NurbsSurface::new(plain, line, Net::new(2, 3, rows.collect()).unwrap(), None)
    };
    let corners = [
        (0.0, 0.0),
        (1.0, 0.0),
        (1.0, height(1.0)),
        (0.0, height(0.0)),
    ];
    let vertices = corners.map(|(x, h)| {
        let [x, y, z] = at(x, h);
        d.add_vertex(VertexRecord::new(Point3::new(x, y, z)))
            .unwrap()
    });
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let mut uses = Vec::new();
    for i in 0..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let ends = [vertices[i], vertices[(i + 1) % 4]];
        let (edge, trim, ends, sense) = if i == 2 {
            // The parabola runs with `x`, against the loop. In space it is three of them.
            let reach = PAST.sqrt();
            let own: Vec<f64> = (0..=spans).map(|k| k as f64 / spans as f64).collect();
            let edge = parabolas(&[0.0, TOP - reach, TOP + reach, 1.0], |x| at(x, height(x)));
            let trim = parabolas(&own, |x| turned([x, height(x)]));
            (edge, trim, [ends[1], ends[0]], Sense::Reversed)
        } else {
            let on = |t: f64| (a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t);
            let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let edge = [0.0, 1.0].map(|t| at(on(t).0, on(t).1)).to_vec();
            let trim = [0.0, 1.0].map(|t| turned([on(t).0, on(t).1])).to_vec();
            let edge = NurbsCurve::new(k(), edge, None).unwrap();
            (
                edge,
                NurbsCurve::new(k(), trim, None).unwrap(),
                ends,
                Sense::Forward,
            )
        };
        let shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(edge)),
            interval: unit,
        };
        let edge = d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(trim)),
            interval: unit,
        };
        uses.push(EdgeUse::new(edge, sense, geom));
    }
    if swapped {
        // Mirrored: the loop runs the other way about the face.
        uses.reverse();
        for u in &mut uses {
            u.sense = u.sense.reversed();
        }
    }
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let surface = Surface::Nurbs(Arc::new(net.unwrap()));
    let loops = vec![LoopRecord::new(uses)];
    d.add_face(FaceRecord::new(surface, [shell, shell], loops))
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The area under the parabola, and over again as many times as the surface runs faster past the
/// line, the cap above it.
fn truth() -> f64 {
    let cubed = |x: f64| x * x * x;
    let under = LINE + PAST - (cubed(1.0 - TOP) + cubed(TOP)) / 3.0;
    under + FASTER * 4.0 / 3.0 * cubed(PAST.sqrt())
}

/// Between all samples (one span is searched at twelve places, sixteen are read for the range)
/// and between the sixteen alone (eight spans): the area is given at every accuracy, holds the
/// closed form within its error, and takes little work.
#[test]
fn a_line_passed_between_two_samples_is_cut_at() {
    for spans in [1, 8] {
        for swapped in [false, true] {
            let b = face(spans, swapped);
            for digits in 4..=12 {
                let what = format!("{spans} spans, swapped {swapped}, 1e-{digits}");
                let accuracy = fmath::powi(10.0, -digits);
                let mut budget = Budget::new(100_000);
                let a = face_area(
                    b.faces().next().unwrap(),
                    RelAccuracy::new(accuracy).unwrap(),
                    &mut Scratch::new(),
                    &mut budget,
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let off = (a.value - truth()).abs();
                assert!(off <= a.error, "{what}: {a:?}, off by {off:e}");
                assert!(a.error <= accuracy * truth(), "{what}: {a:?}");
            }
        }
    }
}
