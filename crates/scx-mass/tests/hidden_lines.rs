// Written for solidcorex. Apache-2.0.
//! Trims that pass a knot line of their surface and come back between two samples, where neither
//! the samples nor the outer rule's nodes show it. The area was then off by the bump, up to 3e-5 of
//! it, with a stated error of 1e-14. `passed_lines.rs` has the turn past the last line of a face
//! whose samples are at two heights; here the samples have one height, the line is inside the face's
//! range, or there are two turns.
//!
//! The face lies in a plane, its net's rows spaced so that the parameter runs three times as fast on
//! the far side of one knot line. Its area is a closed form.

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

/// Where the surface has the height `h`.
fn mapped(h: f64) -> f64 {
    h + FASTER * (h - LINE).max(0.0)
}

/// The control points over `[a, b]` of the polynomial of degree `p` that `f` is there.
fn controls<const D: usize>(
    p: usize,
    (a, b): (f64, f64),
    f: &dyn Fn(f64) -> [f64; D],
) -> Vec<[f64; D]> {
    // Newton's differences at p + 1 even steps, then each power's part of each control point.
    let mut d: Vec<[f64; D]> = (0..=p)
        .map(|i| f(a + (b - a) * i as f64 / p as f64))
        .collect();
    let choose = |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
    let mut powers = vec![[0.0; D]; p + 1];
    let mut falling = vec![1.0];
    for k in 0..=p {
        for (x, c) in falling.iter().enumerate() {
            for (q, d) in powers[x].iter_mut().zip(d[0]) {
                *q += c * d * choose(p, k);
            }
        }
        // the next falling product, `(x - 0) (x - 1) ... (x - k)` over `p (p - 1) ...`, in `t`
        let mut next = vec![0.0; falling.len() + 1];
        for (x, c) in falling.iter().enumerate() {
            next[x + 1] += c * p as f64 / (p - k).max(1) as f64;
            next[x] -= c * k as f64 / (p - k).max(1) as f64;
        }
        falling = next;
        d = d
            .windows(2)
            .map(|w| core::array::from_fn(|i| w[1][i] - w[0][i]))
            .collect();
    }
    (0..=p)
        .map(|i| {
            core::array::from_fn(|c| {
                (0..=i)
                    .map(|k| powers[k][c] * choose(i, k) / choose(p, k))
                    .sum()
            })
        })
        .collect()
}

/// The spline of degree `p` that `f` is, a polynomial over each span between `knots`.
fn spline<const D: usize>(p: usize, knots: &[f64], f: &dyn Fn(f64) -> [f64; D]) -> NurbsCurve<D> {
    let mut points = vec![f(knots[0])];
    let mut k = vec![knots[0]; p + 1];
    for w in knots.windows(2) {
        points.extend(controls(p, (w[0], w[1]), f).into_iter().skip(1));
        k.extend(vec![w[1]; p]);
    }
    k.push(knots[knots.len() - 1]);
    NurbsCurve::new(KnotVector::new(p, k).unwrap(), points, None).unwrap()
}

/// The upper trim of the face: a polynomial of degree `p` over `[0, 1]`, and where it is on the
/// line, in order.
struct Trim {
    p: usize,
    height: Box<dyn Fn(f64) -> f64>,
    on: Vec<f64>,
}

/// A parabola that passes the line by `past`, upwards (`way` 1) or downwards, its turn at `turn`.
fn parabola(turn: f64, past: f64, way: f64) -> Trim {
    let half = (2.0 * past).sqrt();
    Trim {
        p: 2,
        height: Box::new(move |x| LINE + way * (past - 0.5 * (x - turn) * (x - turn))),
        on: vec![turn - half, turn + half],
    }
}

/// A quartic that passes the line by `past` at `mid - half` and at `mid + half`, and lies on its
/// first side between them.
fn twice(mid: f64, half: f64, past: f64) -> Trim {
    let y = move |x: f64| (x - mid) * (x - mid) - half * half;
    let off = (past / 6.0).sqrt();
    let [near, far] = [half * half - off, half * half + off].map(f64::sqrt);
    Trim {
        p: 4,
        height: Box::new(move |x| LINE + past - 6.0 * y(x) * y(x)),
        on: vec![mid - far, mid - near, mid + near, mid + far],
    }
}

impl Trim {
    /// `[0, 1]` cut where the trim is on the line.
    fn cut(&self) -> Vec<f64> {
        let ends = |x| core::iter::once(x);
        ends(0.0)
            .chain(self.on.iter().copied())
            .chain(ends(1.0))
            .collect()
    }

    /// The area under it as the surface has it: a polynomial's over a stretch is the stretch times
    /// the mean of its control points.
    fn truth(&self) -> f64 {
        let area = |w: &[f64]| {
            let c = controls(self.p, (w[0], w[1]), &|x| [mapped((self.height)(x))]);
            (w[1] - w[0]) * c.iter().map(|c| c[0]).sum::<f64>() / c.len() as f64
        };
        self.cut().windows(2).map(area).sum()
    }

    /// The face under it, the line one of constant `v`, or of constant `u` where `swapped`.
    fn face(&self, swapped: bool) -> Brep {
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
        let height = &self.height;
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
                // It runs with `x`, against the loop.
                let edge = spline(self.p, &self.cut(), &|x| at(x, height(x)));
                let trim = spline(self.p, &[0.0, 1.0], &|x| turned([x, height(x)]));
                (edge, trim, [ends[1], ends[0]], Sense::Reversed)
            } else {
                let on = |t: f64| (a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t);
                let over = (LINE - a.1) / (b.1 - a.1);
                let mut knots = vec![0.0, 1.0];
                if 0.0 < over && over < 1.0 {
                    knots.insert(1, over);
                }
                let edge = spline(1, &knots, &|t| at(on(t).0, on(t).1));
                let trim = spline(1, &[0.0, 1.0], &|t| turned([on(t).0, on(t).1]));
                (edge, trim, ends, Sense::Forward)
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
}

/// The area of `trim`'s face is given at every accuracy and holds the closed form within its error.
fn holds(what: &str, trim: &Trim) {
    let truth = trim.truth();
    for swapped in [false, true] {
        let b = trim.face(swapped);
        for digits in [4, 6, 8, 10, 12] {
            let what = format!("{what}, swapped {swapped}, 1e-{digits}");
            let mut budget = Budget::new(100_000);
            let a = face_area(
                b.faces().next().unwrap(),
                RelAccuracy::new(fmath::powi(10.0, -digits)).unwrap(),
                &mut Scratch::new(),
                &mut budget,
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let off = (a.value - truth).abs();
            assert!(off <= a.error, "{what}: {a:?}, off by {off:e}");
        }
    }
}

/// The turn midway between two samples, which then have one height, so that nothing in them says
/// that the trim moved between them: 3e-5 of the area was in no value and in no error.
#[test]
fn a_turn_midway_between_two_samples_is_found() {
    for turn in [0.53, 0.5417, 0.552] {
        for past in [1e-5, 1e-4, 4e-4, 1.6e-3] {
            holds(&format!("{turn} past {past:e}"), &parabola(turn, past, 1.0));
        }
    }
}

/// The same from the line's far side. The line is inside the trims' range, so it was known, and
/// that the trim passes it was not.
#[test]
fn a_turn_past_a_line_inside_the_range_is_found() {
    for turn in [0.53, 0.5417, 0.552] {
        for past in [1e-5, 1e-4, 4e-4, 1.6e-3] {
            let what = format!("{turn} down past {past:e}");
            holds(&what, &parabola(turn, past, -1.0));
        }
    }
}

/// Two turns past the line between the same two samples, and one between them.
#[test]
fn two_turns_between_two_samples_are_both_found() {
    for (mid, half, past) in [
        (0.575, 0.018, 3e-7),
        (0.552, 0.035, 5e-6),
        (0.575, 0.02, 5e-7),
    ] {
        holds(&format!("{mid} {half} {past:e}"), &twice(mid, half, past));
    }
}

/// The samples on either side of the turn stop just short of the line, by nothing or by a
/// billionth of what the trim passes it by, at the twelve steps a parabola is read at and at the
/// sixteen of the face's extent: what no sample shows is the other side.
#[test]
fn a_turn_between_two_samples_on_the_line_is_found() {
    for n in [12.0, 16.0] {
        for short in [0.0, 1e-9, 1e-12] {
            let turn = (f64::floor(0.55 * n) + 0.5) / n;
            let past = 0.125 / (n * n) * (1.0 - short);
            for way in [1.0, -1.0] {
                let what = format!("{n} samples, short by {short:e}, {way}");
                holds(&what, &parabola(turn, past, way));
            }
        }
    }
}
