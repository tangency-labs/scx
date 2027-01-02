// Written for solidcorex. Apache-2.0.
//! A patch on a B-spline surface trimmed by a circle, thickened (row `PF12208`): a crowned disc, whose
//! rim is no iso line of the net it is on and whose offset is a net too. The wall on each rim edge is
//! ruled between the circle and its image on that net.
//!
//! Truth ([`volume_of`]): the patch is the graph of a polynomial over the disc, so its area element,
//! its mean curvature `M` and its Gaussian curvature `K` are closed forms, and the solid between the
//! patch and its offset by `t` along its up normal, walled by its normals, holds the integral of
//! `t - M t^2 + K t^3 / 3` over the patch.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)] // test

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, Undecided};
use scx_curve::{Circle, Curve, Ellipse};
use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::sin_cos;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, Thicken, thicken};
use scx_surface::Surface;

/// The disc's radius, along `x` where it is an ellipse.
const R: f64 = 40.0;
/// Half the side of the square the net is over.
const SIDE: f64 = 41.0;
const DEGREE: usize = 5;

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `z` as a polynomial of `x` and `y`: the factor of `x^i y^j` at `[i][j]`.
type Heights = [[f64; DEGREE + 1]; DEGREE + 1];

/// A dome over the ellipse of the half axes `R` and `across`, a circle where they are alike.
struct Dome {
    z: Heights,
    across: f64,
}

/// `crown (1 - r^2 / R^2)^power (1 + lean x / R)`: level at the rim for `power` 2, and for `power` 1
/// sloping there, by more on one side than on the other where it leans.
fn dome(crown: f64, power: usize, lean: f64) -> Dome {
    over(crown, power, lean, R)
}

/// [`dome`] over the ellipse of the half axes `R` and `across`.
fn over(crown: f64, power: usize, lean: f64, across: f64) -> Dome {
    let mut z = Heights::default();
    z[0][0] = crown;
    for _ in 0..power {
        let was = z;
        for i in 0..DEGREE - 1 {
            for j in 0..DEGREE - 1 {
                z[i + 2][j] -= was[i][j] / (R * R);
                z[i][j + 2] -= was[i][j] / (across * across);
            }
        }
    }
    let was = z;
    for i in 0..DEGREE {
        for j in 0..=DEGREE {
            z[i + 1][j] += lean / R * was[i][j];
        }
    }
    Dome { z, across }
}

/// The control value `i` of `x^k` over `[-SIDE, SIDE]` in the degree-5 Bernstein form: the polynomial's
/// blossom at `i` times the upper end and `5 - i` times the lower.
fn blossom(k: usize, i: usize) -> f64 {
    let mut symmetric = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    for m in 0..DEGREE {
        let end = if m < i { SIDE } else { -SIDE };
        for q in (1..=DEGREE).rev() {
            symmetric[q] += end * symmetric[q - 1];
        }
    }
    symmetric[k] / [1.0, 5.0, 10.0, 10.0, 5.0, 1.0][k]
}

/// What an arc of the rim is drawn as.
#[derive(Debug, Clone, Copy)]
enum Drawn {
    /// The circle or the ellipse.
    Conic,
    /// Its exact rational spline, the last weight this much of the first.
    Spline(f64),
}

/// The patch over the disc in the frame `at`, its rim in `arcs` edges from the angle `from`.
fn patch(dome: &Dome, at: &Frame, arcs: u32, from: f64, drawn: Drawn) -> Brep {
    let (ex, ez) = (at.x().as_vec(), at.z().as_vec());
    let ey = ez.cross(ex);
    let mut net = Vec::new();
    for i in 0..=DEGREE {
        for j in 0..=DEGREE {
            let mut h = 0.0;
            for (m, row) in dome.z.iter().enumerate() {
                for (n, c) in row.iter().enumerate() {
                    h += c * blossom(m, i) * blossom(n, j);
                }
            }
            let p = at.origin() + ex * blossom(1, i) + ey * blossom(1, j) + ez * h;
            net.push(p.to_array());
        }
    }
    let knots = || KnotVector::new(DEGREE, [[-SIDE; 6], [SIDE; 6]].concat()).unwrap();
    let net = Net::new(DEGREE + 1, DEGREE + 1, net).unwrap();
    let surface = NurbsSurface::new(knots(), knots(), net, None).unwrap();
    let mm = Length::from_mm;
    let rim = if dome.across == R {
        Curve::Circle(Circle::new(*at, mm(R), Sense::Forward).unwrap())
    } else {
        Curve::Ellipse(Ellipse::new(*at, mm(R), mm(dome.across), Sense::Forward).unwrap())
    };
    let angle = |i: u32| from + core::f64::consts::TAU * f64::from(i) / f64::from(arcs);
    let n = arcs as usize;
    let arc = |i: u32| match drawn {
        Drawn::Conic => (rim.clone(), Extent1d::new(angle(i), angle(i + 1)).unwrap()),
        Drawn::Spline(k) => {
            let (a, b) = (angle(i), angle(i + 1));
            let w = sin_cos(0.5 * (b - a)).1;
            // where the tangents at the two ends meet
            let (s, c) = sin_cos(0.5 * (a + b));
            let mid = at.origin() + ex * (R * c / w) + ey * (dome.across * s / w);
            let points = [rim.point(a), mid, rim.point(b)].map(Point3::to_array);
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let weights = vec![1.0, w * k.sqrt(), k];
            let c = NurbsCurve::new(knots, points.to_vec(), Some(weights)).unwrap();
            (Curve::Nurbs(Arc::new(c)), Extent1d::new(0.0, 1.0).unwrap())
        }
    };
    let body = SplineBody {
        points: (0..arcs).map(|i| rim.point(angle(i))).collect(),
        edges: (0..arcs)
            .map(|i| {
                let (curve, interval) = arc(i);
                SplineEdge {
                    curve,
                    interval,
                    ends: [i as usize, (i as usize + 1) % n],
                    accuracy: None,
                }
            })
            .collect(),
        collapsed: Vec::new(),
        faces: vec![SplineFace {
            surface: Surface::Nurbs(Arc::new(surface)),
            front: Sense::Forward,
            loops: vec![(0..n).map(|i| (i, Sense::Forward)).collect()],
            pcurves: Vec::new(),
        }],
        kind: BodyKind::Sheet,
    };
    run(Proofs::Prove, |cx| scx_make::spline_body(&body, cx))
        .unwrap()
        .body
}

/// The volume between the patch moved `down` against its normal and `up` along it (module docs).
fn volume_of(dome: &Dome, [down, up]: [f64; 2]) -> f64 {
    const RINGS: u32 = 200;
    const TURNS: u32 = 128;
    // the derivative of `x^k`, `n` times
    let power = |k: usize, n: usize, x: f64| match (k, n) {
        (k, n) if n > k => 0.0,
        (k, 0) => (0..k).map(|_| x).product(),
        (k, 1) => k as f64 * (1..k).map(|_| x).product::<f64>(),
        (k, _) => (k * (k - 1)) as f64 * (2..k).map(|_| x).product::<f64>(),
    };
    // the ellipse is the disc drawn in along `y`
    let squeeze = dome.across / R;
    let mut sum = 0.0;
    for i in 0..RINGS {
        // three Gauss points a ring; the turn's trapezoid rule is exact for its polynomials
        for (g, w) in [(-0.6_f64.sqrt(), 5.0), (0.0, 8.0), (0.6_f64.sqrt(), 5.0)] {
            let step = R / f64::from(RINGS);
            let r = step * (f64::from(i) + 0.5 + 0.5 * g);
            let weight = w / 18.0 * step * r * core::f64::consts::TAU / f64::from(TURNS);
            for j in 0..TURNS {
                let (s, c) = sin_cos(core::f64::consts::TAU * f64::from(j) / f64::from(TURNS));
                let d = |m: usize, n: usize| {
                    let mut v = 0.0;
                    for (a, row) in dome.z.iter().enumerate() {
                        for (b, k) in row.iter().enumerate() {
                            v += k * power(a, m, r * c) * power(b, n, r * s * squeeze);
                        }
                    }
                    v
                };
                let (x, y, xx, xy, yy) = (d(1, 0), d(0, 1), d(2, 0), d(1, 1), d(0, 2));
                let long = 1.0 + x * x + y * y;
                let area = long.sqrt();
                let mean = ((1.0 + y * y) * xx - 2.0 * x * y * xy + (1.0 + x * x) * yy)
                    / (2.0 * long * area);
                let gauss = (xx * yy - xy * xy) / (long * long);
                let to = |t: f64| t - mean * t * t + gauss * t * t * t / 3.0;
                sum += weight * squeeze * area * (to(up) - to(-down));
            }
        }
    }
    sum
}

/// The patch thickened under both proofs: a solid with no finding `asked` for, of the truth's volume,
/// a wall on every edge.
fn holds(z: &Dome, at: &Frame, rim: (u32, f64), by: [f64; 2], asked: Scope) {
    holds_drawn(z, at, rim, by, asked, Drawn::Conic);
}

/// [`holds`] with the rim `drawn` so.
fn holds_drawn(
    z: &Dome,
    at: &Frame,
    (arcs, from): (u32, f64),
    [down, up]: [f64; 2],
    asked: Scope,
    drawn: Drawn,
) {
    let sheet = patch(z, at, arcs, from, drawn);
    let mm = Length::from_mm;
    let how = if down == 0.0 {
        Thicken::Out(mm(up))
    } else if up == 0.0 {
        Thicken::In(mm(down))
    } else {
        Thicken::Both {
            out: mm(up),
            inside: mm(down),
        }
    };
    let truth = volume_of(z, [down, up]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = run(proofs, |cx| thicken(&sheet, how, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{how:?} {proofs:?}: {e} {e:?}"))
            .body;
        let found = run(Proofs::Prove, |cx| scx_check::check(&made, cx, asked)).unwrap();
        assert_eq!(found.class, Class::Solid, "{how:?} {proofs:?}");
        assert!(found.list.is_empty(), "{how:?} {proofs:?}: {found:?}");
        // the walls against the nets they meet square to, a gap of the check (as in
        // `thicken_off_iso`)
        let square = |u: &Undecided| matches!(u, Undecided::SsiRefused { .. });
        assert!(
            found.undecided.iter().all(square),
            "{how:?} {proofs:?}: {found:?}"
        );
        assert_eq!(made.faces().len(), 2 + arcs as usize);
        let acc = RelAccuracy::new(1e-10).unwrap();
        let (mut s, mut u) = (Scratch::new(), Budget::unlimited());
        let v = volume(&made, acc, &mut s, &mut u, &Stop::new())
            .unwrap()
            .value;
        assert!(
            (v - truth).abs() < 2e-6 * truth,
            "{how:?} {proofs:?}: {v} for {truth}"
        );
    }
}

/// A crowned disc level at its rim, as a boundary surface through four quarter arcs has it, thickened
/// up and both ways; and one crowned a little only, down.
#[test]
fn a_crowned_disc_thickens_to_its_integrated_volume() {
    let z = dome(12.0, 2, 0.0);
    for h in [[0.0, 2.0], [1.0, 1.0]] {
        holds(&z, &Frame::WORLD, (4, 0.0), h, Scope::Full);
    }
    let low = dome(2.0, 2, 0.0);
    holds(&low, &Frame::WORLD, (4, 0.0), [2.0, 0.0], Scope::Full);
}

/// The rim as one closed edge, and cut elsewhere, on a tilted patch.
#[test]
fn a_crowned_disc_thickens_wherever_its_rim_is_cut() {
    let z = dome(12.0, 2, 0.0);
    let (o, up, x) = (
        Point3::new(3.0, -7.0, 11.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(3.0, 0.0, -1.0),
    );
    let tilted = Frame::new(o, up, x).unwrap();
    for rim in [(1, 0.0), (3, 0.6131)] {
        holds(&z, &tilted, rim, [0.0, 2.0], Scope::Full);
    }
}

/// A rim that slopes, the same all round (its wall a cone's shape) and by more on one side.
#[test]
fn a_disc_that_slopes_at_its_rim_thickens() {
    for lean in [0.0, 0.4] {
        let z = dome(12.0, 1, lean);
        holds(&z, &Frame::WORLD, (4, 0.0), [2.0, 0.0], Scope::Full);
    }
}

/// An elliptical rim, whose angle its wall is ruled along too. The full check finds nothing on it
/// either, and takes minutes for its face pairs.
#[test]
fn a_crowned_oval_thickens() {
    let z = over(8.0, 2, 0.0, 25.0);
    for h in [[0.0, 2.0], [2.0, 0.0]] {
        holds(&z, &Frame::WORLD, (4, 0.0), h, Scope::Import);
    }
}

/// The rim as exact splines, whose weights are alike at the ends of an arc or not (row `PF13442`): the
/// image on the offset net is a fit with no weights, and the wall stands between the two.
#[test]
fn a_crowned_disc_with_a_spline_rim_of_any_weights_thickens() {
    let z = dome(12.0, 2, 0.0);
    for (k, by) in [(0.25, [0.0, 2.0]), (4.0, [2.0, 0.0]), (1.001, [1.0, 1.0])] {
        let (rim, drawn) = ((4, 0.0), Drawn::Spline(k));
        holds_drawn(&z, &Frame::WORLD, rim, by, Scope::Full, drawn);
    }
}
