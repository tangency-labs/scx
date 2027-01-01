// Written for solidcorex. Apache-2.0.
//! `thicken` of a sheet whose rim has a rational spline with unlike weights at its two ends (row
//! `PF13442`). The weights `w_i c^i` draw the same curve for every `c > 0`, at another speed, so the
//! solid is the same while the weights, as parts of the first, are normal numbers. The tests here go from
//! 0.25 to 4; the limit itself is tested at `spline_rim::from_one` and `level`.
//!
//! Each sheet is cut by `imprint_curves` and freed by `remove_faces`, and is thickened out, in and
//! both ways under both proofs. Each result is a Full-clean solid of the volume worked out here: `A t`
//! on a plane, and on a cylinder the wedge `(r1^2 - r0^2) / 2` times the integral of the height over
//! the angle, as the normals there are level.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)] // test

use core::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use scx_boolean::{Cut, imprint_curves};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_local::remove_faces;
use scx_make::Bound;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_offset::{Join, Thicken, thicken};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Surface};

/// The flat sheet's sides.
const WIDE: f64 = 24.0;
const LONG: f64 = 36.0;
/// The quotient of the two end weights.
const RATIOS: [f64; 6] = [0.25, 0.7, 1.0, 1.001, 2.0, 4.0];

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The sheet's plane: level, and turned over about a general axis.
fn planes() -> [Frame; 2] {
    let (o, z, x) = (
        Point3::new(3.0, -7.0, 11.0),
        Vec3::new(1.0, 2.0, -3.0),
        Vec3::new(3.0, 0.0, 1.0),
    );
    [Frame::WORLD, Frame::new(o, z, x).unwrap()]
}

/// The rectangle from `(0, 0)` to `(WIDE, LONG)` on `at`.
fn rectangle(at: &Frame) -> Brep {
    let p = [[0.0, 0.0], [WIDE, 0.0], [WIDE, LONG], [0.0, LONG]].map(|p| Point2::new(p[0], p[1]));
    let outer = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    let region = Region::new(outer, vec![], Document::default().resolution()).unwrap();
    run(Proofs::Prove, |cx| scx_make::sheet(&[region], at, cx))
        .unwrap()
        .body
}

/// One Bezier piece in the plane: its points and weights.
#[derive(Clone)]
struct Piece {
    points: Vec<[f64; 2]>,
    weights: Vec<f64>,
}

impl Piece {
    /// The same curve with the quotient of its end weights times `k`.
    fn weighed(&self, k: f64) -> Self {
        let c = fmath::powf(k, 1.0 / (self.weights.len() - 1) as f64);
        let mut at = 1.0;
        let mut weights = Vec::new();
        for w in &self.weights {
            weights.push(w * at);
            at *= c;
        }
        Self {
            points: self.points.clone(),
            weights,
        }
    }

    fn reversed(mut self) -> Self {
        self.points.reverse();
        self.weights.reverse();
        self
    }

    fn on(&self, at: &Frame) -> Curve {
        let y = at.z().as_vec().cross(at.x().as_vec());
        let points = self
            .points
            .iter()
            .map(|p| (at.origin() + at.x().as_vec() * p[0] + y * p[1]).to_array())
            .collect();
        spline(points, self.weights.clone())
    }

    /// The area between the curve and the origin, its ends on the two axes: half the integral of
    /// `x dy - y dx`, by Simpson's rule on the Bernstein sums.
    fn area(&self) -> f64 {
        const STEPS: u32 = 4000;
        let n = self.weights.len() - 1;
        let sums = |t: f64| {
            let mut s = [[0.0; 2]; 3];
            for (i, (p, w)) in self.points.iter().zip(&self.weights).enumerate() {
                let pow = |x: f64, k: usize| (0..k).map(|_| x).product::<f64>();
                let c = (1..=i).fold(1.0, |c, j| c * (n + 1 - j) as f64 / j as f64);
                let b = c * pow(t, i) * pow(1.0 - t, n - i);
                let mut d = 0.0;
                if i > 0 {
                    d += c * i as f64 * pow(t, i - 1) * pow(1.0 - t, n - i);
                }
                if i < n {
                    d -= c * (n - i) as f64 * pow(t, i) * pow(1.0 - t, n - i - 1);
                }
                for (s, f) in s.iter_mut().zip([p[0] * w, p[1] * w, *w]) {
                    s[0] += b * f;
                    s[1] += d * f;
                }
            }
            let [x, y, w] = s;
            // the weight's own rate drops out of `x dy - y dx`
            0.5 * (x[0] * y[1] - y[0] * x[1]) / (w[0] * w[0])
        };
        let h = 1.0 / f64::from(STEPS);
        let inner: f64 = (1..STEPS)
            .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * sums(h * f64::from(i)))
            .sum();
        (sums(0.0) + sums(1.0) + inner) * h / 3.0
    }
}

/// A Bezier curve of these points and weights on `[0, 1]`.
fn spline(points: Vec<[f64; 3]>, weights: Vec<f64>) -> Curve {
    let p = points.len() - 1;
    let knots = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
    let knots = KnotVector::new(p, knots).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points, Some(weights)).unwrap(),
    ))
}

/// The faces `sheet`'s one face becomes under `curves`, each alone.
fn pieces(sheet: &Brep, curves: Vec<Curve>) -> Vec<Brep> {
    let face = sheet.faces().next().unwrap().id();
    let cuts: Vec<Cut> = curves.into_iter().map(Cut::whole).collect();
    let cut = run(Proofs::Prove, |cx| imprint_curves(sheet, face, &cuts, cx)).unwrap();
    let all: Vec<FaceId> = cut.regions.iter().map(|r| r.face).collect();
    all.iter()
        .map(|keep| {
            let others: Vec<FaceId> = all.iter().copied().filter(|f| f != keep).collect();
            run(Proofs::Prove, |cx| {
                remove_faces(&cut.done.body, &others, cx)
            })
            .unwrap()
            .done
            .body
        })
        .collect()
}

/// `sheet` thickened each way: a clean solid of two faces and a wall on each edge, and of the volume
/// `of` the lengths it goes down and up.
fn holds(name: &str, sheet: &Brep, of: impl Fn(f64, f64) -> f64) {
    for (down, up) in [(0.0, 2.0), (1.5, 0.0), (0.7, 1.1)] {
        let how = match (down > 0.0, up > 0.0) {
            (false, _) => Thicken::Out(mm(up)),
            (_, false) => Thicken::In(mm(down)),
            _ => Thicken::Both {
                out: mm(up),
                inside: mm(down),
            },
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let name = format!("{name}, {how:?}, {proofs:?}");
            let made = run(proofs, |cx| thicken(sheet, how, Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                .body;
            let found = run(Proofs::Prove, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
            assert_eq!(found.class, Class::Solid, "{name}");
            assert!(found.is_clean(), "{name}: {found:?}");
            assert_eq!(made.faces().len(), 2 + sheet.edges().len(), "{name}");
            let acc = RelAccuracy::new(1e-10).unwrap();
            let (mut s, mut u) = (Scratch::new(), Budget::unlimited());
            let got = volume(&made, acc, &mut s, &mut u, &Stop::new())
                .unwrap()
                .value;
            let want = of(down, up);
            assert!(
                (got - want).abs() <= 1e-8 * want,
                "{name}: {got} for {want}"
            );
        }
    }
}

/// The corner at the origin cut off by `piece`, and what is left, for every ratio, on both planes and
/// with the curve drawn either way.
fn corner(name: &str, piece: &Piece, area: f64) {
    for (i, at) in planes().iter().enumerate() {
        for k in RATIOS {
            // the turned plane takes the curve from its other end
            let drawn = piece.weighed(k);
            let drawn = if i == 0 { drawn } else { drawn.reversed() };
            let both = pieces(&rectangle(at), vec![drawn.on(at)]);
            assert_eq!(both.len(), 2, "{name} {k}");
            for part in both {
                let (which, a) = match part.edges().len() {
                    3 => ("corner", area),
                    5 => ("rest", WIDE * LONG - area),
                    n => panic!("{name} {k}: {n} edges"),
                };
                let name = format!("{name}, {which}, plane {i}, weights {k}");
                holds(&name, &part, |down, up| a * (down + up));
            }
        }
    }
}

/// A quarter of a circle and of an ellipse: `pi a b / 4`.
#[test]
fn a_flat_sheet_with_a_quarter_ellipse_of_any_weights_thickens() {
    for far in [8.0, 13.0] {
        let quarter = Piece {
            points: vec![[8.0, 0.0], [8.0, far], [0.0, far]],
            weights: vec![1.0, 0.5_f64.sqrt(), 1.0],
        };
        corner(&format!("far {far}"), &quarter, PI * 8.0 * far / 4.0);
    }
}

/// An arc of less than a quarter, bulging out of the corner and into it: the triangle and the
/// circle's segment on its chord, added or taken away.
#[test]
fn a_flat_sheet_with_part_of_a_circle_of_any_weights_thickens() {
    for h in [1.5_f64, -1.5] {
        let half = fmath::atan(h.abs() / 4.0);
        let (s, c) = fmath::sin_cos(half);
        let arc = Piece {
            points: vec![[8.0, 0.0], [4.0 + h, 4.0 + h], [0.0, 8.0]],
            weights: vec![1.0, c, 1.0],
        };
        let r = 32.0_f64.sqrt() / s;
        let segment = r * r * (half - s * c) * f64::signum(h);
        corner(&format!("arc {h}"), &arc, 32.0 + segment);
    }
}

/// A rational cubic that is no conic, with a turn of its bend.
#[test]
fn a_flat_sheet_with_a_rational_cubic_of_any_weights_thickens() {
    let cubic = Piece {
        points: vec![[9.0, 0.0], [5.0, 9.0], [7.0, 3.0], [0.0, 12.0]],
        weights: vec![1.0, 0.8, 1.6, 1.0],
    };
    corner("cubic", &cubic, cubic.area());
}

/// Half an ellipse with like weights at its ends, cut by a line: the pieces `imprint_curves` makes
/// of it have unlike ones. Below it from the left end to `x` is `8 x` and the part of the ellipse of
/// the half axes 12 and 18 there.
#[test]
fn the_pieces_of_a_cut_ellipse_thicken() {
    let w = 0.5_f64.sqrt();
    for at in planes() {
        for x in [7.0, 12.0, 20.5] {
            let y = at.z().as_vec().cross(at.x().as_vec());
            let p = |x: f64, v: f64| (at.origin() + at.x().as_vec() * x + y * v).to_array();
            let arch = NurbsCurve::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
                vec![
                    p(0.0, 8.0),
                    p(0.0, 26.0),
                    p(12.0, 26.0),
                    p(24.0, 26.0),
                    p(24.0, 8.0),
                ],
                Some(vec![1.0, w, 1.0, w, 1.0]),
            )
            .unwrap();
            let line = spline(vec![p(x, 0.0), p(x, LONG)], vec![1.0, 1.0]);
            let four = pieces(&rectangle(&at), vec![Curve::Nurbs(Arc::new(arch)), line]);
            assert_eq!(four.len(), 4, "{x}");
            let s = (x - 12.0) / 12.0;
            let under = 8.0 * x
                + 12.0 * 18.0 * 0.5 * (s * (1.0 - s * s).sqrt() + fmath::asin(s) + FRAC_PI_2);
            let below = WIDE * 8.0 + PI * 12.0 * 18.0 / 2.0;
            let areas = [
                under,
                below - under,
                x * LONG - under,
                (WIDE - x) * LONG - (below - under),
            ];
            let mut left = areas.to_vec();
            for part in four {
                // the area it has is told by its own thickness of one
                let one = run(Proofs::Prove, |cx| {
                    thicken(&part, Thicken::Out(mm(1.0)), Join::Extend, cx)
                })
                .unwrap_or_else(|e| panic!("{x}: {e:?}"))
                .body;
                let acc = RelAccuracy::new(1e-10).unwrap();
                let (mut s, mut u) = (Scratch::new(), Budget::unlimited());
                let v = volume(&one, acc, &mut s, &mut u, &Stop::new())
                    .unwrap()
                    .value;
                let i = left
                    .iter()
                    .position(|a| (a - v).abs() < 1e-8 * a)
                    .unwrap_or_else(|| panic!("{x}: {v} is none of {left:?}"));
                let a = left.swap_remove(i);
                holds(&format!("line at {x}, area {a}"), &part, |down, up| {
                    a * (down + up)
                });
            }
        }
    }
}

/// The quarter tubes of [`bent`]: the side the front is on, and the slope of the cut.
const TUBES: [(Sense, f64); 2] = [(Sense::Forward, 0.4), (Sense::Reversed, -0.3)];

/// A quarter of a tube from `z` 0 to 22, as the cylinder or as its spline copy, cut aslant by a spline
/// that is the exact section of the plane `z = 9 + slope x`.
fn bent((front, slope): (Sense, f64), copy: bool, k: f64) {
    const R: f64 = 15.0;
    const TALL: f64 = 22.0;
    let tube = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(R), front).unwrap());
    // the height runs against the frame's axis where the front is inside
    let (low, high) = match front {
        Sense::Forward => (0.0, TALL),
        Sense::Reversed => (-TALL, 0.0),
    };
    let over = Extent2d::from_bounds(0.0, low, R * FRAC_PI_2, high).unwrap();
    let tube = if copy {
        Surface::Nurbs(Arc::new(tube.to_nurbs(&over).unwrap()))
    } else {
        tube
    };
    let sheet = run(Proofs::Prove, |cx| {
        scx_make::face(&tube, &Bound::Box(over), cx)
    })
    .unwrap()
    .body;
    let section = Piece {
        points: vec![[R, 0.0], [R, R], [0.0, R]],
        weights: vec![1.0, 0.5_f64.sqrt(), 1.0],
    }
    .weighed(k);
    let lift = |p: &[f64; 2]| [p[0], p[1], 9.0 + slope * p[0]];
    let points = section.points.iter().map(lift).collect();
    let two = pieces(&sheet, vec![spline(points, section.weights)]);
    assert_eq!(two.len(), 2, "{k}");
    for part in two {
        let low = part.vertices().map(|v| v.point().z).fold(TALL, f64::min);
        // the height over the quarter turn: that of the cut, or what is left above it
        let under = 9.0 * FRAC_PI_2 + slope * R;
        let (which, h) = if low < 1.0 {
            ("under", under)
        } else {
            ("over", TALL * FRAC_PI_2 - under)
        };
        let sign = front.sign();
        let name = format!("{which} {front:?}, copy {copy}, weights {k}");
        holds(&name, &part, |down, up| {
            let (a, b) = (R + sign * up, R - sign * down);
            h * (a * a - b * b).abs() / 2.0
        });
    }
}

/// A bent sheet with a slanted cut, its front out and in.
#[test]
fn a_bent_sheet_with_a_slanted_cut_of_any_weights_thickens() {
    for tube in TUBES {
        for k in [0.25, 1.0, 1.001, 4.0] {
            bent(tube, false, k);
        }
    }
}

/// The same on the cylinder's exact spline copy.
#[test]
fn a_spline_copy_of_a_bent_sheet_with_a_slanted_cut_of_any_weights_thickens() {
    for tube in TUBES {
        for k in [1.0, 0.25, 4.0] {
            bent(tube, true, k);
        }
    }
}
