// Written for solidcorex. Apache-2.0.
//! The fill of a square corner of three alike lead-in rounds: one shape, on which each round runs
//! on round the corner.
//!
//! **What it is.** Where rounds of one lead-in section end at one setback on three planes at right
//! angles, each plane's kept part ends in a rounded corner of its own: the lead-in section drawn
//! flat in the plane, as a fillet of a sketch would be. The surface is the mean of the three ways
//! to sweep the round's section round such a corner, so a reflection that runs along one round
//! turns with the outline and leaves along the next.
//!
//! **The formula.** Let `a`, `b` and `c` be the distances from the three planes, over the distance
//! at which the rounds start on them, and let the setback be `k`. `F(x)`, the [`Wall`] of the
//! section, is the square of the section normal's part along a plane's normal where the section is
//! `x` from that plane: 1 at 0, 0 from 1 up, and `F(a) + F(b) = 1` says that `(a, b)` lies on the
//! section. The rounded least `q(a, b)` is the `q` with
//!
//! ```text
//! F((a - q) / s) + F((b - q) / s) = 1,     s = s(q),
//! ```
//!
//! or the lesser of `a` and `b` where they are more than `s` apart: its contours are square
//! corners rounded by the section at the size `s`. `F(c) + F(q(a, b)) = 1` is then the section
//! swept along the contour `q = 1`, the outline the plane `c = 0` is to have, and the corner is
//!
//! ```text
//! F(a) + F(b) + F(c) + F(q(a, b)) + F(q(b, c)) + F(q(a, c)) = 3.
//! ```
//!
//! Where one distance is past the setback this is the round's own section, for `s(0) = 1`. The
//! outline has the size `s(1) = k - 1`, so that it starts where the rounds end: at `k = 2` the
//! corners of the planes are rounded by the rounds' own size. Between them `s` follows `3 q^2 -
//! 2 q^3`.
//!
//! **The patches.** The surface is implicit; the fill is the module's own `2n` patches
//! ([`super`]), so it is G2 at every seam and to every plane by construction, not by the
//! closeness of the fit. The interior map is that of the corner's symmetry: it turns into
//! itself when the three planes change places, so only its invariant terms are unknowns, and one
//! setback patch and one interior part stand for all six. The outlines are quintics fitted to the
//! flat section first. The rest is a least squares, linear at each step: the patches' samples lie
//! on the formula's surface and their tangents in its tangent planes, with a little bending energy
//! to keep the parameters even.
//!
//! **Inside the planes.** The formula's surface leaves each plane so slowly that a fit within
//! rounding of it could stand out of the plane. The control points' distances from the planes are
//! held at 0 or more, so no patch does.

// `!(x > 0.0)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::{FRAC_1_SQRT_2, SQRT_2};

use scx_algo::bernstein::Bernstein2;
use scx_num::dense::{AffineSolutions, affine_solutions, least_squares, triangular_factor};
use scx_num::fmath;
use scx_num::matrix::Matrix;
use scx_num::qp::{DenseRows, QpOutcome, dual_qp};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::nurbs_health;

use super::{
    ACROSS, FacePlane, FillSide, HomNet, Jets, PatchMap, PlanarFill, Polygon, Work, algebra, basis,
    built, graph, maps, monomials, raised,
};
use crate::fill::{FillError, defect};

/// The interior map's degree.
const DEGREE: usize = 12;
/// The setbacks filled, over the distance at which the rounds start: the planes' corners are
/// rounded by half to one and a half times the rounds' size.
const SETBACKS: [f64; 2] = [1.5, 2.5];
/// How far the corner may be from square and its rounds from alike: far within the fit's own
/// distance from the formula. The seams and the planes do not depend on it.
const ALIKE: f64 = 1e-6;
/// The intervals of a [`Table`].
const NODES: u32 = 512;
/// The samples of a patch each way.
const SAMPLES: u32 = 10;
/// The steps that start the fit, on points alone, and those that finish it, on tangents too.
const STEPS: [usize; 2] = [4, 20];
/// How much a step weighs a sample's bending, the distance of its point from the surface, the
/// slope of its tangents against it, and how far the step moves it.
const WEIGHTS: [f64; 4] = [7e-3, 10.0, 20.0, 0.3];

/// Three coordinates: a point's distances from the three planes.
type Triple = [f64; 3];

/// The fill of `sides`, whose rounds are lead-ins; `None` for a corner that is not square, whose
/// rounds are not alike, are of a higher order than 2 or end at a setback outside [`SETBACKS`],
/// and where the fit is not found to be a fill. No patch is bent the wrong way by more than a trace, but beside the planes the
/// surface is all but flat, so that it bends one way is not asked to be certified
/// ([`PlanarFill::shaped`]).
///
/// The patches' nets, of a high degree, can turn back where the patches do not, so they are held
/// to the body check's whole test ([`nurbs_health`]) and not to its look at the net.
pub(crate) fn flow_fill(
    sides: &[FillSide],
    tolerance: f64,
    fits: &mut CornerFits,
    work: &mut Work<'_>,
) -> Result<Option<PlanarFill>, FillError> {
    let Some(corner) = Square::of(sides)? else {
        return Ok(None);
    };
    let Some(fitted) = fits.of(&corner, work)? else {
        return Ok(None);
    };
    let nets = corner.nets(sides, fitted)?;
    let sound = |s: &NurbsSurface<3>| nurbs_health(s).is_healthy();
    Ok(built(sides, nets, DEGREE, tolerance, &sound, work)?.ok())
}

/// Where a function that rises from 0 or less to 0 or more over `[low, high]` is 0, by its values
/// and slopes from `start`: Newton's steps, halving where one leaves what is left of the interval.
fn root([mut low, mut high]: [f64; 2], start: f64, f: impl Fn(f64) -> [f64; 2]) -> f64 {
    let mut t = start;
    for _ in 0..80 {
        let [y, slope] = f(t);
        if y > 0.0 {
            high = t;
        } else {
            low = t;
        }
        let next = t - y / slope;
        let next = if next > low && next < high {
            next
        } else {
            0.5 * (low + high)
        };
        let step = (next - t).abs();
        t = next;
        if step <= 1e-14 {
            break;
        }
    }
    t
}

/// `f` at 0 to 1 by even steps, its value and slope at each: between them a cubic with both.
struct Table(Vec<[f64; 2]>);

impl Table {
    /// The value and slope at `x`, held at the ends.
    fn at(&self, x: f64) -> [f64; 2] {
        let steps = f64::from(NODES);
        let z = x.clamp(0.0, 1.0) * steps;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // in 0..=NODES
        let k = (z.floor() as usize).min(self.0.len().saturating_sub(2));
        let (Some(&[p, dp]), Some(&[q, dq])) = (self.0.get(k), self.0.get(k + 1)) else {
            return [f64::NAN; 2];
        };
        #[allow(clippy::cast_precision_loss)] // at most NODES
        let f = z - k as f64;
        let (dp, dq) = (dp / steps, dq / steps);
        let (c, d) = (3.0 * (q - p) - 2.0 * dp - dq, 2.0 * (p - q) + dp + dq);
        let value = p + f * (dp + f * (c + f * d));
        [value, (dp + f * (2.0 * c + 3.0 * f * d)) * steps]
    }
}

/// The section as two planes see it (module docs), in the distance at which it starts on them.
struct Wall {
    /// `F` over the cube root of the distance: the section leaves a plane as `t^3`.
    share: Table,
    /// The lesser of the section's two distances over their difference.
    low: Table,
}

impl Wall {
    /// Of the section's homogeneous points `(w a, w b, w)`, from `(1, 0)` to `(0, 1)`.
    fn of(section: &[Triple]) -> Option<Self> {
        // the values and the first two derivatives of `a` and `b`
        let jets = |t: f64| {
            let basis = basis(section.len().saturating_sub(1), t);
            let of = |c: usize| {
                basis.each_ref().map(|b| {
                    let terms = b.iter().zip(section);
                    terms
                        .map(|(b, p)| b * p.get(c).unwrap_or(&0.0))
                        .sum::<f64>()
                })
            };
            let [w, w1, w2] = of(2);
            let over = |[x, x1, x2]: Triple| {
                let r = x / w;
                let r1 = (x1 - r * w1) / w;
                [r, r1, (x2 - 2.0 * r1 * w1 - r * w2) / w]
            };
            [over(of(0)), over(of(1))]
        };
        let steps = f64::from(NODES);
        let mut share = vec![[1.0, 0.0]];
        let mut low = vec![[jets(0.5)[1][0], -0.5]];
        let mut last = 0.0;
        for i in 1..NODES {
            let s = f64::from(i) / steps;
            let t = root([last, 1.0], last, |t| {
                let [_, [b, b1, _]] = jets(t);
                [b - s * s * s, b1]
            });
            last = t;
            let [[_, a1, a2], [_, b1, b2]] = jets(t);
            let whole = a1 * a1 + b1 * b1;
            let slope = 2.0 * a1 * b1 * (a2 * b1 - a1 * b2) / (whole * whole);
            share.push([a1 * a1 / whole, slope / b1 * 3.0 * s * s]);
            let t = root([0.0, 0.5], 0.25, |t| {
                let [[a, a1, _], [b, b1, _]] = jets(t);
                [s - (a - b), b1 - a1]
            });
            let [[_, a1, _], [b, b1, _]] = jets(t);
            low.push([b, b1 / (a1 - b1)]);
        }
        share.push([0.0, 0.0]);
        low.push([0.0, 0.0]);
        let fine = share.iter().chain(&low).flatten().all(|x| x.is_finite());
        fine.then_some(Self {
            share: Table(share),
            low: Table(low),
        })
    }

    /// `F` and its slope at the distance `x`.
    fn share(&self, x: f64) -> [f64; 2] {
        let s = fmath::cbrt(x.clamp(0.0, 1.0));
        let [f, slope] = self.share.at(s);
        // the slope over `s` leaves 0 as `s^3`
        [f, if s > 1e-5 { slope / (3.0 * s * s) } else { 0.0 }]
    }

    /// `q(a, b)` for outlines of the size `size`, and its derivatives.
    fn rounded_least(&self, a: f64, b: f64, size: f64) -> Triple {
        let (least, gap) = (a.min(b), (a - b).abs());
        let mut q = least;
        let mut slopes = [1.0, 0.0];
        for _ in 0..8 {
            let z = q.clamp(0.0, 1.0);
            let s = 1.0 + (size - 1.0) * z * z * (3.0 - 2.0 * z);
            let ds = (size - 1.0) * 6.0 * z * (1.0 - z);
            let [low, dl] = self.low.at(gap / s);
            let d = 1.0 + ds * (low - gap / s * dl);
            slopes = [(1.0 + dl) / d, -dl / d];
            let step = (q - least + s * low) / d;
            q -= step;
            if step.abs() <= 1e-15 {
                break;
            }
        }
        let [near, far] = slopes;
        if a <= b {
            [q, near, far]
        } else {
            [q, far, near]
        }
    }

    /// The corner's sum over 3, 1 on the surface and more outside it, and its gradient.
    fn field(&self, p: Triple, size: f64) -> (f64, Vec3) {
        let mut sum = 0.0;
        let mut slope = [0.0; 3];
        for (x, d) in p.iter().zip(&mut slope) {
            let [f, df] = self.share(*x);
            sum += f;
            *d += df;
        }
        let [a, b, c] = p;
        let mut dv = [0.0; 3];
        for ([x, y], [i, j]) in [([a, b], [0, 1]), ([b, c], [1, 2]), ([a, c], [0, 2])] {
            let [q, qx, qy] = self.rounded_least(x, y, size);
            let [f, df] = self.share(q);
            sum += f;
            for (i, q) in [(i, qx), (j, qy)] {
                if let Some(d) = dv.get_mut(i) {
                    *d += df * q;
                }
            }
        }
        let slope = Vec3::from_array(slope) + Vec3::from_array(dv);
        (sum / 3.0, slope / 3.0)
    }
}

/// A patch, and how each unknown moves its control points.
struct Movable {
    fixed: HomNet,
    moves: Vec<[Vec<f64>; 3]>,
}

/// A patch's jets at one parameter pair (the value, then along `u`, `v`, `uu`, `uv`, `vv`) at the
/// unknowns 0, and how each unknown moves them.
struct Sample {
    fixed: [Vec3; 6],
    moves: Vec<[Vec3; 6]>,
}

impl Sample {
    fn at(&self, y: &[f64]) -> [Vec3; 6] {
        let mut out = self.fixed;
        for (m, &y) in self.moves.iter().zip(y) {
            for (o, m) in out.iter_mut().zip(m) {
                *o += *m * y;
            }
        }
        out
    }
}

/// The rows of a least squares.
#[derive(Clone, Default)]
struct Rows {
    a: Vec<f64>,
    b: Vec<f64>,
}

impl Rows {
    /// `weight (d . (jet k of the sample) - at) = 0`.
    fn along(&mut self, sample: &Sample, k: usize, d: Vec3, at: f64, weight: f64) {
        let of = |j: &[Vec3; 6]| j.get(k).map_or(0.0, |x| x.dot(d));
        self.a.extend(sample.moves.iter().map(|m| weight * of(m)));
        self.b.push(weight * (at - of(&sample.fixed)));
    }

    /// The same in fewer rows: the triangle of them all, without their part no unknown moves.
    fn reduced(&self, unknowns: usize) -> Option<Self> {
        let wide = self.a.chunks(unknowns).zip(&self.b);
        let wide = wide
            .flat_map(|(a, b)| a.iter().chain([b]).copied())
            .collect();
        let wide = Matrix::from_row_major(self.b.len(), unknowns + 1, wide).ok()?;
        let r = triangular_factor(&wide)?;
        let mut out = Self::default();
        for row in r.as_slice().chunks(unknowns + 1).take(unknowns) {
            let (b, a) = row.split_last()?;
            out.a.extend(a);
            out.b.push(*b);
        }
        Some(out)
    }
}

/// The fits one pass has made, each by the section it is of, which says the setback too: a part's
/// corners are often one corner in several places, and in its own coordinates the fit is the same.
#[derive(Default)]
pub(crate) struct CornerFits(Vec<KeptFit>);

struct KeptFit {
    section: Vec<[f64; 4]>,
    fitted: Option<Fitted>,
    /// The work it took, which each corner that takes it is charged.
    work: u64,
}

/// How far, over the distance at which the rounds start, two corners of one fit may differ: the
/// rounding of their places, far within the fit's own distance from the formula.
const ONE_FIT: f64 = 1e-11;

impl CornerFits {
    /// The fit of `corner`, made where none of its section and setback is kept.
    fn of(&mut self, corner: &Square, work: &mut Work<'_>) -> Result<Option<&Fitted>, FillError> {
        let same = |kept: &[[f64; 4]]| {
            kept.len() == corner.section.len()
                && kept
                    .iter()
                    .flatten()
                    .zip(corner.section.iter().flatten())
                    .all(|(a, b)| (a - b).abs() <= ONE_FIT)
        };
        let at = if let Some(at) = self.0.iter().position(|kept| same(&kept.section)) {
            work.units(self.0.get(at).map_or(0, |kept| kept.work))?;
            at
        } else {
            let before = work.budget.used();
            let fitted = corner.fit(work)?;
            self.0.push(KeptFit {
                section: corner.section.clone(),
                fitted,
                work: work.budget.used() - before,
            });
            self.0.len() - 1
        };
        Ok(self.0.get(at).and_then(|kept| kept.fitted.as_ref()))
    }
}

/// The first setback patch and the first interior part in the corner's coordinates.
struct Fitted {
    setback: HomNet,
    part: HomNet,
}

/// A square corner of three alike rounds in its own coordinates: distances from the planes over
/// that at which the rounds start on them.
struct Square {
    /// Where the planes meet.
    vertex: Point3,
    /// What a coordinate of 1 adds to the vertex.
    axes: [Vec3; 3],
    /// The distance at which the rounds start on the planes.
    unit: f64,
    /// The first round's end section, as homogeneous distances from its own plane, the next and
    /// the third.
    section: Vec<[f64; 4]>,
    setback: f64,
    wall: Wall,
}

/// The first round's edge runs along the third axis, and so on round.
fn turned<T: Copy>([a, b, c]: [T; 3], by: usize) -> [T; 3] {
    match by % 3 {
        0 => [a, b, c],
        1 => [c, a, b],
        _ => [b, c, a],
    }
}

impl Square {
    fn of(sides: &[FillSide]) -> Result<Option<Self>, FillError> {
        let [s0, s1, s2] = sides else {
            return Ok(None);
        };
        let faces = [s0.face, s1.face, s2.face];
        let [n0, n1, n2] = faces.map(|f| f.normal);
        let square = [n0.dot(n1), n1.dot(n2), n2.dot(n0)];
        if !square.iter().all(|x| x.abs() <= ALIKE) {
            return Ok(None);
        }
        let det = n0.cross(n1).dot(n2);
        let duals = [n1.cross(n2) / det, n2.cross(n0) / det, n0.cross(n1) / det];
        let vertex = faces.iter().zip(duals).fold(Point3::ORIGIN, |p, (f, d)| {
            p + d * (f.point - Point3::ORIGIN).dot(f.normal)
        });
        let Some(&[x, y, z, w]) = s0.section.first() else {
            return Ok(None);
        };
        // the rounds' side of the planes, and where the first starts on its own
        let start = s1.face.distance(Point3::new(x / w, y / w, z / w));
        if !(start.abs() > 0.0) {
            return Ok(None);
        }
        let first_weight = w;
        // a section of order 2 has the degree 7 or 8, and the patch has room for 4 more
        // ([`Square::slower`]); one of a higher order has not
        if s0.section.len() + 4 > DEGREE + 1 {
            return Ok(None);
        }
        let mut alike: Option<Vec<[f64; 4]>> = None;
        for (m, side) in sides.iter().enumerate() {
            let [own, next, third] = turned(faces, 3 - m);
            // along the edge toward the corner the third distance falls
            if !((side.toward.dot(third.normal) * start.signum() + 1.0).abs() <= ALIKE) {
                return Ok(None);
            }
            let section: Vec<[f64; 4]> = side
                .section
                .iter()
                .map(|&[x, y, z, w]| {
                    let off = |f: FacePlane| {
                        let o = f.point - Point3::ORIGIN;
                        (Vec3::new(x, y, z) - o * w).dot(f.normal) / (start * first_weight)
                    };
                    [off(own), off(next), off(third), w / first_weight]
                })
                .collect();
            // the same from either end, and the same as the others
            let back = section.iter().rev().map(|&[a, b, c, w]| [b, a, c, w]);
            let same =
                |a: [f64; 4], b: [f64; 4]| a.iter().zip(b).all(|(a, b)| (a - b).abs() <= ALIKE);
            let symmetric = section.iter().zip(back).all(|(&a, b)| same(a, b));
            let as_first = alike.as_ref().is_none_or(|first| {
                first.len() == section.len()
                    && first.iter().zip(&section).all(|(&a, &b)| same(a, b))
            });
            if !(symmetric && as_first) {
                return Ok(None);
            }
            alike.get_or_insert(section);
        }
        let section = alike.ok_or(defect("a corner's section"))?;
        let Some(&[_, _, setback, _]) = section.first() else {
            return Ok(None);
        };
        let [least, most] = SETBACKS;
        if !(setback >= least - ALIKE && setback <= most + ALIKE) {
            return Ok(None);
        }
        let flat: Vec<Triple> = section.iter().map(|&[b, a, _, w]| [a, b, w]).collect();
        Ok(Wall::of(&flat).map(|wall| Self {
            vertex,
            axes: duals.map(|d| d * start),
            unit: start.abs(),
            section,
            setback,
            wall,
        }))
    }

    /// The size of the planes' outlines over the rounds'.
    fn size(&self) -> f64 {
        self.setback - 1.0
    }

    /// The point of the surface toward which `p` lies from the point at the setback from all three
    /// planes, and the surface's unit normal there.
    fn seen(&self, p: Vec3) -> (Vec3, Vec3) {
        let from = Vec3::new(self.setback, self.setback, self.setback);
        let ray = p - from;
        let along = root([0.0, 4.0], 1.0, |t| {
            let p = (from + ray * t).to_array();
            if p.iter().any(|&x| x < 0.0) {
                // past a plane is outside, however far
                return [1.0, 0.0];
            }
            let (sum, slope) = self.wall.field(p, self.size());
            [sum - 1.0, slope.dot(ray)]
        });
        let at = from + ray * along;
        let [a, b, c] = at.to_array().map(|x| x.max(0.0));
        let (_, slope) = self.wall.field([a, b, c], self.size());
        // on a plane's kept part the sum is level
        let normal = slope.normalized().filter(|_| slope.length() > 1e-6);
        let flat = if a <= b && a <= c {
            -Vec3::X
        } else if b <= c {
            -Vec3::Y
        } else {
            -Vec3::Z
        };
        (at, normal.map_or(flat, scx_num::math::UnitVec3::as_vec))
    }

    /// Half the outline of a plane's kept part at the rounds' size, from a round's end to the
    /// middle: its speed at the start, and its speed and second derivative at the middle, of the
    /// quintic nearest to the flat section.
    fn outline(&self) -> Option<Triple> {
        let bases: Vec<Vec<f64>> = (1..48)
            .map(|i| {
                let [value, ..] = basis(ACROSS, f64::from(i) / 48.0);
                value
            })
            .collect();
        let miss = |z: Triple| -> Vec<f64> {
            let points = self.outline_points(z);
            bases
                .iter()
                .map(|b| {
                    let of = |c: usize| -> f64 {
                        let terms = b.iter().zip(&points);
                        terms.map(|(b, p)| b * p.get(c).unwrap_or(&0.0)).sum()
                    };
                    let (x, y) = (of(0), of(1));
                    x.min(y) - self.wall.low.at((x - y).abs())[0]
                })
                .collect()
        };
        let size = |miss: &[f64]| miss.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        let mut best: Option<(f64, Triple)> = None;
        for share in [1.0, 0.6, 0.35, 0.2] {
            let mut z = [1.2, 0.72 * share, 1.3 * share * share];
            for _ in 0..40 {
                let here = miss(z);
                let columns: Vec<Vec<f64>> = (0..3)
                    .map(|k| {
                        let mut moved = z;
                        if let Some(x) = moved.get_mut(k) {
                            *x += 1e-6;
                        }
                        let there = miss(moved);
                        there
                            .iter()
                            .zip(&here)
                            .map(|(a, b)| (a - b) / 1e-6)
                            .collect()
                    })
                    .collect();
                let mut rows = Rows::default();
                for (i, m) in here.iter().enumerate() {
                    rows.a
                        .extend(columns.iter().map(|c| c.get(i).unwrap_or(&0.0)));
                    rows.b.push(-m);
                }
                // short steps where the three are near to dependent
                for k in 0..3 {
                    rows.a
                        .extend((0..3).map(|j| if j == k { 2e-4 } else { 0.0 }));
                    rows.b.push(0.0);
                }
                let step = solved(&rows, 3)?;
                for (z, d) in z.iter_mut().zip(&step) {
                    *z += d;
                }
                if size(&step) <= 1e-12 {
                    break;
                }
            }
            let off = size(&miss(z));
            let [start, middle, _] = z;
            if start > 0.0 && middle > 0.0 && best.is_none_or(|(b, _)| off < b) {
                best = Some((off, z));
            }
        }
        best.filter(|(off, _)| *off < 1e-2).map(|(_, z)| z)
    }

    /// The control points of [`Square::outline`], as distances from the plane's two neighbours.
    fn outline_points(&self, [start, middle, turn]: Triple) -> [[f64; 2]; 6] {
        let [m, _] = self.wall.low.at(0.0);
        let (step, bend) = (FRAC_1_SQRT_2 * middle / 5.0, FRAC_1_SQRT_2 * turn / 20.0);
        [
            [0.0, 1.0],
            [0.0, 1.0 - start / 5.0],
            [0.0, 1.0 - 2.0 * start / 5.0],
            [m - 2.0 * step + bend, m + 2.0 * step + bend],
            [m - step, m + step],
            [m, m],
        ]
    }

    /// What makes the round run into the setback patch slower between the planes than on them, as
    /// moves of the patch's net, of degree `q` along the round's section: the round is straight
    /// that way, so the patch meets it to order 2 at any speed that differs from one point of
    /// the section to the next. By `4 v (1 - v)` and its square.
    fn slower(&self, q: usize) -> Result<Vec<Vec<f64>>, FillError> {
        let weights = self.section.iter().map(|h| h[3]).collect();
        let last = self.section.len().saturating_sub(1);
        let weights = Bernstein2::new(0, last, weights).map_err(algebra)?;
        let bump = Bernstein2::new(0, 2, vec![0.0, 2.0, 0.0]).map_err(algebra)?;
        let once = weights.mul(&bump).map_err(algebra)?;
        let twice = once.mul(&bump).map_err(algebra)?;
        let mut out = Vec::new();
        for f in [once, twice] {
            let f = f.elevate(0, q).map_err(algebra)?;
            let mut net = vec![0.0; q + 1];
            for times in [1.0, 2.0] {
                net.extend(f.coefficients().iter().map(|x| times / 5.0 * x));
            }
            net.resize((ACROSS + 1) * (q + 1), 0.0);
            out.push(net);
        }
        Ok(out)
    }

    /// The first setback patch and the first interior part in the corner's coordinates, moved by
    /// the unknowns left once the outlines are met; `None` where they cannot be.
    fn movable(&self, speeds: Triple) -> Result<Option<[Movable; 2]>, FillError> {
        let size = self.size();
        let [start, middle, turn] = speeds.map(|x| x * size);
        let outline = self
            .outline_points(speeds)
            .map(|p| p.map(|x| 1.0 + size * x));
        // the domain's fields: the map's own scale is that of the outlines' middles
        let [.., [centre, _]] = outline;
        let scale = sqrt(3.0) / (SQRT_2 * centre);
        let mut ngon = Polygon::new(3);
        for (field, (bend, corner)) in ngon
            .fields
            .iter_mut()
            .zip(ngon.bends.iter_mut().zip(&ngon.corners))
        {
            *field *= middle * scale / field.length();
            *bend = (*corner - Point2::ORIGIN) * (turn * scale);
        }
        let row = |times: f64| -> Vec<[f64; 4]> {
            let along = times * start / 5.0;
            let points = self.section.iter();
            points
                .map(|&[a, b, c, w]| [a, b, c - along * w, w])
                .collect()
        };
        let rows = [row(0.0), row(1.0), row(2.0)];
        let rows = [rows.clone(), rows.clone(), rows];
        let all = maps(&rows, &ngon, DEGREE)?;
        let (Some(first), Some(part)) = (all.first(), all.get(3)) else {
            return Err(defect("a corner's patches"));
        };
        let terms = terms(DEGREE);
        let [mut first, mut part] = [first, part].map(|map| Movable {
            fixed: map.fixed.clone(),
            moves: terms.iter().map(|t| combined(map, t)).collect(),
        });
        for slower in self.slower(first.fixed.q)? {
            first.moves.push([Vec::new(), Vec::new(), slower]);
            part.moves.push([const { Vec::new() }; 3]);
        }
        // the outline: on the plane three columns deep, and its own points
        let q = first.fixed.q;
        let (mut a, mut b) = (Vec::new(), Vec::new());
        let mut meet = |c: usize, i: usize, at: f64| {
            let of = |m: &[Vec<f64>; 3]| m.get(c).and_then(|m| m.get(i)).copied();
            a.extend(first.moves.iter().map(|m| of(m).unwrap_or(0.0)));
            b.push(at);
        };
        for (r, [near, far]) in outline.into_iter().enumerate().skip(ACROSS - 2) {
            let place = r * (q + 1);
            for column in 0..3 {
                meet(0, place + column, 0.0);
            }
            meet(1, place, near);
            meet(2, place, far);
        }
        let a = Matrix::from_row_major(b.len(), first.moves.len(), a);
        let a = a.map_err(|_| defect("a corner's outline"))?;
        let Some(free) = affine_solutions(&a, &b, 1e-9) else {
            return Ok(None);
        };
        Ok((!free.directions.is_empty()).then(|| [first.along(&free), part.along(&free)]))
    }

    /// The two patches that stand for all six, fitted (module docs).
    fn fit(&self, work: &mut Work<'_>) -> Result<Option<Fitted>, FillError> {
        let Some(speeds) = self.outline() else {
            return Ok(None);
        };
        let Some(patches) = self.movable(speeds)? else {
            return Ok(None);
        };
        let [first, part] = &patches;
        let unknowns = first.moves.len();
        let mut samples = Vec::new();
        let steps = f64::from(SAMPLES);
        let middle = |i: u32| (f64::from(i) + 0.5) / steps;
        for i in 0..SAMPLES {
            for j in 0..SAMPLES {
                // half of each patch: it is its own mirror image
                samples.push(first.sample(middle(i), 0.5 * middle(j)));
                if j <= i {
                    samples.push(part.sample(middle(i), middle(j)));
                }
            }
        }
        let axes = [Vec3::X, Vec3::Y, Vec3::Z];
        let mut energy = Rows::default();
        for s in &samples {
            for (k, weight) in [(3, 1.0), (4, SQRT_2), (5, 1.0)] {
                for d in axes {
                    energy.along(s, k, d, 0.0, weight);
                }
            }
        }
        let Some(energy) = energy.reduced(unknowns) else {
            return Ok(None);
        };
        let bending = |weight: f64| Rows {
            a: energy.a.iter().map(|x| x * weight).collect(),
            b: energy.b.iter().map(|x| x * weight).collect(),
        };
        let Some(mut y) = solved(&energy, unknowns) else {
            return Ok(None);
        };
        let walls = Walls::of(&patches, unknowns)?;
        let [start, finish] = STEPS;
        let [bend, near, slope, stay] = WEIGHTS;
        for step in 0..start + finish {
            work.unit()?;
            let mut rows = bending(bend);
            for s in &samples {
                let [p, du, dv, ..] = s.at(&y);
                let (at, normal) = self.seen(p);
                if step < start {
                    for d in axes {
                        rows.along(s, 0, d, at.dot(d), near);
                    }
                    continue;
                }
                rows.along(s, 0, normal, at.dot(normal), near);
                for (k, d) in [(1, du), (2, dv)] {
                    // not by the unit tangent of a slow one: that would be met by slowing down
                    rows.along(s, k, normal, 0.0, slope / d.length().max(1.0));
                }
                for d in axes {
                    rows.along(s, 0, d, p.dot(d), stay);
                }
            }
            let next = if step < start {
                solved(&rows, unknowns)
            } else {
                walls.solved(&rows)?
            };
            let Some(next) = next else {
                return Ok(None);
            };
            y = next;
        }
        let [mut setback, part] = patches.map(|p| p.at(&y));
        // the columns on the planes, to the last bit
        let q = setback.q;
        for row in setback.pts.chunks_mut(q + 1).skip(ACROSS - 2) {
            for h in row.iter_mut().take(3) {
                h[0] = 0.0;
            }
            for h in row.iter_mut().rev().take(3) {
                h[1] = 0.0;
            }
        }
        Ok(Some(Fitted { setback, part }))
    }

    /// The six patches in space.
    fn nets(&self, sides: &[FillSide], fitted: &Fitted) -> Result<Vec<HomNet>, FillError> {
        let origin = self.vertex - Point3::ORIGIN;
        let placed = |net: &HomNet, m: usize| {
            let place = |&[a, b, c, w]: &[f64; 4]| {
                let at = self.axes.iter().zip(turned([a, b, c], m));
                let [x, y, z] = at.fold(origin * w, |p, (d, x)| p + *d * x).to_array();
                [x, y, z, w]
            };
            HomNet {
                p: net.p,
                q: net.q,
                pts: net.pts.iter().map(place).collect(),
            }
        };
        let mut out = Vec::with_capacity(6);
        for (m, side) in sides.iter().enumerate() {
            let mut net = placed(&fitted.setback, m);
            // the round's own rows, not their image through the corner's coordinates: its end
            // section, moved on along the edge
            let first = side.section.first().map_or(1.0, |h| h[3]);
            let section: Vec<_> = side.section.iter().map(|h| h.map(|x| x / first)).collect();
            let section = raised(&section, net.q)?;
            let rows = fitted.setback.pts.chunks(net.q + 1);
            let ends = rows.clone().next().unwrap_or_default();
            for (row, own) in net.pts.chunks_mut(net.q + 1).zip(rows).take(ACROSS - 2) {
                for (((h, own), end), &[x, y, z, w]) in
                    row.iter_mut().zip(own).zip(ends).zip(&section)
                {
                    let d = side.toward * ((end[2] - own[2]) * self.unit);
                    *h = [x + d.x, y + d.y, z + d.z, w];
                }
            }
            out.push(net);
        }
        out.extend((0..3).map(|m| placed(&fitted.part, m)));
        Ok(out)
    }
}

impl Movable {
    /// The patch over the solutions of its conditions: one unknown a direction.
    fn along(&self, free: &AffineSolutions) -> Self {
        let sum = |x: &[f64], c: usize, out: &mut dyn Iterator<Item = &mut f64>| {
            for (i, o) in out.enumerate() {
                let of = |m: &[Vec<f64>; 3]| m.get(c).and_then(|m| m.get(i)).copied();
                let terms = self.moves.iter().zip(x);
                *o += terms.map(|(m, x)| x * of(m).unwrap_or(0.0)).sum::<f64>();
            }
        };
        let mut fixed = self.fixed.clone();
        for c in 0..3 {
            let mut column = fixed.pts.iter_mut().filter_map(|h| h.get_mut(c));
            sum(&free.origin, c, &mut column);
        }
        let count = fixed.pts.len();
        let moves = free.directions.iter().map(|d| {
            [0, 1, 2].map(|c| {
                let mut out = vec![0.0; count];
                sum(d, c, &mut out.iter_mut());
                out
            })
        });
        Self {
            fixed,
            moves: moves.collect(),
        }
    }

    fn sample(&self, u: f64, v: f64) -> Sample {
        let part = |c: usize| -> Vec<f64> {
            let h = self.fixed.pts.iter();
            h.map(|h| h.get(c).copied().unwrap_or(0.0)).collect()
        };
        let [bu, bv] = [basis(self.fixed.p, u), basis(self.fixed.q, v)];
        let jets = Jets::new(&bu, &bv, &part(3));
        let of = |nets: [&[f64]; 3]| {
            let [x, y, z] = nets.map(|n| jets.of(n));
            let mut out = [Vec3::ZERO; 6];
            for (o, ((x, y), z)) in out.iter_mut().zip(x.into_iter().zip(y).zip(z)) {
                *o = Vec3::new(x, y, z);
            }
            out
        };
        Sample {
            fixed: of([&part(0), &part(1), &part(2)]),
            moves: self.moves.iter().map(|[x, y, z]| of([x, y, z])).collect(),
        }
    }

    fn at(&self, y: &[f64]) -> HomNet {
        let mut net = self.fixed.clone();
        for (m, &y) in self.moves.iter().zip(y) {
            for (c, m) in m.iter().enumerate() {
                for (h, m) in net.pts.iter_mut().zip(m) {
                    if let Some(h) = h.get_mut(c) {
                        *h += y * m;
                    }
                }
            }
        }
        net
    }
}

/// The conditions that keep the control points on the rounds' side of the planes.
struct Walls {
    rows: Matrix,
    least: Vec<f64>,
}

impl Walls {
    /// The first plane's: the corner's symmetry gives the others'.
    fn of(patches: &[Movable; 2], unknowns: usize) -> Result<Self, FillError> {
        let (mut rows, mut least) = (Vec::new(), Vec::new());
        for patch in patches {
            for (i, h) in patch.fixed.pts.iter().enumerate() {
                let row = patch.moves.iter();
                let row = row.map(|[m, ..]| m.get(i).copied().unwrap_or(0.0));
                let row: Vec<f64> = row.collect();
                // a point no unknown moves lies on the plane or where the round has it
                if row.iter().any(|x| x.abs() > 1e-9) {
                    rows.extend(row);
                    least.push(-h[0]);
                }
            }
        }
        let rows = Matrix::from_row_major(least.len(), unknowns, rows);
        let rows = rows.map_err(|_| defect("a corner's planes"))?;
        Ok(Self { rows, least })
    }

    /// The least squares of `rows` within the conditions; `None` where there is none.
    fn solved(&self, rows: &Rows) -> Result<Option<Vec<f64>>, FillError> {
        let n = self.rows.num_columns();
        let (mut square, mut slope) = (vec![0.0; n * n], vec![0.0; n]);
        for (row, b) in rows.a.chunks(n).zip(&rows.b) {
            for ((s, line), &x) in slope.iter_mut().zip(square.chunks_mut(n)).zip(row) {
                *s -= x * b;
                for (s, &y) in line.iter_mut().zip(row) {
                    *s += x * y;
                }
            }
        }
        let square = Matrix::from_row_major(n, n, square);
        let square = square.map_err(|_| defect("a corner's programme"))?;
        let walls = DenseRows::new(&self.rows, &self.least);
        let walls = walls.ok_or(defect("a corner's planes"))?;
        let solve = dual_qp(&square, &slope, &walls, graph::QP_TOL);
        match solve.map_err(|_| defect("a corner's programme"))?.outcome {
            QpOutcome::Solved(y) => Ok(Some(y)),
            QpOutcome::Infeasible { .. } | QpOutcome::NotDefinite => Ok(None),
        }
    }
}

fn solved(rows: &Rows, unknowns: usize) -> Option<Vec<f64>> {
    let a = Matrix::from_row_major(rows.b.len(), unknowns, rows.a.clone()).ok()?;
    least_squares(&a, &rows.b, 1e-13)
}

/// What each monomial's net adds under the coefficients `term`, a coordinate at a time.
fn combined(map: &PatchMap, term: &[Vec<f64>; 3]) -> [Vec<f64>; 3] {
    term.each_ref().map(|term| {
        let mut out = vec![0.0; map.fixed.pts.len()];
        for (add, &c) in map.adds.iter().zip(term) {
            if c != 0.0 {
                for (o, a) in out.iter_mut().zip(add) {
                    *o += c * a;
                }
            }
        }
        out
    })
}

/// The maps of the plane into space, of degree at most `d`, that take each symmetry of the
/// triangle to the change of places of the three planes: each as its three coordinates'
/// coefficients over [`monomials`]. With `z = x + i y` they are the products of `|z|^2` and
/// `Re z^3` by 1 along the diagonal, and by `z` and `conj(z)^2` across it.
fn terms(d: usize) -> Vec<[Vec<f64>; 3]> {
    // a polynomial by its power of x, then of y
    type Poly = Vec<Vec<f64>>;
    // a coefficient, a power of x and one of y
    type Term = (f64, usize, usize);
    type Part<'a> = (&'a [Term], Triple);
    let zero = || vec![vec![0.0; d + 1]; d + 1];
    let times = |a: &Poly, b: &[Term]| {
        let mut out = zero();
        for (i, row) in a.iter().enumerate() {
            for (j, &x) in row.iter().enumerate() {
                for &(c, m, n) in b {
                    if let Some(o) = out.get_mut(i + m).and_then(|r| r.get_mut(j + n)) {
                        *o += c * x;
                    }
                }
            }
        }
        out
    };
    let (third, sixth) = (1.0 / sqrt(3.0), 1.0 / sqrt(6.0));
    let along = [third; 3];
    let first = [-2.0 * sixth, sixth, sixth];
    let second = [0.0, -FRAC_1_SQRT_2, FRAC_1_SQRT_2];
    let one = [(1.0, 0, 0)];
    let (x, y) = ([(1.0, 1, 0)], [(1.0, 0, 1)]);
    let (re, im) = ([(1.0, 2, 0), (-1.0, 0, 2)], [(-2.0, 1, 1)]);
    let mut out = Vec::new();
    let mut cubes = zero();
    if let Some(c) = cubes.first_mut().and_then(|r| r.first_mut()) {
        *c = 1.0;
    }
    for j in 0..=d / 3 {
        let mut power = cubes.clone();
        for i in 0..=(d - 3 * j) / 2 {
            let low = 3 * j + 2 * i;
            let mut term = |parts: &[Part<'_>]| {
                let parts: Vec<_> = parts.iter().map(|(p, e)| (times(&power, p), e)).collect();
                out.push([0, 1, 2].map(|c| {
                    let of = |(a, b): (usize, usize)| -> f64 {
                        let part = parts.iter().map(|(p, e)| {
                            let x = p.get(a).and_then(|r| r.get(b)).unwrap_or(&0.0);
                            x * e.get(c).unwrap_or(&0.0)
                        });
                        part.sum()
                    };
                    monomials(d).map(of).collect()
                }));
            };
            term(&[(&one, along)]);
            if low < d {
                term(&[(&x, first), (&y, second)]);
            }
            if low + 2 <= d {
                term(&[(&re, first), (&im, second)]);
            }
            power = times(&power, &[(1.0, 2, 0), (1.0, 0, 2)]);
        }
        cubes = times(&cubes, &[(1.0, 3, 0), (-3.0, 1, 2)]);
    }
    out
}

#[cfg(test)]
mod tests;
