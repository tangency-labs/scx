// Written for solidcorex. Apache-2.0.
//! IGES restated as a STEP exchange (the pin's `iges_to_step`), read by [`scx_step::import`].
//!
//! Ported from the pin's `iges_in.rs`:
//!
//! - **B-rep solids** (186 over 514 shells, 510 faces, 508 loops, 504 edge lists and 502 vertex
//!   lists) keep their topology: each face's loops become edge loops on its surface, edges
//!   shared through an edge list are one edge, and a face whose sense or shell sense says so is
//!   turned. Faces are then oriented so every shared edge is used once each way.
//! - **Free shells** (514 no 186 holds, as [`crate::write_bodies`] writes a sheet, form 2) are
//!   read the same way, as a surface model, or a solid where the shell closes (PF3088; the pin
//!   reads only 186).
//! - **Trimmed surfaces** (144 over 142 curves on a surface, 143 over 141 boundaries, and bare
//!   128 B-spline surfaces nothing else refers to) are sewn: piece ends within the file's
//!   tolerance are one vertex, near misses up to [`MAX_TRIM_GAP`] close onto the vertex most
//!   pieces agree on, and faces that share edges become one shell (a solid when it closes, a
//!   surface model when not).
//! - **Geometry**: lines (110), arcs (100), composites (102), canonical ellipses (104 form 1),
//!   rational B-splines (126, 128), planes (108, 190), the analytic surfaces 192 to 198,
//!   revolutions (120) and extrusions (122), each placed by its transformation chain (124) and
//!   in millimetres. A matrix written with few digits, or in single precision, is the motion it
//!   comes from, taken once for all it places: a stretch no larger than what its digits leave open
//!   is not told from one.
//!
//! What a file holds that is not read (an entity type, a broken face) is skipped and named in
//! [`Translated::skipped`], as the pin warns; the file is refused only when nothing reads.
//! - **Assemblies** (groups 402, subfigure definitions 308 and instances 408) become products
//!   and placed occurrences ([`assembly`], KS-64): each definition's solids and surfaces are its
//!   product's shape, sewn within the definition, and [`scx_step::ProductTree`] places them.
//! - **Colours** (PF1643): a face's (510, 144, 143 or bare 128) or a solid's (186) colour,
//!   its directory entry's colour number (1 to 8, the specification's black, red, green, blue,
//!   yellow, magenta, cyan and white) or a colour definition (314, percentages and its name)
//!   it points to, styles the restated face or solid (`STYLED_ITEM`, written by
//!   [`scx_step::write::style`]); [`scx_step::presentation::presentation`] reads them back by
//!   entity, and [`scx_step::Built::faces`] maps a face entity to its face.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_base::union_find;
use scx_brep::op::Cx;
use scx_num::expansion::{Expansion, cross3, dot3};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_p21::exchange::{Exchange, FileDescription, FileName, Header, Instance, Param, Record};
use scx_p21::part42::geom::{
    Axis1, BSplineCurve, BSplineSurface, Curve, CurveForm, KnotSpec, Logical, Placement, Surface,
    SurfaceForm, Vector,
};
use scx_p21::part42::write as p42;
use scx_p21::{P21Error, Writer};
use scx_step::write::Colour;
use scx_step::{Import, ReadOptions};

use crate::error::{IgesError, Malformed};
use crate::file::{Entity, File, MAX_ENTITIES, UnitNote, same_scale};

mod assembly;
mod rounded;

type V3 = [f64; 3];
type R<T> = Result<T, IgesError>;
/// A B-spline surface's (k1, k2, m1, m2, s knots, t knots).
type SplineSize = (usize, usize, usize, usize, Vec<f64>, Vec<f64>);

/// What solidcore's files have for a preprocessor ([`crate::Global::preprocessor`]).
const SOLIDCORE: &str = "SolidCraft IGES 5.3";

/// The deepest nesting of transformations and composite curves followed.
const MAX_DEPTH: usize = 32;
/// The longest list (faces, loops, edges, control points) read from one entity.
const MAX_LIST: usize = 1_000_000;
/// The most entities visited and segments made while expanding curves.
const MAX_CURVE_WORK: usize = 4 * MAX_ENTITIES;
/// The rounding a placed shape may have, over its size.
const ROUNDING: f64 = 1e-12;
/// Gaps between the pieces of a trim loop wider than this (mm) are left open: past it, the ends
/// may be different corners of the model rather than one corner written loosely.
pub const MAX_TRIM_GAP: f64 = 0.1;
/// ...and a gap must also be at most this share of the shorter piece on either side.
const MAX_TRIM_GAP_SHARE: f64 = 0.05;

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn mul(a: V3, k: f64) -> V3 {
    [a[0] * k, a[1] * k, a[2] * k]
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
/// `a` divided by the power of two of its largest part, and that power: the squares and products
/// of what is left are numbers whatever the size of `a`, and no digit is lost or changed.
fn sized(a: V3) -> (V3, f64) {
    let k = power_of_two(a.into_iter().fold(0.0, |m: f64, x| m.max(x.abs())));
    (a.map(|x| x / k), k)
}
/// The power of two at or below `x`, for a positive number that is not subnormal; 1 for any other.
fn power_of_two(x: f64) -> f64 {
    if x.is_normal() {
        f64::from_bits(x.abs().to_bits() & (0x7ff << 52))
    } else {
        1.0
    }
}
/// The power that `k`, a [`power_of_two`], is of two.
fn exponent(k: f64) -> i32 {
    i32::try_from(k.to_bits() >> 52).map_or(0, |e| e - 1023)
}
fn norm(a: V3) -> f64 {
    let (a, k) = sized(a);
    dot(a, a).sqrt() * k
}
fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn unit(a: V3) -> Option<V3> {
    let (a, _) = sized(a);
    let n = dot(a, a).sqrt();
    (n > 0.0 && n.is_finite()).then(|| mul(a, 1.0 / n))
}
/// Any direction square to `z`.
fn perp(z: V3) -> V3 {
    let a = if z[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    unit(sub(a, mul(z, dot(a, z)))).unwrap_or([1.0, 0.0, 0.0])
}

/// A 3×4 affine map (IGES 124), rows `[R | t]`.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Xf([[f64; 4]; 3]);

impl Xf {
    const ID: Xf = Xf([
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
    ]);
    fn point(&self, p: V3) -> V3 {
        let r = |m: &[f64; 4]| m[0] * p[0] + m[1] * p[1] + m[2] * p[2] + m[3];
        [r(&self.0[0]), r(&self.0[1]), r(&self.0[2])]
    }
    fn dir(&self, d: V3) -> V3 {
        let r = |m: &[f64; 4]| m[0] * d[0] + m[1] * d[1] + m[2] * d[2];
        [r(&self.0[0]), r(&self.0[1]), r(&self.0[2])]
    }
    /// This map after `inner`.
    fn then(&self, inner: &Xf) -> Xf {
        let [b0, b1, b2] = &inner.0;
        let row = |r: &[f64; 4]| {
            [
                r[0] * b0[0] + r[1] * b1[0] + r[2] * b2[0],
                r[0] * b0[1] + r[1] * b1[1] + r[2] * b2[1],
                r[0] * b0[2] + r[1] * b1[2] + r[2] * b2[2],
                r[0] * b0[3] + r[1] * b1[3] + r[2] * b2[3] + r[3],
            ]
        };
        Xf([row(&self.0[0]), row(&self.0[1]), row(&self.0[2])])
    }
    /// The images of the three axes' directions.
    fn columns(&self) -> [V3; 3] {
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|d| self.dir(d))
    }
    /// Whether the map mirrors.
    fn mirrors(&self) -> bool {
        self.det().0 < 0.0
    }
    /// The determinant, as a number and the power of two it is to be multiplied by: it need not
    /// be a number itself, nor the products it is made of. Each column and then each row is first
    /// divided by the power of two of its largest entry. Where the products nearly cancel, what is
    /// left of them in doubles can be nothing or have the wrong sign, and they are taken exactly,
    /// but for a product below the least double.
    fn det(&self) -> (f64, i32) {
        let mut power = 0;
        let mut whole = |v: V3| {
            let (v, k) = sized(v);
            power += exponent(k);
            v
        };
        let [[xa, xb, xc], [ya, yb, yc], [za, zb, zc]] = self.columns().map(&mut whole);
        let rows = [[xa, ya, za], [xb, yb, zb], [xc, yc, zc]];
        let [a, b, c] = rows.map(&mut whole);
        let det = dot(a, cross(b, c));
        let ([b0, b1, b2], [c0, c1, c2]) = (b.map(f64::abs), c.map(f64::abs));
        let products = [b1 * c2 + b2 * c1, b2 * c0 + b0 * c2, b0 * c1 + b1 * c0];
        let all = dot(a.map(f64::abs), products);
        if !all.is_finite() || (all > 1e-200 && det.abs() > 1e-3 * all) {
            return (det, power);
        }
        let [a, b, c] = [a, b, c].map(|v| v.map(Expansion::of));
        let det = dot3(&a, &cross3(&b, &c)).quotient(&Expansion::of(1.0));
        (det, power)
    }
    /// The length scale (cube root of the determinant's size).
    fn scale(&self) -> f64 {
        let (det, power) = self.det();
        let two = |k: i32| fmath::powi(2.0, k);
        fmath::cbrt(det.abs() * two(power.rem_euclid(3))) * two(power.div_euclid(3))
    }
    /// The definition plane once placed, for a circle or an ellipse in it.
    fn conic(&self) -> Option<Conic> {
        let (x, y) = (self.dir([1.0, 0.0, 0.0]), self.dir([0.0, 1.0, 0.0]));
        // Over the size of the larger one: the square of a scale need not be a number.
        let k = power_of_two(x.into_iter().chain(y).fold(0.0, |m: f64, v| m.max(v.abs())));
        let area = cross(mul(x, 1.0 / k), mul(y, 1.0 / k));
        let (axis, along) = (unit(area)?, unit(x)?);
        let scale = norm(area).sqrt() * k;
        Some(Conic {
            axis,
            along,
            scale,
            off: [
                norm(sub(x, mul(along, scale))),
                norm(sub(y, mul(cross(axis, along), scale))),
            ],
        })
    }
    /// How far the map is from keeping shape, as a share of its scale: no length changes by more
    /// than this against the scale. 0 for a turn, a mirror, one scale and shifts; infinite for a
    /// map that flattens or changes lengths by about a tenth or more.
    fn strain(&self) -> f64 {
        let k = self.scale();
        if !(k > 0.0 && k.is_finite() && k.recip().is_finite()) {
            return f64::INFINITY;
        }
        let [a, b, c] = self.columns().map(|v| mul(v, 1.0 / k));
        // The squares of the three stretches, less 1, are together no more than this.
        let own = [a, b, c].map(|v| dot(v, v) - 1.0);
        let mixed = [dot(a, b), dot(b, c), dot(c, a)];
        let off = (dot(own, own) + 2.0 * dot(mixed, mixed)).sqrt();
        if off < 0.2 {
            off / (1.0 + (1.0 - off).sqrt())
        } else {
            f64::INFINITY
        }
    }
    /// The unit normal of the image of a plane with normal `n`, on the side `n`'s own image is
    /// on. It is that image only under a map that keeps shape.
    fn normal(&self, n: V3) -> Option<V3> {
        let n = unit(n)?;
        let p = perp(n);
        let side = if self.mirrors() { -1.0 } else { 1.0 };
        let [a, b] = [unit(self.dir(p))?, unit(self.dir(cross(n, p)))?];
        unit(mul(cross(a, b), side))
    }
    fn key(&self) -> [u64; 12] {
        let [a, b, c] = &self.0;
        [
            a[0], a[1], a[2], a[3], b[0], b[1], b[2], b[3], c[0], c[1], c[2], c[3],
        ]
        .map(f64::to_bits)
    }
}

/// The image of the definition plane under a map: a circle of radius 1 in it goes to the ellipse
/// with the images of its axes for half diameters, which the circle of radius `scale` about
/// `axis` from `along` misses by no more than the sum of `off`.
struct Conic {
    /// The image plane's normal: the curve runs from the image of `+x` to that of `+y` about it,
    /// also under a map that mirrors.
    axis: V3,
    along: V3,
    scale: f64,
    /// How far each half diameter is from the one of `scale` in its place.
    off: [f64; 2],
}

/// The greatest `far` over a curve between `ends`, or more; `far` is the distance from a point or
/// a line. No bound for a curve this reader does not write.
fn reach(curve: &Curve, ends: [V3; 2], far: impl Fn(V3) -> f64) -> f64 {
    match curve {
        Curve::Line { .. } => ends.map(far).into_iter().fold(0.0, f64::max),
        Curve::Circle { position, radius } => far(position.origin) + radius,
        Curve::Ellipse {
            position,
            semi_axis_1,
            semi_axis_2,
        } => far(position.origin) + semi_axis_1.max(*semi_axis_2),
        Curve::BSpline(b) => b.points.iter().map(|p| far(*p)).fold(0.0, f64::max),
        _ => f64::INFINITY,
    }
}

/// The distance of `p` from the line through `o` along the unit `d`.
fn from_axis(p: V3, o: V3, d: V3) -> f64 {
    norm(cross(sub(p, o), d))
}

/// A rational B-spline curve (homogeneous points), evaluated by de Boor's algorithm.
#[derive(Clone, Debug)]
struct Nurbs {
    deg: usize,
    knots: Vec<f64>,
    pts: Vec<[f64; 4]>,
}

impl Nurbs {
    fn eval(&self, t: f64) -> Option<V3> {
        let h = self.eval_h(t)?;
        (h[3].abs() > 1e-300).then(|| [h[0] / h[3], h[1] / h[3], h[2] / h[3]])
    }
    /// The homogeneous point (x·w, y·w, z·w, w) at `t`.
    fn eval_h(&self, t: f64) -> Option<[f64; 4]> {
        let p = self.deg;
        let n = self.pts.len();
        if n == 0 || self.knots.len() != n + p + 1 {
            return None;
        }
        let (lo, hi) = (*self.knots.get(p)?, *self.knots.get(n)?);
        if lo.partial_cmp(&hi).is_none_or(std::cmp::Ordering::is_gt) || t.is_nan() {
            return None;
        }
        let t = t.clamp(lo, hi);
        let mut k = p;
        while k + 1 < n && self.knots.get(k + 1).is_some_and(|x| *x <= t) {
            k += 1;
        }
        let mut d: Vec<[f64; 4]> = (0..=p)
            .map(|j| self.pts.get((k + j).saturating_sub(p).min(n - 1)).copied())
            .collect::<Option<_>>()?;
        for rr in 1..=p {
            for j in (rr..=p).rev() {
                let i = k + j - p;
                let a0 = *self.knots.get(i)?;
                let a1 = *self.knots.get((i + p + 1 - rr).min(self.knots.len() - 1))?;
                let alpha = if a1 > a0 { (t - a0) / (a1 - a0) } else { 0.0 };
                let (x, y) = (*d.get(j - 1)?, *d.get(j)?);
                let l = |a: f64, b: f64| (1.0 - alpha) * a + alpha * b;
                *d.get_mut(j)? = [l(x[0], y[0]), l(x[1], y[1]), l(x[2], y[2]), l(x[3], y[3])];
            }
        }
        d.get(p).copied()
    }
    fn range(&self) -> (f64, f64) {
        (
            self.knots.get(self.deg).copied().unwrap_or(0.0),
            self.knots.get(self.pts.len()).copied().unwrap_or(0.0),
        )
    }
    /// The part from `v0` to `v1`, an entity's start and end parameters: an end past the knots'
    /// is the knots' end, one within rounding of a knot is that knot. Parameters that name no part
    /// (absent, equal, the wrong way round, or all of it) give `None`, and so do knots that are
    /// not those of a curve that can be cut.
    fn between(&self, v0: f64, v1: f64) -> Option<Nurbs> {
        /// An end is a knot within this share of the whole range: a cut beside a knot would
        /// leave a span too short to tell from none.
        const AT_KNOT: f64 = 1e-9;
        let (lo, hi) = self.range();
        let near = AT_KNOT * (hi - lo);
        let end = |v: f64| {
            let v = v.clamp(lo, hi);
            let gap = |k: &f64| (k - v).abs();
            self.knots
                .iter()
                .copied()
                .filter(|k| gap(k) <= near && (lo..=hi).contains(k))
                .min_by(|a, b| gap(a).total_cmp(&gap(b)))
                .unwrap_or(v)
        };
        if v0.is_nan() || v1.is_nan() || v0 >= v1 {
            return None;
        }
        let (a, b) = (end(v0), end(v1));
        if a >= b || (a <= lo && b >= hi) {
            return None;
        }
        let knots = KnotVector::new(self.deg, self.knots.clone()).ok()?;
        let (points, weights) = self.pts.iter().map(|h| ([h[0], h[1], h[2]], h[3])).unzip();
        let part = NurbsCurve::from_homogeneous(knots, points, weights)
            .ok()?
            .trimmed(Extent1d::new(a, b)?)
            .ok()?;
        Some(Nurbs {
            deg: part.degree(),
            knots: part.knots().to_vec(),
            pts: part
                .weighted_points()?
                .iter()
                .zip(part.weights()?)
                .map(|(p, &w)| [p[0], p[1], p[2], w])
                .collect(),
        })
    }
    /// As a STEP B-spline curve.
    fn curve(&self) -> Curve {
        let (knots, multiplicities) = knot_runs(&self.knots);
        let rational = self.pts.iter().any(|h| (h[3] - 1.0).abs() > 1e-12);
        Curve::BSpline(Box::new(BSplineCurve {
            degree: self.deg,
            points: self
                .pts
                .iter()
                .map(|h| [h[0] / h[3], h[1] / h[3], h[2] / h[3]])
                .collect(),
            weights: rational.then(|| self.pts.iter().map(|h| h[3]).collect()),
            knots,
            multiplicities,
            form: CurveForm::Unspecified,
            closed: Logical::Unknown,
            self_intersect: Logical::Unknown,
            knot_spec: KnotSpec::Unspecified,
        }))
    }
}

/// Distinct knots and their multiplicities (knots within 1e-14 relative are one).
fn knot_runs(knots: &[f64]) -> (Vec<f64>, Vec<usize>) {
    let mut ks: Vec<f64> = Vec::new();
    let mut ms: Vec<usize> = Vec::new();
    for &k in knots {
        match (ks.last(), ms.last_mut()) {
            (Some(&l), Some(m)) if (k - l).abs() <= 1e-14 * (1.0 + k.abs()) => *m += 1,
            _ => {
                ks.push(k);
                ms.push(1);
            }
        }
    }
    (ks, ms)
}

/// A circular arc in its definition plane (at height `c[2]`), counter-clockwise from `a0` to
/// `a1` (radians, `a1 > a0`).
struct CircArc {
    c: V3,
    rad: f64,
    a0: f64,
    a1: f64,
}

impl CircArc {
    /// The least and the greatest of `a x + b y` over the arc, `x` and `y` from its centre.
    fn reach(&self, a: f64, b: f64) -> [f64; 2] {
        use core::f64::consts::PI;
        let at = |t: f64| {
            let (s, c) = fmath::sin_cos(t);
            self.rad * (a * c + b * s)
        };
        let (from, to) = (at(self.a0), at(self.a1));
        let mut reach = [from.min(to), from.max(to)];
        // It turns where the radius is along (a, b) or against it.
        let mut t = fmath::atan2(b, a);
        t += ((self.a0 - t) / PI).ceil() * PI;
        while t < self.a1 {
            reach = [reach[0].min(at(t)), reach[1].max(at(t))];
            t += PI;
        }
        reach
    }

    /// The arc placed by `x`, as an exact rational quadratic B-spline (pieces of at most a
    /// quarter turn).
    fn nurbs(&self, x: &Xf) -> Nurbs {
        let sweep = self.a1 - self.a0;
        let pieces = (sweep / core::f64::consts::FRAC_PI_2)
            .ceil()
            .clamp(1.0, 8.0) as usize;
        let step = sweep / pieces as f64;
        let w = fmath::cos(step / 2.0);
        let on = |t: f64, k: f64| {
            let (s, c) = fmath::sin_cos(t);
            x.point([self.c[0] + k * c, self.c[1] + k * s, self.c[2]])
        };
        let mut pts = Vec::with_capacity(2 * pieces + 1);
        let mut knots = vec![0.0; 3];
        for i in 0..pieces {
            let t = self.a0 + step * i as f64;
            let (p, m) = (on(t, self.rad), on(t + step / 2.0, self.rad / w));
            pts.push([p[0], p[1], p[2], 1.0]);
            pts.push([m[0] * w, m[1] * w, m[2] * w, w]);
            if i > 0 {
                knots.extend([i as f64 / pieces as f64; 2]);
            }
        }
        let p = on(self.a1, self.rad);
        pts.push([p[0], p[1], p[2], 1.0]);
        knots.extend([1.0; 3]);
        Nurbs { deg: 2, knots, pts }
    }
}

/// A segment's curve as it can be rebuilt: a line, or the B-spline `Tr::splines[i]`; another
/// curve keeps its ends.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Shape {
    Line,
    Spline(usize),
    Other,
}

/// A model-space curve piece: its STEP curve and its points at 0, ¼, ½, ¾ and 1 of the way
/// along (in the segment's direction).
#[derive(Clone, Debug)]
struct Seg {
    curve: Arc<Curve>,
    a: V3,
    b: V3,
    q: V3,
    q3: V3,
    mid: V3,
    /// The segment runs against its curve.
    rev: bool,
    shape: Shape,
}

impl Seg {
    fn along(curve: Curve, f: impl Fn(f64) -> V3) -> Seg {
        Seg {
            curve: Arc::new(curve),
            a: f(0.0),
            b: f(1.0),
            q: f(0.25),
            q3: f(0.75),
            mid: f(0.5),
            rev: false,
            shape: Shape::Other,
        }
    }
    fn with(self, shape: Shape) -> Seg {
        Seg { shape, ..self }
    }
    /// Its length along the points it keeps.
    fn length(&self) -> f64 {
        norm(sub(self.q, self.a))
            + norm(sub(self.mid, self.q))
            + norm(sub(self.q3, self.mid))
            + norm(sub(self.b, self.q3))
    }
    fn reversed(self) -> Seg {
        Seg {
            a: self.b,
            b: self.a,
            q: self.q3,
            q3: self.q,
            rev: !self.rev,
            ..self
        }
    }
}

fn placement(o: V3, z: V3, x: V3) -> Placement {
    Placement {
        origin: o,
        axis: Some(z),
        ref_direction: Some(x),
    }
}

fn line(a: V3, b: V3) -> Option<Seg> {
    let len = norm(sub(b, a));
    let d = unit(sub(b, a))?;
    let c = Curve::Line {
        origin: a,
        vector: Vector {
            orientation: d,
            magnitude: len,
            scale: [1.0; 3],
        },
    };
    Some(Seg::along(c, |t| add(a, mul(sub(b, a), t))).with(Shape::Line))
}

/// The IGES file being restated.
struct Tr<'f> {
    f: &'f File,
    /// Millimetres per model unit.
    unit: f64,
    /// Sewing tolerance (mm).
    tol: f64,
    skipped: Vec<IgesError>,
    surf_cache: BTreeMap<(usize, [u64; 12]), Arc<Surface>>,
    /// The motions of the transformations (124) that are written as one: found once each, however
    /// many entities they place.
    turns: BTreeMap<i64, [[f64; 3]; 3]>,
    /// Entities visited and segments made while expanding curves.
    curve_work: usize,
    /// Points of edges read to tell how far a stretched cone goes.
    cone_work: usize,
    /// Composite curves (102) on the path being expanded.
    composites: Vec<i64>,
    /// The B-splines of segments ([`Shape::Spline`]).
    splines: Vec<Nurbs>,
    /// B-spline curves cut to their stated range so far.
    cuts: usize,
    /// Read B-spline curves whole, whatever range they state.
    whole: bool,
    /// Trim gaps left open ([`Translated::open_gaps`]).
    open_gaps: usize,
    /// The colours of restated faces and solids, by STEP entity.
    styles: Vec<(u64, Colour)>,
}

/// The transformation (124) `e` and the motion its digits are rounded from, if they are.
fn turn(e: &Entity) -> Option<(i64, [[f64; 3]; 3])> {
    if e.typ != 124 {
        return None;
    }
    let (mut m, mut digits) = ([[0.0; 3]; 3], [[""; 3]; 3]);
    for (i, (row, written)) in m.iter_mut().zip(&mut digits).enumerate() {
        for (j, (x, text)) in row.iter_mut().zip(written).enumerate() {
            let at = 1 + 4 * i + j;
            (*x, *text) = (e.real(at).ok()?, e.text(at));
        }
    }
    Some((i64::try_from(e.de).ok()?, rounded::motion(&m, digits)?))
}

fn missing(de: i64) -> IgesError {
    IgesError::Entity {
        de: usize::try_from(de).unwrap_or(0),
        typ: 0,
        what: Malformed::Pointer,
    }
}

impl<'f> Tr<'f> {
    fn skip(&mut self, e: IgesError) {
        if !self.skipped.contains(&e) && self.skipped.len() < 200 {
            self.skipped.push(e);
        }
    }
    fn de(&self, seq: i64) -> R<&'f Entity> {
        self.f.entity(seq).ok_or_else(|| missing(seq))
    }
    fn n(&self, seq: i64, i: usize) -> R<f64> {
        self.de(seq)?.real(i)
    }
    fn i(&self, seq: i64, i: usize) -> R<i64> {
        self.de(seq)?.int(i)
    }
    /// How many entries a list has; a number that counts nothing is refused, not taken for an empty
    /// list.
    fn count(&self, seq: i64, i: usize) -> R<usize> {
        self.de(seq)?.count(i, MAX_LIST)
    }
    fn bad(&self, seq: i64, what: Malformed) -> IgesError {
        match self.de(seq) {
            Ok(e) => e.refuse(what),
            Err(e) => e,
        }
    }
    fn unsupported(&self, seq: i64) -> IgesError {
        IgesError::Unsupported {
            de: usize::try_from(seq).unwrap_or(0),
            typ: self.de(seq).map_or(0, |e| e.typ),
        }
    }
    /// The entity's own transformation (its chain), in millimetres.
    fn own_xf(&self, seq: i64) -> R<Xf> {
        self.own_xf_in(seq, 0, self.unit)
    }
    /// The entity's own transformation with translations in units of `unit` millimetres (1 for
    /// a curve in a surface's parameter space, which has no length unit).
    fn own_xf_in(&self, seq: i64, depth: usize, unit: f64) -> R<Xf> {
        let de = self.de(seq)?;
        if de.xform <= 0 {
            return Ok(Xf::ID);
        }
        if depth > MAX_DEPTH {
            return Err(de.refuse(Malformed::Cycle));
        }
        let t = de.xform;
        if self.de(t)?.typ != 124 {
            return Ok(Xf::ID);
        }
        let mut m = [[0.0; 4]; 3];
        let mut k = 1;
        for r in &mut m {
            for x in r.iter_mut() {
                *x = self.n(t, k)?;
                k += 1;
            }
            r[3] *= unit;
        }
        // The motion its digits are rounded from, before anything is placed by it.
        if let Some(turn) = self.turns.get(&t) {
            for (row, [a, b, c]) in m.iter_mut().zip(turn) {
                *row = [*a, *b, *c, row[3]];
            }
        }
        let parent = self.own_xf_in(t, depth + 1, unit)?;
        Ok(parent.then(&Xf(m)))
    }
    fn pt(&self, seq: i64, i: usize) -> R<V3> {
        self.pt_in(seq, i, self.unit)
    }
    fn pt_in(&self, seq: i64, i: usize, u: f64) -> R<V3> {
        Ok([
            self.n(seq, i)? * u,
            self.n(seq, i + 1)? * u,
            self.n(seq, i + 2)? * u,
        ])
    }
    /// A point entity (116), placed.
    fn point_entity(&self, seq: i64, xf: &Xf) -> R<V3> {
        let x = xf.then(&self.own_xf(seq)?);
        Ok(x.point(self.pt(seq, 1)?))
    }
    /// A direction entity (123), placed.
    fn dir_entity(&self, seq: i64, xf: &Xf) -> R<V3> {
        let x = xf.then(&self.own_xf(seq)?);
        unit(x.dir([self.n(seq, 1)?, self.n(seq, 2)?, self.n(seq, 3)?]))
            .ok_or_else(|| self.bad(seq, Malformed::Degenerate))
    }

    /// Curve segments of a model-space curve entity (composite curves give several).
    fn curve(&mut self, seq: i64, xf: &Xf, depth: usize) -> R<Vec<Seg>> {
        if depth > MAX_DEPTH {
            return Err(self.bad(seq, Malformed::Cycle));
        }
        self.curve_work = self.curve_work.saturating_add(1);
        if self.curve_work > MAX_CURVE_WORK {
            return Err(IgesError::Limit { what: "curves" });
        }
        let out = self.curve_parts(seq, xf, depth)?;
        self.curve_work = self.curve_work.saturating_add(out.len());
        if self.curve_work > MAX_CURVE_WORK {
            return Err(IgesError::Limit { what: "curves" });
        }
        Ok(out)
    }

    /// The curve `seq` with its B-splines whole, whatever range they state.
    fn whole_curve(&mut self, seq: i64, xf: &Xf, depth: usize) -> R<Vec<Seg>> {
        self.reading_whole(|t| t.curve(seq, xf, depth))
    }

    fn reading_whole<T>(&mut self, read: impl FnOnce(&mut Self) -> T) -> T {
        let was = core::mem::replace(&mut self.whole, true);
        let out = read(self);
        self.whole = was;
        out
    }

    /// The pieces of a trim loop as `read` gives them. Some files state a range that is not
    /// their curves' (0 to 1 over knots that run further): where the pieces don't meet as they
    /// are stated, and they fit as well or better with their B-splines whole ([`Fit`]), those
    /// are taken.
    fn trim_loop(&mut self, read: impl Fn(&mut Self) -> R<Vec<Seg>>) -> R<Vec<Seg>> {
        let before = self.cuts;
        let stated = read(self)?;
        if self.cuts == before {
            return Ok(stated);
        }
        let tol = self.tol;
        let fit = |l: &[Seg]| {
            let joints = l.iter().zip(l.iter().cycle().skip(1));
            Fit::of(
                joints.map(|(p, n)| (p.b, n.a, p.length().min(n.length()))),
                tol,
            )
        };
        let as_stated = fit(&stated);
        if as_stated == Fit::DIRECT {
            return Ok(stated);
        }
        Ok(match self.reading_whole(read) {
            Ok(whole) if fit(&whole) <= as_stated => whole,
            _ => stated,
        })
    }

    fn curve_parts(&mut self, seq: i64, xf: &Xf, depth: usize) -> R<Vec<Seg>> {
        let de = self.de(seq)?;
        let x = xf.then(&self.own_xf(seq)?);
        match de.typ {
            110 => {
                let (a, b) = (x.point(self.pt(seq, 1)?), x.point(self.pt(seq, 4)?));
                Ok(line(a, b).into_iter().collect())
            }
            100 => {
                let arc = self.arc(seq)?;
                let Some(on) = self.keeps(&x, [arc.rad; 2]) else {
                    return self.stretched_arc(seq, &arc, &x);
                };
                let CircArc { c, rad, a0, a1 } = arc;
                let at = |t: f64| {
                    let (s, co) = fmath::sin_cos(t);
                    x.point([c[0] + rad * co, c[1] + rad * s, c[2]])
                };
                let circle = Curve::Circle {
                    position: placement(x.point(c), on.axis, on.along),
                    radius: rad * on.scale,
                };
                Ok(vec![Seg::along(circle, |t| at(a0 + (a1 - a0) * t))])
            }
            102 => {
                // A composite curve that contains itself, directly or through another, would
                // expand until the depth cap; refusing it on the way down is clearer.
                if self.composites.contains(&seq) {
                    return Err(de.refuse(Malformed::Cycle));
                }
                let n = self.count(seq, 1)?;
                self.composites.push(seq);
                let r = (|| {
                    let mut out = Vec::new();
                    for k in 0..n {
                        let s = self.i(seq, 2 + k)?;
                        out.extend(self.curve(s, &x, depth + 1)?);
                    }
                    Ok(out)
                })();
                self.composites.pop();
                r
            }
            126 => {
                let (nb, cut) = self.nurbs_curve(seq, &x, self.unit)?;
                self.cuts += usize::from(cut);
                self.spline_seg(seq, nb)
            }
            104 => {
                // Ellipse (form 1) in canonical position: A x² + C y² + F = 0.
                let u = self.unit;
                let (a, b, c) = (self.n(seq, 1)?, self.n(seq, 2)?, self.n(seq, 3)?);
                let (d, e, f) = (self.n(seq, 4)?, self.n(seq, 5)?, self.n(seq, 6)?);
                let zt = self.n(seq, 7)? * u;
                if de.form != 1
                    || b.abs() > 1e-12
                    || d.abs() > 1e-12
                    || e.abs() > 1e-12
                    || !(a * f < 0.0 && c * f < 0.0)
                {
                    return Err(de.refuse(Malformed::Conic));
                }
                let (ra, rb) = ((-f / a).sqrt() * u, (-f / c).sqrt() * u);
                let s = [self.n(seq, 8)? * u, self.n(seq, 9)? * u];
                let en = [self.n(seq, 10)? * u, self.n(seq, 11)? * u];
                let t0 = fmath::atan2(s[1] / rb, s[0] / ra);
                let mut t1 = fmath::atan2(en[1] / rb, en[0] / ra);
                while t1 <= t0 + 1e-12 {
                    t1 += core::f64::consts::TAU;
                }
                let Some(on) = self.keeps(&x, [ra, rb]) else {
                    // The ellipse is the unit circle stretched to its semi-axes.
                    let round = Xf([
                        [ra, 0.0, 0.0, 0.0],
                        [0.0, rb, 0.0, 0.0],
                        [0.0, 0.0, 1.0, 0.0],
                    ]);
                    let arc = CircArc {
                        c: [0.0, 0.0, zt],
                        rad: 1.0,
                        a0: t0,
                        a1: t1,
                    };
                    return self.stretched_arc(seq, &arc, &x.then(&round));
                };
                let at = |t: f64| {
                    let (sn, co) = fmath::sin_cos(t);
                    x.point([ra * co, rb * sn, zt])
                };
                let position = placement(x.point([0.0, 0.0, zt]), on.axis, on.along);
                let k = on.scale;
                let curve = if (ra - rb).abs() < 1e-12 * ra {
                    Curve::Circle {
                        position,
                        radius: ra * k,
                    }
                } else {
                    Curve::Ellipse {
                        position,
                        semi_axis_1: ra * k,
                        semi_axis_2: rb * k,
                    }
                };
                Ok(vec![Seg::along(curve, |t| at(t0 + (t1 - t0) * t))])
            }
            _ => Err(self.unsupported(seq)),
        }
    }

    /// Whether a shape drawn within `off` mm of the placed one, `size` mm across, stands for it:
    /// within the sewing tolerance, or the rounding of numbers that large.
    fn close(&self, off: f64, size: f64) -> bool {
        size.is_finite() && off <= self.tol.max(size * ROUNDING)
    }

    /// Where `x` puts an ellipse of half diameters `radii` along x and y, if an ellipse of those
    /// half diameters times one scale stands for it.
    fn keeps(&self, x: &Xf, radii: [f64; 2]) -> Option<Conic> {
        let on = x.conic()?;
        let off = radii[0] * on.off[0] + radii[1] * on.off[1];
        let size = radii[0].max(radii[1]) * on.scale;
        self.close(off, size).then_some(on)
    }

    /// Refuses a surface given by its radii or by a turn (`seq`) that `x` stretches out of its
    /// form: `share` times the strain, over `size` before the placement, bounds how far the one
    /// written is from the one placed. The axis is placed exactly; a radius is off by the strain
    /// `e`, a direction square to the axis and the axis' own by `e` each, and what those leave of
    /// second order is under `4 e` of the first.
    fn keeps_round(&self, seq: i64, x: &Xf, share: f64, size: f64) -> R<()> {
        let (e, size) = (x.strain(), size.abs() * x.scale());
        if self.close(share * e * (1.0 + 4.0 * e) * size, size) {
            Ok(())
        } else {
            Err(self.bad(seq, Malformed::Degenerate))
        }
    }

    /// [`Tr::keeps_round`] for a cone (194), as far from its axis as the face's `edges` go: a
    /// curve and its ends each. It widens without end, but a face of it goes no farther from the
    /// axis than its boundary. An edge is read for every use of it, so what is read is bounded.
    fn keeps_cone<'c>(
        &mut self,
        seq: i64,
        xf: &Xf,
        edges: impl Iterator<Item = (&'c Curve, [V3; 2])>,
    ) -> R<()> {
        if self.de(seq)?.typ != 194 {
            return Ok(());
        }
        let x = xf.then(&self.own_xf(seq)?);
        let e = x.strain();
        if e * (1.0 + 4.0 * e) <= ROUNDING {
            return Ok(());
        }
        let o = self.point_entity(self.i(seq, 1)?, &x)?;
        let z = self.dir_entity(self.i(seq, 2)?, &x)?;
        let mut widest = 0.0_f64;
        for (c, ends) in edges {
            let points = match c {
                Curve::BSpline(b) => b.points.len(),
                _ => 1,
            };
            self.cone_work = self.cone_work.saturating_add(points);
            if self.cone_work > MAX_CURVE_WORK {
                return Err(IgesError::Limit { what: "cone edges" });
            }
            widest = widest.max(reach(c, ends, |p| from_axis(p, o, z)));
        }
        // Square to the wall, a place `rho` from the axis is off by its own radius' error, by its
        // place along the axis (`e` of the way from the apex, no more than `e rho` across the
        // wall) and by what a turned radius has along it, `2 e rho`; the apex by `e` of the radius
        // given.
        let given = self.n(seq, 3)? * self.unit;
        self.keeps_round(seq, &x, 1.0, 4.0 * widest / x.scale() + given)
    }

    /// The arc placed by a map that stretches it: no circle, but exactly a B-spline.
    fn stretched_arc(&mut self, seq: i64, arc: &CircArc, x: &Xf) -> R<Vec<Seg>> {
        if x.conic().is_none() {
            return Err(self.bad(seq, Malformed::Degenerate));
        }
        self.spline_seg(seq, arc.nurbs(x))
    }

    /// The segment a B-spline makes.
    fn spline_seg(&mut self, seq: i64, nb: Nurbs) -> R<Vec<Seg>> {
        let (t0, t1) = nb.range();
        for k in 0..=4 {
            nb.eval(t0 + (t1 - t0) * f64::from(k) / 4.0)
                .filter(|p| p.iter().all(|x| x.is_finite()))
                .ok_or_else(|| self.bad(seq, Malformed::Spline))?;
        }
        let seg = Seg::along(nb.curve(), |t| {
            nb.eval(t0 + (t1 - t0) * t).unwrap_or([0.0; 3])
        });
        self.splines.push(nb);
        Ok(vec![seg.with(Shape::Spline(self.splines.len() - 1))])
    }

    /// A circular arc (100) in its definition plane, in millimetres.
    fn arc(&self, seq: i64) -> R<CircArc> {
        let u = self.unit;
        let zt = self.n(seq, 1)? * u;
        let c = [self.n(seq, 2)? * u, self.n(seq, 3)? * u, zt];
        let s = [self.n(seq, 4)? * u, self.n(seq, 5)? * u, zt];
        let e = [self.n(seq, 6)? * u, self.n(seq, 7)? * u, zt];
        let rad = norm(sub(s, c));
        if rad.is_nan() || rad <= 0.0 {
            return Err(self.bad(seq, Malformed::Degenerate));
        }
        let a0 = fmath::atan2(s[1] - c[1], s[0] - c[0]);
        let mut a1 = fmath::atan2(e[1] - c[1], e[0] - c[0]);
        while a1 <= a0 + 1e-12 {
            a1 += core::f64::consts::TAU;
        }
        Ok(CircArc { c, rad, a0, a1 })
    }

    /// Whether the normal of the surface entity `seq` is the opposite of `made`'s, the STEP surface
    /// read for it. A surface of revolution (120) has its first parameter along the generatrix and
    /// its second round the axis (IGES 5.3 §4.18), a STEP one the other way round. An arc read as
    /// a sphere or a torus has that one's normal, which is outward whichever way the arc runs.
    ///
    /// Along an arc in a plane through the axis, the product of the way along it, `T`, and the way
    /// round, `D x q` (`D` the axis, `q` from it to the point), against the radius `R` is
    /// `(D x q) . (R x T) = q . (n x D)`, with `n` the arc's own normal, the same all along it. So the
    /// side is the one of the axis the arc lies on in its plane. It is taken from the placed
    /// directions, not from points: far out those keep nothing of a short arc's bend.
    ///
    /// A placement of the turn that mirrors (the entity's own and those round it) carries the way
    /// round to the one against a right-handed turn about the placed axis, which is how STEP turns.
    /// It counts once, whatever the generatrix is. The generatrix' own frame does not count: where
    /// that one mirrors, `T` and `n` have it.
    ///
    /// solidcore writes a revolution's faces about STEP's normal. Its files say so by their
    /// preprocessor ([`SOLIDCORE`]), and are read as they are meant.
    ///
    /// # Errors
    ///
    /// [`IgesError::Unsupported`] for a sphere's arc that genuinely crosses the axis, as its normal is
    /// outward on one side and inward on the other, and for one that is nowhere off the axis. An
    /// excursion to a side within the larger of the sewing tolerance and the radius times 1e-9 is
    /// neglected, so an arc may end at a pole.
    fn other_way_round(&self, seq: i64, xf: &Xf, made: &Surface) -> R<bool> {
        if self.de(seq)?.typ != 120 {
            return Ok(false);
        }
        let x = xf.then(&self.own_xf(seq)?);
        // solidcore's normal and a mirrored turn's are each the other one.
        let turned = (self.f.global.preprocessor == SOLIDCORE) != x.mirrors();
        if !matches!(made, Surface::Sphere { .. } | Surface::Torus { .. }) {
            return Ok(!turned);
        }
        let (axis, generatrix) = (self.i(seq, 1)?, self.i(seq, 2)?);
        let ax_x = x.then(&self.own_xf(axis)?);
        let d = ax_x.dir(sub(self.pt(axis, 4)?, self.pt(axis, 1)?));
        let own = x.then(&self.own_xf(generatrix)?);
        let arc = self.arc(generatrix)?;
        let [along, up, _] = own.columns();
        let degenerate = || self.bad(seq, Malformed::Degenerate);
        let n = unit(cross(along, up)).ok_or_else(degenerate)?;
        let h = unit(cross(n, unit(d).ok_or_else(degenerate)?)).ok_or_else(degenerate)?;
        let inward = if let Surface::Torus { .. } = made {
            // A ring does not reach its axis: all of it is where its centre is.
            dot(sub(own.point(arc.c), ax_x.point(self.pt(axis, 1)?)), h) < 0.0
        } else {
            let [low, high] = arc.reach(dot(along, h), dot(up, h));
            let tol = self.tol.max(arc.rad * own.scale() * 1e-9);
            match (low < -tol, high > tol) {
                (true, false) => true,
                (false, true) => false,
                _ => return Err(self.unsupported(generatrix)),
            }
        };
        Ok(inward != turned)
    }

    /// A surface of revolution (120) whose generatrix is the circular arc `seq`, about the axis
    /// through `o` along `d`: an arc in a plane through the axis is a sphere or a torus. Any
    /// other arc, one its own placement stretches by more than the sewing tolerance among them,
    /// turns as an exact rational B-spline of just the arc (a STEP surface of revolution turns
    /// the whole circle).
    fn revolved_arc(&self, seq: i64, xf: &Xf, o: V3, d: V3) -> R<Surface> {
        let x = xf.then(&self.own_xf(seq)?);
        let arc = self.arc(seq)?;
        let spun = |arc: &CircArc| Surface::Revolution {
            profile: Arc::new(arc.nurbs(&x).curve()),
            axis: Axis1 {
                origin: o,
                direction: Some(d),
            },
        };
        let Some(on) = self.keeps(&x, [arc.rad; 2]) else {
            return match x.conic() {
                Some(_) => Ok(spun(&arc)),
                None => Err(self.bad(seq, Malformed::Degenerate)),
            };
        };
        let (n, centre, rad) = (on.axis, x.point(arc.c), arc.rad * on.scale);
        let off = sub(centre, o);
        let h = dot(off, d);
        let rho = norm(sub(off, mul(d, h)));
        let tol = self.tol.max(rad * 1e-9);
        if dot(n, d).abs() < 1e-7 && dot(off, n).abs() <= tol {
            let position = placement(add(o, mul(d, h)), d, perp(d));
            if rho <= tol {
                return Ok(Surface::Sphere {
                    position,
                    radius: rad,
                });
            }
            if rad < rho {
                return Ok(Surface::Torus {
                    position,
                    major_radius: rho,
                    minor_radius: rad,
                });
            }
        }
        Ok(spun(&arc))
    }

    /// A rational B-spline curve (126) from its start to its end parameter, points scaled by
    /// `unit` and placed by `x`, and whether that is only a part of its spline. While
    /// [`Tr::whole`] is set the spline is read whole.
    fn nurbs_curve(&self, seq: i64, x: &Xf, unit: f64) -> R<(Nurbs, bool)> {
        /// Knot spans shorter than this are moved onto (0, 1).
        const MIN_KNOT_SPAN: f64 = 1e-4;
        let de = self.de(seq)?;
        let bad = || de.refuse(Malformed::Spline);
        let k = self.i(seq, 1)?;
        let m = self.i(seq, 2)?;
        if !(0..=MAX_LIST as i64).contains(&k) || !(1..=32).contains(&m) || m > k.max(1) + 1 {
            return Err(bad());
        }
        let (k, m) = (k as usize, m as usize);
        let nk = k + m + 2;
        let knots = (0..nk)
            .map(|j| self.n(seq, 7 + j))
            .collect::<R<Vec<f64>>>()?;
        let base_w = 7 + nk;
        let base_p = base_w + k + 1;
        let mut pts = Vec::with_capacity(k + 1);
        for j in 0..=k {
            let w = self.n(seq, base_w + j)?;
            if w.is_nan() || w <= 0.0 {
                return Err(bad());
            }
            let p = x.point(self.pt_in(seq, base_p + 3 * j, unit)?);
            pts.push([p[0] * w, p[1] * w, p[2] * w, w]);
        }
        if knots.windows(2).any(|w| matches!(w, [a, b] if b < a)) {
            return Err(bad());
        }
        let nb = Nurbs { deg: m, knots, pts };
        let (a, b) = nb.range();
        if b.is_nan() || a.is_nan() || b <= a {
            return Err(bad());
        }
        // V0 and V1 follow the points.
        let v = base_p + 3 * (k + 1);
        let part = match (self.n(seq, v), self.n(seq, v + 1)) {
            (Ok(v0), Ok(v1)) if !self.whole => nb.between(v0, v1),
            _ => None,
        };
        let cut = part.is_some();
        let mut nb = part.unwrap_or(nb);
        let (a, b) = nb.range();
        // Some exporters write a curve over a knot span of 1e-7 or less, which the STEP side
        // reads as a single value. Moving the knots onto (0, 1) keeps the curve's shape; nothing
        // else refers to its parameters.
        if b - a < MIN_KNOT_SPAN {
            let scale = 1.0 / (b - a);
            for k in &mut nb.knots {
                *k = (*k - a) * scale;
            }
        }
        Ok((nb, cut))
    }

    /// A surface entity as a STEP surface (cached by entity and placement).
    fn surface(&mut self, seq: i64, xf: &Xf) -> R<Arc<Surface>> {
        let key = (usize::try_from(seq).unwrap_or(0), xf.key());
        if let Some(s) = self.surf_cache.get(&key) {
            return Ok(Arc::clone(s));
        }
        let s = Arc::new(self.surface_new(seq, xf)?);
        self.surf_cache.insert(key, Arc::clone(&s));
        Ok(s)
    }

    /// The B-spline surface (128) entity's size and knots: (k1, k2, m1, m2, s knots, t knots).
    fn spline_size(&self, seq: i64) -> R<SplineSize> {
        let bad = || self.bad(seq, Malformed::Spline);
        let (k1, k2) = (self.i(seq, 1)?, self.i(seq, 2)?);
        let (m1, m2) = (self.i(seq, 3)?, self.i(seq, 4)?);
        if !(0..=4096).contains(&k1)
            || !(0..=4096).contains(&k2)
            || !(1..=32).contains(&m1)
            || !(1..=32).contains(&m2)
        {
            return Err(bad());
        }
        let (k1, k2, m1, m2) = (k1 as usize, k2 as usize, m1 as usize, m2 as usize);
        if (k1 + 1) * (k2 + 1) > MAX_LIST {
            return Err(IgesError::Limit {
                what: "B-spline surface",
            });
        }
        let (n1, n2) = (k1 + m1 + 2, k2 + m2 + 2);
        let s = (0..n1)
            .map(|j| self.n(seq, 10 + j))
            .collect::<R<Vec<f64>>>()?;
        let t = (0..n2)
            .map(|j| self.n(seq, 10 + n1 + j))
            .collect::<R<Vec<f64>>>()?;
        Ok((k1, k2, m1, m2, s, t))
    }

    /// Control point (i, j) of a B-spline surface, homogeneous and placed by `x`.
    fn net_point(
        &self,
        seq: i64,
        x: &Xf,
        k1: usize,
        base_w: usize,
        base_p: usize,
        i: usize,
        j: usize,
    ) -> R<[f64; 4]> {
        // IGES runs the first index fastest: entry (i, j) is at j * (k1 + 1) + i.
        let idx = j * (k1 + 1) + i;
        let w = self.n(seq, base_w + idx)?;
        if w.is_nan() || w <= 0.0 {
            return Err(self.bad(seq, Malformed::Spline));
        }
        let p = x.point(self.pt(seq, base_p + 3 * idx)?);
        Ok([p[0] * w, p[1] * w, p[2] * w, w])
    }

    fn surface_new(&mut self, seq: i64, xf: &Xf) -> R<Surface> {
        let de = self.de(seq)?;
        let x = xf.then(&self.own_xf(seq)?);
        let u = self.unit;
        let k = x.scale();
        let deg = || de.refuse(Malformed::Degenerate);
        // The reference direction (field `i`) when form 1 gives one, else any square to `z`.
        let xdir = |t: &Self, i: usize, z: V3| match t.i(seq, i) {
            Ok(p) if p > 0 && de.form == 1 => t.dir_entity(p, &x).unwrap_or_else(|_| perp(z)),
            _ => perp(z),
        };
        // Given by its radii or by a turn, and flattened or stretched by a tenth: it is named, not
        // the axis or the point it hangs on.
        if matches!(de.typ, 120 | 192 | 194 | 196 | 198) && !x.strain().is_finite() {
            return Err(deg());
        }
        match de.typ {
            128 => {
                let (k1, k2, m1, m2, s_knots, t_knots) = self.spline_size(seq)?;
                let base_w = 10 + s_knots.len() + t_knots.len();
                let base_p = base_w + (k1 + 1) * (k2 + 1);
                let mut points = Vec::with_capacity(k1 + 1);
                let mut weights = Vec::with_capacity(k1 + 1);
                let mut rational = false;
                for i in 0..=k1 {
                    let mut row = Vec::with_capacity(k2 + 1);
                    let mut wrow = Vec::with_capacity(k2 + 1);
                    for j in 0..=k2 {
                        let h = self.net_point(seq, &x, k1, base_w, base_p, i, j)?;
                        rational |= (h[3] - 1.0).abs() > 1e-12;
                        row.push([h[0] / h[3], h[1] / h[3], h[2] / h[3]]);
                        wrow.push(h[3]);
                    }
                    points.push(row);
                    weights.push(wrow);
                }
                let (u_knots, u_multiplicities) = knot_runs(&s_knots);
                let (v_knots, v_multiplicities) = knot_runs(&t_knots);
                Ok(Surface::BSpline(Box::new(BSplineSurface {
                    u_degree: m1,
                    v_degree: m2,
                    points,
                    weights: rational.then_some(weights),
                    u_knots,
                    u_multiplicities,
                    v_knots,
                    v_multiplicities,
                    form: SurfaceForm::Unspecified,
                    u_closed: Logical::Unknown,
                    v_closed: Logical::Unknown,
                    self_intersect: Logical::Unknown,
                    knot_spec: KnotSpec::Unspecified,
                })))
            }
            108 => {
                let n = [self.n(seq, 1)?, self.n(seq, 2)?, self.n(seq, 3)?];
                let d = self.n(seq, 4)? * u;
                let nn = unit(n).ok_or_else(deg)?;
                let o = mul(nn, d / norm(n));
                let (o, z) = (x.point(o), x.normal(nn).ok_or_else(deg)?);
                Ok(Surface::Plane {
                    position: placement(o, z, perp(z)),
                })
            }
            190 => {
                let o = self.point_entity(self.i(seq, 1)?, &x)?;
                let n = self.i(seq, 2)?;
                let z = x
                    .normal(self.dir_entity(n, &Xf::ID)?)
                    .ok_or_else(|| self.bad(n, Malformed::Degenerate))?;
                let xd = xdir(self, 3, z);
                Ok(Surface::Plane {
                    position: placement(o, z, xd),
                })
            }
            192 | 194 => {
                let o = self.point_entity(self.i(seq, 1)?, &x)?;
                let z = self.dir_entity(self.i(seq, 2)?, &x)?;
                let rad = self.n(seq, 3)? * u * k;
                if de.typ == 192 {
                    self.keeps_round(seq, &x, 1.0, rad / k)?;
                    let xd = xdir(self, 4, z);
                    Ok(Surface::Cylinder {
                        position: placement(o, z, xd),
                        radius: rad,
                    })
                } else {
                    // As far as a face of it goes: [`Tr::keeps_cone`].
                    self.keeps_round(seq, &x, 1.0, rad / k)?;
                    let angle = self.n(seq, 4)?.to_radians();
                    let xd = xdir(self, 5, z);
                    Ok(Surface::Cone {
                        position: placement(o, z, xd),
                        radius: rad,
                        semi_angle: angle,
                    })
                }
            }
            196 => {
                let o = self.point_entity(self.i(seq, 1)?, &x)?;
                let rad = self.n(seq, 2)? * u * k;
                self.keeps_round(seq, &x, 1.0, rad / k)?;
                let (z, xd) = match (self.i(seq, 3), self.i(seq, 4)) {
                    (Ok(a), Ok(b)) if a > 0 && b > 0 && de.form == 1 => {
                        (self.dir_entity(a, &x)?, self.dir_entity(b, &x)?)
                    }
                    _ => (
                        unit(x.dir([0.0, 0.0, 1.0])).ok_or_else(deg)?,
                        unit(x.dir([1.0, 0.0, 0.0])).ok_or_else(deg)?,
                    ),
                };
                Ok(Surface::Sphere {
                    position: placement(o, z, xd),
                    radius: rad,
                })
            }
            198 => {
                let o = self.point_entity(self.i(seq, 1)?, &x)?;
                let z = self.dir_entity(self.i(seq, 2)?, &x)?;
                let (big, small) = (self.n(seq, 3)? * u * k, self.n(seq, 4)? * u * k);
                self.keeps_round(seq, &x, 2.0, (big.abs() + small.abs()) / k)?;
                let xd = xdir(self, 5, z);
                Ok(Surface::Torus {
                    position: placement(o, z, xd),
                    major_radius: big,
                    minor_radius: small,
                })
            }
            120 => {
                // Axis line, generatrix, start and end angles (the face's trim bounds the turn,
                // and how much of the generatrix is used).
                let axis = self.i(seq, 1)?;
                let generatrix = self.i(seq, 2)?;
                if self.de(axis)?.typ != 110 {
                    return Err(self.bad(axis, Malformed::WrongType));
                }
                let ax_x = x.then(&self.own_xf(axis)?);
                let (a, b) = (ax_x.point(self.pt(axis, 1)?), ax_x.point(self.pt(axis, 4)?));
                let d = unit(sub(b, a)).ok_or_else(|| self.bad(axis, Malformed::Degenerate))?;
                let far = |p: V3| from_axis(p, a, d);
                if self.de(generatrix)?.typ == 100 {
                    // The arc's own points: its whole circle may go much farther.
                    let own = x.then(&self.own_xf(generatrix)?);
                    let arc = self.arc(generatrix)?.nurbs(&own).curve();
                    self.keeps_round(seq, &x, 4.0, reach(&arc, [a, b], far) / k)?;
                    return self.revolved_arc(generatrix, &x, a, d);
                }
                let segs = self.whole_curve(generatrix, &x, 1)?;
                let [seg] = segs.as_slice() else {
                    return Err(self.unsupported(generatrix));
                };
                let widest = reach(&seg.curve, [seg.a, seg.b], far);
                self.keeps_round(seq, &x, 4.0, widest / k)?;
                Ok(Surface::Revolution {
                    profile: Arc::clone(&seg.curve),
                    axis: Axis1 {
                        origin: a,
                        direction: Some(d),
                    },
                })
            }
            122 => {
                let directrix = self.i(seq, 1)?;
                let segs = self.curve(directrix, &x, 1)?;
                let [seg] = segs.as_slice() else {
                    return Err(self.unsupported(directrix));
                };
                // From where the directrix is stated to start. The face's trim bounds how much of it
                // is used.
                let end = x.point(self.pt(seq, 2)?);
                let v = sub(end, seg.a);
                let d = unit(v).ok_or_else(deg)?;
                let whole = self.whole_curve(directrix, &x, 1)?;
                let profile = whole.first().unwrap_or(seg);
                Ok(Surface::Extrusion {
                    profile: Arc::clone(&profile.curve),
                    vector: Vector {
                        orientation: d,
                        magnitude: norm(v),
                        scale: [1.0; 3],
                    },
                })
            }
            _ => Err(self.unsupported(seq)),
        }
    }

    /// The start point of a curve in a surface's parameter space (the B curve of a 142): its
    /// (u, v) are the first two coordinates.
    fn param_start(&self, seq: i64, depth: usize) -> R<V3> {
        if depth > MAX_DEPTH {
            return Err(self.bad(seq, Malformed::Cycle));
        }
        let de = self.de(seq)?;
        let x = self.own_xf_in(seq, 0, 1.0)?;
        let p = match de.typ {
            110 => self.pt_in(seq, 1, 1.0)?,
            100 => [self.n(seq, 4)?, self.n(seq, 5)?, self.n(seq, 1)?],
            126 => {
                let (nb, _) = self.nurbs_curve(seq, &Xf::ID, 1.0)?;
                nb.eval(nb.range().0)
                    .ok_or_else(|| de.refuse(Malformed::Spline))?
            }
            102 if self.i(seq, 1)? > 0 => self.param_start(self.i(seq, 2)?, depth + 1)?,
            _ => return Err(self.unsupported(seq)),
        };
        Ok(x.point(p))
    }

    /// The point of a B-spline surface (128) at parameters (u, v), placed as `surface` places
    /// it.
    fn surface_point(&self, seq: i64, xf: &Xf, u: f64, v: f64) -> R<V3> {
        if self.de(seq)?.typ != 128 {
            return Err(self.unsupported(seq));
        }
        let x = xf.then(&self.own_xf(seq)?);
        let (k1, k2, m1, m2, s_knots, t_knots) = self.spline_size(seq)?;
        let base_w = 10 + s_knots.len() + t_knots.len();
        let base_p = base_w + (k1 + 1) * (k2 + 1);
        let bad = || self.bad(seq, Malformed::Spline);
        // Each row of the net at u, then the column of those points at v (homogeneous, so the
        // weights combine as the rational tensor product does).
        let mut column = Vec::with_capacity(k2 + 1);
        for j in 0..=k2 {
            let row = (0..=k1)
                .map(|i| self.net_point(seq, &x, k1, base_w, base_p, i, j))
                .collect::<R<Vec<_>>>()?;
            let nb = Nurbs {
                deg: m1,
                knots: s_knots.clone(),
                pts: row,
            };
            column.push(nb.eval_h(u).ok_or_else(bad)?);
        }
        let nb = Nurbs {
            deg: m2,
            knots: t_knots,
            pts: column,
        };
        nb.eval(v).ok_or_else(bad)
    }

    /// Segment `s` made to run from `pa` to `pb`, the vertices its piece meets the pieces
    /// before and after it at. A line becomes the line between them; a clamped B-spline has its
    /// end control points moved onto them. Any other curve keeps its ends, and the gap is
    /// counted.
    fn closed(&mut self, s: &Seg, pa: V3, pb: V3) -> Seg {
        let gap = norm(sub(s.a, pa)).max(norm(sub(s.b, pb)));
        if gap <= self.tol {
            return s.clone();
        }
        match s.shape {
            Shape::Line if norm(sub(pb, pa)) > self.tol => {
                if let Some(l) = line(pa, pb) {
                    return l;
                }
            }
            Shape::Spline(i) => {
                if let Some(mut nb) = self.splines.get(i).cloned() {
                    let (n, p) = (nb.pts.len(), nb.deg);
                    let first = nb.knots.first().copied();
                    let last = nb.knots.get(n + p).copied();
                    let clamped = n > p
                        && nb.knots.len() == n + p + 1
                        && nb
                            .knots
                            .get(..=p)
                            .is_some_and(|k| k.iter().all(|k| Some(*k) == first))
                        && nb
                            .knots
                            .get(n..)
                            .is_some_and(|k| k.iter().all(|k| Some(*k) == last));
                    if clamped {
                        // The curve runs from `a` to `b`, or from `b` to `a` when reversed.
                        let (start, end) = if s.rev { (pb, pa) } else { (pa, pb) };
                        for (k, q) in [(0, start), (n - 1, end)] {
                            if let Some(h) = nb.pts.get_mut(k) {
                                let w = h[3];
                                *h = [q[0] * w, q[1] * w, q[2] * w, w];
                            }
                        }
                        let (t0, t1) = nb.range();
                        let seg = Seg::along(nb.curve(), |t| {
                            nb.eval(t0 + (t1 - t0) * t).unwrap_or([0.0; 3])
                        });
                        self.splines.push(nb);
                        let seg = seg.with(Shape::Spline(self.splines.len() - 1));
                        return if s.rev { seg.reversed() } else { seg };
                    }
                }
            }
            _ => {}
        }
        self.open_gaps += 1;
        s.clone()
    }

    /// The natural boundary of a B-spline surface (its four edge curves), for trimmed surfaces
    /// with no outer curve.
    fn natural_boundary(&mut self, seq: i64, xf: &Xf) -> R<Vec<Seg>> {
        if self.de(seq)?.typ != 128 {
            return Err(self.bad(seq, Malformed::OpenLoop));
        }
        let x = xf.then(&self.own_xf(seq)?);
        let (k1, k2, m1, m2, s_knots, t_knots) = self.spline_size(seq)?;
        let base_w = 10 + s_knots.len() + t_knots.len();
        let base_p = base_w + (k1 + 1) * (k2 + 1);
        let h = |i: usize, j: usize| self.net_point(seq, &x, k1, base_w, base_p, i, j);
        // Clamped knot vectors: the boundary rows are the boundary curves.
        let row = |j: usize| -> R<Nurbs> {
            Ok(Nurbs {
                deg: m1,
                knots: s_knots.clone(),
                pts: (0..=k1).map(|i| h(i, j)).collect::<R<_>>()?,
            })
        };
        let col = |i: usize| -> R<Nurbs> {
            Ok(Nurbs {
                deg: m2,
                knots: t_knots.clone(),
                pts: (0..=k2).map(|j| h(i, j)).collect::<R<_>>()?,
            })
        };
        // Counter-clockwise in parameter space: v = v0 forward, u = u1 forward, v = v1 back,
        // u = u0 back.
        let curves = [
            (row(0)?, false),
            (col(k1)?, false),
            (row(k2)?, true),
            (col(0)?, true),
        ];
        let mut out = Vec::new();
        for (nb, rev) in curves {
            let (t0, t1) = nb.range();
            let ev = |t: f64| nb.eval(t0 + (t1 - t0) * t);
            let (Some(a), Some(b), Some(mid)) = (ev(0.0), ev(1.0), ev(0.5)) else {
                return Err(self.bad(seq, Malformed::Spline));
            };
            if norm(sub(a, b)) <= self.tol && norm(sub(a, mid)) <= self.tol {
                continue; // a pole
            }
            let seg = Seg::along(nb.curve(), |t| ev(t).unwrap_or([0.0; 3]))
                .with(Shape::Spline(self.splines.len()));
            self.splines.push(nb.clone());
            out.push(if rev { seg.reversed() } else { seg });
        }
        Ok(out)
    }
}

/// An edge after sewing: STEP curve, end vertices, sample points (curve direction).
struct Edge {
    curve: Arc<Curve>,
    /// The curve runs from `v[1]` to `v[0]`.
    rev: bool,
    v: [usize; 2],
    q: V3,
    mid: V3,
}

/// A face being assembled: surface, sense, loops of (edge, forward), colour.
struct FaceB {
    surface: Arc<Surface>,
    sense: bool,
    loops: Vec<Vec<(usize, bool)>>,
    colour: Option<Colour>,
}

/// The colour of the entity `seq` (the pin's `color_of`): its directory entry's colour number,
/// one of the specification's eight (IGES 5.3 §2.2.4.4.13), or the colour definition (314) it
/// points to (percentages, each clamped to 0 to 100, and its name). None for no colour, a
/// pointer to anything else, or a definition that does not read.
fn colour_of(t: &Tr<'_>, seq: i64) -> Option<Colour> {
    let de = t.de(seq).ok()?;
    let (rgb, name) = match de.color {
        c if c < 0 => {
            let d = t.de(c.checked_neg()?).ok()?;
            if d.typ != 314 {
                return None;
            }
            let ch = |i: usize| d.real(i).ok().map(|x| (x / 100.0).clamp(0.0, 1.0));
            ([ch(1)?, ch(2)?, ch(3)?], d.text(4))
        }
        1 => ([0.0, 0.0, 0.0], ""),
        2 => ([1.0, 0.0, 0.0], ""),
        3 => ([0.0, 1.0, 0.0], ""),
        4 => ([0.0, 0.0, 1.0], ""),
        5 => ([1.0, 1.0, 0.0], ""),
        6 => ([1.0, 0.0, 1.0], ""),
        7 => ([0.0, 1.0, 1.0], ""),
        8 => ([1.0, 1.0, 1.0], ""),
        _ => return None,
    };
    Colour::new(rgb, 1.0, name).ok()
}

impl FaceB {
    fn turn(&mut self) {
        self.sense = !self.sense;
        for l in &mut self.loops {
            l.reverse();
            for x in l.iter_mut() {
                x.1 = !x.1;
            }
        }
    }
}

/// Vertices within the tolerance made one (a grid hash) and edges between them.
struct Sewer {
    tol: f64,
    verts: Vec<V3>,
    grid: BTreeMap<[i64; 3], Vec<usize>>,
    edges: Vec<Edge>,
    by_ends: BTreeMap<(usize, usize), Vec<usize>>,
}

impl Sewer {
    fn new(tol: f64) -> Self {
        Sewer {
            tol,
            verts: Vec::new(),
            grid: BTreeMap::new(),
            edges: Vec::new(),
            by_ends: BTreeMap::new(),
        }
    }
    fn key(&self, p: V3) -> [i64; 3] {
        // Neighbouring buckets are this key plus or minus one, so leave room for that.
        let c = |x: f64| (x / self.tol).floor().clamp(-9e15, 9e15) as i64;
        [c(p[0]), c(p[1]), c(p[2])]
    }
    /// The vertex within the tolerance of `p`, if there is one.
    fn find(&self, p: V3) -> Option<usize> {
        let key = self.key(p);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let cell = [key[0] + dx, key[1] + dy, key[2] + dz];
                    for &i in self.grid.get(&cell).into_iter().flatten() {
                        if self
                            .verts
                            .get(i)
                            .is_some_and(|q| norm(sub(*q, p)) <= self.tol)
                        {
                            return Some(i);
                        }
                    }
                }
            }
        }
        None
    }
    fn vertex(&mut self, p: V3) -> usize {
        if let Some(i) = self.find(p) {
            return i;
        }
        let key = self.key(p);
        self.verts.push(p);
        self.grid.entry(key).or_default().push(self.verts.len() - 1);
        self.verts.len() - 1
    }
    /// The edge for a segment (an existing one when another face already has it) and whether
    /// the segment runs along it.
    fn edge(&mut self, s: &Seg) -> (usize, bool) {
        let (a, b) = (self.vertex(s.a), self.vertex(s.b));
        self.edge_between(s, a, b)
    }
    /// [`Sewer::edge`] for a segment from vertex `a` to vertex `b`.
    fn edge_between(&mut self, s: &Seg, a: usize, b: usize) -> (usize, bool) {
        let key = (a.min(b), a.max(b));
        let close = |x: V3, y: V3| norm(sub(x, y)) <= self.tol * 10.0 + 1e-9;
        for &e in self.by_ends.get(&key).into_iter().flatten() {
            let Some(ed) = self.edges.get(e) else {
                continue;
            };
            if !close(ed.mid, s.mid) {
                continue;
            }
            let fwd = if a == b {
                // A closed edge: compare a point a quarter of the way along.
                close(ed.q, s.q)
            } else {
                ed.v[0] == a
            };
            return (e, fwd);
        }
        self.edges.push(Edge {
            curve: Arc::clone(&s.curve),
            rev: s.rev,
            v: [a, b],
            q: s.q,
            mid: s.mid,
        });
        let e = self.edges.len() - 1;
        self.by_ends.entry(key).or_default().push(e);
        (e, true)
    }
}

/// Faces turned so that every shared edge is used once each way (the trimmed surfaces of a
/// shell need not agree on their normals).
fn orient(faces: &mut [FaceB]) {
    let mut uses: BTreeMap<usize, Vec<(usize, bool)>> = BTreeMap::new();
    for (fi, f) in faces.iter().enumerate() {
        for &(e, d) in f.loops.iter().flatten() {
            uses.entry(e).or_default().push((fi, d));
        }
    }
    let mut flip: Vec<Option<bool>> = vec![None; faces.len()];
    for start in 0..faces.len() {
        if flip.get(start).copied().flatten().is_some() {
            continue;
        }
        if let Some(x) = flip.get_mut(start) {
            *x = Some(false);
        }
        let mut stack = vec![start];
        while let Some(fi) = stack.pop() {
            let fl = flip.get(fi).copied().flatten().unwrap_or(false);
            let Some(f) = faces.get(fi) else { continue };
            for &(e, d) in f.loops.iter().flatten() {
                let d = d != fl;
                for &(g, dg) in uses.get(&e).into_iter().flatten() {
                    match flip.get_mut(g) {
                        Some(slot @ None) if g != fi => {
                            // The neighbour must run the edge the other way.
                            *slot = Some(dg == d);
                            stack.push(g);
                        }
                        _ => {}
                    }
                }
            }
        }
    }
    for (f, fl) in faces.iter_mut().zip(flip) {
        if fl == Some(true) {
            f.turn();
        }
    }
}

fn s(text: &str) -> Param {
    Param::Str(text.to_owned())
}
fn r(id: u64) -> Param {
    Param::Ref(id)
}
fn refs(ids: &[u64]) -> Param {
    Param::List(ids.iter().map(|i| r(*i)).collect())
}
fn boolean(b: bool) -> Param {
    Param::Enum(if b { "T" } else { "F" }.to_owned())
}

/// Faces sewn by `sw` written as a shell: its id and whether it closes (every edge used once
/// each way). Each coloured face's colour goes into `styles`.
fn write_shell(
    w: &mut Writer,
    sw: &Sewer,
    faces: &[FaceB],
    styles: &mut Vec<(u64, Colour)>,
) -> Result<(u64, bool), P21Error> {
    // Vertices are written as the shell's edges use them (a sewer may hold several shells).
    let mut vids: BTreeMap<usize, u64> = BTreeMap::new();
    let mut eids: BTreeMap<usize, u64> = BTreeMap::new();
    let mut count: BTreeMap<usize, (usize, usize)> = BTreeMap::new();
    for &(e, d) in faces.iter().flat_map(|f| f.loops.iter().flatten()) {
        let c = count.entry(e).or_insert((0, 0));
        if d {
            c.0 += 1;
        } else {
            c.1 += 1;
        }
    }
    let mut fids = Vec::new();
    for f in faces {
        let mut bounds = Vec::new();
        for (k, l) in f.loops.iter().enumerate() {
            let mut oes = Vec::new();
            for &(e, d) in l {
                let Some(ed) = sw.edges.get(e) else { continue };
                let id = if let Some(id) = eids.get(&e) {
                    *id
                } else {
                    let mut ends = [0u64; 2];
                    for (slot, v) in ends.iter_mut().zip(ed.v) {
                        *slot = if let Some(id) = vids.get(&v) {
                            *id
                        } else {
                            let Some(p) = sw.verts.get(v) else { continue };
                            let c = p42::point(w, *p)?;
                            let id = w.add_distinct(Instance::simple(
                                "VERTEX_POINT",
                                vec![s(""), r(c)],
                            ))?;
                            vids.insert(v, id);
                            id
                        };
                    }
                    let c = p42::curve(w, &ed.curve)?;
                    let id = w.add_distinct(Instance::simple(
                        "EDGE_CURVE",
                        vec![s(""), r(ends[0]), r(ends[1]), r(c), boolean(!ed.rev)],
                    ))?;
                    eids.insert(e, id);
                    id
                };
                oes.push(w.add_distinct(Instance::simple(
                    "ORIENTED_EDGE",
                    vec![s(""), Param::Derived, Param::Derived, r(id), boolean(d)],
                ))?);
            }
            if oes.is_empty() {
                continue;
            }
            let lp = w.add_distinct(Instance::simple("EDGE_LOOP", vec![s(""), refs(&oes)]))?;
            let kind = if k == 0 {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            bounds.push(w.add_distinct(Instance::simple(kind, vec![s(""), r(lp), boolean(true)]))?);
        }
        if bounds.is_empty() {
            continue;
        }
        let sf = p42::surface(w, &f.surface)?;
        let id = w.add_distinct(Instance::simple(
            "ADVANCED_FACE",
            vec![s(""), refs(&bounds), r(sf), boolean(f.sense)],
        ))?;
        if let Some(c) = &f.colour {
            styles.push((id, c.clone()));
        }
        fids.push(id);
    }
    // Closed: every edge used once each way, and every loop runs on from vertex to vertex (a
    // trim gap left open leaves a loop broken even when its edges pair up).
    let ends = |&(e, d): &(usize, bool)| {
        sw.edges.get(e).map(|ed| {
            if d {
                (ed.v[0], ed.v[1])
            } else {
                (ed.v[1], ed.v[0])
            }
        })
    };
    let loops_close = faces.iter().flat_map(|f| f.loops.iter()).all(|l| {
        l.iter()
            .zip(l.iter().cycle().skip(1))
            .all(|(x, y)| matches!((ends(x), ends(y)), (Some((_, b)), Some((a, _))) if a == b))
    });
    let closed = loops_close && !count.is_empty() && count.values().all(|c| *c == (1, 1));
    let kind = if closed { "CLOSED_SHELL" } else { "OPEN_SHELL" };
    let id = w.add_distinct(Instance::simple(kind, vec![s(""), refs(&fids)]))?;
    Ok((id, closed))
}

/// What a solid or sewn surface group becomes.
#[derive(Clone, Copy, Debug)]
enum Item {
    Solid(u64),
    Sheet(u64),
}

/// A manifold solid B-rep (186) with its voids. One with a void that is not read whole is not
/// read: without it, it would be a solid of more than the file's.
fn brep(t: &mut Tr<'_>, w: &mut Writer, seq: i64, name: &str) -> R<Item> {
    let xf = t.own_xf(seq)?;
    let shell = t.i(seq, 1)?;
    let sof = t.i(seq, 2)? != 0;
    // The whole list before any shell of it: as many as the file says, or the solid is refused.
    let listed: Vec<(i64, bool)> = (0..t.count(seq, 3)?)
        .map(|k| Ok((t.i(seq, 4 + 2 * k)?, t.i(seq, 5 + 2 * k)? != 0)))
        .collect::<R<_>>()?;
    let (s0, _) = brep_shell(t, w, shell, sof, &xf)?;
    let mut voids = Vec::new();
    for (v, vof) in listed {
        match brep_shell(t, w, v, vof, &xf)? {
            (s, None) => voids.push(s),
            (_, Some(e)) => return Err(e),
        }
    }
    let id = if voids.is_empty() {
        w.add_distinct(Instance::simple(
            "MANIFOLD_SOLID_BREP",
            vec![s(name), r(s0)],
        ))?
    } else {
        w.add_distinct(Instance::simple(
            "BREP_WITH_VOIDS",
            vec![s(name), r(s0), refs(&voids)],
        ))?
    };
    if let Some(c) = colour_of(t, seq) {
        t.styles.push((id, c));
    }
    Ok(Item::Solid(id))
}

/// The shells (514) the manifold solid B-reps (186) of the file hold, as their outer shell or
/// a void: every other shell stands alone ([`free_shell`]). Of a solid whose count of voids is none,
/// every shell where a void is listed is its own: such a solid is refused, and a shell of it is not
/// a body instead.
fn held_shells(t: &Tr<'_>) -> BTreeSet<usize> {
    let mut held = BTreeSet::new();
    for e in t.f.entities().filter(|e| e.typ == 186) {
        let seq = e.de as i64;
        let listed = e.params.len().saturating_sub(4).div_ceil(2);
        let nv = t.count(seq, 3).map_or(listed, |n| n.min(listed));
        for field in std::iter::once(1).chain((0..nv).map(|k| 4 + 2 * k)) {
            if let Some(s) = t.i(seq, field).ok().and_then(|s| usize::try_from(s).ok()) {
                held.insert(s);
            }
        }
    }
    held
}

/// A shell (514) no solid (186) holds, as `write_bodies` writes a sheet (514 form 2) or a
/// closed surface (514 form 1): a surface model of it. One that closes is read as a STEP
/// file's surface model of a closed shell is ([`scx_step::ClosedModels`]: by default the solid
/// it encloses). Its name and colour are the entity's, as a solid's are.
fn free_shell(t: &mut Tr<'_>, w: &mut Writer, seq: i64, name: &str) -> R<Item> {
    let xf = t.own_xf(seq)?;
    let (shell, _) = brep_shell(t, w, seq, true, &xf)?;
    let id = w.add_distinct(Instance::simple(
        "SHELL_BASED_SURFACE_MODEL",
        vec![s(name), refs(&[shell])],
    ))?;
    if let Some(c) = colour_of(t, seq) {
        t.styles.push((id, c));
    }
    Ok(Item::Sheet(id))
}

/// A B-rep shell (514) of vertex lists (502), edge lists (504), loops (508) and faces (510), and
/// why the first of its faces that is left out was not read.
fn brep_shell(
    t: &mut Tr<'_>,
    w: &mut Writer,
    seq: i64,
    outward: bool,
    xf: &Xf,
) -> R<(u64, Option<IgesError>)> {
    if t.de(seq)?.typ != 514 {
        return Err(t.bad(seq, Malformed::WrongType));
    }
    let nf = t.count(seq, 1)?;
    let mut sw = Sewer::new(t.tol);
    // Edge-list edges already turned into sewn edges.
    let mut done: BTreeMap<(i64, i64), (usize, bool)> = BTreeMap::new();
    let mut faces = Vec::new();
    let mut left_out = None;
    for k in 0..nf {
        let fseq = t.i(seq, 2 + 2 * k)?;
        let of = t.i(seq, 3 + 2 * k)? != 0;
        match brep_face(t, &mut sw, &mut done, fseq, xf) {
            Ok(mut fb) => {
                // Loops run counter-clockwise about the surface normal, so a face whose
                // normal is against its surface's reverses them.
                if of != outward {
                    fb.turn();
                }
                faces.push(fb);
            }
            Err(e) => {
                left_out.get_or_insert_with(|| e.clone());
                t.skip(e);
            }
        }
    }
    if faces.is_empty() {
        return Err(left_out.unwrap_or_else(|| t.bad(seq, Malformed::Degenerate)));
    }
    orient(&mut faces);
    let (id, _closed) = write_shell(w, &sw, &faces, &mut t.styles)?;
    Ok((id, left_out))
}

fn brep_face(
    t: &mut Tr<'_>,
    sw: &mut Sewer,
    done: &mut BTreeMap<(i64, i64), (usize, bool)>,
    seq: i64,
    xf: &Xf,
) -> R<FaceB> {
    if t.de(seq)?.typ != 510 {
        return Err(t.bad(seq, Malformed::WrongType));
    }
    let surface = t.surface(t.i(seq, 1)?, xf)?;
    let nl = t.count(seq, 2)?;
    let mut loops = Vec::new();
    for k in 0..nl {
        let lseq = t.i(seq, 4 + k)?;
        if t.de(lseq)?.typ != 508 {
            return Err(t.bad(lseq, Malformed::WrongType));
        }
        let ne = t.count(lseq, 1)?;
        let mut idx = 2;
        let mut l = Vec::new();
        for _ in 0..ne {
            let typ = t.i(lseq, idx)?;
            let list = t.i(lseq, idx + 1)?;
            let ndx = t.i(lseq, idx + 2)?;
            let of = t.i(lseq, idx + 3)? != 0;
            idx += 5 + 2 * t.count(lseq, idx + 4)?;
            match typ {
                0 => {}
                1 => continue, // a vertex (a pole): no edge
                _ => return Err(t.bad(lseq, Malformed::WrongType)),
            }
            let (e, fwd) = if let Some(x) = done.get(&(list, ndx)) {
                *x
            } else {
                let x = brep_edge(t, sw, list, ndx, xf)?;
                done.insert((list, ndx), x);
                x
            };
            l.push((e, fwd == of));
        }
        if !l.is_empty() {
            loops.push(l);
        }
    }
    if loops.is_empty() {
        return Err(t.bad(seq, Malformed::OpenLoop));
    }
    let edges = loops.iter().flatten().filter_map(|&(e, _)| {
        let e = sw.edges.get(e)?;
        let at = |v: usize| sw.verts.get(v).copied();
        Some((&*e.curve, [at(e.v[0])?, at(e.v[1])?]))
    });
    let on = t.i(seq, 1)?;
    t.keeps_cone(on, xf, edges)?;
    // The loops run about the entity's own normal.
    let sense = !t.other_way_round(on, xf, &surface)?;
    Ok(FaceB {
        surface,
        sense,
        loops,
        colour: colour_of(t, seq),
    })
}

/// Edge `ndx` (from 1) of an edge list (504) as a sewn edge.
fn brep_edge(t: &mut Tr<'_>, sw: &mut Sewer, list: i64, ndx: i64, xf: &Xf) -> R<(usize, bool)> {
    if t.de(list)?.typ != 504 {
        return Err(t.bad(list, Malformed::WrongType));
    }
    let n = t.i(list, 1)?;
    if ndx < 1 || ndx > n {
        return Err(t.bad(list, Malformed::Pointer));
    }
    let base = 2 + 5 * (ndx as usize - 1);
    let curve = t.i(list, base)?;
    let vertex = |t: &Tr<'_>, vl: i64, vi: i64| -> R<V3> {
        if t.de(vl)?.typ != 502 {
            return Err(t.bad(vl, Malformed::WrongType));
        }
        let nv = t.i(vl, 1)?;
        if vi < 1 || vi > nv {
            return Err(t.bad(vl, Malformed::Pointer));
        }
        let x = xf.then(&t.own_xf(vl)?);
        Ok(x.point(t.pt(vl, 2 + 3 * (vi as usize - 1))?))
    };
    let a = vertex(t, t.i(list, base + 1)?, t.i(list, base + 2)?)?;
    let b = vertex(t, t.i(list, base + 3)?, t.i(list, base + 4)?)?;
    let before = t.cuts;
    let mut segs = t.curve(curve, xf, 0)?;
    if let ([s], true) = (segs.as_slice(), t.cuts > before) {
        // A stated range that ends away from the vertices is not the edge's: those bound the whole
        // spline, wherever on it they are. One that nearly ends there is, unless the whole
        // spline's ends are as near or nearer.
        let as_stated = Fit::between(s, a, b, t.tol);
        if as_stated != Fit::DIRECT
            && let Ok(whole) = t.whole_curve(curve, xf, 0)
            && let [w] = whole.as_slice()
            && (as_stated.open > 0 || Fit::between(w, a, b, t.tol) <= as_stated)
        {
            segs = whole;
        }
    }
    let [s] = segs.as_slice() else {
        return Err(t.unsupported(curve));
    };
    // The edge runs from its start vertex to its end vertex; the curve may run the other way.
    let along = norm(sub(s.a, a)) + norm(sub(s.b, b)) <= norm(sub(s.a, b)) + norm(sub(s.b, a));
    let mut s = if along {
        s.clone()
    } else {
        s.clone().reversed()
    };
    s.a = a;
    s.b = b;
    Ok(sw.edge(&s))
}

/// A face read from a trimmed or bounded surface, its loops not yet sewn, and its colour.
struct Draft {
    surface: Arc<Surface>,
    loops: Vec<Vec<Seg>>,
    colour: Option<Colour>,
}

/// A trimmed (144) or bounded (143) surface, or a bare B-spline surface, as a face.
fn trimmed(t: &mut Tr<'_>, seq: i64) -> R<Draft> {
    let tol = t.tol;
    let de = t.de(seq)?;
    let xf = t.own_xf(seq)?;
    let loop_of = |segs: Vec<Seg>| -> Vec<Seg> {
        segs.into_iter()
            .filter(|s| norm(sub(s.a, s.b)) > tol || norm(sub(s.a, s.mid)) > tol)
            .collect()
    };
    let mut loops = Vec::new();
    let surface = match de.typ {
        144 => {
            let surf_seq = t.i(seq, 1)?;
            let surface = t.surface(surf_seq, &xf)?;
            let n1 = t.i(seq, 2)?;
            let n2 = t.count(seq, 3)?;
            let outer = if n1 == 0 {
                t.natural_boundary(surf_seq, &xf)?
            } else {
                let outer = t.i(seq, 4)?;
                t.trim_loop(|t| cos_curve(t, outer, &xf, surf_seq))?
            };
            loops.push(loop_of(outer));
            for k in 0..n2 {
                let inner = t.i(seq, 5 + k)?;
                let segs = t.trim_loop(|t| cos_curve(t, inner, &xf, surf_seq))?;
                loops.push(loop_of(segs));
            }
            surface
        }
        143 => {
            let surface = t.surface(t.i(seq, 2)?, &xf)?;
            let n = t.count(seq, 3)?;
            for k in 0..n {
                let boundary = t.i(seq, 4 + k)?;
                let segs = t.trim_loop(|t| boundary_141(t, boundary, &xf))?;
                loops.push(loop_of(segs));
            }
            surface
        }
        _ => {
            let surface = t.surface(seq, &Xf::ID)?;
            let outer = t.natural_boundary(seq, &Xf::ID)?;
            loops.push(loop_of(outer));
            surface
        }
    };
    loops.retain(|l| !l.is_empty());
    if loops.is_empty() {
        return Err(de.refuse(Malformed::OpenLoop));
    }
    let on = match de.typ {
        144 => t.i(seq, 1)?,
        143 => t.i(seq, 2)?,
        _ => seq,
    };
    let edges = loops.iter().flatten().map(|s| (&*s.curve, [s.a, s.b]));
    t.keeps_cone(on, &xf, edges)?;
    Ok(Draft {
        surface,
        loops,
        colour: colour_of(t, seq),
    })
}

/// The model-space curve of a curve on a surface (142) bounding a trimmed `surface`, its
/// pieces head to tail, starting where its parameter-space curve does.
fn cos_curve(t: &mut Tr<'_>, seq: i64, xf: &Xf, surface: i64) -> R<Vec<Seg>> {
    if t.de(seq)?.typ != 142 {
        return t.curve(seq, xf, 0);
    }
    let x = xf.then(&t.own_xf(seq)?);
    let c = t.i(seq, 4)?;
    if c <= 0 {
        return Err(t.bad(seq, Malformed::Missing));
    }
    let segs = t.curve(c, &x, 0)?;
    let b = t.i(seq, 3).unwrap_or(0);
    let start = if b > 0 {
        t.param_start(b, 0)
            .and_then(|p| t.surface_point(surface, xf, p[0], p[1]))
            .ok()
    } else {
        None
    };
    Ok(head_to_tail(segs, start, t.tol))
}

/// Pieces of a composite curve turned so that each starts where the one before ends, the first
/// at the end nearer `start` (when known), else at its end away from the second piece. A
/// closed piece keeps its direction.
fn head_to_tail(segs: Vec<Seg>, start: Option<V3>, tol: f64) -> Vec<Seg> {
    let from_second = || {
        let (f, n) = (segs.first()?, segs.get(1)?);
        let to_second = |p: V3| norm(sub(p, n.a)).min(norm(sub(p, n.b)));
        Some(if to_second(f.a) < to_second(f.b) {
            f.b
        } else {
            f.a
        })
    };
    let mut prev = start.or_else(from_second);
    segs.into_iter()
        .map(|s| {
            let s = match prev {
                Some(p) if norm(sub(s.a, s.b)) > tol && norm(sub(s.b, p)) < norm(sub(s.a, p)) => {
                    s.reversed()
                }
                _ => s,
            };
            prev = Some(s.b);
            s
        })
        .collect()
}

/// How well curve ends meet the ends they should; less is better. Ends that meet within the
/// file's tolerance beat any that have to be moved onto each other.
#[derive(Clone, Copy, Debug, PartialEq, PartialOrd)]
struct Fit {
    /// Ends too far apart to be one vertex.
    open: usize,
    /// The gaps wider than the file's tolerance, added up.
    gaps: f64,
}

impl Fit {
    /// Every end meets as it is.
    const DIRECT: Fit = Fit { open: 0, gaps: 0.0 };

    /// The fit of `joints`: the two ends at each, and the length of the shorter piece there.
    fn of(joints: impl Iterator<Item = (V3, V3, f64)>, tol: f64) -> Fit {
        joints.fold(Fit::DIRECT, |mut fit, (p, q, length)| {
            let gap = norm(sub(p, q));
            if gap <= tol {
                return fit;
            }
            fit.gaps += gap;
            fit.open += usize::from(gap > MAX_TRIM_GAP || gap > MAX_TRIM_GAP_SHARE * length);
            fit
        })
    }

    /// The fit of an edge's curve between its vertices, whichever way it runs.
    fn between(s: &Seg, a: V3, b: V3, tol: f64) -> Fit {
        let way = |a: V3, b: V3| {
            Fit::of(
                [(s.a, a, s.length()), (s.b, b, s.length())].into_iter(),
                tol,
            )
        };
        let (along, against) = (way(a, b), way(b, a));
        if against < along { against } else { along }
    }
}

/// The model-space curves of a boundary (141), each in its sense.
fn boundary_141(t: &mut Tr<'_>, seq: i64, xf: &Xf) -> R<Vec<Seg>> {
    if t.de(seq)?.typ != 141 {
        return t.curve(seq, xf, 0);
    }
    let x = xf.then(&t.own_xf(seq)?);
    let n = t.count(seq, 4)?;
    let mut out = Vec::new();
    let mut idx = 5;
    for _ in 0..n {
        let c = t.i(seq, idx)?;
        let sense = t.i(seq, idx + 1)?;
        idx += 3 + t.count(seq, idx + 2)?;
        let mut segs = t.curve(c, &x, 0)?;
        if sense == 2 {
            segs = segs.into_iter().rev().map(Seg::reversed).collect();
        }
        out.extend(segs);
    }
    Ok(out)
}

/// Faces read from trimmed surfaces, sewn by their shared edges. A boundary loop is one closed
/// curve, but some exporters write each piece separately and consecutive pieces can miss by a
/// few micrometres to a tenth of a millimetre. Each meeting point of two pieces is still one
/// vertex unless the gap is wider than [`MAX_TRIM_GAP`] or not small next to its pieces; the
/// vertex goes where most of the piece ends meeting there agree, and a piece that misses it is
/// made to end there ([`Tr::closed`]). A gap left open is counted.
fn sew(t: &mut Tr<'_>, sw: &mut Sewer, faces: Vec<Draft>) -> Vec<FaceB> {
    let ends: Vec<Vec<Vec<[usize; 2]>>> = faces
        .iter()
        .map(|f| {
            f.loops
                .iter()
                .map(|l| l.iter().map(|s| [sw.vertex(s.a), sw.vertex(s.b)]).collect())
                .collect()
        })
        .collect();
    let mut same: Vec<usize> = (0..sw.verts.len()).collect();
    let mut wide: Vec<[usize; 2]> = Vec::new();
    for (f, fe) in faces.iter().zip(&ends) {
        for (l, le) in f.loops.iter().zip(fe) {
            for (k, (prev, e)) in l.iter().zip(le).enumerate() {
                let (Some(next), Some(next_ends)) =
                    (l.get((k + 1) % l.len()), le.get((k + 1) % le.len()))
                else {
                    continue;
                };
                let gap = norm(sub(next.a, prev.b));
                if gap > MAX_TRIM_GAP || gap > MAX_TRIM_GAP_SHARE * prev.length().min(next.length())
                {
                    wide.push([e[1], next_ends[0]]);
                    continue;
                }
                union_find::join(&mut same, e[1], next_ends[0]);
            }
        }
    }
    // Counted once all are joined: two ends can still be one vertex by way of the other faces.
    for [a, b] in wide {
        if union_find::root(&mut same, a) != union_find::root(&mut same, b) {
            t.open_gaps += 1;
        }
    }
    // The piece ends at each joined vertex, and the vertex where most of them are.
    let mut at: BTreeMap<usize, Vec<V3>> = BTreeMap::new();
    for (f, fe) in faces.iter().zip(&ends) {
        for (l, le) in f.loops.iter().zip(fe) {
            for (s, [a, b]) in l.iter().zip(le) {
                at.entry(union_find::root(&mut same, *a))
                    .or_default()
                    .push(s.a);
                at.entry(union_find::root(&mut same, *b))
                    .or_default()
                    .push(s.b);
            }
        }
    }
    for (v, pts) in at {
        let agree = |p: V3| pts.iter().filter(|q| norm(sub(**q, p)) <= sw.tol).count();
        let Some(here) = sw.verts.get(v).copied() else {
            continue;
        };
        let mut best = (agree(here), here);
        for p in &pts {
            let n = agree(*p);
            if n > best.0 {
                best = (n, *p);
            }
        }
        if let Some(slot) = sw.verts.get_mut(v) {
            *slot = best.1;
        }
    }
    faces
        .into_iter()
        .zip(ends)
        .map(|(f, ends)| {
            let loops = f
                .loops
                .iter()
                .zip(ends)
                .map(|(l, e)| {
                    l.iter()
                        .zip(e)
                        .map(|(s, [a, b])| {
                            let (a, b) = (
                                union_find::root(&mut same, a),
                                union_find::root(&mut same, b),
                            );
                            let pa = sw.verts.get(a).copied().unwrap_or(s.a);
                            let pb = sw.verts.get(b).copied().unwrap_or(s.b);
                            let s = t.closed(s, pa, pb);
                            sw.edge_between(&s, a, b)
                        })
                        .collect()
                })
                .collect();
            FaceB {
                surface: f.surface,
                sense: true,
                loops,
                colour: f.colour,
            }
        })
        .collect()
}

/// The faces in groups that share edges, in file order.
fn connected(faces: Vec<FaceB>) -> Vec<Vec<FaceB>> {
    let mut parent: Vec<usize> = (0..faces.len()).collect();
    let mut first: BTreeMap<usize, usize> = BTreeMap::new();
    for (fi, f) in faces.iter().enumerate() {
        for &(e, _) in f.loops.iter().flatten() {
            union_find::join(&mut parent, fi, *first.entry(e).or_insert(fi));
        }
    }
    // By their first face: each group's root is its least face, so in root order.
    union_find::groups(&mut parent, faces.into_iter().enumerate())
}

/// The trimmed surfaces `seqs` sewn into shells: solids where a shell closes, surface models
/// where not.
fn sew_surfaces(t: &mut Tr<'_>, w: &mut Writer, seqs: &[i64], name: &str) -> R<Vec<Item>> {
    let mut drafts = Vec::new();
    for &seq in seqs {
        match trimmed(t, seq) {
            Ok(face) => drafts.push(face),
            Err(e) => t.skip(e),
        }
    }
    let mut sw = Sewer::new(t.tol);
    let mut faces = sew(t, &mut sw, drafts);
    if faces.is_empty() {
        return Ok(Vec::new());
    }
    orient(&mut faces);
    // Faces that share no edge, directly or through others, are separate bodies.
    let mut items = Vec::new();
    for (k, piece) in connected(faces).into_iter().enumerate() {
        let (shell, closed) = write_shell(w, &sw, &piece, &mut t.styles)?;
        let name = if k == 0 {
            name.to_owned()
        } else {
            format!("{name} {}", k + 1)
        };
        items.push(if closed {
            Item::Solid(w.add_distinct(Instance::simple(
                "MANIFOLD_SOLID_BREP",
                vec![s(&name), r(shell)],
            ))?)
        } else {
            Item::Sheet(w.add_distinct(Instance::simple(
                "SHELL_BASED_SURFACE_MODEL",
                vec![s(&name), refs(&[shell])],
            ))?)
        });
    }
    Ok(items)
}

/// An IGES file restated as a STEP exchange.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Translated {
    /// The exchange, in millimetres, its distance accuracy the file's resolution.
    pub exchange: Exchange,
    /// The solids and surface models the products list (a solid two definitions hold counts
    /// twice, as the pin counts them).
    pub items: usize,
    /// What was not read: each entity skipped and why (at most 200).
    pub skipped: Vec<IgesError>,
    /// Trim loop gaps left open, in each face by itself: wider than [`MAX_TRIM_GAP`] or than a
    /// twentieth of a piece beside it, or on a curve that cannot be moved onto its vertex.
    pub open_gaps: usize,
    /// Millimetres per unit of the file, as used: the file's own, or the caller's.
    pub unit_mm: f64,
    /// What was unclear about that unit; empty when the file states it plainly.
    pub unit_notes: Vec<UnitNote>,
}

/// Restates an IGES file as a STEP exchange, as the pin's `iges_to_step` does: B-rep solids
/// (186) keep their topology, and trimmed surfaces (144, 143) and bare B-spline surfaces (128)
/// nothing else refers to are sewn into shells. Each group or subfigure definition is a
/// product holding its own solids and surfaces, placed in its parents; the root product
/// (`Import`) holds what no definition holds.
///
/// # Errors
///
/// [`IgesError::UnresolvedUnit`] when the file gives no known scale (retry with
/// [`to_step_with_scale`]); [`IgesError::Exchange`] when the writer refuses an instance; a
/// malformed or over-limit assembly structure (before any geometry is read); otherwise the
/// first entity skipped, or [`IgesError::NoGeometry`], when nothing reads.
pub fn to_step(f: &File) -> Result<Translated, IgesError> {
    convert(f, None)
}

/// Like [`to_step`], supplying millimetres per model unit when the file's scale is unknown.
/// A recognised unit takes precedence, and [`Translated::unit_notes`] says so if the two
/// differ. The file stays in its original units.
///
/// # Errors
///
/// [`IgesError::InvalidUnitScale`] for a non-positive or non-finite scale. Otherwise as
/// [`to_step`], except that the supplied scale resolves [`IgesError::UnresolvedUnit`].
pub fn to_step_with_scale(f: &File, mm_per_unit: f64) -> Result<Translated, IgesError> {
    if !mm_per_unit.is_finite() || mm_per_unit <= 0.0 {
        return Err(IgesError::InvalidUnitScale);
    }
    convert(f, Some(mm_per_unit))
}

fn convert(f: &File, fallback: Option<f64>) -> Result<Translated, IgesError> {
    let (unit, unit_notes) = match (f.global.unit(), fallback) {
        (Some((mm, note)), given) => {
            let unused = given
                .filter(|&given_mm| !same_scale(given_mm, mm))
                .map(|given_mm| UnitNote::ScaleUnused { given_mm });
            (mm, note.into_iter().chain(unused).collect())
        }
        (None, Some(mm)) => (mm, Vec::new()),
        (None, None) => {
            return Err(IgesError::UnresolvedUnit {
                flag: f.global.unit_flag.clone(),
                name: f.global.unit_name.clone(),
            });
        }
    };
    let tol = (f.global.resolution * unit).clamp(1e-6, 0.05).max(1e-5);
    let tol = if tol.is_finite() { tol } else { 1e-5 };
    let mut t = Tr {
        f,
        unit,
        tol,
        skipped: Vec::new(),
        surf_cache: BTreeMap::new(),
        turns: f.entities().filter_map(turn).collect(),
        curve_work: 0,
        cone_work: 0,
        composites: Vec::new(),
        splines: Vec::new(),
        cuts: 0,
        whole: false,
        open_gaps: 0,
        styles: Vec::new(),
    };
    let mut w = Writer::new();
    let app = w.add_distinct(Instance::simple(
        "APPLICATION_CONTEXT",
        vec![s("mechanical design")],
    ))?;
    let pctx = w.add_distinct(Instance::simple(
        "PRODUCT_CONTEXT",
        vec![s(""), r(app), s("mechanical")],
    ))?;
    let pdctx = w.add_distinct(Instance::simple(
        "PRODUCT_DEFINITION_CONTEXT",
        vec![s("part definition"), r(app), s("design")],
    ))?;
    let ctx = context(&mut w, tol)?;
    // The product structure is read (and checked) before any geometry, as the pin does.
    let assembly = assembly::Assembly::read(&t)?;
    let held = held_shells(&t);
    let mut solids = BTreeMap::new();
    let bodies = f
        .entities()
        .filter(|e| e.typ == 186 || (e.typ == 514 && !held.contains(&e.de)));
    for (k, e) in bodies.enumerate() {
        let n = k + 1;
        let name = assembly::entity_name(f, e).unwrap_or_else(|| format!("Body{n}"));
        let read = if e.typ == 186 {
            brep(&mut t, &mut w, e.de as i64, &name)
        } else {
            free_shell(&mut t, &mut w, e.de as i64, &name)
        };
        match read {
            Ok(item) => {
                solids.insert(e.de, item);
            }
            Err(IgesError::Exchange(x)) => return Err(IgesError::Exchange(x)),
            Err(err) => t.skip(err),
        }
    }
    let cxs = assembly::Contexts {
        product: pctx,
        definition: pdctx,
        geometry: ctx,
    };
    let items = assembly.write(&mut t, &mut w, &solids, &cxs)?;
    for (item, c) in &t.styles {
        scx_step::write::style(&mut w, *item, c)?;
    }
    let description = FileDescription {
        description: vec!["IGES import".to_owned()],
        implementation_level: "2;1".to_owned(),
    };
    let file_name = FileName {
        originating_system: f.global.native_system.trim().to_owned(),
        preprocessor_version: "solidcorex IGES".to_owned(),
        ..FileName::default()
    };
    let schema = "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }";
    let header = Header::new(&description, &file_name, &[schema.to_owned()]);
    Ok(Translated {
        exchange: Exchange::new(header, w.finish(None)),
        items,
        skipped: t.skipped,
        open_gaps: t.open_gaps,
        unit_mm: unit,
        unit_notes,
    })
}

/// Millimetre, radian and steradian units and a context stating `tol` mm as its accuracy.
fn context(w: &mut Writer, tol: f64) -> Result<u64, P21Error> {
    let mm = w.add(Instance::complex(vec![
        Record::new("LENGTH_UNIT", vec![]),
        Record::new("NAMED_UNIT", vec![Param::Derived]),
        Record::new(
            "SI_UNIT",
            vec![Param::Enum("MILLI".into()), Param::Enum("METRE".into())],
        ),
    ]))?;
    let rad = w.add(Instance::complex(vec![
        Record::new("NAMED_UNIT", vec![Param::Derived]),
        Record::new("PLANE_ANGLE_UNIT", vec![]),
        Record::new("SI_UNIT", vec![Param::Unset, Param::Enum("RADIAN".into())]),
    ]))?;
    let sr = w.add(Instance::complex(vec![
        Record::new("NAMED_UNIT", vec![Param::Derived]),
        Record::new(
            "SI_UNIT",
            vec![Param::Unset, Param::Enum("STERADIAN".into())],
        ),
        Record::new("SOLID_ANGLE_UNIT", vec![]),
    ]))?;
    let unc = w.add_distinct(Instance::simple(
        "UNCERTAINTY_MEASURE_WITH_UNIT",
        vec![
            Param::typed("LENGTH_MEASURE", Param::Real(tol)),
            r(mm),
            s("distance_accuracy_value"),
            s(""),
        ],
    ))?;
    w.add_distinct(Instance::complex(vec![
        Record::new("GEOMETRIC_REPRESENTATION_CONTEXT", vec![Param::Int(3)]),
        Record::new("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT", vec![refs(&[unc])]),
        Record::new("GLOBAL_UNIT_ASSIGNED_CONTEXT", vec![refs(&[mm, rad, sr])]),
        Record::new("REPRESENTATION_CONTEXT", vec![s(""), s("")]),
    ]))
}

/// Reads IGES text: its solids, or its surfaces sewn into shells, built by the STEP reader
/// (the pin's `iges_import`).
///
/// # Errors
///
/// As [`crate::read`] and [`to_step`], and [`IgesError::Step`] when the STEP reader refuses
/// the restated exchange.
pub fn import(
    text: &str,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> Result<(Import, Translated), IgesError> {
    let f = crate::read(text, crate::MAX_IGES_BYTES)?;
    let tr = to_step(&f)?;
    let imp = scx_step::import(&tr.exchange, opts, cx)?;
    Ok((imp, tr))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A map whose axes go to nearly one line, or whose rows are nearly one, keeps its side and its
    /// scale: the products of its determinant cancel to less than their own rounding.
    #[test]
    fn a_determinant_that_nearly_cancels_keeps_its_sign() {
        let u = fmath::powi(2.0, -27);
        let rows = [
            [1.0, 1.0, 1.0],
            [1.0 + u, 1.0 + 2.0 * u, 1.0],
            [1.0 + 2.0 * u, 1.0 + 3.0 * u, 1.0],
        ];
        let [[a, b, c], [d, e, f], [g, h, i]] = rows;
        let columns = [[a, d, g], [b, e, h], [c, f, i]];
        for m in [rows, columns] {
            for side in [1.0, -1.0] {
                // turned over, and at another size
                let map = |k: f64| Xf(m.map(|[a, b, c]| [k * a, k * b, k * side * c, 0.0]));
                for k in [1.0, fmath::powi(2.0, 300), fmath::powi(2.0, -300)] {
                    let x = map(k);
                    assert_eq!(x.mirrors(), side > 0.0, "{m:?} by {k}, {side}");
                    let scale = k * fmath::powi(2.0, -18);
                    assert!((x.scale() / scale - 1.0).abs() < 1e-14, "{m:?} by {k}");
                }
            }
        }
        // two rows the same: no side and no scale
        let flat = Xf([
            [1.0, 2.0, 3.0, 0.0],
            [1.0, 2.0, 3.0, 0.0],
            [0.1, 0.7, 0.3, 0.0],
        ]);
        assert_eq!((flat.mirrors(), flat.scale()), (false, 0.0));
    }

    /// Faces that share an edge, directly or through others, are one group, the groups by their
    /// first face and each in file order. Face 3 meets face 0 first and face 2 after, so the two
    /// are joined through it, and face 1 between them stays by itself.
    #[test]
    fn faces_joined_through_a_later_one_come_by_their_first() {
        // each face by the edges it shares, after a loop of its own that tells which it is
        let groups = |shared: &[&[usize]]| -> Vec<Vec<usize>> {
            let face = |(i, on): (usize, &&[usize])| FaceB {
                surface: Arc::new(Surface::Plane {
                    position: placement([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                }),
                sense: true,
                loops: vec![
                    vec![(100 + i, true)],
                    on.iter().map(|&e| (e, true)).collect(),
                ],
                colour: None,
            };
            connected(shared.iter().enumerate().map(face).collect())
                .iter()
                .map(|g| g.iter().map(|f| f.loops[0][0].0 - 100).collect())
                .collect()
        };
        assert_eq!(
            groups(&[&[0], &[], &[1], &[0, 1]]),
            [vec![0, 2, 3], vec![1]]
        );
        assert_eq!(groups(&[&[0], &[1], &[0], &[1]]), [[0, 2], [1, 3]]);
        assert_eq!(groups(&[&[], &[], &[]]), [[0], [1], [2]]);
        assert!(groups(&[]).is_empty());
    }
}
