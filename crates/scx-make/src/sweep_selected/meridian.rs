// Written for solidcorex. Apache-2.0.
//! Whether a curve turned about an axis sweeps a regular surface that passes each parallel
//! circle once: its meridian image, the distance from the axis and the height along it
//! `M(t) = (rho(t), h(t))`, is regular and one-to-one.
//!
//! The surface `rot(u) C(t)` has `S_u = a x (C - o)` (length `rho`, along the parallel) and
//! `S_t = C'`, so it is regular where `rho > 0` and `M' != 0` (`C'` not along the parallel),
//! and two of its points coincide only where `M` takes one value twice. The pin turns any
//! curve that misses the axis; this proves the surface sound first, decided up front from
//! the curve alone, with no retry.
//!
//! The certificate cuts the curve where its derivative jumps (a knot of multiplicity its
//! degree, as a circle's NURBS form joins its spans), reads each part's derivative splines
//! on its own, splits the parts at their knots, then halves pieces until it settles:
//!
//! - **Each piece** has `h` or `rho^2` strictly monotone: every B-spline coefficient of the
//!   sign spline of its derivative (`N' W - N W'` for `h = N / W`, `P' W - 2 P W'` for
//!   `rho^2 = P / W^2`) lies past its rounding on one side. The piece's image is then a
//!   graph over that coordinate, one-to-one and regular. The certified turning points of
//!   `h` lie inside pieces where `rho` is monotone, and those of `rho` where `h` is.
//! - **Two pieces next to each other** share a monotone coordinate with the same sense, so
//!   their union is one graph and they meet only at their joint.
//! - **Two pieces farther apart** either share one with every piece between them (one
//!   graph again), or have boxes in `(rho, h)` apart by more than the zone: `h` within its
//!   control heights, `rho^2` within the ratios of the coefficients of `P` and `W^2`
//!   (positive weights).
//!
//! A piece where `M'` vanishes within rounding at an end or the middle (a singular point of
//! the surface, or a curve folded onto itself) is not proved, and neither is one that
//! cannot be halved further in the parameter's precision.
//!
//! **A pole.** An end of the curve on the axis (its control point on its foot there, as the
//! caller moves it) is where the surface collapses to a point, not a singular point of the
//! meridian image to refuse: `rho^2 = |Q|^2 / W^2` has a double root there, so the sign
//! spline of `(rho^2)'` is zero at that end. A piece holding a pole end skips the singular
//! test there, and its `(rho^2)'` coefficient at that end is read as that exact zero when it
//! lies within its rounding: the others past their rounding on one side then prove `rho^2`
//! strictly monotone inside the piece (a curve leaving the pole square to the axis, as a
//! sphere's meridian does, its height still).

use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

/// Monotone senses of a piece's meridian coordinates, as bits.
const H_UP: u8 = 1;
const H_DOWN: u8 = 2;
const R_UP: u8 = 4;
const R_DOWN: u8 = 8;

/// The splines the certificate reads, built once for the whole curve.
struct Meridian<'a> {
    form: &'a NurbsCurve<3>,
    origin: Point3,
    axis: Vec3,
    /// The sign spline of `h'`, and its rounding.
    dh: NurbsCurve<1>,
    eh: f64,
    /// The sign spline of `(rho^2)'`, and its rounding.
    dr: NurbsCurve<1>,
    er: f64,
    /// `rho^2 W^2` and `W^2` (`None` for a polynomial curve), on one knot vector.
    p: NurbsCurve<1>,
    w2: Option<NurbsCurve<1>>,
    /// The parameters of the curve's pole ends within this part.
    poles: [Option<f64>; 2],
}

/// What one piece proves: its monotone senses and its box in `(rho, h)`.
struct Piece {
    mono: u8,
    rho: [f64; 2],
    h: [f64; 2],
}

/// The scalar spline of `values` on the form's knots.
fn scalar(form: &NurbsCurve<3>, values: Vec<[f64; 1]>) -> Option<NurbsCurve<1>> {
    NurbsCurve::new(form.knot_vector().clone(), values, None).ok()
}

/// The senses of `d` over a piece: `up` if every coefficient is past `e` above zero, `down`
/// if every one is past it below. `zero` marks the first and last coefficients that are an
/// exact zero (a pole end's, module docs) where they lie within `e` of it; the others decide.
fn senses(d: &NurbsCurve<1>, e: f64, up: u8, down: u8, zero: [bool; 2]) -> u8 {
    let c = d.points();
    let last = c.len().saturating_sub(1);
    let held = |i: usize, x: f64| x.abs() <= e && ((i == 0 && zero[0]) || (i == last && zero[1]));
    let rest = || {
        c.iter()
            .enumerate()
            .filter(|&(i, x)| !held(i, x[0]))
            .map(|(_, x)| x[0])
    };
    if rest().next().is_none() {
        0
    } else if rest().all(|x| x > e) {
        up
    } else if rest().all(|x| x < -e) {
        down
    } else {
        0
    }
}

impl<'a> Meridian<'a> {
    fn new(
        form: &'a NurbsCurve<3>,
        origin: Point3,
        axis: Vec3,
        poles: [Option<f64>; 2],
    ) -> Option<Self> {
        let count = form.points().len();
        let weights = form
            .weights()
            .map_or_else(|| vec![1.0; count], <[f64]>::to_vec);
        let o = origin - Point3::ORIGIN;
        let ao = axis.dot(o);
        let homog = |c: &[f64; 3], w: f64| (Vec3::new(c[0], c[1], c[2]) - o) * w;
        // `N`: the height numerator; `Q_k`: the components of the homogeneous point less
        // `W o`, less its part along the axis.
        let n: Vec<[f64; 1]> = form
            .points()
            .iter()
            .zip(&weights)
            .map(|(c, &w)| [homog(c, w).dot(axis)])
            .collect();
        let q: Vec<Vec3> = form
            .points()
            .iter()
            .zip(&weights)
            .map(|(c, &w)| {
                let v = homog(c, w);
                v - axis * v.dot(axis)
            })
            .collect();
        let curve_n = scalar(form, n)?;
        let mut p: Option<NurbsCurve<1>> = None;
        let parts: [fn(&Vec3) -> f64; 3] = [|v| v.x, |v| v.y, |v| v.z];
        for part in parts {
            let qk = scalar(form, q.iter().map(|v| [part(v)]).collect())?;
            let sq = qk.times(&qk).ok()?;
            p = Some(match p {
                None => sq,
                Some(s) => s.sum(&sq).ok()?,
            });
        }
        let p = p?;
        // Rounding, as `monotone_along`: each input coefficient within `gamma(8)` of its
        // magnitude; a derivative coefficient `deg` times a difference over a knot span at
        // least `span`; products and the splits' convex sums keep magnitudes. `gamma(32 deg
        // + 16)` of the magnitudes covers every step, splits included, with room.
        let deg = form.degree();
        let knots = form.knots();
        let span = (0..count.saturating_sub(1))
            .filter_map(|i| Some(knots.get(i + deg + 1)? - knots.get(i + 1)?))
            .filter(|&s| s > 0.0)
            .fold(f64::INFINITY, f64::min);
        let mag = form
            .points()
            .iter()
            .zip(&weights)
            .map(|(c, &w)| w.abs() * (c[0].abs() + c[1].abs() + c[2].abs() + o.length() * 3.0))
            .fold(0.0_f64, f64::max);
        let big_n = mag + ao.abs() * weights.iter().fold(0.0_f64, |m, w| m.max(w.abs()));
        let big_p = 3.0 * (2.0 * mag) * (2.0 * mag);
        let big_w = weights.iter().fold(0.0_f64, |m, w| m.max(w.abs()));
        #[allow(clippy::cast_precision_loss)]
        let slope = 4.0 * deg as f64 / span;
        let dn = curve_n.derivative_curve(1).ok()?;
        let dp = p.derivative_curve(1).ok()?;
        let (dh, dr, w2, size_h, size_r) = if form.is_rational() {
            let w: Vec<[f64; 1]> = weights.iter().map(|&w| [w]).collect();
            let cw = scalar(form, w)?;
            let dw = cw.derivative_curve(1).ok()?;
            let dh = dn
                .times(&cw)
                .ok()?
                .difference(&curve_n.times(&dw).ok()?)
                .ok()?;
            let two_p = p.times(&dw).ok()?;
            let dr = dp
                .times(&cw)
                .ok()?
                .difference(&two_p.sum(&two_p).ok()?)
                .ok()?;
            let w2 = cw.times(&cw).ok()?;
            (
                dh,
                dr,
                Some(w2),
                2.0 * slope * big_n * big_w,
                4.0 * slope * big_p * big_w,
            )
        } else {
            (dn, dp, None, slope * big_n, 2.0 * slope * big_p)
        };
        if let Some(w2) = &w2
            && w2.knots() != p.knots()
        {
            return None;
        }
        let e = |size: f64, d: usize| gamma(32 * d + 16) * size;
        let (eh, er) = (e(size_h, deg), e(size_r, 2 * deg));
        (eh.is_finite() && er.is_finite()).then_some(Self {
            form,
            origin,
            axis,
            dh,
            eh,
            dr,
            er,
            p,
            w2,
            poles,
        })
    }

    /// Whether `M'` vanishes within rounding at `t`.
    fn singular(&self, t: f64) -> bool {
        let at = |d: &NurbsCurve<1>| d.point(t, Approach::Above).map_or(f64::INFINITY, |x| x[0]);
        at(&self.dh).abs() <= self.eh && at(&self.dr).abs() <= self.er
    }

    /// The piece over `[a, b]`, or `None` where it holds a singular point or cannot be read.
    fn piece(&self, a: f64, b: f64) -> Option<Piece> {
        let pole = |t: f64| self.poles.contains(&Some(t));
        if [a, 0.5 * (a + b), b]
            .into_iter()
            .any(|t| !pole(t) && self.singular(t))
        {
            return None;
        }
        let over = Extent1d::new(a, b)?;
        let dh = self.dh.trimmed(over).ok()?;
        let dr = self.dr.trimmed(over).ok()?;
        let mono = senses(&dh, self.eh, H_UP, H_DOWN, [false; 2])
            | senses(&dr, self.er, R_UP, R_DOWN, [pole(a), pole(b)]);
        let form = self.form.trimmed(over).ok()?;
        let ao = self.axis.dot(self.origin - Point3::ORIGIN);
        let mut h = [f64::INFINITY, f64::NEG_INFINITY];
        for c in form.points() {
            let y = self.axis.dot(Vec3::new(c[0], c[1], c[2])) - ao;
            h = [h[0].min(y), h[1].max(y)];
        }
        let p = self.p.trimmed(over).ok()?;
        let mut r2 = [f64::INFINITY, f64::NEG_INFINITY];
        match &self.w2 {
            None => {
                for x in p.points() {
                    r2 = [r2[0].min(x[0]), r2[1].max(x[0])];
                }
            }
            Some(w2) => {
                let w2 = w2.trimmed(over).ok()?;
                if w2.points().len() != p.points().len() {
                    return None;
                }
                for (x, w) in p.points().iter().zip(w2.points()) {
                    if w[0] <= 0.0 {
                        return None;
                    }
                    let y = x[0] / w[0];
                    r2 = [r2[0].min(y), r2[1].max(y)];
                }
            }
        }
        let root = |x: f64| x.max(0.0).sqrt();
        Some(Piece {
            mono,
            rho: [root(r2[0]), root(r2[1])],
            h,
        })
    }
}

/// Whether two boxes lie apart by more than `zone` in `rho` or in `h`.
fn apart(a: &Piece, b: &Piece, zone: f64) -> bool {
    let gap = |x: [f64; 2], y: [f64; 2]| (y[0] - x[1]).max(x[0] - y[1]);
    gap(a.rho, b.rho) > zone || gap(a.h, b.h) > zone
}

/// `form` cut at each interior knot of multiplicity its degree or more, where its derivative
/// jumps (a circle's NURBS form joins its quarter spans so): each part a spline whose
/// derivative is a spline, which [`Meridian::new`] reads. `None` where a cut fails.
fn smooth_parts(form: &NurbsCurve<3>) -> Option<Vec<NurbsCurve<3>>> {
    let p = form.degree();
    let dom = form.domain();
    let cuts: Vec<f64> = form
        .knot_vector()
        .breakpoints()
        .filter(|&(k, m)| dom.min() < k && k < dom.max() && m >= p)
        .map(|(k, _)| k)
        .collect();
    let mut parts = Vec::with_capacity(cuts.len() + 1);
    let mut rest = form.clone();
    for k in cuts {
        let (left, right) = rest.split(k).ok()?;
        parts.push(left);
        rest = right;
    }
    parts.push(rest);
    Some(parts)
}

/// Whether `form` (positive weights) turned about the line through `origin` along the unit
/// `axis` has a regular, one-to-one meridian image (module docs), `poles` marking its ends
/// on the axis (start, end; their control points on their feet). `zone` is the resolution's:
/// a piece is halved only while its box is wider than the zone, so a curve whose image comes
/// back within the zone of itself, or turns along its parallels, is not proved after about
/// `log2(size / zone)` halvings, each keeping only the pieces next to the trouble. The form
/// is first cut where its derivative jumps ([`smooth_parts`]); the pieces of all the parts
/// are then one sequence along the curve, each read on its own part's splines.
pub(super) fn one_to_one(
    form: &NurbsCurve<3>,
    origin: Point3,
    axis: Vec3,
    zone: f64,
    poles: [bool; 2],
) -> bool {
    let Some(parts) = smooth_parts(form) else {
        return false;
    };
    let dom = form.domain();
    let ends = [poles[0].then_some(dom.min()), poles[1].then_some(dom.max())];
    let Some(ms) = parts
        .iter()
        .map(|f| Meridian::new(f, origin, axis, ends))
        .collect::<Option<Vec<_>>>()
    else {
        return false;
    };
    let mut pieces: Vec<(usize, [f64; 2], Piece)> = Vec::new();
    for (i, (part, m)) in parts.iter().zip(&ms).enumerate() {
        let mut cuts: Vec<f64> = part.knots().to_vec();
        cuts.dedup();
        for w in cuts.windows(2) {
            let (Some(&a), Some(&b)) = (w.first(), w.get(1)) else {
                continue;
            };
            match m.piece(a, b) {
                Some(x) => pieces.push((i, [a, b], x)),
                None => return false,
            }
        }
    }
    loop {
        let mut halve: Vec<bool> = pieces.iter().map(|(_, _, x)| x.mono == 0).collect();
        if !halve.contains(&true) {
            for i in 0..pieces.len() {
                let Some((_, _, x)) = pieces.get(i) else {
                    continue;
                };
                let mut run = x.mono;
                for j in i + 1..pieces.len() {
                    let Some((_, _, y)) = pieces.get(j) else {
                        continue;
                    };
                    run &= y.mono;
                    let fine = run != 0 || (j > i + 1 && apart(x, y, zone));
                    if !fine {
                        for k in [i, j] {
                            if let Some(s) = halve.get_mut(k) {
                                *s = true;
                            }
                        }
                    }
                }
            }
        }
        if !halve.contains(&true) {
            return true;
        }
        let mut next = Vec::with_capacity(pieces.len() + 2);
        for ((part, [a, b], x), h) in pieces.into_iter().zip(halve) {
            if !h {
                next.push((part, [a, b], x));
                continue;
            }
            let mid = 0.5 * (a + b);
            // A piece within the zone, or one the parameter's precision cannot halve, is not
            // proved.
            let size = (x.rho[1] - x.rho[0]).max(x.h[1] - x.h[0]);
            if size <= zone || !(mid > a && mid < b) {
                return false;
            }
            let Some(m) = ms.get(part) else {
                return false;
            };
            for [lo, hi] in [[a, mid], [mid, b]] {
                match m.piece(lo, hi) {
                    Some(y) => next.push((part, [lo, hi], y)),
                    None => return false,
                }
            }
        }
        pieces = next;
    }
}

#[cfg(test)]
mod tests {
    use super::one_to_one;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};

    /// The cubic `(2 + t^2, 1, t^3 - t)` over `[a, b]` as one Bezier piece (control points
    /// by blossoming). About the z axis its meridian image is `(sqrt(x^2 + 1), h)`, which
    /// meets itself only where `t = 1` and `t = -1` (both at `x = 3, h = 0`).
    fn loop_cubic(a: f64, b: f64) -> NurbsCurve<3> {
        let blossom = |c: [f64; 4], u: [f64; 3]| {
            c[0] + c[1] * (u[0] + u[1] + u[2]) / 3.0
                + c[2] * (u[0] * u[1] + u[0] * u[2] + u[1] * u[2]) / 3.0
                + c[3] * u[0] * u[1] * u[2]
        };
        let (x, h) = ([2.0, 0.0, 1.0, 0.0], [0.0, -1.0, 0.0, 1.0]);
        let args = [[a, a, a], [a, a, b], [a, b, b], [b, b, b]];
        let points = args
            .iter()
            .map(|&u| [blossom(x, u), 1.0, blossom(h, u)])
            .collect();
        let knots = KnotVector::new(3, vec![a, a, a, a, b, b, b, b]).unwrap();
        NurbsCurve::new(knots, points, None).unwrap()
    }

    #[test]
    fn a_meridian_image_turning_in_both_coordinates_is_one_to_one_short_of_its_crossing() {
        let (o, z) = (Point3::ORIGIN, Vec3::Z);
        // Its distance turns at t = 0, its height at t = +-1/sqrt 3; no crossing.
        assert!(one_to_one(&loop_cubic(-0.9, 0.9), o, z, 1e-8, [false; 2]));
        // Past t = +-1 the image crosses itself: not proved.
        assert!(!one_to_one(&loop_cubic(-1.2, 1.2), o, z, 1e-8, [false; 2]));
    }

    #[test]
    fn a_curve_tangent_to_its_parallels_is_not_proved() {
        // The circle of radius 2 about the axis, a quarter of it: rho and h constant, so the
        // surface is singular everywhere (it turns along itself).
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let quarter = NurbsCurve::new(
            knots,
            vec![[2.0, 0.0, 1.0], [2.0, 2.0, 1.0], [0.0, 2.0, 1.0]],
            Some(vec![1.0, w, 1.0]),
        )
        .unwrap();
        assert!(!one_to_one(
            &quarter,
            Point3::ORIGIN,
            Vec3::Z,
            1e-8,
            [false; 2]
        ));
    }
}
