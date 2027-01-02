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
//! **Its work** is paid for before it is done, the stop asked each time: a piece by the control
//! points it is cut from, and a piece held against the later ones by one unit each.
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

use crate::sweep_solid::SweepSolidError;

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
    /// `rho^2 W^2` and `W^2` (`None` for a polynomial curve), on one knot vector, each with how far
    /// it is at most from the exact one.
    p: (NurbsCurve<1>, f64),
    w2: Option<(NurbsCurve<1>, f64)>,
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

/// `so_far` and `next`, each a spline and how far it is at most off, added.
fn added(
    so_far: Option<(NurbsCurve<1>, f64)>,
    next: (NurbsCurve<1>, f64),
) -> Option<(NurbsCurve<1>, f64)> {
    match so_far {
        None => Some(next),
        Some((s, off)) => Some((s.sum(&next.0).ok()?, off + next.1)),
    }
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
        // `P = sum Q_k^2`, and its slope from the slopes of the `Q_k`: a slope of `P` as rounded
        // divides its rounding by the length of a span.
        let (mut p, mut dp) = (None, None);
        let parts: [fn(&Vec3) -> f64; 3] = [|v| v.x, |v| v.y, |v| v.z];
        for part in parts {
            let qk = scalar(form, q.iter().map(|v| [part(v)]).collect())?;
            let slope = qk.derivative_curve(1).ok()?;
            p = Some(added(p, qk.times_with_distance(&qk).ok()?)?);
            dp = Some(added(dp, slope.times_with_distance(&qk).ok()?)?);
        }
        let (p, off_p) = p?;
        let (half, off_half) = dp?;
        let (dp, off_dp) = (half.sum(&half).ok()?, 2.0 * off_half);
        // Rounding, as `monotone_along`: each input coefficient within `gamma(8)` of its
        // magnitude; a derivative coefficient `deg` times a difference over a knot span at
        // least `span`; products and the splits' convex sums keep magnitudes. `gamma(32 deg
        // + 16)` of the magnitudes covers every step, splits included, with room but for the
        // joining of a product's pieces, whose error is measured and added.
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
        let (dh, dr, w2, size_h, size_r, off_h, off_r) = if form.is_rational() {
            let w: Vec<[f64; 1]> = weights.iter().map(|&w| [w]).collect();
            let cw = scalar(form, w)?;
            let dw = cw.derivative_curve(1).ok()?;
            let (a, off_a) = dn.times_with_distance(&cw).ok()?;
            let (b, off_b) = curve_n.times_with_distance(&dw).ok()?;
            let dh = a.difference(&b).ok()?;
            let (c, off_c) = dp.times_with_distance(&cw).ok()?;
            let (d, off_d) = p.times_with_distance(&dw).ok()?;
            let dr = c.difference(&d.sum(&d).ok()?).ok()?;
            let w2 = cw.times_with_distance(&cw).ok()?;
            let most =
                |c: &NurbsCurve<1>| c.points().iter().fold(0.0_f64, |m, x| m.max(x[0].abs()));
            // What `P` and its slope are off goes through the products they are factors of.
            let off_r = off_c + off_dp * big_w + 2.0 * (off_d + off_p * most(&dw));
            (
                dh,
                dr,
                Some(w2),
                2.0 * slope * big_n * big_w,
                4.0 * slope * big_p * big_w,
                off_a + off_b,
                off_r,
            )
        } else {
            (
                dn,
                dp,
                None,
                slope * big_n,
                2.0 * slope * big_p,
                0.0,
                off_dp,
            )
        };
        if let Some((w2, _)) = &w2
            && w2.knots() != p.knots()
        {
            return None;
        }
        let e = |size: f64, d: usize| gamma(32 * d + 16) * size;
        let (eh, er) = (e(size_h, deg) + off_h, e(size_r, 2 * deg) + off_r);
        (eh.is_finite() && er.is_finite()).then_some(Self {
            form,
            origin,
            axis,
            dh,
            eh,
            dr,
            er,
            p: (p, off_p),
            w2,
            poles,
        })
    }

    /// Whether `M'` vanishes within rounding at `t`.
    fn singular(&self, t: f64) -> bool {
        let at = |d: &NurbsCurve<1>| d.point(t, Approach::Above).map_or(f64::INFINITY, |x| x[0]);
        at(&self.dh).abs() <= self.eh && at(&self.dr).abs() <= self.er
    }

    /// [`piece`](Self::piece), paid for first: it is cut from all the control points of this part.
    fn paid_piece(
        &self,
        a: f64,
        b: f64,
        pay: &mut dyn FnMut(usize) -> Result<(), SweepSolidError>,
    ) -> Result<Option<Piece>, SweepSolidError> {
        pay(self.form.points().len())?;
        Ok(self.piece(a, b))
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
        let (p, off_p) = (self.p.0.trimmed(over).ok()?, self.p.1);
        let mut r2 = [f64::INFINITY, f64::NEG_INFINITY];
        match &self.w2 {
            None => {
                for x in p.points() {
                    r2 = [r2[0].min(x[0] - off_p), r2[1].max(x[0] + off_p)];
                }
            }
            Some((w2, off_w)) => {
                let w2 = w2.trimmed(over).ok()?;
                if w2.points().len() != p.points().len() {
                    return None;
                }
                for (x, w) in p.points().iter().zip(w2.points()) {
                    let least = w[0] - off_w;
                    if least.is_nan() || least <= 0.0 {
                        return None;
                    }
                    let (low, high) = ((x[0] - off_p) / (w[0] + off_w), (x[0] + off_p) / least);
                    r2 = [r2[0].min(low), r2[1].max(high)];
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
///
/// `pay` is asked for the units of each step before it is taken (module docs).
///
/// # Errors
///
/// `pay`'s, as it gives them: the curve is then neither proved nor told not to be.
pub(super) fn one_to_one(
    form: &NurbsCurve<3>,
    origin: Point3,
    axis: Vec3,
    zone: f64,
    poles: [bool; 2],
    pay: &mut dyn FnMut(usize) -> Result<(), SweepSolidError>,
) -> Result<bool, SweepSolidError> {
    let Some(parts) = smooth_parts(form) else {
        return Ok(false);
    };
    let dom = form.domain();
    let ends = [poles[0].then_some(dom.min()), poles[1].then_some(dom.max())];
    let Some(ms) = parts
        .iter()
        .map(|f| Meridian::new(f, origin, axis, ends))
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(false);
    };
    let mut pieces: Vec<(usize, [f64; 2], Piece)> = Vec::new();
    for (i, (part, m)) in parts.iter().zip(&ms).enumerate() {
        let mut cuts: Vec<f64> = part.knots().to_vec();
        cuts.dedup();
        for w in cuts.windows(2) {
            let (Some(&a), Some(&b)) = (w.first(), w.get(1)) else {
                continue;
            };
            match m.paid_piece(a, b, pay)? {
                Some(x) => pieces.push((i, [a, b], x)),
                None => return Ok(false),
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
                pay(pieces.len() - (i + 1))?;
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
            return Ok(true);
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
                return Ok(false);
            }
            let Some(m) = ms.get(part) else {
                return Ok(false);
            };
            for [lo, hi] in [[a, mid], [mid, b]] {
                match m.paid_piece(lo, hi, pay)? {
                    Some(y) => next.push((part, [lo, hi], y)),
                    None => return Ok(false),
                }
            }
        }
        pieces = next;
    }
}

#[cfg(test)]
mod tests {
    use super::super::one_way::Work;
    use super::{Meridian, one_to_one};
    use crate::sweep_solid::SweepSolidError;
    use scx_num::budget::{Budget, Stop};
    use scx_num::error::ErrorKind;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};

    /// [`one_to_one`] about the z axis, its ends off it, paid by `pay`.
    fn read(
        form: &NurbsCurve<3>,
        pay: &mut dyn FnMut(usize) -> Result<(), SweepSolidError>,
    ) -> Result<bool, SweepSolidError> {
        one_to_one(form, Point3::ORIGIN, Vec3::Z, 1e-8, [false; 2], pay)
    }

    /// [`read`] with nothing to pay.
    fn proved(form: &NurbsCurve<3>) -> bool {
        read(form, &mut |_| Ok(())).unwrap()
    }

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
        // Its distance turns at t = 0, its height at t = +-1/sqrt 3; no crossing.
        assert!(proved(&loop_cubic(-0.9, 0.9)));
        // Past t = +-1 the image crosses itself: not proved.
        assert!(!proved(&loop_cubic(-1.2, 1.2)));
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
        assert!(!proved(&quarter));
    }

    /// `(x + (t - s)^3, 1, (t - s)^2)` on `[0, 1]` as a curve of degree `p` with the simple knots
    /// `inner`, control points by blossoming: a cusp at `s`, where its slope is zero. No plane through
    /// the `z` axis holds it: a wall in one is proved otherwise.
    fn cusp(p: usize, x: f64, s: f64, inner: &[f64]) -> NurbsCurve<3> {
        let knots = [&vec![0.0; p + 1], inner, &vec![1.0; p + 1]].concat();
        let q = p as f64;
        let points = knots[1..knots.len() - 1]
            .windows(p)
            .map(|args| {
                // the sums of the products of two and of three of them
                let (mut one, mut two, mut three) = (0.0, 0.0, 0.0);
                for u in args.iter().map(|u| u - s) {
                    three += two * u;
                    two += one * u;
                    one += u;
                }
                let pairs = q * (q - 1.0) / 2.0;
                [x + three / (pairs * (q - 2.0) / 3.0), 1.0, two / pairs]
            })
            .collect();
        NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points, None).unwrap()
    }

    /// The sign of `(rho^2)'` is read past what it is counted to be off, and it is never off by
    /// more. Across a short span the slope of `rho^2` as rounded is: by hundreds of thousands of times
    /// at a span of `1e-10`.
    #[test]
    fn the_slope_of_the_distance_is_within_what_is_counted_across_a_short_span() {
        for p in [3, 5, 7, 9] {
            for wide in [1e-2, 1e-4, 1e-6, 1e-8, 1e-10] {
                let (a, b) = (0.5, 0.5 + wide);
                let c = cusp(p, 3.0, 0.3, &[a, b]);
                let m = Meridian::new(&c, Point3::ORIGIN, Vec3::Z, [None; 2]).unwrap();
                for i in 0..=16 {
                    let t = a + wide * f64::from(i) / 16.0;
                    let [at, slope] = c.derivs::<2>(t, Approach::Above).unwrap()[..2] else {
                        panic!()
                    };
                    let want = 2.0 * at[0] * slope[0];
                    let got = m.dr.point(t, Approach::Above).unwrap()[0];
                    assert!(
                        (got - want).abs() <= m.er,
                        "{p}, {wide:e}: {got} for {want}"
                    );
                }
            }
        }
    }

    /// A curve turned about an axis is singular at a cusp, also where the cusp is within a short
    /// span: it is never proved regular.
    #[test]
    fn a_cusp_within_a_short_span_is_not_proved() {
        for p in [3, 5, 7] {
            for wide in [1e-4, 1e-6, 1e-12] {
                for i in 0..100 {
                    let at = f64::from(i) / 100.0;
                    let s = 0.3 + 0.4 * at;
                    let a = s - wide * (0.05 + 0.9 * at);
                    let c = cusp(p, 2.0 + 5.0 * at, s, &[a, a + wide]);
                    assert!(!proved(&c), "{p}, {wide:e}, {s}");
                }
            }
        }
    }

    /// A cubic in the plane `y = 1` with the knots `k0` and `k0 + wide` in `[0, 1]`, singular at the
    /// middle of that span: there its distance from `z`, which grows on either side, stands still,
    /// and its height turns. `bend` are the second derivatives of the two, the distance's going from
    /// minus to plus across the span.
    fn halt(rho: f64, bend: [f64; 2], k0: f64, wide: f64) -> NurbsCurve<3> {
        let knots = [0.0, 0.0, 0.0, 0.0, k0, k0 + wide, 1.0, 1.0, 1.0, 1.0];
        let wide = knots[5] - knots[4];
        // the coefficients of degree `p` from the first one and those of the slope
        let summed = |first: f64, slope: &[f64], p: usize| {
            let u = &knots[3 - p..knots.len() - (3 - p)];
            let mut c = vec![first];
            for (i, q) in slope.iter().enumerate() {
                c.push(c[i] + q * (u[i + p + 1] - u[i + 1]) / p as f64);
            }
            c
        };
        let [a, b] = bend;
        let x = summed(rho, &summed(a * (k0 + wide / 4.0), &[-a, -a, a, a], 2), 3);
        let z = summed(0.0, &summed(-b * (k0 + wide / 2.0), &[b; 4], 2), 3);
        let points = x.iter().zip(&z).map(|(&x, &z)| [x, 1.0, z]).collect();
        NurbsCurve::new(KnotVector::new(3, knots.to_vec()).unwrap(), points, None).unwrap()
    }

    /// A cubic that is singular within a short span is never proved regular: the slope of its
    /// distance there is less than the rounding of a product divided by the span.
    #[test]
    fn a_cubic_that_halts_within_a_short_span_is_not_proved() {
        for wide in [1e-6, 1e-7, 1e-8, 1e-9] {
            let mut passed = 0;
            for n in 0..250_u32 {
                let at = |k: u32| f64::from((n * 7919 + k * 104_729) % 9973) / 9973.0;
                let (rho, k0) = (2.0 + 5.0 * at(3), 0.3 + 0.4 * at(1));
                let c = halt(rho, [1.0 + at(4), 1.0 + at(5)], k0, wide);
                let slope = c.derivs::<2>(k0 + wide / 2.0, Approach::Above).unwrap()[1];
                assert!(slope.iter().all(|x| x.abs() < 1e-14), "{slope:?}");
                passed += usize::from(proved(&c));
            }
            assert_eq!(passed, 0, "of 250 at {wide:e}");
        }
    }

    /// Each piece and each pair is paid for before it is read: a grant of what the proof takes is
    /// enough, one unit less runs out, and a stop set on the way ends it at the next step. None of
    /// them is the answer that the curve is not proved.
    #[test]
    fn the_pieces_and_their_pairs_are_paid_before_they_are_read() {
        // the pieces made until each has a sense of its own, and how many of them are left then to
        // be held against each other; the second curve crosses itself and is not proved
        for (form, want, made_first, left) in [
            (loop_cubic(-0.9, 0.9), true, 7, 4),
            (loop_cubic(-1.2, 1.2), false, 11, 6),
        ] {
            // the stop is set once `halt` units are paid
            let run = |limit: u64, halt: u64| {
                let (mut budget, stop) = (Budget::new(limit), Stop::new());
                let (mut paid, mut steps) = (0, Vec::new());
                let mut work = Work::new(&mut budget, &stop);
                let made = read(&form, &mut |units| {
                    if paid >= halt {
                        stop.set();
                    }
                    work.read(units)?;
                    paid += units as u64;
                    steps.push(units as u64);
                    Ok(())
                });
                (made.map_err(|e| e.kind()), budget.used(), steps)
            };
            let (made, told, steps) = run(1 << 20, u64::MAX);
            assert_eq!(made, Ok(want));
            assert_eq!(steps.iter().sum::<u64>(), told);
            // four control points a piece, and a unit for each later piece
            let first: Vec<u64> = core::iter::repeat_n(4, made_first)
                .chain((0..left).rev())
                .collect();
            assert_eq!(steps[..first.len()], first);

            let (made, used, _) = run(told, u64::MAX);
            assert_eq!((made, used), (Ok(want), told));
            for short in [0, 3, 27, 28, told / 2, told - 1] {
                let (made, used, _) = run(short, u64::MAX);
                assert_eq!(made, Err(ErrorKind::Exhausted), "{short} of {told}");
                assert!(used > short && used <= told, "{short} of {told}: {used}");
            }
            for halt in [0, 4, 28, told / 2] {
                let (made, used, _) = run(u64::MAX, halt);
                assert_eq!(made, Err(ErrorKind::Cancelled), "{halt} of {told}");
                // the step that reaches `halt` is the last one taken
                let most = steps.iter().max().unwrap();
                assert!(used >= halt && used < halt + most, "{halt}: {used}");
            }
        }
    }
}
