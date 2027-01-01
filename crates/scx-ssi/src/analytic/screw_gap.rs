// Written for solidcorex. Apache-2.0.
//! How far a written section of a screw wall, and its pcurves, stand from what they lie on
//! ([`super::screw_plane`]): bounds read off the control points as they are stored, in
//! intervals.
//!
//! A section is a quotient whose weight `W = g_d - g_o` runs to nought toward a ruling lying in
//! the cutter. What the coefficients are rounded by is of the wall's own size and is divided by
//! that weight, so no fixed allowance holds it. Here each difference is written over the pieces'
//! own positive weights as one polynomial over another, both of one degree, and the quotient is
//! at most the largest of the coefficients' quotients: with `W_i > 0`,
//! `|sum B_i n_i| / sum B_i W_i <= max |n_i| / W_i`.
//!
//! A curve `P / q` and the net's point `M / m` at its pcurve are, but for rounding, one quotient
//! written alike: `P = M` and `q = m` at one degree. So with `r = P - M` and `e = q - m`,
//! `P / q - M / m = (r - (M / m) e) / q`, and only differences are multiplied by a length.
//!
//! Every value is worked out beside the sum of its terms' sizes ([`Sum`]): of `k` roundings on any
//! way through it, a value is off by `k` halves of `EPSILON` of that sum at most (Higham, Accuracy
//! and Stability of Numerical Algorithms, 3.1). None here has more than 40, and [`Sum::most`]
//! allows 128.
//!
//! Polynomials are held by their Bernstein coefficients times the binomials, so a product is a
//! plain convolution; the binomials cancel in the quotients.

use core::ops::{Add, Div, Mul, Sub};

use scx_num::vector3d::Vec3;
use scx_surface::Plane;

/// A value worked out in floating point from stored ones, and the same with every term taken by
/// its size.
#[derive(Clone, Copy)]
struct Sum {
    value: f64,
    size: f64,
}

impl Sum {
    const NIL: Self = Self {
        value: 0.0,
        size: 0.0,
    };

    /// A stored value, or the difference of two: one rounding, of its own size.
    const fn of(x: f64) -> Self {
        Self {
            value: x,
            size: x.abs(),
        }
    }

    /// The most the exact value comes to, either way.
    fn most(self) -> f64 {
        self.value.abs() + 64.0 * f64::EPSILON * self.size
    }
}

impl Add for Sum {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            value: self.value + b.value,
            size: self.size + b.size,
        }
    }
}

impl Sub for Sum {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self {
            value: self.value - b.value,
            size: self.size + b.size,
        }
    }
}

impl Mul for Sum {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self {
            value: self.value * b.value,
            size: self.size * b.size,
        }
    }
}

/// By a stored positive number.
impl Div<f64> for Sum {
    type Output = Self;
    fn div(self, b: f64) -> Self {
        Self {
            value: self.value / b,
            size: self.size / b,
        }
    }
}

/// One of the wall's spans and the part of it a piece runs over.
pub(super) struct Under<'a> {
    /// The rows' homogeneous control points, at the places 0 and 1, and their weights.
    pub(super) rows: [&'a [[f64; 3]; 3]; 2],
    pub(super) w: &'a [f64; 3],
    /// The span's parameters, and the piece's.
    pub(super) t: [f64; 2],
    pub(super) part: [f64; 2],
    /// The wall's `v` at the place 0, and from there to the place 1.
    pub(super) v: [f64; 2],
}

/// How far a piece may stand from the wall's net at its pcurve's point, and off the cutter's
/// level function there (both mm).
#[derive(Clone, Copy, Debug)]
pub(super) struct Off {
    pub(super) wall: f64,
    pub(super) level: f64,
}

/// A stored polynomial's Bernstein coefficients, each times its binomial.
fn scaled<const N: usize>(c: [f64; N]) -> [Sum; N] {
    let mut binomial = 1.0;
    let mut i = 0.0;
    c.map(|x| {
        let y = Sum::of(x) * Sum::of(binomial);
        // exact: whole numbers, of degree 4 at most
        #[expect(clippy::cast_precision_loss, reason = "a small degree")]
        let left = (N - 1) as f64 - i;
        i += 1.0;
        binomial = binomial * left / i;
        y
    })
}

/// The product of two, of degree `N - 1` (`A + B = N + 1`).
fn times<const A: usize, const B: usize, const N: usize>(a: &[Sum; A], b: &[Sum; B]) -> [Sum; N] {
    const { assert!(A + B == N + 1) };
    let mut out = [Sum::NIL; N];
    for (i, &x) in a.iter().enumerate() {
        for (o, &y) in out.iter_mut().skip(i).zip(b) {
            *o = *o + x * y;
        }
    }
    out
}

fn with<const N: usize>(a: &[Sum; N], b: &[Sum; N], f: impl Fn(Sum, Sum) -> Sum) -> [Sum; N] {
    core::array::from_fn(|i| match (a.get(i), b.get(i)) {
        (Some(&x), Some(&y)) => f(x, y),
        _ => Sum::NIL,
    })
}

/// The most `|n / d|` comes to over a piece, `n` and `d` of one degree; `None` where a
/// coefficient of `d` is not proved positive.
fn most(n: impl Iterator<Item = f64>, d: &[Sum]) -> Option<f64> {
    let mut out = 0.0_f64;
    for (n, d) in n.zip(d) {
        let least = d.value - 64.0 * f64::EPSILON * d.size;
        let q = n / least * (1.0 + 8.0 * f64::EPSILON);
        if !(least > 0.0 && q.is_finite()) {
            return None;
        }
        out = out.max(q);
    }
    Some(out)
}

/// A stored quadratic in Bernstein form over the part `[a, b]` of its span `[ta, tb]`, by its
/// blossom; as it is over the whole.
fn over(c: [f64; 3], [ta, tb]: [f64; 2], [a, b]: [f64; 2]) -> [Sum; 3] {
    if a == ta && b == tb {
        return scaled(c);
    }
    let [c0, c1, c2] = c.map(Sum::of);
    // both of a place's parts by one difference each, so neither loses its own size
    let place = |t: f64| [Sum::of(tb - t), Sum::of(t - ta)].map(|x| x / (tb - ta));
    let at = |[r, s]: [Sum; 2], [q, t]: [Sum; 2]| c0 * r * q + c1 * (s * q + t * r) + c2 * s * t;
    let (a, b) = (place(a), place(b));
    [at(a, a), Sum::of(2.0) * at(a, b), at(b, b)]
}

/// How far the piece of a section stands from the wall and the cutter, as written: `curve` its
/// homogeneous control points `(P w, w)`, `on_wall` its pcurve's `(u W, v W, _, W)`, both on one
/// parameter and of positive weights. The level function at the place `s` is
/// `n . X + (1 - s) c_0 + s c_1`, in mm, the same function's constants `c_0` and `c_1` on the
/// rows. `None` where a value is not finite or a weight not proved positive.
// perf: some 180 products of two a piece, each piece of a plane's or a cone's section.
pub(super) fn off(
    curve: &[[f64; 4]; 5],
    on_wall: &[[f64; 4]; 4],
    under: &Under<'_>,
    (n, [c0, c1]): (Vec3, [f64; 2]),
) -> Option<Off> {
    let one = [Sum::of(1.0); 2];
    let [px, py, pz, q] = columns(curve);
    let [uw, vw, _, ww] = columns(on_wall);
    let (q1, ww) = (times::<5, 2, 6>(&scaled(q), &one), scaled(ww));
    // `s W` and `(1 - s) W`, `s` the place of the pcurve's `v` between the rows.
    let [v0, length] = under.v;
    let sw = with(&scaled(vw), &ww, |v, w| (v - Sum::of(v0) * w) / length);
    let rw = with(&ww, &sw, |w, s| w - s);

    // The net at the piece's own parameter `t`, linear over it, and the pcurve's `v`.
    let w = over(*under.w, under.t, under.part);
    let m = times::<4, 3, 6>(&ww, &w);
    let e = with(&q1, &m, |a, b| a - b);
    let [ro, rd] = under.rows.map(columns);
    let mut apart = [[0.0; 3]; 6];
    let mut level = times::<4, 3, 6>(
        &with(&rw, &sw, |r, s| r * Sum::of(c0) + s * Sum::of(c1)),
        &w,
    );
    let axes = [px, py, pz].into_iter().zip(ro).zip(rd).zip(n.to_array());
    for (k, (((p, o), d), n)) in axes.enumerate() {
        let (o, d) = (over(o, under.t, under.part), over(d, under.t, under.part));
        let net = with(
            &times::<4, 3, 6>(&rw, &o),
            &times::<4, 3, 6>(&sw, &d),
            |a, b| a + b,
        );
        let p = times::<5, 2, 6>(&scaled(p), &one);
        for ((out, &p), &net) in apart.iter_mut().zip(&p).zip(&net) {
            if let Some(x) = out.get_mut(k) {
                *x = (p - net).most();
            }
        }
        level = with(&level, &net, |l, x| l + x * Sum::of(n));
    }
    let long = |x: [f64; 3]| Vec3::from_array(x).length();
    // The net's points between the rows lie no farther from the origin than the rows' own.
    let far = (under.rows.into_iter().flatten())
        .zip(under.w.iter().cycle())
        .map(|(&p, &w)| long(p) / w)
        .fold(0.0, f64::max);
    let rest = (apart.iter().zip(&e)).map(|(&r, e)| long(r) + 2.0 * far * e.most());
    let on_net = most(rest, &q1)?;

    // The pcurve's `u` against that parameter, times the rows' speed in it.
    let u = with(
        &times::<4, 2, 5>(&scaled(uw), &one),
        &times::<4, 2, 5>(&ww, &under.part.map(Sum::of)),
        |a, b| a - b,
    );
    let turned = most(u.iter().map(|x| x.most()), &times::<4, 2, 5>(&ww, &one))?;
    let wall = on_net + turned * speed(under);

    // The level function at the net's point, and from there to the curve's.
    let level = most(level.iter().map(|x| x.most()), &m)? + on_net * n.length();
    (wall.is_finite() && level.is_finite()).then_some(Off { wall, level })
}

/// The coordinates of `points`, each by itself.
fn columns<const D: usize, const N: usize>(points: &[[f64; D]; N]) -> [[f64; N]; D] {
    core::array::from_fn(|k| points.map(|p| p.get(k).copied().unwrap_or(f64::NAN)))
}

/// A bound of how fast a point of the net between the rows moves with `u` over the span, twice
/// what the control points give (a rational quadratic's `2 (w_max / w_min)^2 max |p' - p|`): the
/// place may lie a rounding outside the rows, the parameter outside the span.
fn speed(under: &Under<'_>) -> f64 {
    let (least, largest) =
        (under.w.iter()).fold((f64::INFINITY, 0.0_f64), |(a, b), &w| (a.min(w), b.max(w)));
    let step = under
        .rows
        .iter()
        .flat_map(|r| {
            let mut p = r.iter().zip(under.w);
            let mut next = || {
                p.next().map_or(Vec3::new(f64::NAN, 0.0, 0.0), |(&p, &w)| {
                    Vec3::from_array(p) * (1.0 / w)
                })
            };
            let (a, b, c) = (next(), next(), next());
            [(b - a).length(), (c - b).length()]
        })
        .fold(0.0, f64::max);
    let ratio = largest / least;
    4.0 * ratio * ratio * step / (under.t[1] - under.t[0])
}

/// How far the plane's point at the pcurve `on_plane` may stand from the curve `pts`, both
/// homogeneous on one parameter with the one weight `w`: the largest of the control points'.
pub(super) fn off_plane(plane: &Plane, pts: &[[f64; 4]], on_plane: &[[f64; 2]]) -> Option<f64> {
    let f = plane.frame();
    let of = |v: Vec3| v.to_array().map(Sum::of);
    let (o, x, y) = (
        of(f.origin().to_vec()),
        of(f.x().as_vec()),
        of(f.y().as_vec()),
    );
    let mut out = 0.0_f64;
    for (&[px, py, pz, w], &[a, b]) in pts.iter().zip(on_plane) {
        let mut off = [0.0; 3];
        for ((((e, p), &o), &x), &y) in off.iter_mut().zip([px, py, pz]).zip(&o).zip(&x).zip(&y) {
            let on = o * Sum::of(w) + x * Sum::of(a) + y * Sum::of(b);
            *e = (Sum::of(p) - on).most();
        }
        out = out.max(most(
            [Vec3::from_array(off).length()].into_iter(),
            &[Sum::of(w)],
        )?);
    }
    Some(out)
}
