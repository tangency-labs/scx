// Written for solidcorex. Apache-2.0.
//! The monotone cubic a network curve is placed by (the pin's `geom::spline_space::Monotone`):
//! from the common parameters to a curve's own crossing parameters, with the speed at each end
//! scaled by the tangent strength of the held curve it ends on (#24168).
//!
//! Hermite pieces with the Fritsch-Butland slopes (F. N. Fritsch and J. Butland, "A method for
//! constructing local monotone piecewise cubic interpolants", SIAM J. Sci. Stat. Comput. 5
//! (1984)), the secant at the ends: it rises, is C1, and through two points is the line.
//!
//! **End factors** ([`Monotone::with_end_factors`], the pin's #24168 review). Through two
//! points both ends are ends and the cubic's end slopes are scaled: for factors `α`, `β` in
//! `(0, 3]` it rises (Fritsch and Carlson's square, F. N. Fritsch and R. E. Carlson, SIAM J.
//! Numer. Anal. 17 (1980)), stopping only at its midpoint where both are 3. Through three
//! points or more an end interval keeps its cubic `c` and runs it at another speed:
//! `c(x0 + h tau(s))` with the quartic `tau(s) = s + (sigma - 1) s (1 - s)^3`, so
//! `tau'(0) = sigma` and `tau = 1`, `tau' = 1`, `tau'' = 0` at the inner node; the function is
//! as smooth there as at factor 1, and rises for any factor in `(0, 5)`. The last interval
//! takes the mirror image `1 - tau(1 - s)`. A factor of exactly 1 is the plain cubic.

use super::{PatchError, defect};

/// The largest end factor ([`Monotone::with_end_factors`]): the side of Fritsch and Carlson's
/// square (the pin's `MAX_END_FACTOR`).
pub(super) const MAX_END_FACTOR: f64 = 3.0;

/// A monotone piecewise cubic through rising points (module docs).
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Monotone {
    x: Vec<f64>,
    y: Vec<f64>,
    /// The slopes at each point, from the interval before it and into the one after: one
    /// number, but where the map is given two ([`Monotone::with_slopes`]).
    m: Vec<[f64; 2]>,
    /// The factor on each end slope that its end interval's change of speed carries (1: none).
    ends: [f64; 2],
    /// Made with an end factor other than 1.
    scaled: bool,
}

impl Monotone {
    /// The monotone cubic through `(xs[i], ys[i])`, both rising.
    pub(super) fn new(xs: &[f64], ys: &[f64]) -> Result<Self, PatchError> {
        let n = xs.len();
        if n < 2 || ys.len() != n {
            return Err(defect("a monotone map of fewer than two points"));
        }
        let secant = |j: usize| match (xs.get(j), xs.get(j + 1), ys.get(j), ys.get(j + 1)) {
            (Some(&x0), Some(&x1), Some(&y0), Some(&y1)) => (x1 - x0, (y1 - y0) / (x1 - x0)),
            _ => (0.0, 0.0),
        };
        let m = (0..n)
            .map(|j| {
                if j == 0 {
                    return secant(0).1;
                }
                if j + 1 == n {
                    return secant(j - 1).1;
                }
                let ((h0, d0), (h1, d1)) = (secant(j - 1), secant(j));
                if d0 * d1 <= 0.0 {
                    return 0.0;
                }
                3.0 * (h0 + h1) / ((2.0 * h1 + h0) / d0 + (h1 + 2.0 * h0) / d1)
            })
            .map(|m| [m; 2])
            .collect();
        Ok(Self {
            x: xs.to_vec(),
            y: ys.to_vec(),
            m,
            ends: [1.0, 1.0],
            scaled: false,
        })
    }

    /// The cubic through `(xs[i], ys[i])`, both rising, with the slopes `slopes[i]` there, from
    /// the interval before and into the one after: a map whose own slope is known, where it is
    /// sampled finely enough to rise between its points (held between them where it is not).
    pub(super) fn with_slopes(
        xs: &[f64],
        ys: &[f64],
        slopes: Vec<[f64; 2]>,
    ) -> Result<Self, PatchError> {
        if slopes.len() != xs.len() {
            return Err(defect("a map's slopes"));
        }
        let mut f = Self::new(xs, ys)?;
        f.m = slopes;
        Ok(f)
    }

    /// [`Monotone::new`] with the slope at each end `factors` times its value (the pin's
    /// `with_end_factors`): through two points the cubic's end slopes scaled, through more the
    /// end interval run at another speed (module docs). The factors are tangent strengths,
    /// already in `(0, MAX_END_FACTOR]`.
    pub(super) fn with_end_factors(
        xs: &[f64],
        ys: &[f64],
        factors: [f64; 2],
    ) -> Result<Self, PatchError> {
        let mut f = Self::new(xs, ys)?;
        f.scaled = factors.iter().any(|x| *x != 1.0);
        if f.m.len() > 2 {
            f.ends = factors;
            return Ok(f);
        }
        for (slot, factor) in f.m.iter_mut().zip(factors) {
            if factor != 1.0 {
                *slot = slot.map(|m| m * factor);
            }
        }
        Ok(f)
    }

    /// Whether an end factor is other than 1: the map is then no longer the plain one.
    pub(super) const fn scaled(&self) -> bool {
        self.scaled
    }

    /// The change of speed on interval `k` at `s` in `[0, 1]`: `tau`, `tau'`, `tau''`, or
    /// `None` where the interval keeps its speed.
    fn speed(&self, k: usize, s: f64) -> Option<[f64; 3]> {
        let n = self.x.len();
        let [first, last] = self.ends;
        // tau = s + (sigma - 1) s r^3 written with sigma itself, r = 1 - s:
        // tau' = sigma g + (1 - g), g = r^2 (1 - 4 s), exactly sigma at the end.
        let quartic = |sigma: f64, s: f64| {
            let r = 1.0 - s;
            let (r3, g) = (r * r * r, r * r * (1.0 - 4.0 * s));
            [
                sigma * s * r3 + s * (1.0 - r3),
                sigma * g + (1.0 - g),
                (sigma - 1.0) * r * (12.0 * s - 6.0),
            ]
        };
        if n < 3 {
            None
        } else if k == 0 && first != 1.0 {
            Some(quartic(first, s))
        } else if k + 2 == n && last != 1.0 {
            let [t, d1, d2] = quartic(last, 1.0 - s);
            Some([1.0 - t, d1, -d2])
        } else {
            None
        }
    }

    /// The interval of `t` and the points, slopes and width of its cubic.
    fn piece(&self, t: f64) -> (usize, [f64; 6]) {
        let n = self.x.len();
        let k = self.x.partition_point(|&x| x <= t).clamp(1, n - 1) - 1;
        let g = |v: &[f64], i: usize| v.get(i).copied().unwrap_or(0.0);
        (
            k,
            [
                g(&self.x, k),
                g(&self.x, k + 1),
                g(&self.y, k),
                g(&self.y, k + 1),
                self.m.get(k).map_or(0.0, |m| m[1]),
                self.m.get(k + 1).map_or(0.0, |m| m[0]),
            ],
        )
    }

    /// The value at `t`: the points themselves exactly, held between the interval's ends.
    pub(super) fn at(&self, t: f64) -> f64 {
        let (k, [x0, x1, y0, y1, m0, m1]) = self.piece(t);
        if t == x0 {
            return y0;
        }
        if t == x1 {
            return y1;
        }
        let h = x1 - x0;
        let s = (t - x0) / h;
        let s = self.speed(k, s).map_or(s, |[tau, ..]| tau);
        let (s2, s3) = (s * s, s * s * s);
        let y = (2.0 * s3 - 3.0 * s2 + 1.0) * y0
            + (s3 - 2.0 * s2 + s) * h * m0
            + (-2.0 * s3 + 3.0 * s2) * y1
            + (s3 - s2) * h * m1;
        y.clamp(y0.min(y1), y0.max(y1))
    }

    /// The parameter at which the map reaches `y` (the pin's `Placement::param_of`): its
    /// inverse by bisection over the points' range, the map rising; the range's ends for a `y`
    /// past them.
    pub(super) fn inverse(&self, y: f64) -> f64 {
        let (Some(&x0), Some(&x1)) = (self.x.first(), self.x.last()) else {
            return y;
        };
        if y <= self.at(x0) {
            return x0;
        }
        if y >= self.at(x1) {
            return x1;
        }
        let (mut lo, mut hi) = (x0, x1);
        // 64 halvings reach the neighbouring floats of any range within [0, 1].
        for _ in 0..64 {
            let mid = 0.5 * (lo + hi);
            if mid <= lo || mid >= hi {
                break;
            }
            if self.at(mid) < y {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// The value and first two derivatives at `t`, within the points' range (the pin's `eval`).
    pub(super) fn jet(&self, t: f64) -> [f64; 3] {
        let (k, [x0, x1, y0, y1, m0, m1]) = self.piece(t);
        let h = x1 - x0;
        let s = (t - x0) / h;
        let speed = self.speed(k, s);
        let s = speed.map_or(s, |[tau, ..]| tau);
        let (s2, s3) = (s * s, s * s * s);
        let value = (2.0 * s3 - 3.0 * s2 + 1.0) * y0
            + (s3 - 2.0 * s2 + s) * h * m0
            + (-2.0 * s3 + 3.0 * s2) * y1
            + (s3 - s2) * h * m1;
        let d1 = ((6.0 * s2 - 6.0 * s) * y0
            + (3.0 * s2 - 4.0 * s + 1.0) * h * m0
            + (-6.0 * s2 + 6.0 * s) * y1
            + (3.0 * s2 - 2.0 * s) * h * m1)
            / h;
        let d2 = ((12.0 * s - 6.0) * y0
            + (6.0 * s - 4.0) * h * m0
            + (-12.0 * s + 6.0) * y1
            + (6.0 * s - 2.0) * h * m1)
            / (h * h);
        match speed {
            // the cubic at x0 + h tau(s): the chain rule
            Some([_, ds, dds]) => [value, d1 * ds, d2 * ds * ds + d1 * dds / h],
            None => [value, d1, d2],
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]
mod tests {
    use super::{MAX_END_FACTOR, Monotone};

    #[test]
    fn the_monotone_map_goes_through_its_points_and_rises() {
        let xs = [0.0, 0.3, 0.5, 1.0];
        let ys = [0.0, 0.1, 0.7, 1.0];
        let m = Monotone::new(&xs, &ys).unwrap();
        for (&x, &y) in xs.iter().zip(&ys) {
            assert_eq!(m.at(x), y);
        }
        let mut last = -1.0;
        for i in 0..=1000 {
            let y = m.at(f64::from(i) / 1000.0);
            assert!(y >= last);
            last = y;
        }
    }

    /// The inverse (the pin's `Placement::param_of`) takes each value back to its parameter,
    /// at strength 1 and with end factors, and the range's ends past it.
    #[test]
    fn the_inverse_finds_the_parameter_of_a_value() {
        let (x, y) = (vec![0.0, 0.3, 1.0], vec![0.0, 0.6, 1.0]);
        for factors in [[1.0, 1.0], [0.5, 3.0], [2.0, 0.1]] {
            let m = Monotone::with_end_factors(&x, &y, factors).unwrap();
            for i in 0..=100 {
                let t = f64::from(i) / 100.0;
                assert!((m.inverse(m.at(t)) - t).abs() < 1e-12, "{factors:?} at {t}");
            }
            assert_eq!(m.inverse(-1.0), 0.0);
            assert_eq!(m.inverse(2.0), 1.0);
        }
    }

    /// The pin's `monotone_end_factors_scale_the_end_slopes_and_keep_it_increasing`: the end
    /// slopes are the factors times the plain ones, the function rises for every factor in
    /// range, factor 1 is the plain cubic, and two points at 3 and 3 stop at the midpoint.
    #[test]
    fn monotone_end_factors_scale_the_end_slopes_and_keep_it_increasing() {
        let (x, y) = (
            vec![0.0, 0.2, 0.45, 0.7, 1.0],
            vec![0.0, 0.1, 0.5, 0.6, 1.0],
        );
        let plain = Monotone::new(&x, &y).unwrap();
        for a in [0.1, 0.5, 1.0, 2.0, MAX_END_FACTOR] {
            for b in [0.1, 1.0, 2.5, MAX_END_FACTOR] {
                for (xs, ys) in [(&x, &y), (&vec![0.0, 1.0], &vec![0.0, 1.0])] {
                    let m = Monotone::with_end_factors(xs, ys, [a, b]).unwrap();
                    let p = Monotone::new(xs, ys).unwrap();
                    let [lo, hi] = [xs[0], xs[xs.len() - 1]];
                    assert!((m.jet(lo)[1] - a * p.jet(lo)[1]).abs() < 1e-12);
                    assert!((m.jet(hi)[1] - b * p.jet(hi)[1]).abs() < 1e-12);
                    let mut last = -1.0;
                    for i in 0..=2000 {
                        let t = f64::from(i) / 2000.0;
                        let v = m.at(t);
                        assert!(v >= last, "[{a}, {b}] at {t}");
                        last = v;
                        let d = m.jet(t)[1];
                        let stops = xs.len() == 2 && a == 3.0 && b == 3.0 && t == 0.5;
                        assert!(d > 0.0 || stops, "[{a}, {b}] slope {d} at {t}");
                    }
                }
            }
        }
        let one = Monotone::with_end_factors(&x, &y, [1.0, 1.0]).unwrap();
        assert_eq!(one, plain);
        let two = Monotone::with_end_factors(&[0.0, 1.0], &[0.0, 1.0], [3.0, 3.0]).unwrap();
        assert!(two.jet(0.5)[1].abs() < 1e-15);
    }

    /// The pin's `monotone_end_factors_keep_the_inner_nodes_as_smooth_as_strength_one`: at
    /// the inner nodes the value, slope and second derivative are those at factor 1, from
    /// either side.
    #[test]
    fn monotone_end_factors_keep_the_inner_nodes_as_smooth_as_strength_one() {
        let (x, y) = (vec![0.0, 0.3, 0.6, 1.0], vec![0.0, 0.2, 0.7, 1.0]);
        let one = Monotone::new(&x, &y).unwrap();
        for a in [0.25, 2.0, 3.0] {
            for b in [0.5, 1.0, 3.0] {
                let m = Monotone::with_end_factors(&x, &y, [a, b]).unwrap();
                for node in [0.3, 0.6] {
                    for t in [node - 1e-9, node, node + 1e-9] {
                        let (got, want) = (m.jet(t), one.jet(t));
                        for (g, w) in got.iter().zip(want) {
                            assert!((g - w).abs() < 1e-6 * w.abs().max(1.0), "{got:?} {want:?}");
                        }
                    }
                }
                // the middle interval is untouched
                assert_eq!(m.jet(0.45), one.jet(0.45));
            }
        }
    }
}
