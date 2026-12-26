// Written for solidcorex. Apache-2.0.
//! Sums and lengths that say how far they may be off, for the values a file states
//! ([`crate::write::Validation`]) and those its values are held against.

/// A sum of estimates, and how far it may be off: by the error of each and by its own rounding.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Total {
    pub value: f64,
    pub error: f64,
}

impl Total {
    /// Adds `times` times the estimate `x`.
    pub(crate) fn add(&mut self, times: f64, x: f64, error: f64) {
        let x = times * x;
        self.value += x;
        // Each of the two is half of this off at most; the rest is for the error's own rounding.
        self.error += times * error + f64::EPSILON * (x.abs() + self.value.abs());
    }
}

/// A sum of many terms that keeps what each addition rounds off, so that how far it may be off
/// does not go by how many there are: two last places of it, and nothing to speak of beside.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Long {
    sum: f64,
    lost: f64,
}

impl Long {
    /// Nothing.
    pub(crate) const ZERO: Self = Self {
        sum: 0.0,
        lost: 0.0,
    };

    /// Adds `x`.
    pub(crate) fn add(&mut self, x: f64) {
        let sum = self.sum + x;
        self.lost += if self.sum.abs() >= x.abs() {
            (self.sum - sum) + x
        } else {
            (x - sum) + self.sum
        };
        self.sum = sum;
    }

    /// Adds all of `more`.
    pub(crate) fn and(&mut self, more: Self) {
        self.add(more.sum);
        self.lost += more.lost;
    }

    /// The sum. One past every number is infinite, and what it lost is no number.
    pub(crate) fn value(self) -> f64 {
        if self.sum.is_finite() {
            self.sum + self.lost
        } else {
            self.sum
        }
    }
}

/// The length of `v`, whatever its size: no square of a component leaves the numbers there are.
/// Infinite or no number only where a component is, or the length itself is past them.
pub(crate) fn norm(v: [f64; 3]) -> f64 {
    let largest = v.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    if largest > 0.0 && v.iter().all(|x| x.is_finite()) {
        let squares: f64 = v.iter().map(|x| (x / largest) * (x / largest)).sum();
        largest * squares.sqrt()
    } else {
        // Zero, or what the component at fault is: the largest leaves out one that is no number.
        v.iter().map(|x| x.abs()).sum()
    }
}

/// Whether `error` is within `accuracy` of `size`, and says something: an infinite error is not
/// within an infinite size.
pub(crate) fn known(error: f64, size: f64, accuracy: f64) -> bool {
    error.is_finite() && size.is_finite() && error <= accuracy * size.abs()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What rounding takes of 1e16, 1 and -1e16 is in the error.
    #[test]
    fn what_a_sum_loses_is_in_its_error() {
        let mut sum = Total::default();
        for x in [1e16, 1.0, -1e16] {
            sum.add(1.0, x, 0.0);
        }
        let off = (sum.value - 1.0).abs();
        assert!(off > 0.5 && off <= sum.error, "{off} {}", sum.error);
    }

    /// A million tenths beside 1e9 are a hundred thousand, which a plain sum has wrong by more than
    /// 1e-3; and two halves of the terms, each summed, say the same.
    #[test]
    fn a_long_sum_loses_nothing_to_speak_of() {
        let (mut plain, mut sum, mut half) = (1e9, Long::ZERO, Long::ZERO);
        sum.add(1e9);
        for _ in 0..500_000 {
            plain += 0.1;
            half.add(0.1);
        }
        for _ in 0..500_000 {
            plain += 0.1;
            sum.add(0.1);
        }
        sum.and(half);
        assert!((plain - 1_000_100_000.0_f64).abs() > 1e-3, "{plain}");
        assert!((sum.value() - 1_000_100_000.0).abs() < 1e-6);
        sum.add(f64::MAX);
        sum.add(f64::MAX);
        assert!(sum.value().is_infinite());
    }

    /// 3, 4 and 12 have the length 13, at any size.
    #[test]
    fn a_length_is_right_at_any_size() {
        for scale in [1e-200, 1.0, 1e160, 1e306] {
            let length = norm([3.0 * scale, -4.0 * scale, 12.0 * scale]);
            assert!((length / (13.0 * scale) - 1.0).abs() < 1e-15, "{length:e}");
        }
        assert!(norm([0.0; 3]).abs() < f64::MIN_POSITIVE);
        assert!(norm([f64::NAN, 1.0, 2.0]).is_nan());
        assert!(norm([1.0, f64::INFINITY, 2.0]).is_infinite());
    }

    /// Nothing that is not finite is known.
    #[test]
    fn an_infinite_error_is_within_nothing() {
        let far = f64::INFINITY;
        assert!(known(1e150, 1e160, 1e-6) && !known(1e155, 1e160, 1e-6));
        for (error, size) in [(far, far), (0.0, far), (far, 1.0), (f64::NAN, 1.0)] {
            assert!(!known(error, size, 1e-6), "{error} {size}");
        }
    }
}
