// Written for solidcorex. Apache-2.0.
//! An angle brought within half a turn of zero.
//!
//! `atan2(y, x)` is -π where `y` is -0 and `x` is negative, and the difference of two angles can
//! be up to a whole turn. A function that promises `(-π, π]` ends with [`wrap_angle`]
//! (`docs/07-conventions.md` §6 rule 6).

use core::f64::consts::{PI, TAU};

/// The angle `a` (radians) less its whole turns, in `(-π, π]`: above `-PI` and no more than `PI`.
///
/// - An angle there already comes back as it is, to the bit, a zero of either sign too.
/// - `-PI` becomes `PI`. That is also what `atan2` rounds to for a direction less than 3.4e-16 past
///   the half turn, so such a direction gets `PI` as well, as if it lay on the half turn.
/// - Any other angle is less the multiple of [`TAU`] that brings it there, with no rounding: exact
///   for the double `TAU`, which is 2.4e-16 less than a turn. So this is for an angle of a few
///   turns, such as a sum or a difference of angles.
/// - NaN for a NaN or an infinity.
///
/// Where -π and π mean two different things, as the two ways round at a reversal, don't wrap.
#[must_use]
#[inline]
pub const fn wrap_angle(a: f64) -> f64 {
    if a > -PI && a <= PI {
        return a;
    }
    // The remainder is exact. Past half a turn it is within a factor of two of the turn, so the
    // difference and the sum are exact too.
    let rest = a % TAU;
    if rest > PI {
        rest - TAU
    } else if rest <= -PI {
        rest + TAU
    } else {
        rest
    }
}

#[cfg(test)]
mod tests {
    use core::f64::consts::{FRAC_PI_2, PI, TAU};

    use super::wrap_angle;
    use crate::fmath::atan2;

    /// `x` and the two doubles on either side of it.
    fn beside(x: f64) -> [f64; 5] {
        [
            x.next_down().next_down(),
            x.next_down(),
            x,
            x.next_up(),
            x.next_up().next_up(),
        ]
    }

    #[test]
    fn an_angle_in_the_range_comes_back_to_the_bit() {
        let inside = [
            0.0,
            -0.0,
            f64::from_bits(1),
            -f64::from_bits(1),
            1e-300,
            -1e-17,
            1.0,
            -1.0,
            FRAC_PI_2,
            -FRAC_PI_2,
            PI.next_down(),
            (-PI).next_up(),
            PI,
        ];
        for a in inside {
            assert_eq!(wrap_angle(a).to_bits(), a.to_bits(), "{a:e}");
        }
    }

    #[test]
    fn a_half_turn_back_is_a_half_turn_on() {
        assert_eq!(wrap_angle(-PI), PI);
        assert_eq!(wrap_angle(atan2(-0.0, -1.0)), PI);
        assert_eq!(wrap_angle(atan2(0.0, -1.0)), PI);
        // the nearest double to the angle of a place just past the half turn is -PI
        assert_eq!(atan2(-1e-17, -1.0), -PI);
        assert_eq!(wrap_angle(atan2(-1e-17, -1.0)), PI);
        // one farther past it keeps its own
        let past = atan2(-1e-15, -1.0);
        assert!(past > -PI && wrap_angle(past) == past);
    }

    /// One step past an end of the range is one step inside the other.
    #[test]
    fn the_doubles_beside_half_a_turn_go_to_the_other_end() {
        let step = PI.next_up() - PI;
        assert_eq!(wrap_angle(PI.next_up()), -PI + step);
        assert_eq!(wrap_angle((-PI).next_down()), PI - step);
    }

    #[test]
    fn whole_turns_are_taken_off_without_rounding() {
        for turns in [-3.0, -2.0, -1.0, 1.0, 2.0, 3.0] {
            assert_eq!(wrap_angle(turns * TAU), 0.0);
            // quarters of a turn are exact beside a few whole ones
            for quarter in [-FRAC_PI_2, FRAC_PI_2] {
                let a = turns * TAU + quarter;
                let off = a - turns * TAU;
                assert_eq!(wrap_angle(a), off, "{turns} {quarter}");
            }
        }
    }

    #[test]
    fn every_finite_angle_lands_in_the_range() {
        let mut angles: Vec<f64> = (-12..=12)
            .flat_map(|k| beside(f64::from(k) * FRAC_PI_2))
            .collect();
        angles.extend([1e6, -1e6, 1e300, -1e300, f64::MAX, f64::MIN]);
        for a in angles {
            let w = wrap_angle(a);
            assert!(w > -PI && w <= PI, "{a:e} {w:e}");
            assert_eq!(wrap_angle(w).to_bits(), w.to_bits(), "{a:e}");
        }
    }

    #[test]
    fn what_is_no_angle_is_nan() {
        for a in [f64::NAN, -f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(wrap_angle(a).is_nan());
        }
    }
}
