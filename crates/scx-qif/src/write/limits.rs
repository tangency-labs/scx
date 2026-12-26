// Written for solidcorex. Apache-2.0.
//! The numbers of a tolerance in the document's unit.
//!
//! In millimetres they are written as they are. In inches each is a quotient that rounds, the
//! nominal value's too, and an interval of rounded numbers may be narrower than the one it stands
//! for. So a limit is moved outward where that is the case, by a few spacings of the numbers, and
//! only there: 25.4 with 0.254 is 1 with 0.01. What is compared is the decimals, those of the
//! document in inches with those the same document has in millimetres.

use std::cmp::Ordering;

use scx_num::rational::Rational;

use super::{LengthUnit, Omission};

/// The length `value`, given in mm, in `unit`.
///
/// # Errors
///
/// [`Omission::TooSmall`] where it is not 0 and its number would be.
pub(super) fn length(unit: LengthUnit, value: f64) -> Result<f64, Omission> {
    let x = unit.of_mm(value);
    if x == 0.0 && value != 0.0 {
        Err(Omission::TooSmall { value })
    } else {
        Ok(x)
    }
}

/// A nominal value and its deviations in `unit`, given in mm: what they allow together holds
/// all that was allowed. `None` where one of them is not finite there.
pub(super) fn deviations(
    unit: LengthUnit,
    value: f64,
    upper: f64,
    lower: f64,
) -> Option<(f64, f64, f64)> {
    let nominal = unit.of_mm(value);
    let above = outward(unit, value, nominal, upper)?;
    // The lower one is the upper one of the mirrored interval.
    let below = -outward(unit, -value, -nominal, -lower)?;
    Some((nominal, above, below))
}

/// The size of a tolerance zone in `unit`, given in mm: not smaller.
pub(super) fn zone(unit: LengthUnit, value: f64) -> Option<f64> {
    outward(unit, 0.0, 0.0, value)
}

/// `limit` in `unit`, raised until `nominal` and it reach to where `value` and `limit` do.
fn outward(unit: LengthUnit, value: f64, nominal: f64, limit: f64) -> Option<f64> {
    let near = unit.of_mm(limit);
    if unit == LengthUnit::Millimetre {
        return near.is_finite().then_some(near);
    }
    let spacing = |x: f64| x.abs().next_up() - x.abs();
    // Half a spacing for each number as decimal text, on both sides, for each quotient and for
    // 25.4 as an `f64`: under eight of the two together, so the last step holds unasked.
    let step = spacing(nominal) + spacing(near);
    let mut out = near;
    for steps in [1.0, 2.0, 4.0, 8.0] {
        // One that is not 0 is not written as 0, where the nominal value makes up for it either.
        let lost = out == 0.0 && limit > 0.0;
        if !lost && reaches([nominal, out], [value, limit]) == Some(true) {
            break;
        }
        out = near + steps * step;
    }
    out.is_finite().then_some(out)
}

/// Whether the decimals of `inches` come to no less than those of `mm`; `None` for numbers too
/// far apart to compare.
fn reaches(inches: [f64; 2], mm: [f64; 2]) -> Option<bool> {
    let sum = |[a, b]: [f64; 2]| shortest(a)?.checked_add(&shortest(b)?);
    // 25.4 is 127 fifths.
    let left = sum(inches)?.checked_mul(&Rational::from_u128(127))?;
    let right = sum(mm)?.checked_mul(&Rational::from_u128(5))?;
    Some(left.checked_cmp(&right)? != Ordering::Less)
}

/// The shortest decimal that reads back as `x`, exactly.
fn shortest(x: f64) -> Option<Rational> {
    let text = format!("{:e}", x.abs());
    let (digits, tens) = text.split_once('e')?;
    let (whole, part) = digits.split_once('.').unwrap_or((digits, ""));
    let number: u128 = format!("{whole}{part}").parse().ok()?;
    let tens = tens.parse::<i32>().ok()? - i32::try_from(part.len()).ok()?;
    let mut scale = Rational::one();
    let ten = Rational::from_u128(10);
    for _ in 0..tens.unsigned_abs() {
        scale = scale.checked_mul(&ten)?;
    }
    let number = Rational::from_u128(number);
    let out = if tens < 0 {
        number.checked_div(&scale)?
    } else {
        number.checked_mul(&scale)?
    };
    Some(if x < 0.0 { out.negated() } else { out })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// `text` in units of 1e-28, from its digits alone, without what is under one.
    fn units(text: &str) -> i128 {
        let (sign, text) = text.strip_prefix('-').map_or((1, text), |t| (-1, t));
        let (whole, part) = text.split_once('.').unwrap_or((text, ""));
        let part = part.get(..28).unwrap_or(part);
        sign * format!("{whole}{part:0<28}").parse::<i128>().unwrap()
    }

    /// What is allowed in inches holds what is allowed in mm, by the decimals of both, and is
    /// wider by rounding alone.
    #[test]
    fn a_tolerance_in_inches_is_never_tighter() {
        let inch = LengthUnit::Inch;
        let mut moved = 0;
        for k in 1..4000_u32 {
            let value = f64::from(k) * 0.37;
            let upper = f64::from(k % 97) * 0.001;
            let lower = f64::from(k % 89) * -0.003;
            let (t, u, l) = deviations(inch, value, upper, lower).unwrap();
            assert_eq!(t, value / 25.4);
            let of = |x: f64| units(&x.to_string());
            let high = 127 * (of(t) + of(u)) - 5 * (of(value) + of(upper));
            let low = 127 * (of(t) + of(l)) - 5 * (of(value) + of(lower));
            // What `units` cuts off is under 1e-25 of an inch, far less than a spacing.
            assert!(high > -999 && low < 999, "{value} {upper} {lower}");
            // Sixteen spacings of the nominal value, in 127ths of an inch.
            #[allow(clippy::cast_possible_truncation)]
            let most = 127 * (16.0 * (t.next_up() - t) * 1e28) as i128;
            assert!(high <= most && -low <= most, "{value} {upper} {lower}");
            moved += u32::from(u != upper / 25.4) + u32::from(l != lower / 25.4);
            let z = zone(inch, upper).unwrap();
            assert!(127 * of(z) - 5 * of(upper) > -999);
        }
        assert!(moved > 1000, "{moved}");
    }

    /// Where nothing rounds the numbers stay the ones a person would write.
    #[test]
    fn what_is_whole_in_inches_stays_so() {
        let inch = LengthUnit::Inch;
        assert_eq!(
            deviations(inch, 25.4, 0.254, -0.127),
            Some((1.0, 0.01, -0.005))
        );
        assert_eq!(zone(inch, 0.0), Some(0.0));
        let mm = LengthUnit::Millimetre;
        assert_eq!(deviations(mm, 8.0, 0.05, -0.02), Some((8.0, 0.05, -0.02)));
        assert_eq!(zone(mm, 0.1), Some(0.1));
    }

    /// A length that is not 0 is not written as 0, nor is a limit.
    #[test]
    fn what_is_not_zero_is_not_written_as_zero() {
        let (inch, mm) = (LengthUnit::Inch, LengthUnit::Millimetre);
        let least = f64::from_bits(1);
        let lost = Err(Omission::TooSmall { value: least });
        assert_eq!(length(inch, least), lost);
        assert_eq!(length(mm, least), Ok(least));
        // The least length with a number in inches, and the one below.
        assert_eq!(length(inch, f64::from_bits(13)), Ok(least));
        assert!(length(inch, f64::from_bits(12)).is_err());
        assert_eq!(length(inch, 0.0), Ok(0.0));
        assert!(zone(inch, least).unwrap() > 0.0);
        for value in [5.0, 8.0, 25.4] {
            let (_, u, l) = deviations(inch, value, least, -least).unwrap();
            assert!(u > 0.0 && l < 0.0, "{value}");
        }
    }

    /// The greatest and smallest numbers there are end in an answer.
    #[test]
    fn numbers_at_the_ends_of_the_range_have_an_answer() {
        let inch = LengthUnit::Inch;
        for x in [f64::MAX, 1e300, 1e-300, 5e-324] {
            let (_, u, l) = deviations(inch, x, x, -x).unwrap();
            assert!(u >= x / 25.4 && l <= -x / 25.4);
            assert!(zone(inch, x).unwrap() >= x / 25.4);
        }
        assert_eq!(zone(inch, f64::INFINITY), None);
        assert_eq!(zone(LengthUnit::Millimetre, f64::NAN), None);
    }
}
