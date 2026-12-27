// Written for solidcorex. Apache-2.0.
//! The units of a document's lengths and angles.
//!
//! A value is in the unit it names (`linearUnit`, `angularUnit`), which `FileUnits` states, or in
//! the primary one. What is required and measured is in the primary PMI unit where there is one
//! (`PrimaryUnitsType`).
//!
//! A unit is a name and a conversion to the SI unit, which the schema lets a document leave out.
//! Published samples do so, of QIF 3 for `degree` and of QIF 2 also for `mm` and `inch`: such a
//! unit is what its name says, not the SI unit.
//!
//! A name of [`LENGTHS`] or [`ANGLES`] with a conversion is that unit too, exactly, if the factor
//! is the name's as somebody may have written it ([`agrees`]): rounded to the digits it has, or
//! the double beside it. So 0.017453293 is a degree and 0.0010005 no millimetre. Where the two
//! disagree, where an angle's unit has a length's name or a length's an angle's, or where an
//! unusual name has no conversion, the document does not say how large the unit is, and a value
//! in it is not read. A name of neither table with a conversion is what the conversion says and
//! nothing else, however near that comes to a unit with a name.
//!
//! `mil` is in [`LENGTHS`] alone, the thousandth of an inch. The angular mil has several sizes, so
//! an angle in a unit of that name is not read, with a conversion or without.

use std::cmp::Ordering;
use std::collections::BTreeMap;

use super::error::Malformed;
use super::tree::{At, Wrong, number};

/// What a value measures.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Quantity {
    /// A length, given in mm.
    Length,
    /// An angle, given in radians.
    Angle,
}

/// The names of a unit and what one of it is in the SI unit. Case does not count.
type Name = (&'static [&'static str], &'static str);

/// The names of lengths and what one of each is in metres.
const LENGTHS: [Name; 9] = [
    (
        &[
            "mm",
            "millimeter",
            "millimeters",
            "millimetre",
            "millimetres",
        ],
        "0.001",
    ),
    (&["in", "inch", "inches"], "0.0254"),
    (&["m", "meter", "meters", "metre", "metres"], "1"),
    (
        &[
            "cm",
            "centimeter",
            "centimeters",
            "centimetre",
            "centimetres",
        ],
        "0.01",
    ),
    (
        &[
            "um",
            "\u{B5}m",
            "\u{3BC}m",
            "micron",
            "microns",
            "micrometer",
            "micrometre",
        ],
        "0.000001",
    ),
    (&["km", "kilometer", "kilometre"], "1000"),
    (&["ft", "foot", "feet"], "0.3048"),
    (&["mi", "mile", "miles"], "1609.344"),
    (&["mil", "mils", "thou"], "0.0000254"),
];

/// The names of angles and what one of each is in radians: what no decimal is, to more digits
/// than a double has.
const ANGLES: [Name; 3] = [
    (&["rad", "radian", "radians"], "1"),
    (
        &["deg", "degree", "degrees"],
        "0.01745329251994329576923690768488612713",
    ),
    (
        &["revolution", "revolutions"],
        "6.283185307179586476925286766559005768",
    ),
];

/// What takes a number to mm or radians.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Factor {
    by: f64,
    /// Whether the unit is mm or the radian itself. A factor that only rounds to 1 is not.
    same: bool,
}

impl Factor {
    /// Whether this and `other` are the same unit for certain.
    pub fn is(self, other: Self) -> bool {
        self.same && other.same
    }

    /// A factor the caller gives, which is what it is.
    fn given(by: f64) -> Self {
        Self {
            by,
            same: by.to_bits() == 1.0f64.to_bits(),
        }
    }

    /// The factor of a unit that is the decimal `si` times the SI one.
    fn of(si: &str, quantity: Quantity) -> Option<Self> {
        let (by, own) = match quantity {
            Quantity::Length => (thousandfold(si)?, "0.001"),
            Quantity::Angle => (number(si)?, "1"),
        };
        let same = by.to_bits() == 1.0f64.to_bits() && equal(si, own);
        (by > 0.0 && by.is_normal()).then_some(Self { by, same })
    }
}

/// The factors that take a document's values to mm and radians.
#[derive(Debug, Default)]
pub(crate) struct Units {
    lengths: Table,
    angles: Table,
    assumed: Option<scx_p21::units::Units>,
}

/// How large a unit is that the document states.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Size {
    /// The factor to mm or radians.
    Of(Factor),
    /// The document does not say, or says two.
    Unsaid,
}

impl Size {
    fn by(&self) -> Option<Factor> {
        match self {
            Self::Of(factor) => Some(*factor),
            Self::Unsaid => None,
        }
    }
}

/// The units stated for one quantity.
#[derive(Debug, Default)]
struct Table {
    named: BTreeMap<String, Size>,
    primary: Option<Size>,
    pmi: Option<Size>,
}

impl Units {
    /// Those `document` states, and `assumed` where it states no primary one.
    pub fn read(
        document: At<'_, '_>,
        assumed: Option<scx_p21::units::Units>,
    ) -> Result<Self, Wrong> {
        let mut out = Self {
            assumed,
            ..Self::default()
        };
        let Some(units) = document.only("FileUnits")? else {
            return Ok(out);
        };
        units.only("PrimaryUnits")?;
        for list in units.children() {
            let primary = list.name() == "PrimaryUnits";
            for u in list.children() {
                let (table, quantity) = match u.name() {
                    "LinearUnit" | "PMILinearUnit" => (&mut out.lengths, Quantity::Length),
                    "AngularUnit" | "PMIAngularUnit" => (&mut out.angles, Quantity::Angle),
                    _ => continue,
                };
                let (name, factor) = unit(u, quantity)?;
                if primary {
                    let slot = if u.name().starts_with("PMI") {
                        &mut table.pmi
                    } else {
                        &mut table.primary
                    };
                    if slot.replace(factor).is_some() {
                        return Err(u.wrong(Malformed::Unit));
                    }
                }
                // Two sizes under one name are none.
                table
                    .named
                    .entry(name.to_owned())
                    .and_modify(|f| {
                        if *f != factor {
                            *f = Size::Unsaid;
                        }
                    })
                    .or_insert(factor);
            }
        }
        Ok(out)
    }

    /// The factor for a length of the geometry that names the unit `name`, or none; `None`
    /// where the document does not state it.
    pub fn length(&self, name: Option<&str>) -> Option<Factor> {
        match name {
            Some(name) => self.lengths.named.get(name).and_then(Size::by),
            None => match self.lengths.primary {
                Some(size) => size.by(),
                None => self.assumed.map(|a| Factor::given(a.len)),
            },
        }
    }

    /// The factor for an angle of the geometry that names the unit `name`, or none; `None` where
    /// the document does not state it.
    pub fn angle(&self, name: Option<&str>) -> Option<Factor> {
        match name {
            Some(name) => self.angles.named.get(name).and_then(Size::by),
            None => match self.angles.primary {
                Some(size) => size.by(),
                None => self.assumed.map(|a| Factor::given(a.ang)),
            },
        }
    }

    /// The factor for a PMI value of `quantity` that names the unit `name`, or none; `None`
    /// where the document does not state it.
    pub fn pmi(&self, quantity: Quantity, name: Option<&str>) -> Option<Factor> {
        let (table, assumed) = match quantity {
            Quantity::Length => (&self.lengths, self.assumed.map(|a| a.len)),
            Quantity::Angle => (&self.angles, self.assumed.map(|a| a.ang)),
        };
        let stated = match name {
            Some(name) => Some(*table.named.get(name)?),
            None => table.pmi.or(table.primary),
        };
        match stated {
            Some(size) => size.by(),
            None => assumed.map(Factor::given),
        }
    }
}

/// The name of the unit `u` and its size.
fn unit<'t>(u: At<'t, '_>, quantity: Quantity) -> Result<(&'t str, Size), Wrong> {
    let wrong = || u.wrong(Malformed::Unit);
    let name = u.only("UnitName")?.map_or("", At::text);
    let (si, own_names, other_names): (_, &[Name], &[Name]) = match quantity {
        Quantity::Length => ("meter", &LENGTHS, &ANGLES),
        Quantity::Angle => ("radian", &ANGLES, &LENGTHS),
    };
    if name.is_empty()
        || u.only("SIUnitName")?
            // An empty element has the value the schema fixes.
            .is_some_and(|n| !n.text().is_empty() && n.text() != si)
    {
        return Err(wrong());
    }
    let known = named(own_names, name);
    let Some(c) = u.only("UnitConversion")? else {
        let size = known.and_then(|k| Factor::of(k, quantity));
        return Ok((name, size.map_or(Size::Unsaid, Size::Of)));
    };
    // A length or angle of nothing is nothing in every unit.
    if c.only("Offset")?
        .is_some_and(|o| number(o.text()).is_none() || !is_zero(o.text()))
    {
        return Err(wrong());
    }
    let stated = c.only("Factor")?.ok_or_else(wrong)?.text();
    let own = Factor::of(stated, quantity).ok_or_else(wrong)?;
    let size = match known {
        // The name of a unit of the other quantity, which no factor makes one of this.
        None if named(other_names, name).is_some() => Size::Unsaid,
        None => Size::Of(own),
        Some(k) if agrees(stated, k) => Factor::of(k, quantity).map_or(Size::Unsaid, Size::Of),
        Some(_) => Size::Unsaid,
    };
    Ok((name, size))
}

/// What the unit `name` of `table` is in the SI unit.
fn named(table: &[Name], name: &str) -> Option<&'static str> {
    table
        .iter()
        .find(|(names, _)| names.iter().any(|n| n.eq_ignore_ascii_case(name)))
        .map(|u| u.1)
}

/// Whether the factor `written` may be `truth`, written down: `truth` to the last digit that
/// `written` has, by at most half of one there, or one of the two doubles beside that nearest to
/// `truth`. Published samples need the second for `km` and `mi`, whose 1000.0000000000001 and
/// 1609.3439999999998 are doubles somebody computed.
fn agrees(written: &str, truth: &str) -> bool {
    let beside = match (number(written), number(truth)) {
        (Some(w), Some(t)) => [t, t.next_up(), t.next_down()].contains(&w),
        _ => false,
    };
    beside || rounds_to(written, truth).unwrap_or(false)
}

/// Whether `truth` is `written` to the last digit of that; `None` for more digits than are
/// compared, which are more than a double has.
fn rounds_to(written: &str, truth: &str) -> Option<bool> {
    let ((w, last), (t, end)) = (decimal(written)?, decimal(truth)?);
    let (w, t) = (w.parse::<i128>().ok()?, t.parse::<i128>().ok()?);
    let ten = |n: i64| 10i128.checked_pow(u32::try_from(n).ok()?);
    Some(if last >= end {
        let one = ten(last.checked_sub(end)?)?;
        w.checked_mul(one)?.checked_sub(t)?.abs().checked_mul(2)? <= one
    } else {
        w == t.checked_mul(ten(end.checked_sub(last)?)?)?
    })
}

/// Whether two decimals above 0 are the same number, whatever a double makes of them.
fn equal(a: &str, b: &str) -> bool {
    let plain = |text| {
        let (digits, last) = decimal(text)?;
        let short = digits.trim_end_matches('0');
        let cut = i64::try_from(digits.len() - short.len()).ok()?;
        Some((short.to_owned(), last.checked_add(cut)?))
    };
    plain(a).is_some_and(|a| Some(a) == plain(b))
}

/// The digits of a number that is not below 0, from the first that is not 0, and the power of
/// ten of the last.
fn decimal(text: &str) -> Option<(String, i64)> {
    let (digits, power) = text.split_once(['e', 'E']).unwrap_or((text, "0"));
    let digits = digits.strip_prefix('+').unwrap_or(digits);
    let (whole, part) = digits.split_once('.').unwrap_or((digits, ""));
    let all = format!("{whole}{part}");
    let last = power.parse::<i64>().ok()?;
    let last = last.checked_sub(i64::try_from(part.len()).ok()?)?;
    Some((all.trim_start_matches('0').to_owned(), last))
}

/// Two numbers as whole ones of the same power of ten, which is the third; `None` for more
/// digits than fit.
fn aligned(a: &str, b: &str) -> Option<(i128, i128, i64)> {
    let whole = |text: &str| {
        let (digits, last) = decimal(text)?;
        let digits = if is_zero(text) { "0" } else { &digits };
        Some((digits.parse::<i128>().ok()?, last))
    };
    let ((a, i), (b, k)) = (whole(a)?, whole(b)?);
    let last = i.min(k);
    let up = |x: i128, from: i64| {
        let more = u32::try_from(from.checked_sub(last)?).ok()?;
        x.checked_mul(10i128.checked_pow(more)?)
    };
    Some((up(a, i)?, up(b, k)?, last))
}

/// The number `a` less the number `b`, as they are written: rounded once, however many digits
/// the two have in common. `None` for more digits than fit.
pub(crate) fn difference(a: &str, b: &str, factor: Factor) -> Option<f64> {
    let (a, b, last) = aligned(a, b)?;
    let less: f64 = format!("{}e{last}", a.checked_sub(b)?).parse().ok()?;
    Some(less * factor.by)
}

/// How the numbers `a` and `b` compare as they are written, however many digits they have; `None`
/// for a power of ten that is no number of 64 bits.
pub(crate) fn order(a: &str, b: &str) -> Option<Ordering> {
    // Below 0, the power of ten of the first digit, and the digits from there without the zeros
    // they end with, which compare as they would filled up with those.
    let parts = |text: &str| {
        let below = text.starts_with('-');
        let (digits, last) = decimal(text.trim_start_matches('-'))?;
        let first = last.checked_add(i64::try_from(digits.len()).ok()?)?;
        Some((below, first, digits.trim_end_matches('0').to_owned()))
    };
    let sign = |text: &str| match (is_zero(text), text.starts_with('-')) {
        (true, _) => 0,
        (false, false) => 1,
        (false, true) => -1,
    };
    match sign(a).cmp(&sign(b)) {
        Ordering::Equal if is_zero(a) => Some(Ordering::Equal),
        Ordering::Equal => {
            let ((below, i, x), (_, k, y)) = (parts(a)?, parts(b)?);
            let size = i.cmp(&k).then_with(|| x.cmp(&y));
            Some(if below { size.reverse() } else { size })
        }
        other => Some(other),
    }
}

/// Half a unit of the last digit of the number `text`, in mm or radians: how far the number it
/// was rounded from can be.
pub(crate) fn half_unit(text: &str, factor: Factor) -> Option<f64> {
    let (_, last) = decimal(text)?;
    let half: f64 = format!("5e{}", last.checked_sub(1)?).parse().ok()?;
    // Without a bound it would let everything pass.
    Some(half * factor.by).filter(|x| x.is_finite())
}

/// The numbers of a direction, whose size says nothing, and half a unit of the finest digit any of
/// them has; `None` where one is no number, or is not 0 and too small for a double.
///
/// Numbers all very large or very small are taken by a power of ten that they have in common: a
/// double holds fewer digits of the smallest, and the squares of others are 0 or infinite.
pub(crate) fn of_direction(texts: [&str; 3]) -> Option<([f64; 3], f64)> {
    let (mut first, mut finest) = (None, i64::MAX);
    for text in texts {
        exact(text)?;
        let (digits, last) = decimal(text.trim_start_matches('-'))?;
        finest = finest.min(last);
        if !is_zero(text) {
            first = first.max(Some(last.checked_add(i64::try_from(digits.len()).ok()?)?));
        }
    }
    let common = first.filter(|p| p.abs() > 100).unwrap_or(0);
    let mut out = [0.0; 3];
    for (x, text) in out.iter_mut().zip(texts) {
        if is_zero(text) {
            *x = number(text)?;
        } else {
            let (digits, power) = text.split_once(['e', 'E']).unwrap_or((text, "0"));
            let power = power.parse::<i64>().ok()?.checked_sub(common)?;
            *x = number(&format!("{digits}e{power}"))?;
        }
    }
    let half = finest.checked_sub(common)?.checked_sub(1)?;
    let half = format!("5e{half}").parse::<f64>().ok()?;
    half.is_finite().then_some((out, half))
}

/// Whether the number `text` writes is 0 itself, not one that a double rounds to 0.
fn is_zero(text: &str) -> bool {
    let digits = text.split(['e', 'E']).next().unwrap_or(text);
    !digits.bytes().any(|c| matches!(c, b'1'..=b'9'))
}

/// The double nearest to a thousand times the number `text` writes, which a product of two
/// doubles need not be.
fn thousandfold(text: &str) -> Option<f64> {
    number(text)?;
    let (digits, power) = text.split_once(['e', 'E']).unwrap_or((text, "0"));
    let power = power.parse::<i32>().ok()?.checked_add(3)?;
    number(&format!("{digits}e{power}"))
}

/// What the number `text` writes is in mm or radians, `factor` of them to its unit; `None` for
/// what is no finite number and for one that is not 0 but would be.
///
/// In mm and radians themselves it is the double nearest to the number written. Elsewhere it is
/// within 4 / 2^53 of the exact product, as a part of it: the number, the factor and the product
/// are each rounded once.
pub(crate) fn scaled(text: &str, factor: Factor) -> Option<f64> {
    let read = number(text)?;
    let out = read * factor.by;
    // Below the normal numbers a rounding has no bound as a part of the number.
    let kept = is_zero(text)
        || if factor.same {
            out != 0.0
        } else {
            read.is_normal() && out.is_normal()
        };
    kept.then_some(out).filter(|x| x.is_finite())
}

/// The number `text` writes, without a unit; `None` also for one that is not 0 but would be.
pub(crate) fn exact(text: &str) -> Option<f64> {
    number(text).filter(|x| *x != 0.0 || is_zero(text))
}

#[cfg(test)]
mod tests {
    use core::f64::consts::PI;

    use super::*;

    #[test]
    fn a_factor_in_metres_is_not_rounded_twice() {
        assert_eq!(thousandfold("0.0254"), Some(25.4));
        assert_eq!(thousandfold("2.54E-2"), Some(25.4));
        assert_eq!(thousandfold("+0.001"), Some(1.0));
        for k in 1..5000 {
            let exact: f64 = format!("{k}e-4").parse().unwrap_or(f64::NAN);
            assert_eq!(thousandfold(&format!("{k}e-7")), Some(exact));
        }
        for bad in ["", "e", "1e", "1e308", "1e99999999999", "1e2147483647", "x"] {
            assert_eq!(thousandfold(bad), None, "{bad}");
        }
    }

    /// A name's own factor as somebody may have written it, and one that is another.
    #[test]
    fn a_factor_agrees_to_the_digits_it_has() {
        let (degree, turn) = (ANGLES[1].1, ANGLES[2].1);
        for (written, truth) in [
            ("0.001", "0.001"),
            ("1E-3", "0.001"),
            ("0.00100000000000000000000000000000000000000000000", "0.001"),
            ("0.017453293", degree),
            ("0.01745", degree),
            ("0.017453292519943", degree),
            ("6.283185307179586", turn),
            // Of the published samples.
            ("1000.0000000000001", "1000"),
            ("1000.000000000000114", "1000"),
            ("1609.3439999999998", "1609.344"),
            ("1609.343999999999824", "1609.344"),
        ] {
            assert!(agrees(written, truth), "{written} {truth}");
        }
        for (written, truth) in [
            ("0.0010005", "0.001"),
            ("0.00100001", "0.001"),
            ("1", "0.001"),
            ("0.001", "0.0000254"),
            ("0.01745330", degree),
            ("0.017453292", degree),
            ("0.304800609601", "0.3048"),
            ("1.609344", "1609.344"),
            ("1e999999999999999999999", "0.001"),
        ] {
            assert!(!agrees(written, truth), "{written} {truth}");
        }
    }

    /// Only the unit itself is no conversion, not one whose factor a double rounds to 1.
    #[test]
    fn a_factor_that_rounds_to_one_is_a_conversion() {
        let same = |si, quantity| Factor::of(si, quantity).map(|f| (f.by, f.same));
        for si in ["0.001", "1e-3", "+0.00100", "10E-4"] {
            assert_eq!(same(si, Quantity::Length), Some((1.0, true)), "{si}");
        }
        for si in ["0.0010000000000000001", "0.00099999999999999999"] {
            assert_eq!(same(si, Quantity::Length), Some((1.0, false)), "{si}");
        }
        assert_eq!(same("1.0", Quantity::Angle), Some((1.0, true)));
        assert_eq!(
            same("1.00000000000000000001", Quantity::Angle),
            Some((1.0, false))
        );
        // What the tables say comes to the doubles nearest to it.
        assert_eq!(
            same(ANGLES[1].1, Quantity::Angle),
            Some((PI / 180.0, false))
        );
        assert_eq!(same(ANGLES[2].1, Quantity::Angle), Some((2.0 * PI, false)));
    }

    /// However the two are spelt, and whatever a double makes of them.
    #[test]
    fn numbers_compare_as_they_are_written() {
        let zeros = "0".repeat(60);
        for (a, b, want) in [
            ("0.1", "0.10000000000000001", Ordering::Less),
            (
                "0.1",
                &format!("0.10000000000000001{zeros}"),
                Ordering::Less,
            ),
            ("0.1", &format!("0.1{zeros}"), Ordering::Equal),
            ("0.1", &format!("0.1{zeros}1"), Ordering::Less),
            (&format!("{zeros}9.5"), "10", Ordering::Less),
            ("1e2", "+100.0", Ordering::Equal),
            ("-0.1", "-0.10000000000000001", Ordering::Greater),
            ("-3", "2", Ordering::Less),
            ("-0.0", "0e5", Ordering::Equal),
            ("-0", "1e-300", Ordering::Less),
            ("0", "-1e-300", Ordering::Greater),
            ("12e-1", "1.21", Ordering::Less),
        ] {
            assert_eq!(order(a, b), Some(want), "{a} {b}");
            assert_eq!(order(b, a), Some(want.reverse()), "{b} {a}");
        }
    }

    /// A direction is the same however large it is written, with as many digits.
    #[test]
    fn a_direction_has_no_size() {
        let at = |x: &str| {
            let each = ["0.6000", "-0.0000", "0.8000"].map(|t| format!("{t}{x}"));
            let none = ([f64::NAN; 3], f64::NAN);
            let (v, half) = of_direction([&each[0], &each[1], &each[2]]).unwrap_or(none);
            assert_eq!(v[1], 0.0);
            (v[0] / v[2], half / v[2])
        };
        for x in [
            "", "e-99", "e99", "e-162", "e-200", "E+200", "e307", "e-319",
        ] {
            let (ratio, half) = at(x);
            assert!((ratio - 0.75).abs() < 1e-15, "{x} {ratio}");
            assert!((half / 6.25e-5 - 1.0).abs() < 1e-14, "{x} {half}");
        }
        // Not taken by another power of ten than they are written with, if they need not be.
        let own = of_direction(["0.1", "0.2", "0.3"]);
        assert_eq!(own, Some(([0.1, 0.2, 0.3], 0.05)));
        assert_eq!(of_direction(["1e400", "0", "1"]), None);
        assert_eq!(of_direction(["1e-400", "0", "1"]), None);
        assert_eq!(half_unit("0e400", Factor::given(1.0)), None);
    }

    /// What is not 0 does not become 0, and a 0 stays one.
    #[test]
    fn a_number_is_not_lost_to_zero() {
        assert_eq!(scaled("-0.0e-999", Factor::given(25.4)), Some(0.0));
        assert_eq!(
            scaled("5e-324", Factor::given(1.0)),
            Some(f64::from_bits(1))
        );
        for (text, factor) in [
            ("1e-400", 1.0),
            ("0.00000001e-320", 1.0),
            ("5e-324", 25.4),
            ("1e-300", 1e-20),
            ("1e300", 1e20),
        ] {
            assert_eq!(scaled(text, Factor::given(factor)), None, "{text} {factor}");
        }
    }
}
