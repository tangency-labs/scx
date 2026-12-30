// Written for solidcorex. Apache-2.0.
//! Pg threads (the steel conduit thread of DIN 40430): the ten sizes and their basic dimensions.
//!
//! The Pg thread is a shallow 80 degree thread with rounded crest and root, named by a number (`Pg 7` to `Pg 48`)
//! that is no diameter. It is the older conduit and cable gland thread; EN 50262 replaced it by metric threads in
//! new designs.
//!
//! # What this rests on
//!
//! No free primary source exists for this family; DIN 40430 was never read. The ten sizes come from publishers'
//! tables (gewinde-normen.de, heyco.com, norres.com), and the dimensions are a rule inferred from their numbers
//! (`rule_noformula.py`, RULES.md `noformula_pg_sizes`). [`Thread::standing`] and [`Basic::standing`] say so: the
//! sizes are [`Basis::NoRuleATrueInput`] (RULES.md `series_pg`) and the dimensions
//! [`Basis::InferredFromTheNumbers`].
//!
//! The depth factor is not a found value: three distinct pitches pin it only to the interval
//! [`DEPTH_FACTOR_INTERVAL`], and every factor inside gives the same ten sizes. [`DEPTH_FACTOR`] is the simplest
//! value inside. For that reason there is no free function for a Pg thread of another pitch.
//!
//! # Classes
//!
//! None, so there is no class type and no limits. (One reference page prints limits for the male thread; the
//! database keeps them as a side table, not as a limits file. The pin keeps an empty `Class` enum for the shape of
//! the other families; there is nothing to port in it.)
//!
//! Diameters and pitches are [`Length`].

use core::fmt;

use scx_num::units::Length;

use crate::error::{Quantity, Result, Sought, ThreadError};
use crate::text::without_spaces;
use crate::types::checked_in_range;
pub use crate::types::{Basis, Standing};

#[cfg(test)]
pub(crate) mod oracle;

/// The standing of every Pg thread: the sizes are publishers' list, the dimensions a rule inferred from them.
pub const STANDING: Standing = Standing {
    sizes: Basis::NoRuleATrueInput,
    dimensions: Some(Basis::InferredFromTheNumbers),
    sources: "publishers' tables (gewinde-normen.de, heyco.com, norres.com); DIN 40430 itself was not read",
};

// ---------------------------------------------------------------------------------------------------------------
// The form
// ---------------------------------------------------------------------------------------------------------------

/// The angle between the flanks, degrees (`raw/conduit_glands.json`, profile `included_angle_deg` 80, "DIN 40430, 80
/// degree profile").
pub const INCLUDED_ANGLE_DEGREES: f64 = 80.0;

/// The thread depth H1 = 0.477 P, rounded half up to 0.01 mm, as thousandths (`rule_noformula.PG_K_DEPTH`, RULES.md
/// `noformula_pg_sizes`: "Thread depth H1 = 0.477 P rounded to 0.01 mm (half up)"; inferred from the numbers).
pub const DEPTH_FACTOR: u32 = 477;

/// The interval the printed depths pin the depth factor to (RULES.md `noformula_pg_sizes`: "The depth factor k is
/// pinned only to [0.47638, 0.47835) by three distinct pitches ... 0.477 is the simplest value inside"), with its
/// ends exact: [121/254, 243/508), about [0.4763780, 0.4783465). The lower end is the depth 0.61 mm of 20 threads
/// per inch less a half hundredth, 60.5 / 127; the upper end the depth 0.67 mm of 18 threads per inch plus a half
/// hundredth, 67.5 / (2540 / 18). RULES.md gives the ends to five places, and its upper end is 3.5e-6 too high: a
/// factor from 0.4783465 up to 0.47835 makes the depth of the sizes of 18 threads per inch 0.68 mm.
pub const DEPTH_FACTOR_INTERVAL: (f64, f64) = (121.0 / 254.0, 243.0 / 508.0);

/// The radius at crest and root r = 0.107 P, rounded half up to 0.01 mm, as thousandths
/// (`rule_noformula.PG_K_RADIUS`; RULES.md `noformula_pg_sizes`: "The radius factor is pinned to [0.1063, 0.1098);
/// 0.107 is inside, no two-digit value is").
pub const RADIUS_FACTOR: u32 = 107;

// ---------------------------------------------------------------------------------------------------------------
// The sizes
// ---------------------------------------------------------------------------------------------------------------

/// The ten sizes: (the Pg number in tenths, the major diameter d in tenths of a millimetre). The numbers name the
/// sizes; the diameters are conduit tube diameters and follow no series (`rule_noformula.PG_D`; RULES.md
/// `series_pg`, "no rule: a true input": "12.5 x 20, 15.2, 18.6, 20.4, 22.5 x 18, 28.3, 37, 47, 54, 59.3 x 16").
pub const SIZES: [(u16, u16); 10] = [
    (70, 125),
    (90, 152),
    (110, 186),
    (135, 204),
    (160, 225),
    (210, 283),
    (290, 370),
    (360, 470),
    (420, 540),
    (480, 593),
];

/// Threads per inch by size: (from the Pg number in tenths, threads per inch). 20 for Pg 7, 18 for Pg 9 to Pg 16,
/// 16 for Pg 21 to Pg 48 (`rule_noformula.pg_tpi`; RULES.md `noformula_pg_sizes`).
pub const TPI_BANDS: [(u16, u8); 3] = [(70, 20), (90, 18), (210, 16)];

/// The one series.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Series {
    /// The Pg threads of DIN 40430, Pg 7 to Pg 48.
    Pg,
}

impl Series {
    /// Every series.
    pub const ALL: [Series; 1] = [Series::Pg];

    /// The series' name: `Pg`.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Series::Pg => "Pg",
        }
    }

    /// The series of a name: `Pg` in any case.
    #[must_use]
    pub fn from_name(name: &str) -> Option<Series> {
        name.trim().eq_ignore_ascii_case("pg").then_some(Series::Pg)
    }

    /// The ten threads, by ascending size.
    #[must_use]
    pub fn threads(self) -> Vec<Thread> {
        SIZES
            .iter()
            .map(|&(number_tenths, major_tenths)| Thread {
                number_tenths,
                major_tenths,
            })
            .collect()
    }
}

impl fmt::Display for Series {
    /// The series' name ([`Series::name`]).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Threads
// ---------------------------------------------------------------------------------------------------------------

/// A Pg thread: one of the ten sizes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Thread {
    /// The Pg number in tenths.
    number_tenths: u16,
    /// The major diameter in tenths of a millimetre, found when the thread is made, so that a thread always has it.
    major_tenths: u16,
}

/// The basic dimensions of a Pg thread.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Basic {
    /// The major diameter d.
    pub major: Length,
    /// The pitch P = 25.4 / n.
    pub pitch: Length,
    /// Threads per inch n.
    pub tpi: u8,
    /// The thread depth H1 = 0.477 P rounded half up to 0.01 mm.
    pub thread_depth: Length,
    /// The pitch diameter d2 = d - H1, from the rounded depth.
    pub pitch_diameter: Length,
    /// The minor diameter d1 = d - 2 H1, from the rounded depth (rounding the depth first and then doubling it is
    /// what the publishers' numbers show: RULES.md `noformula_pg_sizes`).
    pub minor_diameter: Length,
    /// The radius at crest and root r = 0.107 P rounded half up to 0.01 mm.
    pub radius: Length,
    /// The tap drill: d1 rounded half up to 0.1 mm.
    pub tap_drill: Length,
    /// How these numbers stand.
    pub standing: Standing,
}

/// Whole units of `num / den` rounded half up (both positive).
fn half_up_div(num: u64, den: u64) -> Option<u64> {
    num.checked_mul(2)?
        .checked_add(den)?
        .checked_div(den.checked_mul(2)?)
}

/// The thread of this major diameter and threads per inch: both within 1e-9 of one of the ten sizes.
///
/// # Errors
///
/// [`ThreadError::NotFound`] where there is no such thread; [`ThreadError::NotFinite`] or
/// [`ThreadError::OutOfRange`] for a diameter or threads per inch not above 0 and up to 1000.
pub fn find(diameter: Length, tpi: f64) -> Result<Thread> {
    let d = checked_in_range(Quantity::Diameter, diameter.mm(), 0.0, 1000.0)?;
    let n = checked_in_range(Quantity::ThreadsPerInch, tpi, 0.0, 1000.0)?;
    Series::Pg
        .threads()
        .into_iter()
        .find(|t| (t.diameter().mm() - d).abs() <= 1e-9 && (f64::from(t.tpi()) - n).abs() <= 1e-9)
        .ok_or(ThreadError::NotFound {
            what: Sought::PgThread,
        })
}

impl Thread {
    /// The thread of this Pg number in tenths (`70` for Pg 7, `135` for Pg 13.5), if it is one of the ten.
    #[must_use]
    pub fn new(number_tenths: u16) -> Option<Thread> {
        let &(_, major_tenths) = SIZES.iter().find(|&&(n, _)| n == number_tenths)?;
        Some(Thread {
            number_tenths,
            major_tenths,
        })
    }

    /// The thread a designation names: `Pg 7`, `PG 13.5`, `Pg13,5`, in any case and spacing.
    ///
    /// # Errors
    ///
    /// [`ThreadError::NotFound`] for text that names no thread.
    pub fn from_designation(text: &str) -> Result<Thread> {
        let missing = || ThreadError::NotFound {
            what: Sought::PgDesignation,
        };
        let squeezed = without_spaces(text).to_lowercase();
        let rest = squeezed
            .strip_prefix("pg")
            .ok_or_else(missing)?
            .replace(',', ".");
        let (whole, tenth) = match rest.split_once('.') {
            Some((w, t)) => (w, t),
            None => (rest.as_str(), "0"),
        };
        let digits =
            |s: &str| !s.is_empty() && s.len() <= 2 && s.bytes().all(|b| b.is_ascii_digit());
        if !digits(whole) || tenth.len() != 1 || !digits(tenth) {
            return Err(missing());
        }
        let w: u16 = whole.parse().map_err(|_| missing())?;
        let t: u16 = tenth.parse().map_err(|_| missing())?;
        Thread::new(w * 10 + t).ok_or_else(missing)
    }

    /// The series.
    #[must_use]
    pub const fn series(self) -> Series {
        Series::Pg
    }

    /// The Pg number in tenths (`135` for Pg 13.5).
    #[must_use]
    pub const fn number_tenths(self) -> u16 {
        self.number_tenths
    }

    /// The Pg number as a designation writes it: `7`, `13.5`.
    #[must_use]
    pub fn number(self) -> String {
        let n = self.number_tenths();
        if n.is_multiple_of(10) {
            format!("{}", n / 10)
        } else {
            format!("{}.{}", n / 10, n % 10)
        }
    }

    /// The major diameter in tenths of a millimetre.
    #[must_use]
    pub const fn diameter_tenths(self) -> u16 {
        self.major_tenths
    }

    /// The major diameter.
    #[must_use]
    pub fn diameter(self) -> Length {
        Length::from_mm(f64::from(self.diameter_tenths()) / 10.0)
    }

    /// Threads per inch.
    #[must_use]
    pub fn tpi(self) -> u8 {
        let n = self.number_tenths();
        TPI_BANDS
            .iter()
            .rev()
            .find(|&&(from, _)| n >= from)
            .map_or(TPI_BANDS[0].1, |&(_, tpi)| tpi)
    }

    /// The pitch: 25.4 / n mm.
    #[must_use]
    pub fn pitch(self) -> Length {
        Length::from_mm(25.4 / f64::from(self.tpi()))
    }

    /// The designation: `Pg 7`, `Pg 13.5`.
    #[must_use]
    pub fn designation(self) -> String {
        format!("Pg {}", self.number())
    }

    /// The thread depth H1 in hundredths of a millimetre: 0.477 P rounded half up.
    ///
    /// # Errors
    ///
    /// [`ThreadError::Arithmetic`] if the rounding does not fit (never for a thread of the series).
    pub fn depth_hundredths(self) -> Result<u16> {
        // 0.477 x 25.4 / n mm = 477 x 254 / (100 n) hundredths
        factor_hundredths(DEPTH_FACTOR, self.tpi())
    }

    /// The basic dimensions.
    ///
    /// # Errors
    ///
    /// [`ThreadError::Arithmetic`] if a dimension does not work out (never for a thread of the series).
    pub fn basic(self) -> Result<Basic> {
        let fail = || ThreadError::Arithmetic {
            what: Quantity::PgDimension,
        };
        let d = u32::from(self.diameter_tenths()) * 10;
        let h1 = u32::from(self.depth_hundredths()?);
        let r = factor_hundredths(RADIUS_FACTOR, self.tpi())?;
        let d2 = d.checked_sub(h1).ok_or_else(fail)?;
        let d1 = d.checked_sub(2 * h1).ok_or_else(fail)?;
        let tap = half_up_div(u64::from(d1), 10).ok_or_else(fail)?;
        let hundredths = |v: u32| Length::from_mm(f64::from(v) / 100.0);
        Ok(Basic {
            major: self.diameter(),
            pitch: self.pitch(),
            tpi: self.tpi(),
            thread_depth: hundredths(h1),
            pitch_diameter: hundredths(d2),
            minor_diameter: hundredths(d1),
            radius: hundredths(u32::from(r)),
            tap_drill: Length::from_mm(f64::from(u32::try_from(tap).map_err(|_| fail())?) / 10.0),
            standing: STANDING,
        })
    }

    /// How the size and its dimensions stand ([`STANDING`]).
    #[must_use]
    pub const fn standing(self) -> Standing {
        STANDING
    }
}

/// `k P` in hundredths of a millimetre, rounded half up, for a factor `k` in thousandths and n threads per inch:
/// k / 1000 x 25.4 / n mm = k x 254 / (100 n) hundredths.
fn factor_hundredths(k_thousandths: u32, tpi: u8) -> Result<u16> {
    let fail = || ThreadError::Arithmetic {
        what: Quantity::PgDepth,
    };
    let den = 100 * u64::from(tpi);
    let v = half_up_div(u64::from(k_thousandths) * 254, den).ok_or_else(fail)?;
    u16::try_from(v).map_err(|_| fail())
}

impl fmt::Display for Thread {
    /// The designation ([`Thread::designation`]).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.designation())
    }
}
