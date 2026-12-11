// Written for solidcorex. Apache-2.0.
//! Photographic filter threads (ISO 1948, JIS B 7111): the 28 screw-in filter sizes.
//!
//! ISO 1948 lists 25 sizes (8 of pitch 0.5 mm, 12 of 0.75 mm, 5 of 1 mm); JIS B 7111 adds M27x0.5, M34x0.5 and
//! M37.5x0.5 in its Annex JA, which makes 28. Both give the ISO 68-1 metric profile, so the basic dimensions are
//! ISO 724's and the limits of size ISO 965-1's: [`Thread::basic`] and [`Thread::limits`] are [`metric::basic`] and
//! [`metric::limits`] at the size. No size is a thread of ISO 261, so a filter designation always names its pitch
//! and never collides with a coarse metric one (`M27` is the coarse M27x3).
//!
//! Diameters and pitches are [`Length`], held exactly in hundredths of a millimetre.

use core::fmt;

use scx_num::units::Length;

use crate::error::{Quantity, Result, Sought, ThreadError};
use crate::metric::{self, Basic, Class, ClassLimits, Profile};
use crate::num::hundredths;
use crate::types::checked_in_range;

/// The 28 sizes, ascending: (major diameter, pitch) in hundredths of a millimetre. Pitch 0.5: 13.5, 16.5, 19.5,
/// 22.5, 25.5, 27, 30.5, 34, 35.5, 37.5, 40.5. Pitch 0.75: 43, 46, 49, 52, 55, 58, 60, 62, 67, 72, 77, 82.
/// Pitch 1: 86, 95, 100, 112, 122. (ISO 1948 Table 1, and JIS B 7111 Annex JA for 27, 34 and 37.5.)
pub const SIZES: [(u32, u32); 28] = [
    (1350, 50),
    (1650, 50),
    (1950, 50),
    (2250, 50),
    (2550, 50),
    (2700, 50),
    (3050, 50),
    (3400, 50),
    (3550, 50),
    (3750, 50),
    (4050, 50),
    (4300, 75),
    (4600, 75),
    (4900, 75),
    (5200, 75),
    (5500, 75),
    (5800, 75),
    (6000, 75),
    (6200, 75),
    (6700, 75),
    (7200, 75),
    (7700, 75),
    (8200, 75),
    (8600, 100),
    (9500, 100),
    (10000, 100),
    (11200, 100),
    (12200, 100),
];

/// The one series.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Series {
    /// The screw-in photographic filter threads of ISO 1948 and JIS B 7111.
    CameraFilter,
}

impl Series {
    /// Every series.
    pub const ALL: [Series; 1] = [Series::CameraFilter];

    /// The series' name: `Camera filter (ISO 1948)`.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Series::CameraFilter => "Camera filter (ISO 1948)",
        }
    }

    /// The series of a name, in any case.
    #[must_use]
    pub fn from_name(name: &str) -> Option<Series> {
        let name = name.trim();
        Self::ALL
            .into_iter()
            .find(|s| s.name().eq_ignore_ascii_case(name))
    }

    /// The 28 threads, by ascending size.
    #[must_use]
    pub fn threads(self) -> Vec<Thread> {
        match self {
            Series::CameraFilter => all_threads(),
        }
    }
}

impl fmt::Display for Series {
    /// The series' name ([`Series::name`]).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// A camera filter thread: one of the 28 sizes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Thread {
    diameter: u32,
    pitch: u32,
}

impl Thread {
    /// The thread of this diameter and pitch (hundredths of a millimetre), if it is one of [`SIZES`].
    #[must_use]
    pub fn new(diameter_hundredths: u32, pitch_hundredths: u32) -> Option<Thread> {
        SIZES
            .binary_search(&(diameter_hundredths, pitch_hundredths))
            .is_ok()
            .then_some(Thread {
                diameter: diameter_hundredths,
                pitch: pitch_hundredths,
            })
    }

    /// The thread a designation names: `M52x0.75`, `M40.5 x 0.5`, `M40,5 × 0,5`, in either case, spaces ignored.
    /// The pitch is required, so `M27` stays the coarse thread of ISO 261.
    ///
    /// # Errors
    ///
    /// [`ThreadError::NotFound`] for text that names no size.
    pub fn from_designation(text: &str) -> Result<Thread> {
        let missing = || ThreadError::NotFound {
            what: Sought::CameraFilterDesignation,
        };
        let t: String = text
            .chars()
            .filter(|c| !c.is_whitespace())
            .collect::<String>()
            .to_ascii_uppercase();
        let rest = t.strip_prefix('M').ok_or_else(missing)?;
        let (d, p) = rest.split_once(['X', '×']).ok_or_else(missing)?;
        let d = metric::parse_hundredths(d).ok_or_else(missing)?;
        let p = metric::parse_hundredths(p).ok_or_else(missing)?;
        Thread::new(d, p).ok_or_else(missing)
    }

    /// The series.
    #[must_use]
    pub const fn series(self) -> Series {
        Series::CameraFilter
    }

    /// The major diameter in hundredths of a millimetre.
    #[must_use]
    pub const fn diameter_hundredths(self) -> u32 {
        self.diameter
    }

    /// The pitch in hundredths of a millimetre.
    #[must_use]
    pub const fn pitch_hundredths(self) -> u32 {
        self.pitch
    }

    /// The major diameter.
    #[must_use]
    pub fn diameter(self) -> Length {
        Length::from_mm(f64::from(self.diameter) / 100.0)
    }

    /// The pitch.
    #[must_use]
    pub fn pitch(self) -> Length {
        Length::from_mm(f64::from(self.pitch) / 100.0)
    }

    /// The designation: `M40.5x0.5`, `M52x0.75`, `M86x1`.
    #[must_use]
    pub fn designation(self) -> String {
        format!(
            "M{}x{}",
            metric::mm_text(self.diameter),
            metric::mm_text(self.pitch)
        )
    }

    /// The ISO 724 basic dimensions on the ISO 68-1 M profile.
    ///
    /// # Errors
    ///
    /// As [`metric::basic`]; a thread of the series always has them.
    pub fn basic(self) -> Result<Basic> {
        metric::basic(Profile::M, self.diameter(), self.pitch())
    }

    /// The recommended ISO 965-1 classes whose tables give limits at this size.
    #[must_use]
    pub fn classes(self) -> Vec<Class> {
        Class::RECOMMENDED
            .into_iter()
            .filter(|&c| self.limits(c).is_ok())
            .collect()
    }

    /// The limits of size in an ISO 965-1 class.
    ///
    /// # Errors
    ///
    /// As [`metric::limits`].
    pub fn limits(self, class: Class) -> Result<ClassLimits> {
        metric::limits(Profile::M, self.diameter(), self.pitch(), class)
    }
}

impl fmt::Display for Thread {
    /// The designation ([`Thread::designation`]).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.designation())
    }
}

/// Every thread of [`SIZES`], by ascending size.
#[must_use]
pub fn all_threads() -> Vec<Thread> {
    SIZES
        .into_iter()
        .map(|(diameter, pitch)| Thread { diameter, pitch })
        .collect()
}

/// The thread with this diameter and pitch, each within 1e-9 mm of a whole number of hundredths of a millimetre.
///
/// # Errors
///
/// [`ThreadError::NotFinite`] or [`ThreadError::OutOfRange`] for a number not in `(0, MAX_DIAMETER]`,
/// [`ThreadError::NotFound`] where no size has them.
pub fn find(diameter: Length, pitch: Length) -> Result<Thread> {
    let d = checked_in_range(Quantity::Diameter, diameter.mm(), 0.0, metric::MAX_DIAMETER)?;
    let p = checked_in_range(Quantity::Pitch, pitch.mm(), 0.0, metric::MAX_DIAMETER)?;
    let missing = || ThreadError::NotFound {
        what: Sought::CameraFilterThread,
    };
    let d = hundredths(d).ok_or_else(missing)?;
    let p = hundredths(p).ok_or_else(missing)?;
    Thread::new(d, p).ok_or_else(missing)
}
