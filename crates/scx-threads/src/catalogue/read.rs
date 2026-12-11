// Written for solidcorex. Apache-2.0.
//! Reading a designation: [`read`], [`find`], [`read_as_written`], and [`Special`], a thread of a catalogue
//! item that the catalogue does not list but its family's rule works out (`M7x0.9`, `1/4-21 UNS`, `Tr 25x5`).
//!
//! A designation is read in three steps; the first that gives a thread is the answer:
//!
//! 1. the catalogue's own spelling, or any spelling a family's reader takes, of a thread the catalogue lists;
//! 2. the pipe threads in any case and spacing, Rc and Rp among them, and an inch buttress size off the
//!    handbook's preferred series;
//! 3. the spellings CAD programs' thread and hole tools write ([`Special`]), and a custom thread.
//!
//! Any designation may end in `LH`, a left-hand thread. ISO 965-1 writes a class after a dash, which typeset
//! text gives as an en dash: [`read`] reads it as the hyphen.

use core::fmt;

use scx_num::units::Length;

use super::{
    Class, FamilyThread, Item, Measured, MeasuredLimits, SAME_SIZE_MM, Thread, acme_dimensions,
    buttress_dimensions, metric_dimensions, trapezoidal_dimensions, unified_dimensions,
};
use crate::error::{Broken, Result, Sought, ThreadError};
use crate::num::{inch_decimal_label, inch_fraction_label, parse_fraction};
use crate::types::{Inches, Provenance, Side};
use crate::{acme, buttress, camera_filter, custom, hose, knuckle, metric, pg, pipe, square, sti};
use crate::{trapezoidal, unified, unj, whitworth};

/// The longest designation [`read`] and [`find`] read, in bytes; longer text is `NotFound` at once.
pub const MAX_DESIGNATION_BYTES: usize = crate::types::MAX_DESIGNATION_BYTES;

/// The decimals of a millimetre a millimetre item's size off its lists is read and written to ([`Special`]): six,
/// whole nanometres.
const MM_PLACES: usize = 6;

/// Nanometres in a millimetre.
const NM_PER_MM: u64 = 1_000_000;

/// Nanometres in a micrometre, the unit of ISO 2902's pitches ([`trapezoidal::Pitch::from_um`]).
const NM_PER_UM: u64 = 1000;

/// A length held in nanometres: the float nearest its six-place decimal. A size's numbers are below 10^15 nm
/// (nine whole digits of a millimetre at most, [`fixed`]), below 2^53, so they convert exactly before the division.
fn nm_to_mm(nm: u64) -> Length {
    Length::from_mm(nm as f64 / 1e6)
}

/// A length as whole nanometres, as a size off the lists holds it ([`Special`]): `None` where it lies further than
/// [`SAME_SIZE_MM`] from a whole nanometre (a seventh decimal, or a float of many digits such as 25.4 / 21) or
/// rounds to none.
pub(super) fn whole_nanometres(length: Length) -> Option<u64> {
    let mm = length.mm();
    let nm = (mm * 1e6).round();
    let whole = (mm - nm / 1e6).abs() <= SAME_SIZE_MM && nm >= 1.0;
    whole.then_some(nm as u64)
}

/// A thread of a catalogue item that the catalogue does not list, of a size its family's rule works out: a metric
/// or MJ size of any diameter and pitch, a unified size no series has (UNS), a trapezoidal size on ISO 2902's plan,
/// a metric or inch buttress size, an Acme or Stub Acme size.
///
/// The numbers are held exactly: the diameter in nanometres (a millimetre item: six decimals) or ten-thousandths
/// of an inch (an inch item), the pitch in nanometres or the threads per inch in hundredths.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Special {
    pub(super) item: Item,
    /// The major diameter: nanometres for a millimetre item, ten-thousandths of an inch for an inch item.
    pub(super) major: u64,
    /// The pitch in nanometres for a millimetre item; the threads per inch in hundredths for an inch item.
    pub(super) pitch: u64,
}

impl Special {
    /// Whether the item's standard is an inch one.
    pub(super) const fn is_inch(self) -> bool {
        matches!(
            self.item,
            Item::Uns | Item::Acme | Item::StubAcme | Item::ButtressInch
        )
    }

    /// The catalogue item the size stands in.
    pub(super) const fn item(self) -> Item {
        self.item
    }

    /// The major diameter of a millimetre item.
    pub(super) fn major_length(self) -> Length {
        nm_to_mm(self.major)
    }

    /// The major diameter of an inch item.
    fn major_inches(self) -> Inches {
        Inches::new(self.major as f64 / 10_000.0)
    }

    /// The threads per inch of an inch item.
    pub(super) fn tpi_value(self) -> Option<f64> {
        self.is_inch().then_some(self.pitch as f64 / 100.0)
    }

    /// The pitch of a millimetre item.
    pub(super) fn pitch_length(self) -> Length {
        nm_to_mm(self.pitch)
    }

    /// The metric profile of a metric item.
    fn metric_profile(self) -> metric::Profile {
        if self.item == Item::Mj {
            metric::Profile::Mj
        } else {
            metric::Profile::M
        }
    }

    /// The Acme series of an Acme item.
    fn acme_series(self) -> acme::Series {
        if self.item == Item::StubAcme {
            acme::Series::Stub
        } else {
            acme::Series::GeneralPurpose
        }
    }

    /// The threads per inch of an inch item; `NotFound` for a millimetre item.
    fn tpi(self) -> Result<f64> {
        self.tpi_value().ok_or(ThreadError::NotFound {
            what: Sought::MillimetreThreadsPerInch,
        })
    }

    /// The designation, as the item's family writes its own: `M7x0.9`, `MJ7x0.9`, `1/4-21 UNS`, `Tr 25x5`,
    /// `S25x5`, `1-7 BUTT`, `1 1/4-6 ACME`, `1 1/4-6 Stub ACME`.
    pub(super) fn designation(self) -> String {
        let (d, p) = (mm_label(self.major), mm_label(self.pitch));
        let major = inch_number(self.major);
        let tpi = tpi_label(inch_number(self.pitch));
        let fraction = |separator: &str, places: u32| {
            inch_fraction_label(major, separator)
                .unwrap_or_else(|| inch_decimal_label(major, places))
        };
        match self.item {
            Item::Mj => format!("MJ{d}x{p}"),
            Item::Trapezoidal => format!("Tr {d}x{p}"),
            Item::ButtressMetric => format!("S{d}x{p}"),
            Item::Uns => format!(
                "{}-{tpi} UNS",
                unified::Size::from_ten_thousandths(major).label(unified::Spelling::Spaced)
            ),
            Item::Acme => format!("{}-{tpi} ACME", fraction(" ", 4)),
            Item::StubAcme => format!("{}-{tpi} Stub ACME", fraction(" ", 4)),
            Item::ButtressInch => format!("{}-{tpi} BUTT", fraction("-", 3)),
            _ => format!("M{d}x{p}"),
        }
    }

    /// The basic dimensions in the unit of the standard, by the family's rule.
    pub(super) fn dimensions(self) -> Result<Measured> {
        match self.item {
            Item::IsoMetricFine | Item::Mj => {
                Ok(Measured::Millimetre(metric_dimensions(metric::basic(
                    self.metric_profile(),
                    self.major_length(),
                    self.pitch_length(),
                )?)))
            }
            Item::Uns => Ok(Measured::Inch(unified_dimensions(unified::basic(
                self.major_inches(),
                self.tpi()?,
            )?))),
            Item::Trapezoidal => {
                // ISO 2902's pitches are whole micrometres.
                let pitch = u32::try_from(self.pitch / NM_PER_UM)
                    .ok()
                    .filter(|_| self.pitch.is_multiple_of(NM_PER_UM))
                    .and_then(trapezoidal::Pitch::from_um)
                    .ok_or(ThreadError::NotFound {
                        what: Sought::Iso2902TrapezoidalPitch,
                    })?;
                Ok(Measured::Millimetre(trapezoidal_dimensions(
                    trapezoidal::basic(self.major_length(), pitch)?,
                )))
            }
            Item::ButtressMetric => Ok(Measured::Millimetre(buttress_dimensions(
                buttress::metric_basic(self.major_length(), self.pitch_length())?,
            ))),
            Item::ButtressInch => Ok(Measured::Inch(buttress_dimensions(buttress::inch_basic(
                self.major_inches(),
                self.tpi()?,
            )?))),
            Item::Acme | Item::StubAcme => Ok(Measured::Inch(acme_dimensions(acme::basic(
                self.acme_series(),
                self.major_inches(),
                self.tpi()?,
            )?))),
            _ => Err(ThreadError::NotFound {
                what: Sought::RuleForOffListSize,
            }),
        }
    }

    /// The classes the family's rule gives limits for, each with its side, in the family's order: the ISO 965
    /// classes of [`metric::Class::RECOMMENDED`] (MJ: 4h6h, and 4H6H up to 5 mm or 4H5H above), the unified
    /// classes 2A, 2B, 3A and 3B, the trapezoidal classes, the Acme classes (2G for Stub Acme) and the inch
    /// buttress classes, each on both sides, whose limits the rule gives for the size; none for the metric
    /// buttress thread.
    pub(super) fn classes(self) -> Vec<Class> {
        let both = [Side::External, Side::Internal];
        let candidates: Vec<Class> = match self.item {
            Item::IsoMetricFine => metric::Class::RECOMMENDED
                .into_iter()
                .map(Class::Metric)
                .collect(),
            Item::Mj => {
                // FED-STD-H28/21B 5.2.1: 4H6H up to and including 5 mm (`metric::MJ_4H6H_UP_TO`, hundredths of a
                // millimetre, 10 000 nm each).
                let internal = if self.major <= u64::from(metric::MJ_4H6H_UP_TO) * 10_000 {
                    "4H6H"
                } else {
                    "4H5H"
                };
                ["4h6h", internal]
                    .into_iter()
                    .filter_map(metric::Class::from_name)
                    .map(Class::Metric)
                    .collect()
            }
            Item::Uns => unified::Class::ALL
                .into_iter()
                .filter(|c| !matches!(c, unified::Class::A1 | unified::Class::B1))
                .map(Class::Unified)
                .collect(),
            Item::Trapezoidal => trapezoidal::Class::ALL
                .into_iter()
                .map(Class::Trapezoidal)
                .collect(),
            Item::Acme | Item::StubAcme => {
                let mut c = vec![acme::Class::G2];
                if self.item == Item::Acme {
                    c.extend([acme::Class::G3, acme::Class::G4]);
                    if self.major >= u64::from(acme::CENTRALIZING_FROM) {
                        c.extend([
                            acme::Class::C2,
                            acme::Class::C3,
                            acme::Class::C4,
                            acme::Class::C5,
                            acme::Class::C6,
                        ]);
                    }
                }
                c.into_iter()
                    .flat_map(|k| both.into_iter().map(move |s| Class::Acme(k, s)))
                    .collect()
            }
            Item::ButtressInch => buttress::Class::ALL
                .into_iter()
                .flat_map(|k| both.into_iter().map(move |s| Class::Buttress(k, s)))
                .collect(),
            _ => Vec::new(),
        };
        candidates
            .into_iter()
            .filter(|&c| self.limits(c).is_ok())
            .collect()
    }

    /// The limits of size in a class, by the family's rule, with where they come from where the family says.
    pub(super) fn limits(self, class: Class) -> Result<(MeasuredLimits, Option<Provenance>)> {
        let not_offered = ThreadError::NotFound {
            what: Sought::ClassOfCatalogueThread,
        };
        match (self.item, class) {
            (Item::IsoMetricFine | Item::Mj, Class::Metric(c)) => {
                let l = metric::limits(
                    self.metric_profile(),
                    self.major_length(),
                    self.pitch_length(),
                    c,
                )?;
                Ok((MeasuredLimits::Millimetre(l.limits), l.provenance))
            }
            (Item::Uns, Class::Unified(c)) => {
                let l = unified::limits(
                    self.major_inches(),
                    self.tpi()?,
                    unified::Series::Uns,
                    c,
                    unified::Options::default(),
                )?;
                Ok((MeasuredLimits::Inch(l.limits), Some(l.provenance)))
            }
            (Item::Trapezoidal, Class::Trapezoidal(c)) => {
                let l = trapezoidal::limits(self.major_length(), self.pitch_length(), c)?;
                Ok((MeasuredLimits::Millimetre(l.limits), Some(l.provenance)))
            }
            (Item::Acme | Item::StubAcme, Class::Acme(c, s)) => {
                let l = acme::limits(self.acme_series(), self.major_inches(), self.tpi()?, c, s)?;
                Ok((MeasuredLimits::Inch(l.limits), None))
            }
            (Item::ButtressInch, Class::Buttress(c, s)) => {
                let l = buttress::limits(self.major_inches(), self.tpi()?, c, s)?;
                Ok((MeasuredLimits::Inch(l.limits), Some(l.provenance)))
            }
            _ => Err(not_offered),
        }
    }

    /// The thread of `item` with these numbers (see [`Special`] for their units), when the family's rule makes a
    /// thread of them; the rule's refusal otherwise.
    pub(super) fn thread(item: Item, major: u64, pitch: u64) -> Result<Thread> {
        let thread = Thread {
            family: FamilyThread::Special(Special { item, major, pitch }),
            item,
        };
        thread.dimensions()?;
        Ok(thread)
    }
}

/// A number of nanometres as a designation writes it in millimetres, to six decimals without trailing zeros: `7`,
/// `0.9`, `8.5`, `0.125`, `8.5001`, `1.250001`.
fn mm_label(nm: u64) -> String {
    let (whole, rest) = (nm / NM_PER_MM, nm % NM_PER_MM);
    if rest == 0 {
        return whole.to_string();
    }
    let digits = format!("{rest:06}");
    format!("{whole}.{}", digits.trim_end_matches('0'))
}

/// An inch item's number as its family's labels take it, ten-thousandths of an inch or hundredths of a thread per
/// inch: the readers and `Item::write_size` give it as a `u32` ([`Special`]), so it narrows back whole.
fn inch_number(n: u64) -> u32 {
    u32::try_from(n).unwrap_or(u32::MAX)
}

/// Threads per inch held in hundredths as a designation writes them: `20`, `4 1/2`, `11.75`.
fn tpi_label(hundredths: u32) -> String {
    let (whole, rest) = (hundredths / 100, hundredths % 100);
    match rest {
        0 => whole.to_string(),
        50 => format!("{whole} 1/2"),
        _ => {
            let digits = format!("{rest:02}");
            format!("{whole}.{}", digits.trim_end_matches('0'))
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Finding threads
// ---------------------------------------------------------------------------------------------------------------

/// Every thread of the catalogue (2,176), in its order: [`Item::threads`] of every item of [`Item::ALL`].
#[must_use]
pub fn all() -> Vec<Thread> {
    Item::ALL.into_iter().flat_map(Item::threads).collect()
}

/// Each family's reading of a designation, in the order [`read`] tries them first.
const READERS: [fn(&str) -> Option<FamilyThread>; 14] = [
    |s| {
        metric::Thread::from_designation(s)
            .ok()
            .map(FamilyThread::Metric)
    },
    |s| {
        camera_filter::Thread::from_designation(s)
            .ok()
            .map(FamilyThread::CameraFilter)
    },
    |s| {
        unified::Thread::from_designation(s)
            .ok()
            .map(FamilyThread::Unified)
    },
    |s| unj::Thread::from_designation(s).ok().map(FamilyThread::Unj),
    |s| {
        pipe::Thread::from_designation(s)
            .ok()
            .map(FamilyThread::Pipe)
    },
    |s| {
        hose::Thread::from_designation(s)
            .ok()
            .map(FamilyThread::Hose)
    },
    |s| pg::Thread::from_designation(s).ok().map(FamilyThread::Pg),
    |s| {
        acme::Thread::from_designation(s)
            .ok()
            .map(FamilyThread::Acme)
    },
    |s| {
        trapezoidal::Thread::from_designation(s)
            .ok()
            .map(FamilyThread::Trapezoidal)
    },
    |s| {
        square::Thread::from_designation(s)
            .ok()
            .map(FamilyThread::Square)
    },
    |s| {
        buttress::Thread::from_designation(s)
            .ok()
            .map(FamilyThread::Buttress)
    },
    |s| {
        whitworth::Thread::from_designation(s)
            .ok()
            .map(FamilyThread::Whitworth)
    },
    |s| {
        knuckle::Thread::from_designation(s)
            .ok()
            .map(FamilyThread::Knuckle)
    },
    // The STI family reads a text only when it ends in `STI`, so a plain metric or unified designation (`M8x1`,
    // `1/4-20`) is never an insert's hole.
    |s| sti::Thread::from_designation(s).ok().map(FamilyThread::Sti),
];

/// Every catalogue thread some family reads the text as (the test checks that no catalogue designation is read
/// two ways).
#[cfg(test)]
pub(crate) fn readings(designation: &str) -> Vec<Thread> {
    if designation.len() > MAX_DESIGNATION_BYTES {
        return Vec::new();
    }
    READERS
        .iter()
        .filter_map(|read| read(designation))
        .filter_map(|f| Thread::try_from(f).ok())
        .collect()
}

/// A designation as [`read`] reads it: its thread, and what it says besides the size.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Reading {
    /// The thread.
    pub thread: Thread,
    /// The number of starts the designation gives by its lead, 1 to 8: 2 for `M16xPh3P1.5` (lead 3, pitch 1.5,
    /// ISO 965-1) and `Tr 40x14(P7)` (lead 14, pitch 7, ISO 2903); 1 for a designation that gives no lead.
    pub starts: u8,
    /// Whether the designation ends in `LH`, a left-hand thread (`M8x1-LH`, `Tr 40x7LH`, `1/4-20 UNC-2A-LH`).
    pub left_hand: bool,
    /// The tolerance class written after the size, as the thread's classes name it: `2A` of `1/4-20 UNC-2A`, `6g` of
    /// `M8x1-6g`, `2G` of `1/2-10 ACME-2G`, `2` of `2.5-8 BUTT-2A`, `A` of `G 1/2 A`; `None` where the designation
    /// writes none. A name only: on which side the thread has it is for [`Thread::classes`] to say.
    pub class: Option<String>,
}

/// A thread a designation names by a spelling the families' own readers do not take, with its starts and class.
struct Spelled {
    thread: Thread,
    starts: u8,
    class: Option<String>,
}

/// A reader of one family's spellings: the thread a text names, `None` where the text is not of the family, or
/// the family's refusal.
type Speller = fn(&str) -> Option<Result<Spelled>>;

/// The readers of the spellings the families' own readers do not take, in the order [`read`] tries them.
const SPELLINGS: [Speller; 8] = [
    pipe_spelled,
    metric_spelled,
    unified_spelled,
    |s| plan_spelled(s, Item::Trapezoidal),
    |s| plan_spelled(s, Item::ButtressMetric),
    acme_spelled,
    buttress_spelled,
    custom_spelled,
];

/// The thread a designation names, with what it says besides its size. A designation is read in three steps (the
/// module doc): the first step that gives a thread gives the answer.
///
/// Each en dash is read as a hyphen first. A trailing `LH` is then read and taken off ([`Reading::left_hand`]).
/// Text longer than [`MAX_DESIGNATION_BYTES`] and text no step reads give `NotFound`; a text a step reads that
/// names no thread gives that step's refusal (`M16xPh4P1.5`: a lead that is no whole number of pitches; `M5.5`:
/// no coarse pitch; `Custom 10x1.5x19`: a V's angle below 20 degrees). [`read_as_written`] also refuses what a
/// designation writes that its standard does not.
///
/// # Errors
///
/// [`ThreadError::NotFound`] or the refusal of the step that read the text.
pub fn read(designation: &str) -> Result<Reading> {
    let not_found = ThreadError::NotFound {
        what: Sought::CatalogueDesignation,
    };
    // However many en dashes it has, a text this long is too long once each is a hyphen.
    if designation.len() > MAX_DESIGNATION_BYTES.saturating_mul(EN_DASH.len_utf8()) {
        return Err(not_found);
    }
    let dashed = designation.replace(EN_DASH, "-");
    if dashed.len() > MAX_DESIGNATION_BYTES {
        return Err(not_found);
    }
    let (text, left_hand) = without_hand(&dashed);
    for reader in READERS {
        if let Some(thread) = reader(text).and_then(|f| Thread::try_from(f).ok()) {
            return Ok(Reading {
                thread,
                starts: 1,
                left_hand,
                class: None,
            });
        }
    }
    for spelling in SPELLINGS {
        if let Some(found) = spelling(text) {
            let s = found?;
            return Ok(Reading {
                thread: s.thread,
                starts: s.starts,
                left_hand,
                class: s.class,
            });
        }
    }
    Err(not_found)
}

/// The thread a designation names ([`read`], without what it says besides the size).
///
/// # Errors
///
/// As [`read`].
pub fn find(designation: &str) -> Result<Thread> {
    read(designation).map(|r| r.thread)
}

/// The dash ISO 965-1 writes before a class, as typeset text gives it: the en dash, U+2013, which [`read`] reads as
/// a hyphen.
const EN_DASH: char = '\u{2013}';

/// Why [`read_as_written`] refuses a designation: [`read`]'s refusal of its text, or what the text writes that its
/// standard does not, which [`read`] reads all the same.
#[derive(Clone, Debug, PartialEq)]
pub enum Misread {
    /// [`read`]'s refusal of the text.
    Refused(ThreadError),
    /// An ISO metric size followed by a hyphen and an end shaped as a tolerance class (a grade and a letter, once
    /// or twice: `M8-5g`, `M8-6d`) that is no class of ISO 965-1: the end as written.
    NotAClass(String),
    /// An ISO metric class written the same for both diameters (`M8-6g6g`), which ISO 965-1 writes once (`6g`):
    /// the class as written.
    RepeatedClass(String),
    /// A unified callout whose symbol (`UNC`, `UNF` or `UNEF`) names another series than the one its size and
    /// pitch stand in: `1/4-20 UNF` (UNF's 1/4 in size has 28 threads per inch; 1/4-20 is UNC's).
    SymbolMismatch {
        /// The item the symbol names.
        named: Item,
        /// The thread the size and pitch name.
        found: Thread,
    },
}

impl fmt::Display for Misread {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Misread::Refused(e) => e.fmt(f),
            Misread::NotAClass(c) => write!(f, "{c} is no class of ISO 965-1"),
            Misread::RepeatedClass(c) => write!(f, "the class {c} is written twice over"),
            Misread::SymbolMismatch { named, found } => write!(
                f,
                "the symbol names {named}, but the size and pitch are {found}'s"
            ),
        }
    }
}

impl core::error::Error for Misread {}

/// The thread a designation names as its standard writes it: [`read`]'s reading of the text (its spaces trimmed),
/// refused ([`Misread`]) where the text writes what the standards do not: an ISO metric size followed by an end
/// shaped as a class that is no class of ISO 965-1 ([`Misread::NotAClass`]: `M8-5g`); a unified callout whose
/// symbol names another series than its size and pitch stand in ([`Misread::SymbolMismatch`]: `1/4-20 UNF`); and
/// an ISO metric class written the same for both diameters ([`Misread::RepeatedClass`]: `M8-6g6g`). The checks are
/// made in that order on the callout as [`read`] reads it, each en dash a hyphen and a trailing `LH` taken off.
///
/// # Errors
///
/// [`Misread`].
pub fn read_as_written(designation: &str) -> core::result::Result<Reading, Misread> {
    let text = designation.trim();
    // The callout the checks look at, as `read` reads it: each en dash a hyphen, a trailing `LH` taken off.
    let dashed = text.replace(EN_DASH, "-");
    let (callout, _) = without_hand(&dashed);
    let reading = match read(text) {
        Ok(reading) => reading,
        Err(refused) => {
            return Err(not_a_class(callout).map_or(Misread::Refused(refused), Misread::NotAClass));
        }
    };
    if let Some(named) = unified_symbol(callout).filter(|&named| named != reading.thread.item()) {
        return Err(Misread::SymbolMismatch {
            named,
            found: reading.thread,
        });
    }
    if let Some(class) = repeated_class(callout, reading.thread) {
        return Err(Misread::RepeatedClass(class));
    }
    Ok(reading)
}

/// The ISO metric series (coarse, fine, and camera filter), whose classes are ISO 965-1's.
fn is_iso_metric(item: Item) -> bool {
    matches!(
        item,
        Item::IsoMetricCoarse | Item::IsoMetricFine | Item::CameraFilter
    )
}

/// The end of an ISO metric designation shaped as a tolerance class that is none ([`Misread::NotAClass`]): the text
/// after the callout's last hyphen, its spaces trimmed, is a grade and a letter once or twice (`5g`, `6d6d`) and
/// the text before it a size [`read`] reads as an ISO metric coarse or fine thread. `None` for any other text. The
/// callout is the text as [`read`] reads it, each en dash a hyphen and its hand taken off ([`read_as_written`]).
fn not_a_class(callout: &str) -> Option<String> {
    let (size, class) = callout.rsplit_once('-')?;
    let class = class.trim();
    let shaped = |grade: u8, letter: u8| grade.is_ascii_digit() && letter.is_ascii_alphabetic();
    let class_shaped = match *class.as_bytes() {
        [g, l] => shaped(g, l),
        [g1, l1, g2, l2] => shaped(g1, l1) && shaped(g2, l2),
        _ => false,
    };
    let iso_metric = || {
        read(size.trim())
            .is_ok_and(|r| is_iso_metric(r.thread.item()) && r.thread.dimensions().is_ok())
    };
    (class_shaped && iso_metric()).then(|| class.to_string())
}

/// An ISO metric class written the same for both diameters ([`Misread::RepeatedClass`]): the thread is of the ISO
/// metric coarse or fine series and the text after the callout's last hyphen (the text as [`read`] reads it, its
/// hand taken off: [`read_as_written`]), its spaces trimmed, is a grade and a letter twice over (`6g6g`). `None`
/// for any other designation.
fn repeated_class(callout: &str, thread: Thread) -> Option<String> {
    if !is_iso_metric(thread.item()) {
        return None;
    }
    let (_, class) = callout.rsplit_once('-')?;
    let class = class.trim();
    match *class.as_bytes() {
        [g1, l1, g2, l2]
            if g1 == g2 && l1 == l2 && g1.is_ascii_digit() && l1.is_ascii_alphabetic() =>
        {
            Some(class.to_string())
        }
        _ => None,
    }
}

/// The item a unified callout's symbol names ([`Misread::SymbolMismatch`]): its last word up to a class's hyphen,
/// `UNC`, `UNF` or `UNEF` in any case, of the callout as [`read`] reads it, its hand taken off
/// ([`read_as_written`]). `None` for any other text.
fn unified_symbol(callout: &str) -> Option<Item> {
    let word = callout.split_whitespace().next_back().unwrap_or_default();
    let symbol = word.split('-').next().unwrap_or_default();
    match symbol.to_ascii_uppercase().as_str() {
        "UNC" => Some(Item::Unc),
        "UNF" => Some(Item::Unf),
        "UNEF" => Some(Item::Unef),
        _ => None,
    }
}

/// The text without a trailing `LH` (in any case, after a hyphen or a space or right after the size), and whether
/// it had one.
fn without_hand(text: &str) -> (&str, bool) {
    let t = text.trim_end();
    let cut = t.len().checked_sub(2).and_then(|at| {
        let (head, tail) = (t.get(..at)?, t.get(at..)?);
        tail.eq_ignore_ascii_case("LH").then_some(head)
    });
    match cut {
        Some(head) => (head.trim_end().trim_end_matches('-').trim_end(), true),
        None => (text, false),
    }
}

/// A decimal number above zero in units of 10^-`places` (`2.5` with three places is 2500): digits with at most one
/// point, at most nine whole digits and at most `places` decimals after trailing zeros are dropped. `None` for
/// anything else.
fn fixed(text: &str, places: usize) -> Option<u64> {
    let (whole, fraction) = text.split_once('.').unwrap_or((text, ""));
    let fraction = fraction.trim_end_matches('0');
    let digits = |s: &str| s.bytes().all(|b| b.is_ascii_digit());
    if !digits(whole)
        || !digits(fraction)
        || whole.len() > 9
        || fraction.len() > places
        || !text.bytes().any(|b| b.is_ascii_digit())
    {
        return None;
    }
    let padding = core::iter::repeat_n(b'0', places.saturating_sub(fraction.len()));
    let mut value: u64 = 0;
    for b in whole.bytes().chain(fraction.bytes()).chain(padding) {
        value = value
            .checked_mul(10)?
            .checked_add(u64::from(b.checked_sub(b'0')?))?;
    }
    (value > 0).then_some(value)
}

/// Threads per inch in hundredths: `20`, `11.5`, `11.75`, `4 1/2` or `4-1/2`.
fn tpi_hundredths(text: &str) -> Option<u32> {
    let t = text.trim();
    if t.contains('/') {
        return parse_fraction(t, 4)?.checked_mul(25);
    }
    u32::try_from(fixed(t, 2)?).ok()
}

/// The size and the threads per inch of `1/4-20`, `1-1/8-7`, `2-4 1/2` or `2-4-1/2`.
fn size_and_tpi(head: &str) -> Option<(&str, String)> {
    let (rest, last) = head.rsplit_once('-')?;
    if last.contains('/') && !last.trim().contains(' ') {
        // `2-4-1/2`: a whole number and a half of threads per inch, hyphenated.
        let (size, whole) = rest.rsplit_once('-')?;
        return Some((size.trim(), format!("{} {}", whole.trim(), last.trim())));
    }
    Some((rest.trim(), last.trim().to_string()))
}

/// The number of starts of a lead and a pitch (any one unit): their quotient, a whole number from 1 to 8.
fn starts_of(lead: u64, pitch: u64) -> Option<u8> {
    let n = lead.checked_div(pitch)?;
    if lead.checked_rem(pitch)? != 0 {
        return None;
    }
    u8::try_from(n).ok().filter(|k| (1..=8).contains(k))
}

/// The refusal of a lead that is no whole number of pitches from 1 to 8.
fn lead_refused() -> ThreadError {
    ThreadError::NotAThread {
        why: Broken::LeadNotOneToEightPitches,
    }
}

/// The thread a spelling names, from `listed` (the catalogue's thread of its numbers, if it has one) or else the
/// family's rule for the numbers ([`Special::thread`]).
fn listed_or_special(
    listed: Option<FamilyThread>,
    item: Item,
    major: u64,
    pitch: u64,
) -> Result<Thread> {
    listed
        .and_then(|f| Thread::try_from(f).ok())
        .map_or_else(|| Special::thread(item, major, pitch), Ok)
}

/// An American pipe thread's designation as the pipe family's reader takes it: the size, the threads per inch if
/// given, a space and the symbol (`1/2-14NPT` is `1/2-14 NPT`). `None` for a text that ends in no such symbol.
fn american_pipe(upper: &str) -> Option<String> {
    ["DRYSEAL NPTF", "NPTF", "NPT", "NPSM", "NPSL"]
        .into_iter()
        .find_map(|symbol| {
            let head = upper.strip_suffix(symbol)?.trim_end().trim_end_matches('-');
            Some(format!("{} {symbol}", head.trim()))
        })
}

/// An ISO pipe thread's designation as the pipe family's reader takes it: the symbol as ISO 228-1 and ISO 7-1
/// write it (`G`, `R`, `Rc`, `Rp`; `BSPP` is G and `BSPT` R), a space and the size, with a G thread's class letter
/// after its size taken off (`G 1/2 A`, `G1/2B`). `None` for a text that starts with no such symbol.
fn iso_pipe(upper: &str) -> Option<(String, Option<String>)> {
    let (symbol, rest) = [
        ("BSPP", "G"),
        ("BSPT", "R"),
        ("RP", "Rp"),
        ("RC", "Rc"),
        ("R", "R"),
        ("G", "G"),
    ]
    .into_iter()
    .find_map(|(prefix, symbol)| Some((symbol, upper.strip_prefix(prefix)?.trim())))?;
    let (rest, class) = rest
        .strip_suffix(['A', 'B'])
        .filter(|_| symbol == "G")
        .map_or((rest, None), |size| (size.trim(), rest.get(size.len()..)));
    Some((format!("{symbol} {rest}"), class.map(str::to_string)))
}

/// The pipe threads in any case and spacing: `RP3/4`, `rc 1/2`, `G1/2A` (class A), `BSPP 1/4`, `BSPT 1/2`,
/// `1/2-14NPT`, `1 npt`, as the pipe family's reader takes them once the symbol is written as the standard writes
/// it. Rc and Rp stand in the item `BSPT (R, Rp, Rc)`; NPSC, NPSF and NPSI in none.
fn pipe_spelled(text: &str) -> Option<Result<Spelled>> {
    let joined = text.split_whitespace().collect::<Vec<_>>().join(" ");
    let upper = joined.to_ascii_uppercase();
    let (candidate, class) = american_pipe(&upper)
        .map(|c| (c, None))
        .or_else(|| iso_pipe(&upper))?;
    let t = pipe::Thread::from_designation(&candidate).ok()?;
    let family = FamilyThread::Pipe(t);
    let item = family.candidate_item()?;
    Some(Ok(Spelled {
        thread: Thread { family, item },
        starts: 1,
        class,
    }))
}

/// ISO metric and MJ: `M<d>x<p>` with any diameter and pitch, each to six decimals ([`Special`]), the multi-start
/// `M<d>xPh<lead>P<p>` (ISO 965-1), `M<d>` with the coarse pitch, each with a class after a hyphen (`M8x1-6g`),
/// spaces anywhere, `x` or `×`, a decimal point or comma.
fn metric_spelled(text: &str) -> Option<Result<Spelled>> {
    let squeezed: String = text.chars().filter(|c| !c.is_whitespace()).collect();
    // A class after the size: the case of its letter names its side, so it is read before the text is folded.
    let (body, class) = match squeezed.rsplit_once('-') {
        Some((body, c)) => (body, Some(metric::Class::from_name(c)?.name())),
        None => (squeezed.as_str(), None),
    };
    let t = body
        .to_ascii_uppercase()
        .replace('×', "X")
        .replace(',', ".");
    let (profile, item, rest) = if let Some(r) = t.strip_prefix("MJ") {
        (metric::Profile::Mj, Item::Mj, r)
    } else {
        (
            metric::Profile::M,
            Item::IsoMetricFine,
            t.strip_prefix('M')?,
        )
    };
    let Some((d, pitch)) = rest.split_once('X') else {
        // `M8`: the coarse pitch, which the family's reader gives (`M5.5` and an MJ size have none).
        fixed(rest, MM_PLACES)?;
        let thread = metric::Thread::from_designation(body)
            .and_then(|m| Thread::try_from(FamilyThread::Metric(m)))
            .map_err(|_| ThreadError::NotFound {
                what: Sought::MetricCoarsePitch,
            });
        return Some(thread.map(|thread| Spelled {
            thread,
            starts: 1,
            class,
        }));
    };
    let d = fixed(d, MM_PLACES)?;
    let (pitch, starts) = match pitch.strip_prefix("PH").and_then(|r| r.split_once('P')) {
        Some((lead, p)) => {
            let (lead, p) = (fixed(lead, MM_PLACES)?, fixed(p, MM_PLACES)?);
            match starts_of(lead, p) {
                Some(n) => (p, n),
                None => return Some(Err(lead_refused())),
            }
        }
        None => (fixed(pitch, MM_PLACES)?, 1),
    };
    let listed = metric::find(profile, nm_to_mm(d), nm_to_mm(pitch))
        .ok()
        .map(FamilyThread::Metric)
        .or_else(|| {
            (profile == metric::Profile::M)
                .then(|| camera_filter::find(nm_to_mm(d), nm_to_mm(pitch)).ok())
                .flatten()
                .map(FamilyThread::CameraFilter)
        });
    Some(
        listed_or_special(listed, item, d, pitch).map(|thread| Spelled {
            thread,
            starts,
            class,
        }),
    )
}

/// Unified: `<size>-<tpi> UNC`, `UNF`, `UNEF`, `UN` or `UNS` with any size (`#10`, `1/4`, `1 1/4`, `0.25`) and
/// threads per inch, in any case, with a class `-1A` to `-3B` after the symbol. A size and pitch of a series is
/// that series' thread, whatever the symbol says; one no series has is a special thread UNS.
fn unified_spelled(text: &str) -> Option<Result<Spelled>> {
    let upper = text
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
        .to_ascii_uppercase();
    let (head, suffix) = upper.rsplit_once(' ')?;
    let (symbol, class) = suffix
        .split_once('-')
        .map_or((suffix, None), |(s, c)| (s, Some(c)));
    if !matches!(symbol, "UNC" | "UNF" | "UNEF" | "UN" | "UNS")
        || class.is_some_and(|c| !matches!(c, "1A" | "2A" | "3A" | "1B" | "2B" | "3B"))
    {
        return None;
    }
    let (size, tpi) = size_and_tpi(head)?;
    let size = unified::Size::parse(size)?;
    let tpi = tpi_hundredths(&tpi)?;
    let listed = unified::find(size.inches(), f64::from(tpi) / 100.0)
        .ok()
        .map(FamilyThread::Unified);
    let (major, tpi) = (u64::from(size.ten_thousandths()), u64::from(tpi));
    Some(
        listed_or_special(listed, Item::Uns, major, tpi).map(|thread| Spelled {
            thread,
            starts: 1,
            class: class.map(str::to_string),
        }),
    )
}

/// The threads on ISO 2902's plan: trapezoidal `Tr<d>x<p>`, the multi-start `Tr<d>x<lead>(P<p>)` (ISO 2903) and
/// `Tr<d>` with the preferred pitch of the plan's line, and the metric buttress thread `S` alike; each number to six
/// decimals ([`Special`]), spaces anywhere, `x` or `×`, a decimal point or comma, any case.
fn plan_spelled(text: &str, item: Item) -> Option<Result<Spelled>> {
    let t: String = text.chars().filter(|c| !c.is_whitespace()).collect();
    let t = t.to_ascii_uppercase().replace('×', "X").replace(',', ".");
    let prefix = if item == Item::Trapezoidal { "TR" } else { "S" };
    let rest = t.strip_prefix(prefix)?;
    if !rest.starts_with(|c: char| c.is_ascii_digit()) {
        return None;
    }
    let family = |d: u64, p: u64| -> Option<FamilyThread> {
        let (d, p) = (nm_to_mm(d), nm_to_mm(p));
        if item == Item::Trapezoidal {
            trapezoidal::find(d, p).ok().map(FamilyThread::Trapezoidal)
        } else {
            buttress::find_metric(d, p).ok().map(FamilyThread::Buttress)
        }
    };
    let Some((d, pitch)) = rest.split_once('X') else {
        // `Tr40`: the preferred pitch of the plan's line (ISO 2902), for the buttress thread one of its series.
        let d = fixed(rest, MM_PLACES)?;
        let preferred = u16::try_from(d / NM_PER_MM)
            .ok()
            .filter(|_| d % NM_PER_MM == 0)
            .and_then(trapezoidal::plan_line)
            .map(|line| u64::from(line.preferred().um()) * NM_PER_UM);
        let listed = preferred.and_then(|p| family(d, p));
        return Some(
            listed
                .and_then(|f| Thread::try_from(f).ok())
                .map(|thread| Spelled {
                    thread,
                    starts: 1,
                    class: None,
                })
                .ok_or(ThreadError::NotFound {
                    what: Sought::StandardPitchOfDiameter,
                }),
        );
    };
    let d = fixed(d, MM_PLACES)?;
    let (pitch, starts) = match pitch.split_once("(P") {
        Some((lead, p)) => {
            let lead = fixed(lead, MM_PLACES)?;
            let p = fixed(p.strip_suffix(')')?, MM_PLACES)?;
            match starts_of(lead, p) {
                Some(n) => (p, n),
                None => return Some(Err(lead_refused())),
            }
        }
        None => (fixed(pitch, MM_PLACES)?, 1),
    };
    Some(
        listed_or_special(family(d, pitch), item, d, pitch).map(|thread| Spelled {
            thread,
            starts,
            class: None,
        }),
    )
}

/// Whether a class written after an Acme designation is one: a grade and `G` or `C` (`2G`, `5C`).
fn acme_class(c: &str) -> bool {
    matches!(c.as_bytes(), [g, b'G' | b'C'] if g.is_ascii_digit())
}

/// Acme and Stub Acme: `<size>-<tpi> ACME` or `STUB ACME` with any size and threads per inch, in any case, with a
/// class after it or before the word (`1/2-10 ACME-2G`, `1/2-10-2G ACME`).
fn acme_spelled(text: &str) -> Option<Result<Spelled>> {
    let upper = text
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
        .to_ascii_uppercase();
    let (body, after) = upper
        .rsplit_once('-')
        .filter(|(_, c)| acme_class(c))
        .map_or((upper.as_str(), None), |(b, c)| (b.trim_end(), Some(c)));
    let (head, item) = match body.strip_suffix("STUB ACME") {
        Some(h) => (h, Item::StubAcme),
        None => (body.strip_suffix("ACME")?, Item::Acme),
    };
    let head = head.trim().trim_end_matches('-').trim();
    let (head, before) = head
        .rsplit_once('-')
        .filter(|(_, c)| acme_class(c.trim()))
        .map_or((head, None), |(h, c)| (h.trim(), Some(c.trim())));
    let (size, tpi) = size_and_tpi(head)?;
    let size = unified::Size::parse(size)?;
    let tpi = tpi_hundredths(&tpi)?;
    let series = if item == Item::StubAcme {
        acme::Series::Stub
    } else {
        acme::Series::GeneralPurpose
    };
    let listed = acme::find_in(series, size.inches(), f64::from(tpi) / 100.0)
        .ok()
        .map(FamilyThread::Acme);
    let (major, tpi) = (u64::from(size.ten_thousandths()), u64::from(tpi));
    Some(
        listed_or_special(listed, item, major, tpi).map(|thread| Spelled {
            thread,
            starts: 1,
            class: after.or(before).map(str::to_string),
        }),
    )
}

/// The class number of a class written after an inch buttress designation: a grade and the side's letter (`2A`,
/// `3B`), which the handbook's classes name by their grade.
fn buttress_class(c: &str) -> Option<&str> {
    match c.as_bytes() {
        [g, b'A' | b'B'] if g.is_ascii_digit() => c.get(..1),
        _ => None,
    }
}

/// The inch buttress thread: `<size>-<tpi> BUTT`, `N BUTT`, `PUSH-BUTT` or `PULL-BUTT` with any size and threads
/// per inch, in any case, with a class after it or before the word (`2.5-8 BUTT-2A`). The family's reader takes
/// any diameter from 1/2 to 24 in with a preferred pitch, the series' or not; another pitch is a size the
/// handbook's basic form gives, without its tolerances. Either way a size whose basic dimensions the rule refuses
/// (`1/2-1 BUTT`, a pitch too coarse for the diameter) is refused here, where it is read.
fn buttress_spelled(text: &str) -> Option<Result<Spelled>> {
    let upper = text
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
        .to_ascii_uppercase();
    let (body, after) = upper
        .rsplit_once('-')
        .and_then(|(b, c)| Some((b.trim_end(), buttress_class(c)?)))
        .map_or((upper.as_str(), None), |(b, c)| (b, Some(c)));
    let head = ["PUSH-BUTT", "PULL-BUTT", "N BUTT", "BUTT"]
        .into_iter()
        .find_map(|s| body.strip_suffix(s))?;
    let head = head.trim().trim_end_matches('-').trim();
    let (head, before) = head
        .rsplit_once('-')
        .and_then(|(h, c)| Some((h.trim(), buttress_class(c.trim())?)))
        .map_or((head, None), |(h, c)| (h, Some(c)));
    let class = after.or(before).map(str::to_string);
    let family = buttress::Thread::from_designation(&format!("{head} BUTT"))
        .ok()
        .filter(|t| t.series() == buttress::Series::Inch);
    if let Some(t) = family {
        // As `Special::thread` below: a size whose basic dimensions the family's rule refuses names no thread
        // (`1/2-1 BUTT`: the pitch is too coarse for the diameter).
        let thread = Thread {
            family: FamilyThread::Buttress(t),
            item: Item::ButtressInch,
        };
        return Some(thread.dimensions().map(|_| Spelled {
            thread,
            starts: 1,
            class,
        }));
    }
    let (size, tpi) = size_and_tpi(head)?;
    let size = unified::Size::parse(size)?;
    let tpi = tpi_hundredths(&tpi)?;
    let (major, tpi) = (u64::from(size.ten_thousandths()), u64::from(tpi));
    Some(
        Special::thread(Item::ButtressInch, major, tpi).map(|thread| Spelled {
            thread,
            starts: 1,
            class,
        }),
    )
}

/// A custom thread in millimetres, `Custom <d>x<P>x<angle>` for a V and `Custom <symbol><d>x<P>` for another
/// profile (`Custom 10x1.5x60`, `custom tr 20 x 2.5`): a text that starts with the word `Custom` is the custom
/// family's to read ([`custom::Thread::from_designation`]), which gives its thread, of [`Item::Custom`], or the
/// refusal that says why it names none. Its starts and hand are the thread feature's, and it has no class.
fn custom_spelled(text: &str) -> Option<Result<Spelled>> {
    if !custom::is_custom(text) {
        return None;
    }
    Some(custom::Thread::from_designation(text).map(|t| Spelled {
        thread: Thread::from(t),
        starts: 1,
        class: None,
    }))
}
