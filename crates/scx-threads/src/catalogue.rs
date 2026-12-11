// Written for solidcorex. Apache-2.0.
//! The catalogue: one door to every thread of the crate, without knowing which family module it lives in.
//!
//! The database's `catalogue/threads.csv` lists 2,176 threads in 4 [`Group`]s and 29 [`Item`]s. This module gives
//! the same view through the families' public APIs: list the items, list the threads of one ([`Item::threads`]),
//! find a thread by its designation ([`find`]) or by its numbers ([`Item::find`]), and for a [`Thread`] get its
//! dimensions, its form, its tolerance classes with their limits, its tap drills and how well founded it is, the
//! same way for every family.
//!
//! After the database's items come two of the library's own: [`Item::CameraFilter`], the 28 photographic filter
//! threads of ISO 1948 and JIS B 7111 ([`crate::camera_filter`]), in the speciality group, and [`Item::Custom`],
//! alone in the last group [`Group::Custom`]: a thread off the standards' lists, a standard's profile at the diameter and pitch its
//! designation gives (`Custom 10x1.5x60`, `Custom Tr20x2.5`; [`crate::custom`]). It lists no threads; [`read`]
//! reads them, and they have the same view as any other thread (no classes, one tap drill:
//! [`Standing::UserDefined`]).
//!
//! # What the catalogue holds
//!
//! Exactly the threads of `catalogue/threads.csv`, in its order: item by item in the order of [`Item::ALL`], each
//! item's threads by major diameter and then from the coarsest pitch. A family may know more threads than the
//! catalogue lists: the dairy sanitary Acme threads, the NH hose threads, the pipe threads Rc, Rp, NPSC, NPSF and
//! NPSI, the buttress threads off the preferred series, and two knuckle sizes the database rejected for a
//! misprinted chart. [`all`] and [`Item::threads`] do not list them and `Thread::try_from` refuses them; [`read`]
//! reads those that stand in a catalogue item, and the family's own API has the others.
//!
//! # Units and numbers
//!
//! A thread's dimensions are in the unit of its standard, typed: [`Measured`] is [`Dimensions`] of [`Inches`] or
//! of [`Length`] (millimetres). [`Thread::dimensions_mm`] gives the same numbers in millimetres, an inch standard's
//! times 25.4 unrounded. The catalogue's columns are the database's own arithmetic: each diameter rounded to four
//! places and, for many rows, computed from a pitch the collection stored to four, five or six places. So the two
//! agree to the rounding, not to the last bit; the catalogue test pins the largest difference of every column.
//!
//! # Limits
//!
//! [`Thread::classes`] gives the classes the library has limits for, each with its side; [`Thread::limits`] gives
//! them as the shared [`Limits`], in the unit of the standard and in millimetres as the limits files write them,
//! with the [`Provenance`] where the family gives one. A custom thread has no class. The taper pipe threads R, NPT
//! and NPTF have no limits of size: their classes are listed, [`Thread::limits`] refuses them, and
//! [`Thread::taper`] gives the family's [`pipe::Taper`] instead.

use core::fmt;

use scx_num::units::Length;

use crate::error::{Broken, Quantity, Result, Sought, ThreadError};
use crate::types::{Diameter, Inches, Limits, Provenance, Side, checked_in_range};
use crate::{
    acme, buttress, camera_filter, custom, hose, knuckle, metric, pg, pipe, square, sti,
    tap_drills, trapezoidal, unified, unj, whitworth,
};

mod groove;
#[cfg(test)]
pub(crate) mod oracle;
mod read;

pub use groove::Groove;
#[cfg(test)]
pub(crate) use read::readings;
pub use read::{
    MAX_DESIGNATION_BYTES, Misread, Reading, Special, all, find, read, read_as_written,
};

/// Millimetres in an inch.
pub(crate) const MM_PER_INCH: f64 = 25.4;

// ---------------------------------------------------------------------------------------------------------------
// The forms: flank angles and tapers
// ---------------------------------------------------------------------------------------------------------------

/// The included angle of the 60 degree threads, degrees: ISO metric, MJ, unified, UNJ, STI, the American pipe
/// threads and the hose coupling threads (ISO 68-1; ASME B1.1; ASME B1.20.1; handbook H28 (1957) part II sections
/// VII and VIII).
pub const SIXTY_DEGREE_INCLUDED_ANGLE: f64 = 60.0;

/// The included angle of the Whitworth form, degrees: BSW, BSF and the pipe threads G and R.
pub const WHITWORTH_INCLUDED_ANGLE: f64 = 55.0;

/// The included angle of the British Association thread BA, degrees.
pub const BA_INCLUDED_ANGLE: f64 = 47.5;

/// The radius at crest and root of the BA thread, as a fraction of the pitch: 2/11. (numerator, denominator)
pub const BA_RADIUS: (u8, u8) = (2, 11);

/// The included angle of the Acme and Stub Acme threads, degrees (ASME B1.5).
pub const ACME_INCLUDED_ANGLE: f64 = acme::INCLUDED_ANGLE_DEGREES;

/// The taper of the taper pipe threads on the diameter: 1 in 16. ISO 7-1 (R): `pipe::iso::TAPER_DENOMINATOR`; NPT
/// and NPTF: 3/4 in per foot, which is 1/16 on the diameter.
#[must_use]
pub fn pipe_taper() -> f64 {
    1.0 / pipe::iso::TAPER_DENOMINATOR as f64
}

/// The kind of profile a thread has, for drawing it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Profile {
    /// A symmetric V with flat (truncated) crests and roots: ISO metric, unified, STI, the American pipe and hose
    /// threads; MJ and UNJ with the rounded root [`Dimensions::root_radius`] gives.
    V,
    /// A symmetric V rounded at crest and root: Whitworth BSW and BSF, the pipe threads G and R, BA and Pg.
    RoundedV,
    /// A trapezoid, flat at crest and root: Acme, Stub Acme and the metric trapezoidal thread Tr.
    Trapezoidal,
    /// Two unequal flanks: the inch and the metric buttress threads.
    Buttress,
    /// Arcs at crest and root joined by short flanks: the knuckle thread Rd.
    Round,
    /// The square thread.
    Square,
}

impl Profile {
    /// `V`, `rounded V`, `trapezoidal`, `buttress`, `round`, `square`.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Profile::V => "V",
            Profile::RoundedV => "rounded V",
            Profile::Trapezoidal => "trapezoidal",
            Profile::Buttress => "buttress",
            Profile::Round => "round",
            Profile::Square => "square",
        }
    }
}

impl fmt::Display for Profile {
    /// The name ([`Profile::name`]).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// What a CAD program needs to draw a thread's profile: its kind, its flank angles and, for a taper thread, its
/// taper. The dimensions are in [`Thread::dimensions`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Form {
    /// The kind of profile.
    pub profile: Profile,
    /// The angles of the two flanks, degrees, each from the normal to the axis: for a buttress thread the pressure
    /// flank first, for a symmetric thread half the included angle each. `None` where neither the thread module
    /// nor the database states an angle (the square thread).
    pub flanks: Option<(f64, f64)>,
    /// The taper on the diameter (1/16 for R, NPT and NPTF), `None` for a parallel thread.
    pub taper: Option<f64>,
}

impl Form {
    /// The included angle between the flanks, degrees: the sum of the two flank angles.
    #[must_use]
    pub fn included_angle(&self) -> Option<f64> {
        self.flanks.map(|(a, b)| a + b)
    }

    const fn symmetric(profile: Profile, included: f64) -> Form {
        Form {
            profile,
            flanks: Some((included / 2.0, included / 2.0)),
            taper: None,
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Groups, items and families
// ---------------------------------------------------------------------------------------------------------------

/// The catalogue's four groups, and the library's own fifth, of the custom threads.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Group {
    /// `1. Metric and unified fastener threads`.
    Fastener,
    /// `2. Pipe and sealing threads`.
    Pipe,
    /// `3. Power transmission and motion threads`.
    Power,
    /// `4. Speciality and legacy threads`.
    Speciality,
    /// `5. Custom threads`: the library's own group, of [`Item::Custom`] alone (the database has none).
    Custom,
}

impl Group {
    /// Every group, in the catalogue's order, [`Group::Custom`] last.
    pub const ALL: [Group; 5] = [
        Group::Fastener,
        Group::Pipe,
        Group::Power,
        Group::Speciality,
        Group::Custom,
    ];

    /// The catalogue's text for the group.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Group::Fastener => "1. Metric and unified fastener threads",
            Group::Pipe => "2. Pipe and sealing threads",
            Group::Power => "3. Power transmission and motion threads",
            Group::Speciality => "4. Speciality and legacy threads",
            Group::Custom => "5. Custom threads",
        }
    }

    /// The group of a name, as [`Group::name`] writes it (case and surrounding spaces are ignored).
    #[must_use]
    pub fn from_name(name: &str) -> Option<Group> {
        Group::ALL
            .into_iter()
            .find(|g| g.name().eq_ignore_ascii_case(name.trim()))
    }

    /// The group's items, in the catalogue's order.
    #[must_use]
    pub fn items(self) -> Vec<Item> {
        Item::ALL
            .into_iter()
            .filter(|i| i.group() == self)
            .collect()
    }
}

impl fmt::Display for Group {
    /// The name ([`Group::name`]).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// The catalogue's 31 items, in its order: the database's 29, then [`Item::CameraFilter`], and the library's own
/// last, [`Item::Custom`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Item {
    /// `ISO metric coarse (M)`.
    IsoMetricCoarse,
    /// `ISO metric fine (M)`.
    IsoMetricFine,
    /// `MJ`.
    Mj,
    /// `UNC`.
    Unc,
    /// `UNF`.
    Unf,
    /// `UNEF`.
    Unef,
    /// `UN constant pitch`.
    UnConstantPitch,
    /// `UNS special sizes`.
    Uns,
    /// `UNJ`.
    Unj,
    /// `NPT`.
    Npt,
    /// `NPTF`.
    Nptf,
    /// `NPSM`.
    Npsm,
    /// `NPSL`.
    Npsl,
    /// `NPSH`.
    Npsh,
    /// `BSPP (G)`.
    BsppG,
    /// `BSPT (R, Rp, Rc)`: the catalogue lists the R thread of each size.
    BsptR,
    /// `Pg`.
    Pg,
    /// `Acme`.
    Acme,
    /// `Stub Acme`.
    StubAcme,
    /// `Trapezoidal (Tr)`.
    Trapezoidal,
    /// `Square`.
    Square,
    /// `Buttress, metric (DIN 513)`.
    ButtressMetric,
    /// `Buttress, inch (ANSI B1.9)`.
    ButtressInch,
    /// `Whitworth BSW`.
    WhitworthBsw,
    /// `Whitworth BSF`.
    WhitworthBsf,
    /// `BA`.
    Ba,
    /// `Knuckle (Rd, DIN 405)`.
    Knuckle,
    /// `STI, inch`.
    StiInch,
    /// `STI, metric`.
    StiMetric,
    /// `Camera filter (ISO 1948)`: screw-in photographic lens filter threads (ISO 1948 / JIS B 7111).
    CameraFilter,
    /// `Custom`: the library's own item, in its own group [`Group::Custom`]. It lists no threads
    /// ([`Item::threads`] is empty); [`read`] gives them.
    Custom,
}

impl Item {
    /// Every item, in the catalogue's order, [`Item::Custom`] last.
    pub const ALL: [Item; 31] = [
        Item::IsoMetricCoarse,
        Item::IsoMetricFine,
        Item::Mj,
        Item::Unc,
        Item::Unf,
        Item::Unef,
        Item::UnConstantPitch,
        Item::Uns,
        Item::Unj,
        Item::Npt,
        Item::Nptf,
        Item::Npsm,
        Item::Npsl,
        Item::Npsh,
        Item::BsppG,
        Item::BsptR,
        Item::Pg,
        Item::Acme,
        Item::StubAcme,
        Item::Trapezoidal,
        Item::Square,
        Item::ButtressMetric,
        Item::ButtressInch,
        Item::WhitworthBsw,
        Item::WhitworthBsf,
        Item::Ba,
        Item::Knuckle,
        Item::StiInch,
        Item::StiMetric,
        Item::CameraFilter,
        Item::Custom,
    ];

    /// The catalogue's text for the item (the column `item`), and `Custom` for the custom threads.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Item::IsoMetricCoarse => "ISO metric coarse (M)",
            Item::IsoMetricFine => "ISO metric fine (M)",
            Item::Mj => "MJ",
            Item::Unc => "UNC",
            Item::Unf => "UNF",
            Item::Unef => "UNEF",
            Item::UnConstantPitch => "UN constant pitch",
            Item::Uns => "UNS special sizes",
            Item::Unj => "UNJ",
            Item::Npt => "NPT",
            Item::Nptf => "NPTF",
            Item::Npsm => "NPSM",
            Item::Npsl => "NPSL",
            Item::Npsh => "NPSH",
            Item::BsppG => "BSPP (G)",
            Item::BsptR => "BSPT (R, Rp, Rc)",
            Item::Pg => "Pg",
            Item::Acme => "Acme",
            Item::StubAcme => "Stub Acme",
            Item::Trapezoidal => "Trapezoidal (Tr)",
            Item::Square => "Square",
            Item::ButtressMetric => "Buttress, metric (DIN 513)",
            Item::ButtressInch => "Buttress, inch (ANSI B1.9)",
            Item::WhitworthBsw => "Whitworth BSW",
            Item::WhitworthBsf => "Whitworth BSF",
            Item::Ba => "BA",
            Item::Knuckle => "Knuckle (Rd, DIN 405)",
            Item::StiInch => "STI, inch",
            Item::StiMetric => "STI, metric",
            Item::CameraFilter => "Camera filter (ISO 1948)",
            Item::Custom => "Custom",
        }
    }

    /// The item of a name, as [`Item::name`] writes it (case and surrounding spaces are ignored).
    #[must_use]
    pub fn from_name(name: &str) -> Option<Item> {
        Item::ALL
            .into_iter()
            .find(|i| i.name().eq_ignore_ascii_case(name.trim()))
    }

    /// The group the item stands in.
    #[must_use]
    pub const fn group(self) -> Group {
        match self {
            Item::IsoMetricCoarse
            | Item::IsoMetricFine
            | Item::Mj
            | Item::Unc
            | Item::Unf
            | Item::Unef
            | Item::UnConstantPitch
            | Item::Uns
            | Item::Unj => Group::Fastener,
            Item::Npt
            | Item::Nptf
            | Item::Npsm
            | Item::Npsl
            | Item::Npsh
            | Item::BsppG
            | Item::BsptR
            | Item::Pg => Group::Pipe,
            Item::Acme
            | Item::StubAcme
            | Item::Trapezoidal
            | Item::Square
            | Item::ButtressMetric
            | Item::ButtressInch => Group::Power,
            Item::WhitworthBsw
            | Item::WhitworthBsf
            | Item::Ba
            | Item::Knuckle
            | Item::StiInch
            | Item::StiMetric
            | Item::CameraFilter => Group::Speciality,
            Item::Custom => Group::Custom,
        }
    }

    /// The family module whose threads the item holds.
    #[must_use]
    pub const fn family(self) -> Family {
        match self {
            Item::IsoMetricCoarse | Item::IsoMetricFine | Item::Mj => Family::Metric,
            Item::Unc | Item::Unf | Item::Unef | Item::UnConstantPitch | Item::Uns => {
                Family::Unified
            }
            Item::Unj => Family::Unj,
            Item::Npt | Item::Nptf | Item::Npsm | Item::Npsl | Item::BsppG | Item::BsptR => {
                Family::Pipe
            }
            Item::Npsh => Family::Hose,
            Item::Pg => Family::Pg,
            Item::Acme | Item::StubAcme => Family::Acme,
            Item::Trapezoidal => Family::Trapezoidal,
            Item::Square => Family::Square,
            Item::ButtressMetric | Item::ButtressInch => Family::Buttress,
            Item::WhitworthBsw | Item::WhitworthBsf | Item::Ba => Family::Whitworth,
            Item::Knuckle => Family::Knuckle,
            Item::StiInch | Item::StiMetric => Family::Sti,
            Item::CameraFilter => Family::CameraFilter,
            Item::Custom => Family::Custom,
        }
    }

    /// The form of the item's threads. A custom thread's form is its profile's ([`Thread::form`]);
    /// [`Item::Custom`]'s is a symmetric V of 60 degrees, that of a custom V written with the angle 60.
    #[must_use]
    pub fn form(self) -> Form {
        match self {
            Item::IsoMetricCoarse
            | Item::IsoMetricFine
            | Item::Mj
            | Item::Unc
            | Item::Unf
            | Item::Unef
            | Item::UnConstantPitch
            | Item::Uns
            | Item::Unj
            | Item::Npsm
            | Item::Npsl
            | Item::Npsh
            | Item::StiInch
            | Item::StiMetric
            | Item::CameraFilter
            | Item::Custom => Form::symmetric(Profile::V, SIXTY_DEGREE_INCLUDED_ANGLE),
            Item::Npt | Item::Nptf => Form {
                taper: Some(pipe_taper()),
                ..Form::symmetric(Profile::V, SIXTY_DEGREE_INCLUDED_ANGLE)
            },
            Item::BsppG | Item::WhitworthBsw | Item::WhitworthBsf => {
                Form::symmetric(Profile::RoundedV, WHITWORTH_INCLUDED_ANGLE)
            }
            Item::BsptR => Form {
                taper: Some(pipe_taper()),
                ..Form::symmetric(Profile::RoundedV, WHITWORTH_INCLUDED_ANGLE)
            },
            Item::Ba => Form::symmetric(Profile::RoundedV, BA_INCLUDED_ANGLE),
            Item::Pg => Form::symmetric(Profile::RoundedV, pg::INCLUDED_ANGLE_DEGREES),
            Item::Acme | Item::StubAcme => {
                Form::symmetric(Profile::Trapezoidal, ACME_INCLUDED_ANGLE)
            }
            Item::Trapezoidal => {
                Form::symmetric(Profile::Trapezoidal, trapezoidal::FLANK_ANGLE_DEGREES)
            }
            Item::Square => Form {
                profile: Profile::Square,
                flanks: None,
                taper: None,
            },
            Item::ButtressInch => Form {
                profile: Profile::Buttress,
                flanks: Some((
                    buttress::PRESSURE_FLANK_DEGREES,
                    buttress::CLEARANCE_FLANK_DEGREES,
                )),
                taper: None,
            },
            Item::ButtressMetric => Form {
                profile: Profile::Buttress,
                flanks: Some(buttress::METRIC_FLANK_DEGREES),
                taper: None,
            },
            Item::Knuckle => Form::symmetric(Profile::Round, knuckle::INCLUDED_ANGLE_DEGREES),
        }
    }

    /// The item's threads as their families hold them, in the families' order (not yet the catalogue's).
    fn family_threads(self) -> Vec<FamilyThread> {
        fn of<T: Copy>(threads: Vec<T>, f: fn(T) -> FamilyThread) -> Vec<FamilyThread> {
            threads.into_iter().map(f).collect()
        }
        let unified = |series: &[unified::Series]| -> Vec<FamilyThread> {
            series
                .iter()
                .flat_map(|s| s.threads())
                .map(FamilyThread::Unified)
                .collect()
        };
        match self {
            Item::IsoMetricCoarse => of(metric::Series::Coarse.threads(), FamilyThread::Metric),
            Item::IsoMetricFine => of(metric::Series::Fine.threads(), FamilyThread::Metric),
            Item::Mj => [metric::Series::MjFastener, metric::Series::MjScrew]
                .into_iter()
                .flat_map(metric::Series::threads)
                .map(FamilyThread::Metric)
                .collect(),
            Item::Unc => unified(&[unified::Series::Unc]),
            Item::Unf => unified(&[unified::Series::Unf]),
            Item::Unef => unified(&[unified::Series::Unef]),
            Item::UnConstantPitch => unified(&[
                unified::Series::Un4,
                unified::Series::Un6,
                unified::Series::Un8,
                unified::Series::Un12,
                unified::Series::Un16,
                unified::Series::Un20,
                unified::Series::Un28,
                unified::Series::Un32,
            ]),
            Item::Uns => unified(&[unified::Series::Uns]),
            Item::Unj => unj::all_threads()
                .into_iter()
                .map(FamilyThread::Unj)
                .collect(),
            Item::Npt => of(pipe::Series::Npt.threads(), FamilyThread::Pipe),
            Item::Nptf => of(pipe::Series::Nptf.threads(), FamilyThread::Pipe),
            Item::Npsm => of(pipe::Series::Npsm.threads(), FamilyThread::Pipe),
            Item::Npsl => of(pipe::Series::Npsl.threads(), FamilyThread::Pipe),
            Item::Npsh => of(hose::Series::Npsh.threads(), FamilyThread::Hose),
            Item::BsppG => of(pipe::Series::G.threads(), FamilyThread::Pipe),
            Item::BsptR => of(pipe::Series::R.threads(), FamilyThread::Pipe),
            Item::Pg => of(pg::Series::Pg.threads(), FamilyThread::Pg),
            Item::Acme => of(acme::Series::GeneralPurpose.threads(), FamilyThread::Acme),
            Item::StubAcme => of(acme::Series::Stub.threads(), FamilyThread::Acme),
            Item::Trapezoidal => of(trapezoidal::Series::Tr.threads(), FamilyThread::Trapezoidal),
            Item::Square => of(square::Series::Square.threads(), FamilyThread::Square),
            Item::ButtressMetric => of(buttress::Series::Metric.threads(), FamilyThread::Buttress),
            Item::ButtressInch => of(buttress::Series::Inch.threads(), FamilyThread::Buttress),
            Item::WhitworthBsw => of(whitworth::Series::Bsw.threads(), FamilyThread::Whitworth),
            Item::WhitworthBsf => of(whitworth::Series::Bsf.threads(), FamilyThread::Whitworth),
            Item::Ba => of(whitworth::Series::Ba.threads(), FamilyThread::Whitworth),
            // The two sizes the database rejected (grade X, `catalogue/rejected.csv`) are not in its catalogue.
            Item::Knuckle => knuckle::all_threads()
                .into_iter()
                .filter(|&t| knuckle::in_catalogue(t))
                .map(FamilyThread::Knuckle)
                .collect(),
            Item::StiInch => [
                sti::Series::InchCoarse,
                sti::Series::InchFine,
                sti::Series::InchOther,
            ]
            .into_iter()
            .flat_map(sti::Series::threads)
            .map(FamilyThread::Sti)
            .collect(),
            Item::StiMetric => [sti::Series::MetricCoarse, sti::Series::MetricFine]
                .into_iter()
                .flat_map(sti::Series::threads)
                .map(FamilyThread::Sti)
                .collect(),
            Item::CameraFilter => of(camera_filter::all_threads(), FamilyThread::CameraFilter),
            // A custom thread is any size its designation gives: the item lists none.
            Item::Custom => Vec::new(),
        }
    }

    /// The item's threads in the catalogue's order: by major diameter and then from the coarsest pitch, both in
    /// millimetres ([`Thread::dimensions_mm`]).
    #[must_use]
    pub fn threads(self) -> Vec<Thread> {
        let mut out: Vec<(Thread, (f64, f64))> = self
            .family_threads()
            .into_iter()
            .map(|family| {
                let t = Thread { family, item: self };
                let key = t
                    .dimensions_mm()
                    .map_or((f64::INFINITY, 0.0), |d| (d.major.mm(), d.pitch.mm()));
                (t, key)
            })
            .collect();
        out.sort_by(|a, b| a.1.0.total_cmp(&b.1.0).then(b.1.1.total_cmp(&a.1.1)));
        out.into_iter().map(|(t, _)| t).collect()
    }

    /// Whether the item's standard counts threads per inch (then [`Item::find`] takes [`Pitch::Tpi`]).
    #[must_use]
    pub fn counts_tpi(self) -> bool {
        self.family_threads()
            .first()
            .is_some_and(|&family| Thread { family, item: self }.tpi().is_some())
    }

    /// The thread of the item with this basic major diameter and pitch: the major diameter and the pitch (or the
    /// threads per inch) must each agree within [`FIND_TOLERANCE`] in the unit of the item's standard
    /// ([`Thread::unit`]); a [`Distance`] in the other unit is converted. For a pipe thread the major diameter is
    /// the pipe's (NPT, NPTF) or the thread's (G, R) as [`Dimensions::major`] says.
    ///
    /// # Errors
    ///
    /// `NotFinite`, `OutOfRange` (beyond 0 to 100 000 for either number) or `NotFound` otherwise.
    pub fn find(self, major: Distance, pitch: Pitch) -> Result<Thread> {
        let unit = self.unit();
        let d = checked_in_range(Quantity::MajorDiameter, major.in_unit(unit), 0.0, 100_000.0)?;
        let (value, by_tpi) = match pitch {
            Pitch::Length(p) => (
                checked_in_range(Quantity::Pitch, p.in_unit(unit), 0.0, 100_000.0)?,
                false,
            ),
            Pitch::Tpi(n) => (
                checked_in_range(Quantity::ThreadsPerInch, n, 0.0, 100_000.0)?,
                true,
            ),
        };
        let near = |a: f64, b: f64| (a - b).abs() <= FIND_TOLERANCE;
        for t in self.threads() {
            let Ok(dims) = t.dimensions() else { continue };
            let step = if by_tpi {
                dims.tpi()
            } else {
                Some(dims.pitch_value())
            };
            if near(dims.major_value(), d) && step.is_some_and(|s| near(s, value)) {
                return Ok(t);
            }
        }
        Err(ThreadError::NotFound {
            what: Sought::CatalogueThreadByNumbers,
        })
    }
}

impl fmt::Display for Item {
    /// The name ([`Item::name`]).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// How close [`Item::find`] needs the numbers to agree, in the unit of the item's standard.
pub const FIND_TOLERANCE: f64 = 1e-6;

/// A length in its unit, typed: what a caller gives where the unit of a number is not fixed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Distance {
    /// A length in inches.
    Inch(Inches),
    /// A length in millimetres.
    Millimetre(Length),
}

impl Distance {
    /// The length's number in a unit: an inch length in millimetres is times 25.4, and the other way divided.
    #[must_use]
    pub fn in_unit(self, unit: Unit) -> f64 {
        match (self, unit) {
            (Distance::Inch(x), Unit::Inch) => x.inches(),
            (Distance::Inch(x), Unit::Millimetre) => x.inches() * MM_PER_INCH,
            (Distance::Millimetre(x), Unit::Millimetre) => x.mm(),
            (Distance::Millimetre(x), Unit::Inch) => x.mm() / MM_PER_INCH,
        }
    }
}

/// How [`Item::find`] is given the pitch: its length or the threads per inch.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Pitch {
    /// The pitch as a length.
    Length(Distance),
    /// The threads per inch.
    Tpi(f64),
}

// ---------------------------------------------------------------------------------------------------------------
// A series' facts, its sizes and the size a face takes
// ---------------------------------------------------------------------------------------------------------------

/// Two sizes are the same size when their millimetre numbers differ by less than this.
pub const SAME_SIZE_MM: f64 = 1e-9;

/// A thread is the one drawn at a diameter when its major diameter is within this of it, millimetres.
pub const DRAWN_AT_MM: f64 = 1e-6;

/// A family of series: a thread of one series of a family takes a size of another.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SeriesFamily {
    /// ISO metric coarse and fine.
    IsoMetric,
    /// The unified series UNC, UNF, UNEF, the constant pitch series and UNS.
    Unified,
}

impl SeriesFamily {
    /// The items of the family.
    #[must_use]
    pub fn items(self) -> Vec<Item> {
        Item::ALL
            .into_iter()
            .filter(|i| i.series_family() == Some(self))
            .collect()
    }

    /// The coarsest thread of each major diameter of the family beyond `largest_mm`, that a side takes.
    fn coarsest_beyond(self, largest_mm: f64, side: Side) -> Vec<Thread> {
        let mut found: Vec<(f64, f64, Thread)> = self
            .items()
            .into_iter()
            .filter(|&item| item != Item::CameraFilter)
            .flat_map(Item::threads)
            .filter_map(|t| {
                let d = t.dimensions_mm().ok()?;
                (d.major.mm() > largest_mm).then_some((d.major.mm(), d.pitch.mm(), t))
            })
            .collect();
        // By major diameter and then from the coarsest pitch; the sort keeps the catalogue's order on a tie.
        found.sort_by(|a, b| a.0.total_cmp(&b.0).then(b.1.total_cmp(&a.1)));
        let mut out: Vec<Thread> = Vec::new();
        let mut last: Option<f64> = None;
        for (major, _, t) in found {
            if last.is_some_and(|m| (major - m).abs() < SAME_SIZE_MM) {
                continue;
            }
            if let Some(made) = t.mates(side).into_iter().find(|m| m.takes_side(side)) {
                out.push(made);
                last = Some(major);
            }
        }
        out
    }
}

/// The sides on which an item makes threads.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Sides {
    /// It makes external threads (a shaft).
    pub external: bool,
    /// It makes internal threads (a hole).
    pub internal: bool,
}

/// The standard that gives an item's chamfered tip.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Tip {
    /// ISO 4753.
    Iso4753,
}

/// How [`Item::fit`] picks the thread of an internal face.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FitRule {
    /// The thread whose nominal size is drawn, else the one whose tap drill is nearest.
    Nominal,
    /// The thread whose tap drill is nearest, whatever the nominal size.
    DrillOnly,
}

impl Item {
    /// The family of series the item stands in, if it stands in one.
    #[must_use]
    pub const fn series_family(self) -> Option<SeriesFamily> {
        match self {
            Item::IsoMetricCoarse | Item::IsoMetricFine | Item::CameraFilter => {
                Some(SeriesFamily::IsoMetric)
            }
            Item::Unc | Item::Unf | Item::Unef | Item::UnConstantPitch | Item::Uns => {
                Some(SeriesFamily::Unified)
            }
            _ => None,
        }
    }

    /// The unit of the item's standard.
    #[must_use]
    pub const fn unit(self) -> Unit {
        match self {
            Item::Unc
            | Item::Unf
            | Item::Unef
            | Item::UnConstantPitch
            | Item::Uns
            | Item::Unj
            | Item::Npt
            | Item::Nptf
            | Item::Npsm
            | Item::Npsl
            | Item::Npsh
            | Item::Acme
            | Item::StubAcme
            | Item::ButtressInch
            | Item::WhitworthBsw
            | Item::WhitworthBsf
            | Item::StiInch => Unit::Inch,
            Item::IsoMetricCoarse
            | Item::IsoMetricFine
            | Item::Mj
            | Item::BsppG
            | Item::BsptR
            | Item::Pg
            | Item::Trapezoidal
            | Item::Square
            | Item::ButtressMetric
            | Item::Ba
            | Item::Knuckle
            | Item::StiMetric
            | Item::CameraFilter
            | Item::Custom => Unit::Millimetre,
        }
    }

    /// The sides on which the item makes threads.
    #[must_use]
    pub fn sides(self) -> Sides {
        if self == Item::Custom {
            return Sides {
                external: true,
                internal: true,
            };
        }
        let mut sides = Sides {
            external: false,
            internal: false,
        };
        for family in self.family_threads() {
            let t = Thread { family, item: self };
            let made = |side: Side| t.mates(side).into_iter().any(|m| m.takes_side(side));
            sides.external = sides.external || made(Side::External);
            sides.internal = sides.internal || made(Side::Internal);
            if sides.external && sides.internal {
                break;
            }
        }
        sides
    }

    /// Whether [`read`] reads sizes of the item off its lists.
    #[must_use]
    pub const fn off_list_sizes(self) -> bool {
        matches!(
            self,
            Item::IsoMetricCoarse
                | Item::IsoMetricFine
                | Item::Mj
                | Item::Uns
                | Item::Trapezoidal
                | Item::ButtressMetric
                | Item::ButtressInch
                | Item::Acme
                | Item::StubAcme
        )
    }

    /// The standard that gives the item's chamfered tip, if one does.
    #[must_use]
    pub const fn tip(self) -> Option<Tip> {
        match self {
            Item::IsoMetricCoarse | Item::IsoMetricFine | Item::CameraFilter => Some(Tip::Iso4753),
            _ => None,
        }
    }

    /// The item's threads as a side takes them: ISO 7-1's R on a shaft, Rc and Rp in a hole.
    #[must_use]
    pub fn threads_on(self, side: Side) -> Vec<Thread> {
        self.threads()
            .into_iter()
            .flat_map(|t| t.mates(side))
            .filter(|t| t.takes_side(side))
            .collect()
    }

    /// The designations of [`Item::threads_on`].
    #[must_use]
    pub fn designations_on(self, side: Side) -> Vec<String> {
        self.threads_on(side)
            .into_iter()
            .map(Thread::designation)
            .collect()
    }

    /// The thread of the item with these major diameter and pitch, millimetres (the same to
    /// [`SAME_SIZE_MM`]), if the item lists one.
    #[must_use]
    pub fn size_of(self, major: Length, pitch: Length) -> Option<Thread> {
        let same = |a: f64, b: f64| (a - b).abs() < SAME_SIZE_MM;
        self.threads().into_iter().find(|t| {
            t.dimensions_mm()
                .is_ok_and(|d| same(d.major.mm(), major.mm()) && same(d.pitch.mm(), pitch.mm()))
        })
    }

    /// The threads of the item of this major diameter, millimetres, in the catalogue's order.
    #[must_use]
    pub fn sizes_at(self, major: Length) -> Vec<Thread> {
        self.threads()
            .into_iter()
            .filter(|t| {
                t.dimensions_mm()
                    .is_ok_and(|d| (d.major.mm() - major.mm()).abs() < SAME_SIZE_MM)
            })
            .collect()
    }

    /// The largest major diameter the item lists, if it lists a thread.
    #[must_use]
    pub fn largest_major(self) -> Option<Length> {
        self.threads()
            .into_iter()
            .filter_map(|t| t.dimensions_mm().ok())
            .map(|d| d.major)
            .reduce(Length::max)
    }

    /// The designation of the size with this major diameter and pitch, millimetres: the listed thread's, or for
    /// an item whose sizes [`read`] reads off its lists, the designation the family's rule gives.
    ///
    /// # Errors
    ///
    /// `NotFound` for an item that has its listed sizes alone, or for numbers that are not a size to six decimals
    /// (whole nanometres) or, for an inch item, to four decimals of an inch and hundredths of a thread per inch;
    /// the family's refusal where its rule does not reach the size.
    pub fn write_size(self, major: Length, pitch: Length) -> Result<String> {
        if let Some(t) = self.size_of(major, pitch) {
            return Ok(t.designation());
        }
        if !self.off_list_sizes() {
            return Err(ThreadError::NotFound {
                what: Sought::SizeByThoseNumbers,
            });
        }
        let d = checked_in_range(
            Quantity::MajorDiameter,
            major.mm(),
            0.0,
            metric::MAX_DIAMETER,
        )?;
        let p = checked_in_range(Quantity::Pitch, pitch.mm(), 0.0, d)?;
        let item = match self {
            // ISO 261's rule is one for both its series: `read` reads a size off them as the fine series' (`M8.5x1`).
            Item::IsoMetricCoarse | Item::IsoMetricFine => Item::IsoMetricFine,
            Item::Mj | Item::Trapezoidal | Item::ButtressMetric => self,
            // The inch items: UNS, Acme, Stub Acme and the inch buttress thread.
            _ => return self.inch_size(d, p),
        };
        let (Some(major), Some(pitch)) = (
            read::whole_nanometres(Length::from_mm(d)),
            read::whole_nanometres(Length::from_mm(p)),
        ) else {
            return Err(ThreadError::NotFound {
                what: Sought::SizeToSixDecimals,
            });
        };
        // The thread `read` reads the designation as: the family's rule makes it, or refuses the numbers as it would.
        let thread = Special::thread(item, major, pitch)?;
        Ok(thread.designation())
    }

    fn inch_size(self, major_mm: f64, pitch_mm: f64) -> Result<String> {
        let held = |x: f64, per: f64| {
            let n = (x * per).round();
            let whole =
                (x - n / per).abs() <= FIND_TOLERANCE && (1.0..=f64::from(u32::MAX)).contains(&n);
            whole.then_some(n as u32)
        };
        let major = held(major_mm / MM_PER_INCH, 10_000.0);
        let tpi = held(MM_PER_INCH / pitch_mm, 100.0);
        match (major, tpi) {
            (Some(major), Some(pitch)) => {
                let thread = Special::thread(self, u64::from(major), u64::from(pitch))?;
                Ok(thread.designation())
            }
            _ => Err(ThreadError::NotFound {
                what: Sought::InchSizeAndTpi,
            }),
        }
    }

    /// The thread of the item a cylinder of this diameter takes on a side, `None` where the item has none.
    #[must_use]
    pub fn fit(self, diameter: Length, side: Side, rule: FitRule) -> Option<Thread> {
        self.fit_among(diameter, side, rule, None)
    }

    fn fit_among(
        self,
        diameter: Length,
        side: Side,
        rule: FitRule,
        also: Option<Thread>,
    ) -> Option<Thread> {
        let d = diameter.mm();
        if !(d.is_finite() && d > 0.0) {
            return None;
        }
        let mut candidates: Vec<Thread> = self
            .threads()
            .into_iter()
            .filter_map(|t| t.mates(side).into_iter().find(|m| m.takes_side(side)))
            .collect();
        let beyond = self
            .series_family()
            .filter(|_| self != Item::CameraFilter)
            .zip(self.largest_major())
            .filter(|&(_, largest)| d > largest.mm());
        if let Some((family, largest)) = beyond {
            candidates.extend(family.coarsest_beyond(largest.mm(), side));
        }
        if let Some(t) = also.filter(|t| !candidates.contains(t)) {
            candidates.push(t);
        }
        let (lowest, highest) = candidates.iter().filter_map(|t| t.span(side).ok()).fold(
            (f64::INFINITY, f64::NEG_INFINITY),
            |(lo, hi), (inner, outer)| (lo.min(2.0 * inner.mm()), hi.max(2.0 * outer.mm())),
        );
        if !(lowest..=highest).contains(&d) {
            return None;
        }
        let major = |t: Thread| t.dimensions_mm().ok().map(|x| x.major.mm());
        let drill = |t: Thread| t.default_tap_drill().ok().map(Length::mm);
        match (side, rule) {
            (Side::External, _) => nearest(&candidates, d, &major),
            (Side::Internal, FitRule::Nominal) => candidates
                .iter()
                .copied()
                .find(|&t| major(t).is_some_and(|m| (m - d).abs() <= DRAWN_AT_MM))
                .or_else(|| nearest(&candidates, d, &drill)),
            (Side::Internal, FitRule::DrillOnly) => nearest(&candidates, d, &drill),
        }
    }
}

fn nearest(candidates: &[Thread], d: f64, of: &dyn Fn(Thread) -> Option<f64>) -> Option<Thread> {
    candidates
        .iter()
        .filter_map(|&t| of(t).map(|x| (t, (x - d).abs())))
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(t, _)| t)
}

/// The designation's text before the last `cut`, without trailing spaces.
fn size_before(designation: &str, cut: char) -> String {
    designation
        .rsplit_once(cut)
        .map_or(designation, |(size, _)| size)
        .trim_end()
        .to_string()
}

/// The family modules, each of which holds one or more items.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Family {
    /// [`crate::acme`].
    Acme,
    /// [`crate::buttress`].
    Buttress,
    /// [`crate::camera_filter`].
    CameraFilter,
    /// [`crate::custom`].
    Custom,
    /// [`crate::hose`].
    Hose,
    /// [`crate::knuckle`].
    Knuckle,
    /// [`crate::metric`].
    Metric,
    /// [`crate::pg`].
    Pg,
    /// [`crate::pipe`].
    Pipe,
    /// [`crate::square`].
    Square,
    /// [`crate::sti`].
    Sti,
    /// [`crate::trapezoidal`].
    Trapezoidal,
    /// [`crate::unified`].
    Unified,
    /// [`crate::unj`].
    Unj,
    /// [`crate::whitworth`].
    Whitworth,
}

impl Family {
    /// Every family, sorted by name.
    pub const ALL: [Family; 15] = [
        Family::Acme,
        Family::Buttress,
        Family::CameraFilter,
        Family::Custom,
        Family::Hose,
        Family::Knuckle,
        Family::Metric,
        Family::Pg,
        Family::Pipe,
        Family::Square,
        Family::Sti,
        Family::Trapezoidal,
        Family::Unified,
        Family::Unj,
        Family::Whitworth,
    ];

    /// The module's name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Family::Acme => "acme",
            Family::Buttress => "buttress",
            Family::CameraFilter => "camera_filter",
            Family::Custom => "custom",
            Family::Hose => "hose",
            Family::Knuckle => "knuckle",
            Family::Metric => "metric",
            Family::Pg => "pg",
            Family::Pipe => "pipe",
            Family::Square => "square",
            Family::Sti => "sti",
            Family::Trapezoidal => "trapezoidal",
            Family::Unified => "unified",
            Family::Unj => "unj",
            Family::Whitworth => "whitworth",
        }
    }

    /// The items the family holds.
    #[must_use]
    pub fn items(self) -> Vec<Item> {
        Item::ALL
            .into_iter()
            .filter(|i| i.family() == self)
            .collect()
    }
}

impl fmt::Display for Family {
    /// The name ([`Family::name`]).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// The unit of a standard.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Unit {
    /// Inches.
    Inch,
    /// Millimetres.
    Millimetre,
}

impl Unit {
    /// `in` or `mm`.
    #[must_use]
    pub const fn symbol(self) -> &'static str {
        match self {
            Unit::Inch => "in",
            Unit::Millimetre => "mm",
        }
    }
}

impl fmt::Display for Unit {
    /// The symbol ([`Unit::symbol`]).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.symbol())
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Threads
// ---------------------------------------------------------------------------------------------------------------

/// A thread as its family module holds it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FamilyThread {
    /// An Acme thread.
    Acme(acme::Thread),
    /// A buttress thread.
    Buttress(buttress::Thread),
    /// A camera filter thread (ISO 1948 / JIS B 7111).
    CameraFilter(camera_filter::Thread),
    /// A custom thread.
    Custom(custom::Thread),
    /// A hose coupling thread.
    Hose(hose::Thread),
    /// A knuckle thread.
    Knuckle(knuckle::Thread),
    /// A metric thread.
    Metric(metric::Thread),
    /// A Pg thread.
    Pg(pg::Thread),
    /// A pipe thread.
    Pipe(pipe::Thread),
    /// A square thread.
    Square(square::Thread),
    /// A thread insert's hole.
    Sti(sti::Thread),
    /// A trapezoidal thread.
    Trapezoidal(trapezoidal::Thread),
    /// A unified thread.
    Unified(unified::Thread),
    /// A UNJ thread.
    Unj(unj::Thread),
    /// A Whitworth or BA thread.
    Whitworth(whitworth::Thread),
    /// A thread of a catalogue item that no list holds: the size of a family's rule off the lists, as [`read`]
    /// reads it (`M7x0.9`, `1/4-21 UNS`, `Tr 25x5`).
    Special(Special),
}

impl FamilyThread {
    /// The family the thread is from.
    #[must_use]
    pub const fn family(self) -> Family {
        match self {
            FamilyThread::Acme(_) => Family::Acme,
            FamilyThread::Buttress(_) => Family::Buttress,
            FamilyThread::CameraFilter(_) => Family::CameraFilter,
            FamilyThread::Custom(_) => Family::Custom,
            FamilyThread::Hose(_) => Family::Hose,
            FamilyThread::Knuckle(_) => Family::Knuckle,
            FamilyThread::Metric(_) => Family::Metric,
            FamilyThread::Pg(_) => Family::Pg,
            FamilyThread::Pipe(_) => Family::Pipe,
            FamilyThread::Square(_) => Family::Square,
            FamilyThread::Sti(_) => Family::Sti,
            FamilyThread::Trapezoidal(_) => Family::Trapezoidal,
            FamilyThread::Unified(_) => Family::Unified,
            FamilyThread::Unj(_) => Family::Unj,
            FamilyThread::Whitworth(_) => Family::Whitworth,
            FamilyThread::Special(s) => s.item().family(),
        }
    }

    /// The item the thread would stand in, if a catalogue item takes it.
    fn candidate_item(self) -> Option<Item> {
        Some(match self {
            FamilyThread::Acme(t) => match t.series() {
                acme::Series::GeneralPurpose => Item::Acme,
                acme::Series::Stub => Item::StubAcme,
                acme::Series::SanitaryFitting => return None,
            },
            FamilyThread::Buttress(t) => match t.series() {
                buttress::Series::Inch => Item::ButtressInch,
                buttress::Series::Metric => Item::ButtressMetric,
            },
            FamilyThread::CameraFilter(_) => Item::CameraFilter,
            FamilyThread::Custom(_) => Item::Custom,
            FamilyThread::Hose(t) => match t.series() {
                hose::Series::Npsh => Item::Npsh,
                hose::Series::Nh | hose::Series::NhSpecial => return None,
            },
            FamilyThread::Knuckle(_) => Item::Knuckle,
            FamilyThread::Metric(t) => match t.series() {
                metric::Series::Coarse => Item::IsoMetricCoarse,
                metric::Series::Fine => Item::IsoMetricFine,
                metric::Series::MjFastener | metric::Series::MjScrew => Item::Mj,
            },
            FamilyThread::Pg(_) => Item::Pg,
            FamilyThread::Pipe(t) => match t.series() {
                pipe::Series::Npt => Item::Npt,
                pipe::Series::Nptf => Item::Nptf,
                pipe::Series::Npsm => Item::Npsm,
                pipe::Series::Npsl => Item::Npsl,
                pipe::Series::G => Item::BsppG,
                pipe::Series::R | pipe::Series::Rc | pipe::Series::Rp => Item::BsptR,
                pipe::Series::Npsc | pipe::Series::Npsf | pipe::Series::Npsi => {
                    return None;
                }
            },
            FamilyThread::Square(_) => Item::Square,
            FamilyThread::Sti(t) => {
                if t.series().is_inch() {
                    Item::StiInch
                } else {
                    Item::StiMetric
                }
            }
            FamilyThread::Trapezoidal(_) => Item::Trapezoidal,
            FamilyThread::Unified(t) => match t.series() {
                unified::Series::Unc => Item::Unc,
                unified::Series::Unf => Item::Unf,
                unified::Series::Unef => Item::Unef,
                unified::Series::Uns => Item::Uns,
                _ => Item::UnConstantPitch,
            },
            FamilyThread::Unj(_) => Item::Unj,
            FamilyThread::Whitworth(t) => match t.series() {
                whitworth::Series::Bsw => Item::WhitworthBsw,
                whitworth::Series::Bsf => Item::WhitworthBsf,
                whitworth::Series::Ba => Item::Ba,
            },
            FamilyThread::Special(s) => s.item(),
        })
    }
}

/// A thread of the catalogue, whatever its family: the family's thread and the item it stands in.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Thread {
    family: FamilyThread,
    item: Item,
}

/// The basic dimensions of a thread, in the unit `D` of its standard (inches or millimetres); `None` where the
/// standard gives none. [`Thread::dimensions`] gives them, [`Thread::dimensions_mm`] in millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dimensions<D: Diameter = Length> {
    /// The basic major diameter: for a pipe thread the pipe's outside diameter (NPT, NPTF) or the thread's
    /// (G, R, NPSM and so on).
    pub major: D,
    /// The pitch.
    pub pitch: D,
    /// The threads per inch, where the standard counts them.
    pub tpi: Option<f64>,
    /// The basic pitch diameter.
    pub pitch_diameter: Option<D>,
    /// The basic minor diameter of the internal thread.
    pub minor_internal: Option<D>,
    /// The basic root (minor) diameter of the external thread.
    pub root_external: Option<D>,
    /// The basic major diameter of the internal thread, where it differs from the major.
    pub major_internal: Option<D>,
    /// The basic thread height.
    pub thread_height: Option<D>,
    /// The crest clearance.
    pub crest_clearance: Option<D>,
    /// The smallest and largest root radius (MJ, UNJ).
    pub root_radius: Option<(D, D)>,
    /// The radius at crest and root (Pg).
    pub crest_root_radius: Option<D>,
    /// The pitch diameter at the small end of a taper thread.
    pub pitch_diameter_at_small_end: Option<D>,
    /// The length of effective thread of a taper thread.
    pub effective_thread_length: Option<D>,
}

impl<D: Diameter> Dimensions<D> {
    /// Dimensions with a major diameter and a pitch alone.
    #[must_use]
    pub const fn new(major: D, pitch: D) -> Self {
        Dimensions {
            major,
            pitch,
            tpi: None,
            pitch_diameter: None,
            minor_internal: None,
            root_external: None,
            major_internal: None,
            thread_height: None,
            crest_clearance: None,
            root_radius: None,
            crest_root_radius: None,
            pitch_diameter_at_small_end: None,
            effective_thread_length: None,
        }
    }

    /// The same dimensions with each length converted by `f`.
    fn map<E: Diameter>(&self, f: impl Fn(D) -> E) -> Dimensions<E> {
        Dimensions {
            major: f(self.major),
            pitch: f(self.pitch),
            tpi: self.tpi,
            pitch_diameter: self.pitch_diameter.map(&f),
            minor_internal: self.minor_internal.map(&f),
            root_external: self.root_external.map(&f),
            major_internal: self.major_internal.map(&f),
            thread_height: self.thread_height.map(&f),
            crest_clearance: self.crest_clearance.map(&f),
            root_radius: self.root_radius.map(|(a, b)| (f(a), f(b))),
            crest_root_radius: self.crest_root_radius.map(&f),
            pitch_diameter_at_small_end: self.pitch_diameter_at_small_end.map(&f),
            effective_thread_length: self.effective_thread_length.map(&f),
        }
    }
}

impl Dimensions<Inches> {
    /// The same dimensions in millimetres: each length times 25.4, unrounded.
    #[must_use]
    pub fn to_mm(&self) -> Dimensions<Length> {
        self.map(|v| Length::from_mm(v.inches() * MM_PER_INCH))
    }
}

/// A thread's dimensions in the unit of its standard.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Measured {
    /// A thread of an inch standard.
    Inch(Dimensions<Inches>),
    /// A thread of a metric standard.
    Millimetre(Dimensions<Length>),
}

impl Measured {
    /// The unit of the dimensions.
    #[must_use]
    pub const fn unit(&self) -> Unit {
        match self {
            Measured::Inch(_) => Unit::Inch,
            Measured::Millimetre(_) => Unit::Millimetre,
        }
    }

    /// The major diameter, in the unit.
    #[must_use]
    pub fn major_value(&self) -> f64 {
        match self {
            Measured::Inch(d) => d.major.inches(),
            Measured::Millimetre(d) => d.major.mm(),
        }
    }

    /// The pitch, in the unit.
    #[must_use]
    pub fn pitch_value(&self) -> f64 {
        match self {
            Measured::Inch(d) => d.pitch.inches(),
            Measured::Millimetre(d) => d.pitch.mm(),
        }
    }

    /// The threads per inch, where the standard counts them.
    #[must_use]
    pub const fn tpi(&self) -> Option<f64> {
        match self {
            Measured::Inch(d) => d.tpi,
            Measured::Millimetre(d) => d.tpi,
        }
    }

    /// The dimensions in millimetres: an inch standard's times 25.4, unrounded.
    #[must_use]
    pub fn to_mm(&self) -> Dimensions<Length> {
        match self {
            Measured::Inch(d) => d.to_mm(),
            Measured::Millimetre(d) => *d,
        }
    }
}

/// A tolerance class of a catalogue thread, whatever its family.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Class {
    /// An Acme class on a side.
    Acme(acme::Class, Side),
    /// A buttress class on a side.
    Buttress(buttress::Class, Side),
    /// A hose coupling class.
    Hose(hose::Class),
    /// An ISO 965 class.
    Metric(metric::Class),
    /// A pipe thread class.
    Pipe(pipe::Class),
    /// An insert hole's class.
    Sti(sti::Class),
    /// A trapezoidal class.
    Trapezoidal(trapezoidal::Class),
    /// A unified class.
    Unified(unified::Class),
    /// A UNJ class.
    Unj(unj::Class),
    /// A Whitworth class.
    Whitworth(whitworth::Class),
}

impl Class {
    /// The class's name as its standard writes it.
    #[must_use]
    pub fn name(self) -> String {
        match self {
            Class::Acme(c, _) => c.name().to_string(),
            Class::Buttress(c, _) => c.name().to_string(),
            Class::Hose(c) => c.name().to_string(),
            Class::Metric(c) => c.name(),
            Class::Pipe(c) => c.name().to_string(),
            Class::Sti(c) => c.name().to_string(),
            Class::Trapezoidal(c) => c.name().to_string(),
            Class::Unified(c) => c.name().to_string(),
            Class::Unj(c) => c.name().to_string(),
            Class::Whitworth(c) => c.name().to_string(),
        }
    }

    /// The side of the class: external (a shaft) or internal (a hole).
    #[must_use]
    pub const fn side(self) -> Side {
        match self {
            Class::Acme(_, s) | Class::Buttress(_, s) => s,
            Class::Hose(c) => c.side(),
            Class::Metric(c) => c.side(),
            Class::Pipe(c) => c.side(),
            Class::Sti(c) => c.side(),
            Class::Trapezoidal(c) => c.side(),
            Class::Unified(c) => c.side(),
            Class::Unj(c) => c.side(),
            Class::Whitworth(c) => c.side(),
        }
    }
}

impl fmt::Display for Class {
    /// The name, and the side where the name does not give it.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let name = self.name();
        if name == self.side().as_csv() {
            f.write_str(&name)
        } else {
            write!(f, "{name} {}", self.side())
        }
    }
}

/// The limits of size in the unit of a thread's standard.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MeasuredLimits {
    /// The limits of an inch standard.
    Inch(Limits<Inches>),
    /// The limits of a metric standard.
    Millimetre(Limits<Length>),
}

impl MeasuredLimits {
    /// The limits in millimetres, as the limits files write an inch standard's.
    ///
    /// # Errors
    ///
    /// [`ThreadError::Arithmetic`] where the exact rounding cannot be done.
    pub fn to_mm_as_written(&self) -> Result<Limits<Length>> {
        match self {
            MeasuredLimits::Inch(l) => l.to_mm_as_written(),
            MeasuredLimits::Millimetre(l) => Ok(*l),
        }
    }

    /// The largest and smallest limit of each diameter as `(name, value in the unit)` pairs (see
    /// [`Limits::named`]).
    #[must_use]
    pub fn named(&self) -> [(&'static str, Option<f64>); 6] {
        match self {
            MeasuredLimits::Inch(l) => l.named().map(|(n, v)| (n, v.map(Inches::inches))),
            MeasuredLimits::Millimetre(l) => l.named().map(|(n, v)| (n, v.map(Length::mm))),
        }
    }
}

/// The limits of size of a catalogue thread in one class.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClassLimits {
    /// The class.
    pub class: Class,
    /// The side of the class.
    pub side: Side,
    /// The limits in the unit of the standard.
    pub limits: MeasuredLimits,
    /// The same limits in millimetres: an inch standard's as the limits files write them.
    pub limits_mm: Limits<Length>,
    /// Where the values come from, where the family says.
    pub provenance: Option<Provenance>,
}

/// Where a tap drill comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum TapDrillFrom {
    /// A table of [`crate::tap_drills`].
    Table(tap_drills::Series),
    /// The Pg family's rule (d1 rounded half up to 0.1 mm).
    PgRule,
    /// The basic minor diameter of the internal thread (a custom thread).
    BasicMinor,
}

/// A tap drill of a catalogue thread.
#[derive(Clone, Debug, PartialEq)]
pub struct TapDrill {
    /// Where it comes from.
    pub from: TapDrillFrom,
    /// Its diameter.
    pub diameter: Length,
    /// The drill as its table gives it, where it comes from a table.
    pub drill: Option<tap_drills::Drill>,
}

/// The one drill a tapped hole is made with, and the table row it comes from, if one.
#[derive(Clone, Debug, PartialEq)]
pub struct DefaultDrill {
    /// Its diameter.
    pub diameter: Length,
    /// The drill, where a table gives one.
    pub drill: Option<TapDrill>,
}

/// How well founded a thread is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Standing {
    /// A standard's rule or tables give the thread and its classes.
    Standard,
    /// A thread without classes, from a publisher's table or an inference (the knuckle, Pg and square threads).
    Publishers(Option<crate::types::Standing>),
    /// A custom thread: a standard's profile at a size no standard lists.
    UserDefined,
}

impl Thread {
    /// The thread as its family module holds it.
    #[must_use]
    pub const fn family_thread(self) -> FamilyThread {
        self.family
    }

    /// The family of the thread.
    #[must_use]
    pub const fn family(self) -> Family {
        self.family.family()
    }

    /// The catalogue item the thread stands in.
    #[must_use]
    pub const fn item(self) -> Item {
        self.item
    }

    /// The group of the item.
    #[must_use]
    pub const fn group(self) -> Group {
        self.item.group()
    }

    /// The thread's designation, as its family writes it.
    #[must_use]
    pub fn designation(self) -> String {
        match self.family {
            FamilyThread::Acme(t) => t.designation(),
            FamilyThread::Buttress(t) => t.designation(),
            FamilyThread::CameraFilter(t) => t.designation(),
            FamilyThread::Custom(t) => t.designation(),
            FamilyThread::Hose(t) => t.designation(),
            FamilyThread::Knuckle(t) => t.designation(),
            FamilyThread::Metric(t) => t.designation(),
            FamilyThread::Pg(t) => t.designation(),
            FamilyThread::Pipe(t) => t.designation(),
            FamilyThread::Square(t) => t.designation(),
            FamilyThread::Sti(t) => t.designation(),
            FamilyThread::Trapezoidal(t) => t.designation(),
            FamilyThread::Unified(t) => t.designation(),
            FamilyThread::Unj(t) => t.designation(),
            FamilyThread::Whitworth(t) => t.designation(),
            FamilyThread::Special(s) => s.designation(),
        }
    }

    /// The unit of the thread's standard.
    #[must_use]
    pub fn unit(self) -> Unit {
        let inch = match self.family {
            FamilyThread::Acme(_)
            | FamilyThread::Hose(_)
            | FamilyThread::Unified(_)
            | FamilyThread::Unj(_) => true,
            FamilyThread::Buttress(t) => t.series() == buttress::Series::Inch,
            FamilyThread::Pipe(t) => !t.series().is_iso(),
            FamilyThread::Sti(t) => t.series().is_inch(),
            FamilyThread::Whitworth(t) => t.series() != whitworth::Series::Ba,
            FamilyThread::Special(s) => s.is_inch(),
            FamilyThread::CameraFilter(_)
            | FamilyThread::Custom(_)
            | FamilyThread::Knuckle(_)
            | FamilyThread::Metric(_)
            | FamilyThread::Pg(_)
            | FamilyThread::Square(_)
            | FamilyThread::Trapezoidal(_) => false,
        };
        if inch { Unit::Inch } else { Unit::Millimetre }
    }

    /// The threads per inch, where the standard counts them.
    fn tpi(self) -> Option<f64> {
        match self.family {
            FamilyThread::Acme(t) => Some(f64::from(t.tpi())),
            FamilyThread::Buttress(t) => t.tpi().map(buttress::Tpi::value),
            FamilyThread::Hose(t) => Some(t.tpi()),
            FamilyThread::Knuckle(t) => Some(f64::from(t.tpi())),
            FamilyThread::Pg(t) => Some(f64::from(t.tpi())),
            FamilyThread::Pipe(t) => Some(t.tpi()),
            FamilyThread::Sti(t) => t.tpi(),
            FamilyThread::Unified(t) => Some(t.tpi()),
            FamilyThread::Unj(t) => Some(t.tpi()),
            FamilyThread::Whitworth(t) => t.tpi(),
            FamilyThread::Special(s) => s.tpi_value(),
            FamilyThread::CameraFilter(_)
            | FamilyThread::Custom(_)
            | FamilyThread::Metric(_)
            | FamilyThread::Square(_)
            | FamilyThread::Trapezoidal(_) => None,
        }
    }

    /// The standard's basic dimensions, from the family's `basic()`, in the unit of the standard.
    ///
    /// # Errors
    ///
    /// The family's refusal, or [`ThreadError::Arithmetic`] where a pipe thread's major diameter is not given.
    pub fn dimensions(self) -> Result<Measured> {
        let mut d = match self.family {
            FamilyThread::Unified(t) => Measured::Inch(unified_dimensions(t.basic()?)),
            FamilyThread::Unj(t) => {
                let b = t.basic()?;
                Measured::Inch(Dimensions {
                    tpi: Some(b.tpi),
                    pitch_diameter: Some(b.pitch_diameter),
                    minor_internal: Some(b.minor_internal),
                    root_external: Some(b.minor_external),
                    root_radius: Some((b.root_radius_min, b.root_radius_max)),
                    ..Dimensions::new(b.major, b.pitch)
                })
            }
            FamilyThread::Metric(t) => Measured::Millimetre(metric_dimensions(t.basic()?)),
            FamilyThread::CameraFilter(t) => Measured::Millimetre(metric_dimensions(t.basic()?)),
            FamilyThread::Acme(t) => Measured::Inch(acme_dimensions(t.basic()?)),
            FamilyThread::Buttress(t) => match t.basic()? {
                buttress::ThreadBasic::Inch(b) => Measured::Inch(buttress_dimensions(b)),
                buttress::ThreadBasic::Metric(b) => Measured::Millimetre(buttress_dimensions(b)),
            },
            FamilyThread::Whitworth(t) => match t.basic()? {
                whitworth::ThreadBasic::Inch(b) => Measured::Inch(Dimensions {
                    pitch_diameter: Some(b.pitch_diameter),
                    minor_internal: Some(b.minor),
                    root_external: Some(b.minor),
                    thread_height: Some(b.depth),
                    ..Dimensions::new(b.major, b.pitch)
                }),
                whitworth::ThreadBasic::Ba(ba) => {
                    let b = ba.basic;
                    Measured::Millimetre(Dimensions {
                        pitch_diameter: Some(b.pitch_diameter),
                        minor_internal: Some(b.minor),
                        root_external: Some(b.minor),
                        thread_height: Some(b.depth),
                        ..Dimensions::new(b.major, b.pitch)
                    })
                }
            },
            FamilyThread::Pipe(t) => Self::pipe_dimensions(t)?,
            FamilyThread::Hose(t) => {
                let b = t.basic()?;
                Measured::Inch(Dimensions {
                    pitch_diameter: Some(b.pitch_diameter),
                    root_external: Some(b.minor),
                    thread_height: Some(b.height),
                    ..Dimensions::new(b.major, b.pitch)
                })
            }
            FamilyThread::Sti(t) => match t.basic() {
                sti::Basic::Inch(b) => Measured::Inch(Dimensions {
                    pitch_diameter: Some(b.pitch_diameter),
                    minor_internal: Some(b.minor),
                    ..Dimensions::new(b.major, b.pitch)
                }),
                sti::Basic::Metric(b) => Measured::Millimetre(Dimensions {
                    pitch_diameter: Some(b.pitch_diameter),
                    minor_internal: Some(b.minor),
                    ..Dimensions::new(b.major, b.pitch)
                }),
            },
            FamilyThread::Trapezoidal(t) => {
                Measured::Millimetre(trapezoidal_dimensions(t.basic()?))
            }
            FamilyThread::Knuckle(t) => {
                let b = t.basic()?;
                Measured::Millimetre(Dimensions {
                    pitch_diameter: Some(b.pitch_diameter),
                    minor_internal: Some(b.minor_diameter_internal),
                    root_external: Some(b.root_diameter_external),
                    major_internal: Some(b.major_diameter_internal),
                    ..Dimensions::new(b.major, b.pitch)
                })
            }
            FamilyThread::Pg(t) => {
                let b = t.basic()?;
                Measured::Millimetre(Dimensions {
                    pitch_diameter: Some(b.pitch_diameter),
                    minor_internal: Some(b.minor_diameter),
                    root_external: Some(b.minor_diameter),
                    thread_height: Some(b.thread_depth),
                    crest_root_radius: Some(b.radius),
                    ..Dimensions::new(b.major, b.pitch)
                })
            }
            FamilyThread::Square(t) => {
                let b = t.basic();
                Measured::Millimetre(Dimensions::new(b.major, b.pitch))
            }
            FamilyThread::Special(s) => s.dimensions()?,
            FamilyThread::Custom(t) => {
                let b = t.basic()?;
                Measured::Millimetre(Dimensions {
                    pitch_diameter: Some(b.pitch_diameter),
                    minor_internal: Some(b.minor_internal),
                    root_external: Some(b.minor_external),
                    major_internal: (b.major_internal > b.major).then_some(b.major_internal),
                    thread_height: Some(b.thread_height),
                    crest_clearance: b.crest_clearance,
                    ..Dimensions::new(b.major, b.pitch)
                })
            }
        };
        let tpi = self.tpi();
        match &mut d {
            Measured::Inch(x) => x.tpi = tpi,
            Measured::Millimetre(x) => x.tpi = tpi,
        }
        Ok(d)
    }

    fn pipe_dimensions(t: pipe::Thread) -> Result<Measured> {
        match t.series() {
            pipe::Series::Npsm | pipe::Series::Npsl => {
                let class = if t.series() == pipe::Series::Npsm {
                    pipe::Class::A2
                } else {
                    pipe::Class::External
                };
                let pipe::ThreadLimits::American(l) = t.limits(class)? else {
                    return Err(ThreadError::Arithmetic {
                        what: Quantity::CatalogueDimension,
                    });
                };
                let major = l.limits.major_max.ok_or(ThreadError::Arithmetic {
                    what: Quantity::CatalogueDimension,
                })?;
                Ok(Measured::Inch(Dimensions {
                    pitch_diameter: l.limits.pitch_max,
                    ..Dimensions::new(major, Inches::new(1.0 / t.tpi()))
                }))
            }
            _ => match t.basic()? {
                pipe::Basic::Iso(b) => Ok(Measured::Millimetre(Dimensions {
                    pitch_diameter: Some(b.pitch_diameter),
                    minor_internal: Some(b.minor),
                    root_external: Some(b.minor),
                    thread_height: Some(b.height),
                    ..Dimensions::new(b.major, b.pitch_exact)
                })),
                pipe::Basic::American(b) => Ok(Measured::Inch(Dimensions {
                    thread_height: Some(b.height),
                    pitch_diameter_at_small_end: Some(b.e0),
                    effective_thread_length: Some(b.l2),
                    ..Dimensions::new(b.outside_diameter, Inches::new(1.0 / b.tpi))
                })),
            },
        }
    }

    /// The same dimensions in millimetres: an inch standard's times 25.4, unrounded.
    ///
    /// # Errors
    ///
    /// As [`Thread::dimensions`].
    pub fn dimensions_mm(self) -> Result<Dimensions<Length>> {
        self.dimensions().map(|d| d.to_mm())
    }

    /// The thread's form: the item's, but for a parallel pipe thread (no taper) and a custom thread (its
    /// profile's).
    #[must_use]
    pub fn form(self) -> Form {
        let form = self.item.form();
        match self.family {
            FamilyThread::Pipe(t) if !t.series().is_taper() => Form {
                taper: None,
                ..form
            },
            FamilyThread::Custom(t) => groove::custom_form(t.profile()),
            _ => form,
        }
    }

    /// The classes the library has limits for, each with its side; none for a thread no standard gives classes.
    #[must_use]
    pub fn classes(self) -> Vec<Class> {
        let both = [Side::External, Side::Internal];
        match self.family {
            FamilyThread::Acme(t) => t
                .classes()
                .into_iter()
                .flat_map(|c| both.into_iter().map(move |s| Class::Acme(c, s)))
                .collect(),
            FamilyThread::Buttress(t) => t
                .classes()
                .into_iter()
                .flat_map(|c| both.into_iter().map(move |s| Class::Buttress(c, s)))
                .collect(),
            FamilyThread::Hose(t) => t.classes().into_iter().map(Class::Hose).collect(),
            FamilyThread::Metric(t) => t.classes().into_iter().map(Class::Metric).collect(),
            FamilyThread::CameraFilter(t) => t.classes().into_iter().map(Class::Metric).collect(),
            FamilyThread::Pipe(t) => t.classes().into_iter().map(Class::Pipe).collect(),
            FamilyThread::Sti(t) => t.classes().into_iter().map(Class::Sti).collect(),
            FamilyThread::Trapezoidal(t) => {
                t.classes().into_iter().map(Class::Trapezoidal).collect()
            }
            FamilyThread::Unified(t) => t.classes().into_iter().map(Class::Unified).collect(),
            FamilyThread::Unj(t) => t.classes().into_iter().map(Class::Unj).collect(),
            FamilyThread::Whitworth(t) => t.classes().into_iter().map(Class::Whitworth).collect(),
            FamilyThread::Special(s) => s.classes(),
            FamilyThread::Custom(_)
            | FamilyThread::Knuckle(_)
            | FamilyThread::Pg(_)
            | FamilyThread::Square(_) => Vec::new(),
        }
    }

    /// Whether the thread offers the class: for an M thread only the recommended classes, which are the ones
    /// [`Thread::classes`] lists.
    fn offers(self, class: Class) -> bool {
        match (self.family, class) {
            (FamilyThread::Metric(t), Class::Metric(c)) if t.profile() == metric::Profile::M => {
                metric::Class::RECOMMENDED.contains(&c)
            }
            _ => self.classes().contains(&class),
        }
    }

    /// Whether the thread takes the class without offering it: any ISO 965 class an M thread's rule reaches.
    fn takes(self, class: Class) -> bool {
        matches!((self.family, class), (FamilyThread::Metric(t), Class::Metric(_)) if t.profile() == metric::Profile::M)
            || matches!(
                (self.family, class),
                (FamilyThread::CameraFilter(_), Class::Metric(_))
            )
    }

    /// The limits of size of the thread in a class.
    ///
    /// # Errors
    ///
    /// `NotFound` for a class the thread does not have; the family's refusal where its limits are not defined at
    /// the size (a taper pipe thread has none: see [`Thread::taper`]); the shared check of
    /// [`Limits::checked_as_thread`] on the result.
    pub fn limits(self, class: Class) -> Result<ClassLimits> {
        let not_offered = ThreadError::NotFound {
            what: Sought::ClassOfCatalogueThread,
        };
        if !self.offers(class) && !self.takes(class) {
            return Err(not_offered);
        }
        let (limits, provenance) = match (self.family, class) {
            (FamilyThread::Acme(t), Class::Acme(c, s)) => {
                (MeasuredLimits::Inch(t.limits(c, s)?.limits), None)
            }
            (FamilyThread::Buttress(t), Class::Buttress(c, s)) => {
                let l = t.limits(c, s)?;
                (MeasuredLimits::Inch(l.limits), Some(l.provenance))
            }
            (FamilyThread::Hose(t), Class::Hose(c)) => {
                let l = t.limits(c)?;
                (MeasuredLimits::Inch(l.limits), Some(l.provenance))
            }
            (FamilyThread::Metric(t), Class::Metric(c)) => {
                let l = t.limits(c)?;
                (MeasuredLimits::Millimetre(l.limits), l.provenance)
            }
            (FamilyThread::CameraFilter(t), Class::Metric(c)) => {
                let l = t.limits(c)?;
                (MeasuredLimits::Millimetre(l.limits), l.provenance)
            }
            (FamilyThread::Pipe(t), Class::Pipe(c)) => match t.limits(c)? {
                pipe::ThreadLimits::Iso(l) => (MeasuredLimits::Millimetre(l.limits), None),
                pipe::ThreadLimits::American(l) => (MeasuredLimits::Inch(l.limits), None),
            },
            (FamilyThread::Sti(t), Class::Sti(c)) => {
                let l = t.limits(c)?;
                (MeasuredLimits::Inch(l.limits), Some(l.provenance))
            }
            (FamilyThread::Trapezoidal(t), Class::Trapezoidal(c)) => {
                let l = t.limits(c)?;
                (MeasuredLimits::Millimetre(l.limits), Some(l.provenance))
            }
            (FamilyThread::Unified(t), Class::Unified(c)) => {
                let l = t.limits(c)?;
                (MeasuredLimits::Inch(l.limits), Some(l.provenance))
            }
            (FamilyThread::Unj(t), Class::Unj(c)) => {
                let l = t.limits(c)?;
                (MeasuredLimits::Inch(l.limits), Some(l.provenance))
            }
            (FamilyThread::Whitworth(t), Class::Whitworth(c)) => {
                let l = t.limits(c)?;
                (MeasuredLimits::Inch(l.limits), Some(l.provenance))
            }
            (FamilyThread::Special(s), c) => s.limits(c)?,
            _ => return Err(not_offered),
        };
        let (limits, limits_mm) = match limits {
            MeasuredLimits::Inch(l) => {
                let l = l.checked_as_thread()?;
                (
                    MeasuredLimits::Inch(l),
                    l.to_mm_as_written()?.checked_as_thread()?,
                )
            }
            MeasuredLimits::Millimetre(l) => {
                let l = l.checked_as_thread()?;
                (MeasuredLimits::Millimetre(l), l)
            }
        };
        Ok(ClassLimits {
            class,
            side: class.side(),
            limits,
            limits_mm,
            provenance,
        })
    }

    /// The gauging tolerance of a taper pipe thread (R, Rc, NPT, NPTF) in a class it offers.
    ///
    /// # Errors
    ///
    /// `NotFound` for a class the thread does not offer; `NotAThread` for a thread that is not a taper pipe
    /// thread.
    pub fn taper(self, class: Class) -> Result<pipe::Taper> {
        if !self.offers(class) {
            return Err(ThreadError::NotFound {
                what: Sought::ClassOfCatalogueThread,
            });
        }
        match (self.family, class) {
            (FamilyThread::Pipe(t), Class::Pipe(c)) if t.series().is_taper() => t.taper(c),
            _ => Err(ThreadError::NotAThread {
                why: Broken::NotATaperThread,
            }),
        }
    }

    /// The tap drills of the thread: ISO 2306's and the handbook's inch drills for the metric, unified and pipe
    /// threads, the one drill of the Pg rule, a custom thread's basic minor diameter; none for the others.
    ///
    /// # Errors
    ///
    /// The refusal of the table or rule that gives a drill.
    pub fn tap_drill(self) -> Result<Vec<TapDrill>> {
        let of = match self.family {
            FamilyThread::Metric(t) => tap_drills::Of::Metric(t),
            FamilyThread::Unified(t) => tap_drills::Of::Unified(t),
            FamilyThread::Pipe(t) => match t.series() {
                pipe::Series::R => match pipe::Thread::new(pipe::Series::Rp, t.size()) {
                    Some(rp) => tap_drills::Of::Pipe(rp),
                    None => return Ok(Vec::new()),
                },
                _ => tap_drills::Of::Pipe(t),
            },
            FamilyThread::Pg(t) => {
                return Ok(vec![TapDrill {
                    from: TapDrillFrom::PgRule,
                    diameter: t.basic()?.tap_drill,
                    drill: None,
                }]);
            }
            FamilyThread::Custom(_) => {
                return Ok(vec![TapDrill {
                    from: TapDrillFrom::BasicMinor,
                    diameter: self.minor_drill()?,
                    drill: None,
                }]);
            }
            _ => return Ok(Vec::new()),
        };
        let mut out = Vec::new();
        for series in tap_drills::Series::ALL {
            let Some(table) = tap_drills::Thread::new(series, of) else {
                continue;
            };
            for class in table.classes() {
                for d in table.drills(class)? {
                    out.push(TapDrill {
                        from: TapDrillFrom::Table(series),
                        diameter: d.diameter_mm,
                        drill: Some(d),
                    });
                }
            }
        }
        Ok(out)
    }

    /// How well founded the thread is.
    #[must_use]
    pub fn standing(self) -> Standing {
        if matches!(self.family, FamilyThread::Custom(_)) {
            return Standing::UserDefined;
        }
        if !self.classes().is_empty() {
            return Standing::Standard;
        }
        Standing::Publishers(match self.family {
            FamilyThread::Knuckle(_) => Some(knuckle::STANDING),
            FamilyThread::Pg(t) => Some(t.standing()),
            FamilyThread::Square(t) => Some(t.standing()),
            _ => None,
        })
    }

    /// Whether the catalogue lists the thread (as against a thread of a family it knows beyond the list).
    #[must_use]
    pub fn is_listed(self) -> bool {
        Thread::try_from(self.family).is_ok_and(|t| t == self)
    }

    /// Whether the thread is made on a side: a thread with no classes on both, a thread with classes on the side
    /// of any of them.
    #[must_use]
    pub fn takes_side(self, side: Side) -> bool {
        let classes = self.classes();
        classes.is_empty() || classes.iter().any(|c| c.side() == side)
    }

    /// The threads of the item the thread stands in as a side takes them: ISO 7-1's R is external and its
    /// internal mates are Rc and Rp; every other thread is its own.
    fn mates(self, side: Side) -> Vec<Thread> {
        let FamilyThread::Pipe(p) = self.family else {
            return vec![self];
        };
        let series: &[pipe::Series] = match (p.series(), side) {
            (pipe::Series::R, Side::Internal) => &[pipe::Series::Rc, pipe::Series::Rp],
            (pipe::Series::Rc | pipe::Series::Rp, Side::External) => &[pipe::Series::R],
            _ => return vec![self],
        };
        series
            .iter()
            .filter_map(|&s| pipe::Thread::new(s, p.size()))
            .map(|m| Thread {
                family: FamilyThread::Pipe(m),
                item: self.item,
            })
            .collect()
    }

    /// The thread's nominal size as its designation writes it before the pitch (`1/4`, `M8`, `Tr 40`, `Custom 10`).
    #[must_use]
    pub fn nominal(self) -> String {
        match self.family {
            FamilyThread::Unified(t) => t.nominal(),
            FamilyThread::Unj(t) => t.nominal(),
            FamilyThread::Acme(t) => t.nominal(),
            FamilyThread::Buttress(t) if t.series() == buttress::Series::Inch => t.nominal(),
            FamilyThread::Whitworth(t) => match t.ba_number() {
                Some(n) => n.to_string(),
                None => size_before(&t.designation(), ' '),
            },
            FamilyThread::Pg(t) => t.designation(),
            FamilyThread::Pipe(t) if t.series().is_iso() => t.designation(),
            FamilyThread::Pipe(t) => size_before(&t.designation(), '-'),
            FamilyThread::Hose(t) => size_before(&t.designation(), '-'),
            FamilyThread::Sti(t) if t.series().is_inch() => size_before(&t.designation(), '-'),
            FamilyThread::Special(s) if s.is_inch() => size_before(&s.designation(), '-'),
            // A custom thread's size before its first `x`: a V's pitch and angle follow it (`Custom 10` of
            // `Custom 10x1.5x60`), another profile's pitch (`Custom Tr20` of `Custom Tr20x2.5`).
            FamilyThread::Custom(t) => {
                let designation = t.designation();
                designation
                    .split_once('x')
                    .map_or(designation.as_str(), |(size, _)| size)
                    .trim_end()
                    .to_string()
            }
            // A size and its pitch after an `x`: metric, MJ, trapezoidal, square, metric buttress, knuckle, STI
            // metric and custom threads.
            _ => size_before(&self.designation(), 'x'),
        }
    }

    /// The radii the thread spans on a side, millimetres: the smallest (root of an external thread, crest of an
    /// internal one) and the largest.
    ///
    /// # Errors
    ///
    /// The refusal of the dimensions or of the thread's section.
    pub fn span(self, side: Side) -> Result<(Length, Length)> {
        let d = self.dimensions_mm()?;
        let half = |x: Length| x / 2.0;
        let inner = match side {
            Side::External => d.root_external.or(d.minor_internal),
            Side::Internal => d.minor_internal.or(d.root_external),
        };
        if let Some(inner) = inner {
            let outer = match side {
                Side::External => d.major,
                Side::Internal => d.major_internal.unwrap_or(d.major),
            };
            return Ok((half(inner), half(outer)));
        }
        let s = self.section()?;
        let half_mm = |x: f64| half(Length::from_mm(x));
        Ok(match side {
            Side::External => (half_mm(s.external.root), half_mm(s.external.crest)),
            Side::Internal => (half_mm(s.internal.crest), half_mm(s.internal.root)),
        })
    }

    /// Whether a face of this diameter takes the thread on a side: within a pitch of its major diameter for an
    /// external thread, within a pitch of its span for an internal one, or the thread the item gives for the
    /// diameter.
    ///
    /// # Errors
    ///
    /// The refusal of the thread's dimensions or span.
    pub fn fits(self, side: Side, diameter: Length) -> Result<bool> {
        let d = diameter.mm();
        if !(d.is_finite() && d > 0.0) {
            return Ok(false);
        }
        let dims = self.dimensions_mm()?;
        let (p, major) = (dims.pitch.mm(), dims.major.mm());
        let within = match side {
            Side::External => (d - major).abs() <= p,
            Side::Internal => {
                let (inner, outer) = self.span(side)?;
                (2.0 * inner.mm() - p..=2.0 * outer.mm() + p).contains(&d)
            }
        };
        Ok(within
            || self
                .item
                .fit_among(diameter, side, FitRule::Nominal, Some(self))
                .and_then(|t| t.dimensions_mm().ok())
                .is_some_and(|x| (x.major.mm() - major).abs() <= SAME_SIZE_MM))
    }

    /// The thread's designation with a class and a hand: `M8x1-6g-LH`.
    ///
    /// # Errors
    ///
    /// `NotFound` for a class name longer than [`MAX_DESIGNATION_BYTES`].
    pub fn spelled(self, class: Option<&str>, left_hand: bool) -> Result<String> {
        if class.is_some_and(|c| c.len() > MAX_DESIGNATION_BYTES) {
            return Err(ThreadError::NotFound {
                what: Sought::ClassOfThread,
            });
        }
        let mut text = self.designation();
        if let Some(c) = class {
            text.push('-');
            text.push_str(c);
        }
        if left_hand {
            text.push_str("-LH");
        }
        Ok(text)
    }
}

fn unified_dimensions(b: unified::Basic) -> Dimensions<Inches> {
    Dimensions {
        tpi: Some(b.tpi),
        pitch_diameter: Some(b.pitch_diameter),
        minor_internal: Some(b.minor_internal),
        root_external: Some(b.minor_external),
        ..Dimensions::new(b.major, b.pitch)
    }
}

fn metric_dimensions(b: metric::Basic) -> Dimensions<Length> {
    Dimensions {
        pitch_diameter: Some(b.pitch_diameter),
        minor_internal: Some(b.minor_internal),
        root_external: Some(b.minor_external),
        root_radius: b.root_radius,
        ..Dimensions::new(b.major, b.pitch)
    }
}

fn acme_dimensions(b: acme::Basic) -> Dimensions<Inches> {
    Dimensions {
        pitch_diameter: Some(b.pitch_diameter),
        minor_internal: Some(b.minor),
        root_external: Some(b.minor),
        thread_height: Some(b.height),
        ..Dimensions::new(b.major, b.pitch)
    }
}

fn trapezoidal_dimensions(b: trapezoidal::Basic) -> Dimensions<Length> {
    Dimensions {
        pitch_diameter: Some(b.pitch_diameter),
        minor_internal: Some(b.minor_internal),
        root_external: Some(b.minor_external),
        major_internal: Some(b.major_internal),
        crest_clearance: Some(b.crest_clearance),
        ..Dimensions::new(b.major, b.pitch)
    }
}

fn buttress_dimensions<D: Diameter>(b: buttress::Basic<D>) -> Dimensions<D> {
    Dimensions {
        pitch_diameter: Some(b.pitch_diameter),
        minor_internal: Some(b.minor_internal),
        root_external: Some(b.minor_external),
        major_internal: b.major_internal,
        thread_height: Some(b.thread_height),
        ..Dimensions::new(b.major, b.pitch)
    }
}

impl fmt::Display for Thread {
    /// The designation ([`Thread::designation`]).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.designation())
    }
}

impl From<Thread> for FamilyThread {
    fn from(t: Thread) -> FamilyThread {
        t.family
    }
}

impl TryFrom<FamilyThread> for Thread {
    type Error = ThreadError;

    /// The catalogue's thread of a family thread, `NotFound` where the catalogue does not list it.
    fn try_from(family: FamilyThread) -> Result<Thread> {
        let missing = ThreadError::NotFound {
            what: Sought::ThreadInCatalogue,
        };
        let item = family.candidate_item().ok_or(missing)?;
        if item.family_threads().contains(&family) {
            Ok(Thread { family, item })
        } else {
            Err(missing)
        }
    }
}

macro_rules! family_conversions {
    ($($variant:ident: $module:ident),* $(,)?) => {
        $(
            impl TryFrom<$module::Thread> for Thread {
                type Error = ThreadError;

                fn try_from(t: $module::Thread) -> Result<Thread> {
                    Thread::try_from(FamilyThread::$variant(t))
                }
            }

            impl TryFrom<Thread> for $module::Thread {
                type Error = ThreadError;

                fn try_from(t: Thread) -> Result<$module::Thread> {
                    match t.family {
                        FamilyThread::$variant(x) => Ok(x),
                        _ => Err(ThreadError::NotFound { what: Sought::ThreadOfThatFamily }),
                    }
                }
            }
        )*
    };
}

family_conversions!(
    Acme: acme,
    Buttress: buttress,
    CameraFilter: camera_filter,
    Hose: hose,
    Knuckle: knuckle,
    Metric: metric,
    Pg: pg,
    Pipe: pipe,
    Square: square,
    Sti: sti,
    Trapezoidal: trapezoidal,
    Unified: unified,
    Unj: unj,
    Whitworth: whitworth,
);

impl From<custom::Thread> for Thread {
    fn from(t: custom::Thread) -> Thread {
        Thread {
            family: FamilyThread::Custom(t),
            item: Item::Custom,
        }
    }
}

impl TryFrom<Thread> for custom::Thread {
    type Error = ThreadError;

    fn try_from(t: Thread) -> Result<custom::Thread> {
        match t.family {
            FamilyThread::Custom(x) => Ok(x),
            _ => Err(ThreadError::NotFound {
                what: Sought::ThreadOfThatFamily,
            }),
        }
    }
}
