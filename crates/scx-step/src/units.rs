// Written for solidcorex.
//! The units and uncertainty of a representation context, with nothing defaulted.
//!
//! [`scx_p21::units::context`] reads a context's units and says which it leaves out
//! ([`scx_p21::units::Unit::Missing`]) and which it contradicts; an importer must not guess, so
//! this module asks it for the units, with an assumption only where the caller states one
//! ([`MissingUnits`], [`UnitsFault`]), and keeps [`Uncertainty::Absent`] for a context that
//! states none.

use scx_p21::Lookup;
pub use scx_p21::units::{MissingUnits, UnitsFault};
use scx_p21::units::{UndefinedPrefix, UnitKind, Units, context};

/// A context's distance uncertainty.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Uncertainty {
    /// The context names none that reads as finite and positive, or only in units of their own
    /// whose size does not read. SP2 takes the document's
    /// resolution.
    Absent,
    /// The context's `UNCERTAINTY_MEASURE_WITH_UNIT`, in millimetres: its value times the factor
    /// of its unit (the context's length unit when it names none). Where a context lists
    /// several, the largest: the file's stated accuracy is the coarsest it claims.
    Stated(f64),
}

/// A representation context's units and uncertainty, with what was assumed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Resolved {
    /// Millimetres per file length unit, radians per file plane angle unit. A part that
    /// [`Resolved::assumed`] marks is the caller's assumption, not the file's.
    pub units: Units,
    /// Which of the two units the caller assumed because the file names none.
    pub assumed: MissingUnits,
    /// Which of the two are read as if an SI prefix STEP does not define were not there: their
    /// size is a guess, solidcore's, and not the file's
    /// ([`scx_p21::units::Context::undefined_prefixes`] names the unit and the prefix).
    pub guessed: MissingUnits,
    /// The context's uncertainty.
    pub uncertainty: Uncertainty,
    /// The context lists several different uncertainties, so [`Uncertainty::Stated`] is the
    /// largest.
    pub several_uncertainties: bool,
}

/// Resolve the context `context` (`None`: the representation names none). `assume` supplies
/// the units the file leaves out; with `None`, a missing unit is [`UnitsFault::Missing`].
/// A unit a file names that cannot be read (a conversion to an unreadable unit) counts as
/// not named, and one with an SI prefix STEP does not define is read as unprefixed
/// ([`Resolved::guessed`]). What is left out beside the units used, an unreadable unit or
/// uncertainty, is not said here: [`scx_p21::units::context`] lists it.
///
/// # Errors
/// [`UnitsFault`]: a unit missing and not assumed, or two different units of one kind.
pub fn resolve(
    ex: &impl Lookup,
    context_id: Option<u64>,
    assume: Option<Units>,
) -> Result<Resolved, UnitsFault> {
    resolve_noting(ex, context_id, assume).map(|(r, _)| r)
}

/// What a context names and [`resolve`] cannot read as written, for the read's warnings.
pub(crate) struct Unreadable {
    /// The units read as if their undefined SI prefix were not there
    /// ([`scx_p21::units::Context::undefined_prefixes`]).
    pub prefixes: Vec<UndefinedPrefix>,
    /// The length and plane angle units ([`scx_p21::units::Context::unreadable`]).
    pub units: Vec<(UnitKind, u64)>,
    /// The uncertainties ([`scx_p21::units::Context::unreadable_distances`]).
    pub uncertainties: Vec<u64>,
}

/// [`resolve`], with what it could not read.
pub(crate) fn resolve_noting(
    ex: &impl Lookup,
    context_id: Option<u64>,
    assume: Option<Units>,
) -> Result<(Resolved, Unreadable), UnitsFault> {
    let c = context_id.map_or_else(Default::default, |id| context(ex, id));
    let (units, assumed) = c.units(assume)?;
    let u = c.uncertainty(units.len);
    let guessed = |kind| c.undefined_prefixes.iter().any(|p| p.kind == kind);
    let resolved = Resolved {
        units,
        assumed,
        guessed: MissingUnits {
            length: guessed(UnitKind::Length),
            angle: guessed(UnitKind::Angle),
        },
        uncertainty: u.largest.map_or(Uncertainty::Absent, Uncertainty::Stated),
        several_uncertainties: u.several,
    };
    let unreadable = Unreadable {
        prefixes: c.undefined_prefixes,
        units: c.unreadable,
        uncertainties: c.unreadable_distances,
    };
    Ok((resolved, unreadable))
}

/// The value `v` of a figure in a unit of `size` millimetres (or radians, square millimetres, ...);
/// `None` where the product is no figure: not finite, or 0 for a value that is not.
pub(crate) fn scaled(v: f64, size: f64) -> Option<f64> {
    let x = v * size;
    (x.is_finite() && (x == 0.0) == (v == 0.0)).then_some(x)
}

/// Whether `units` can be assumed: both factors finite and positive.
pub(crate) fn assumable(units: Units) -> bool {
    let size = |f: f64| f.is_finite() && f > 0.0;
    size(units.len) && size(units.ang)
}
