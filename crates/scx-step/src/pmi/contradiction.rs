// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! What a tolerance or a datum reference may not say at once. The STEP reader and writer ask the
//! same, so a tolerance that was read is one that can be written.

use core::fmt;

use super::datum::DatumRef;
use super::datum_modifier::{DatumModifier, DatumValue};
use super::losses::MAX_TEXT;
use super::modifier::{ToleranceModifier, is_word};
use super::per_unit::PerUnit;
use super::tolerance::Tolerance;
use super::zone::{AffectedPlane, Zone, ZoneDirection};

/// Two things that exclude each other, or a value that is none.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Contradiction {
    /// Ⓜ and Ⓛ on one tolerance or one datum reference.
    MaximumAndLeast,
    /// One modifier twice: they are a set.
    RepeatedModifier,
    /// An `Other` modifier whose word is no enumeration word, is one of the table, or has more
    /// than 200 characters, which the reader does not keep.
    NotAWord,
    /// The value of a datum reference's modifier is not a positive length.
    DatumModifierValue,
    /// An upper limit of a tolerance with neither Ⓜ nor Ⓛ (AP242
    /// `geometric_tolerance_with_maximum_tolerance` WR1).
    LimitWithoutMaterial,
    /// An upper limit that is not above the value (WR2).
    LimitNotAboveValue,
    /// A unit whose length or angle is not positive and finite.
    PerUnitSize,
    /// A spherical unit area without an oriented zone on this tolerance (WR5).
    SphericalZone,
    /// The shift of an unequally disposed zone is not finite.
    Disposition,
    /// A projected zone whose length is not positive.
    ProjectionLength,
    /// The offset of a projected zone is not finite.
    ProjectionOffset,
    /// A zone angle is not finite.
    ZoneAngle,
    /// A direction or orientation without its datum system.
    ZoneDatum,
    /// A line of an affected plane that is not finite or has no length.
    AffectedLine,
    /// A projected or a non-uniform zone, or one by an affected plane, on a [`Zone::Width`]:
    /// they are said of a zone, so its form must be named, if only as [`Zone::Unknown`].
    ZoneNotNamed,
    /// A zone that is not uniform with a form of another name: AP242's rule
    /// `non_uniform_zone_definition_constraint` has it on [`Zone::NonUniform`] alone.
    NonUniformForm,
    /// A [`Zone::Named`] with no name, with one of the table's, or with one of more than 200
    /// bytes, which the reader does not keep.
    ZoneName,
    /// [`Tolerance::element_sizes`] that do not add up to the items, have an element without one,
    /// or stand beside no modifier that takes elements one by one.
    ElementSizes,
}

impl Contradiction {
    /// Its stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::MaximumAndLeast => "pmi_maximum_and_least",
            Self::RepeatedModifier => "pmi_repeated_modifier",
            Self::NotAWord => "pmi_not_a_word",
            Self::DatumModifierValue => "pmi_datum_modifier_value",
            Self::LimitWithoutMaterial => "pmi_limit_without_material",
            Self::LimitNotAboveValue => "pmi_limit_not_above_value",
            Self::PerUnitSize => "pmi_per_unit_size",
            Self::SphericalZone => "pmi_spherical_zone",
            Self::Disposition => "pmi_disposition",
            Self::ProjectionLength => "pmi_projection_length",
            Self::ProjectionOffset => "pmi_projection_offset",
            Self::ZoneAngle => "pmi_zone_angle",
            Self::ZoneDatum => "pmi_zone_datum",
            Self::AffectedLine => "pmi_affected_line",
            Self::ZoneNotNamed => "pmi_zone_not_named",
            Self::NonUniformForm => "pmi_non_uniform_form",
            Self::ZoneName => "pmi_zone_name",
            Self::ElementSizes => "pmi_element_sizes",
        }
    }
}

impl fmt::Display for Contradiction {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::MaximumAndLeast => "maximum and least material at once",
            Self::RepeatedModifier => "one modifier twice",
            Self::NotAWord => "a modifier's word is not one of its own",
            Self::DatumModifierValue => "a datum modifier's value is not a positive length",
            Self::LimitWithoutMaterial => "an upper limit needs maximum or least material",
            Self::LimitNotAboveValue => "the upper limit is not above the value",
            Self::PerUnitSize => "a unit's size is not a positive finite length or angle",
            Self::SphericalZone => "a spherical unit area needs an oriented zone on this tolerance",
            Self::Disposition => "the shift of an unequally disposed zone is not finite",
            Self::ProjectionLength => "a projected zone's length is not positive",
            Self::ProjectionOffset => "a projected zone's offset is not finite",
            Self::ZoneAngle => "a zone angle is not finite",
            Self::ZoneDatum => "a directed or oriented zone needs a datum system",
            Self::AffectedLine => "an affected plane's line has no length",
            Self::ZoneNotNamed => "what is said of a zone needs its form",
            Self::NonUniformForm => "a zone that is not uniform has a form of another name",
            Self::ZoneName => "a zone's name is not one of its own",
            Self::ElementSizes => "the sizes of its elements are not those of its items",
        })
    }
}

fn is_size(v: f64) -> bool {
    v.is_finite() && v > 0.0
}

/// Whether one of `list` is in it twice. The lists are short: a table's at most, unless a
/// caller makes a longer one.
fn repeats<T: PartialEq>(list: &[T]) -> bool {
    list.iter()
        .enumerate()
        .any(|(k, m)| list.iter().skip(k + 1).any(|n| n == m))
}

impl DatumRef {
    /// What its modifiers may not say at once, if they do.
    #[must_use]
    pub fn contradiction(&self) -> Option<Contradiction> {
        datum_modifiers(&self.modifiers)
    }
}

/// A common datum and each of its elements have separate sets of modifiers.
fn datum_modifiers(m: &[DatumModifier]) -> Option<Contradiction> {
    if m.contains(&DatumModifier::MaximumMaterial) && m.contains(&DatumModifier::LeastMaterial) {
        return Some(Contradiction::MaximumAndLeast);
    }
    let own = |m: &DatumModifier| match m {
        DatumModifier::Other(w) => {
            is_word(w) && matches!(DatumModifier::of(w), DatumModifier::Other(_))
        }
        DatumModifier::Valued {
            kind: DatumValue::Other(w),
            ..
        } => is_word(w) && matches!(DatumValue::of(w), DatumValue::Other(_)),
        _ => true,
    };
    if !m.iter().all(own) {
        return Some(Contradiction::NotAWord);
    }
    let sized = |m: &DatumModifier| match m {
        DatumModifier::Valued { value_mm, .. } => is_size(*value_mm),
        _ => true,
    };
    if !m.iter().all(sized) {
        return Some(Contradiction::DatumModifierValue);
    }
    repeats(m).then_some(Contradiction::RepeatedModifier)
}

impl<I> Tolerance<I> {
    /// What this frame may not say at once, if it does, its datum references included. The
    /// frames below it are their own.
    #[must_use]
    pub fn contradiction(&self) -> Option<Contradiction> {
        let m = &self.modifiers;
        let has = |x: ToleranceModifier| m.contains(&x);
        let (most, least) = (
            has(ToleranceModifier::MaximumMaterial),
            has(ToleranceModifier::LeastMaterial),
        );
        let own = |m: &ToleranceModifier| match m {
            ToleranceModifier::Other(w) => {
                is_word(w) && matches!(ToleranceModifier::of(w), ToleranceModifier::Other(_))
            }
            _ => true,
        };
        let line = |p: &AffectedPlane| match p {
            AffectedPlane::Plane(_) => true,
            AffectedPlane::Line { from, to } => {
                from.iter().chain(to).all(|v| v.is_finite()) && from != to
            }
        };
        let with_datum = self.zone_with_datum.as_ref();
        let bad_angle = with_datum.is_some_and(
            |z| matches!(z.direction, ZoneDirection::OrientedAngular(v) if !v.is_finite()),
        );
        let of_a_zone = self.non_uniform
            || with_datum.is_some()
            || !self.projected.is_empty()
            || !self.runout.is_empty()
            || !self.affected_planes.is_empty();
        let sizes = self.per_unit.map(PerUnit::sizes);
        let found = [
            (most && least, Contradiction::MaximumAndLeast),
            (
                bad_angle || self.runout.iter().any(|r| !r.angle_rad.is_finite()),
                Contradiction::ZoneAngle,
            ),
            (
                with_datum.is_some_and(|z| z.datums.is_empty()),
                Contradiction::ZoneDatum,
            ),
            (!m.iter().all(own), Contradiction::NotAWord),
            (repeats(m), Contradiction::RepeatedModifier),
            (
                self.upper_limit_mm.is_some() && !(most || least),
                Contradiction::LimitWithoutMaterial,
            ),
            (
                self.upper_limit_mm
                    .is_some_and(|v| !(v.is_finite() && v > self.value_mm)),
                Contradiction::LimitNotAboveValue,
            ),
            (
                sizes.is_some_and(|(a, b)| !(is_size(a) && b.is_none_or(is_size))),
                Contradiction::PerUnitSize,
            ),
            (
                self.per_unit.is_some_and(|u| !u.fits_zone(with_datum)),
                Contradiction::SphericalZone,
            ),
            (
                self.unequal_mm.is_some_and(|v| !v.is_finite()),
                Contradiction::Disposition,
            ),
            (
                !self.projected.iter().all(|p| is_size(p.length_mm)),
                Contradiction::ProjectionLength,
            ),
            (
                self.projected
                    .iter()
                    .any(|p| p.offset_mm.is_some_and(|v| !v.is_finite())),
                Contradiction::ProjectionOffset,
            ),
            (
                !self.affected_planes.iter().all(line),
                Contradiction::AffectedLine,
            ),
            (
                of_a_zone && self.zone == Zone::Width,
                Contradiction::ZoneNotNamed,
            ),
            (
                self.non_uniform && self.zone != Zone::NonUniform,
                Contradiction::NonUniformForm,
            ),
            (
                matches!(&self.zone, Zone::Named(n) if n.len() > MAX_TEXT || Zone::of(n) != self.zone),
                Contradiction::ZoneName,
            ),
            (
                !self.element_sizes.is_empty() && !self.has_whole_elements(),
                Contradiction::ElementSizes,
            ),
        ];
        found.iter().find(|f| f.0).map(|f| f.1).or_else(|| {
            self.compartments().find_map(|c| {
                datum_modifiers(&c.modifiers)
                    .or_else(|| c.references.iter().find_map(DatumRef::contradiction))
            })
        })
    }
}
