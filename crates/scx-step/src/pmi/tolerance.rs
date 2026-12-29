// Written for solidcorex (docs/research/100-step-pmi.md). Ported from SolidCraft's STEP PMI
// adapter (`kernel-solidcore` `step_out/pmi.rs` and `step_in/pmi.rs`). Apache-2.0.
//! Geometric tolerances: their kinds and the frames of a composite one. Zones and modifiers are
//! in modules of their own.

use super::datum::{Compartment, Material};
use super::filter::Filtration;
use super::modifier::ToleranceModifier;
use super::per_unit::PerUnit;
use super::zone::{AffectedPlane, Projection, Runout, RunoutReference, Zone, ZoneWithDatum};

/// The kind of a geometric tolerance.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(missing_docs)]
pub enum ToleranceKind {
    Straightness,
    Flatness,
    Roundness,
    Cylindricity,
    LineProfile,
    SurfaceProfile,
    Parallelism,
    Perpendicularity,
    Angularity,
    Position,
    Coaxiality,
    Concentricity,
    Symmetry,
    CircularRunout,
    TotalRunout,
}

const KINDS: [(ToleranceKind, &str); 15] = [
    (ToleranceKind::Straightness, "STRAIGHTNESS_TOLERANCE"),
    (ToleranceKind::Flatness, "FLATNESS_TOLERANCE"),
    (ToleranceKind::Roundness, "ROUNDNESS_TOLERANCE"),
    (ToleranceKind::Cylindricity, "CYLINDRICITY_TOLERANCE"),
    (ToleranceKind::LineProfile, "LINE_PROFILE_TOLERANCE"),
    (ToleranceKind::SurfaceProfile, "SURFACE_PROFILE_TOLERANCE"),
    (ToleranceKind::Parallelism, "PARALLELISM_TOLERANCE"),
    (
        ToleranceKind::Perpendicularity,
        "PERPENDICULARITY_TOLERANCE",
    ),
    (ToleranceKind::Angularity, "ANGULARITY_TOLERANCE"),
    (ToleranceKind::Position, "POSITION_TOLERANCE"),
    (ToleranceKind::Coaxiality, "COAXIALITY_TOLERANCE"),
    (ToleranceKind::Concentricity, "CONCENTRICITY_TOLERANCE"),
    (ToleranceKind::Symmetry, "SYMMETRY_TOLERANCE"),
    (ToleranceKind::CircularRunout, "CIRCULAR_RUNOUT_TOLERANCE"),
    (ToleranceKind::TotalRunout, "TOTAL_RUNOUT_TOLERANCE"),
];

impl ToleranceKind {
    /// Its entity.
    #[must_use]
    pub fn entity(self) -> &'static str {
        KINDS
            .iter()
            .find(|k| k.0 == self)
            .map_or("GEOMETRIC_TOLERANCE", |k| k.1)
    }

    pub(crate) fn of(entity: &str) -> Option<Self> {
        KINDS.iter().find(|k| k.1 == entity).map(|k| k.0)
    }

    /// Whether its entity is a `GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE`: one to three datums.
    #[must_use]
    pub const fn needs_datums(self) -> bool {
        matches!(
            self,
            Self::Parallelism
                | Self::Perpendicularity
                | Self::Angularity
                | Self::Coaxiality
                | Self::Concentricity
                | Self::Symmetry
                | Self::CircularRunout
                | Self::TotalRunout
        )
    }

    /// Whether it is a form tolerance, which has no datum (RP 4.1 Table 12).
    #[must_use]
    pub const fn takes_no_datums(self) -> bool {
        matches!(
            self,
            Self::Straightness | Self::Flatness | Self::Roundness | Self::Cylindricity
        )
    }
}

/// A geometric tolerance.
#[derive(Clone, Debug, PartialEq)]
pub struct Tolerance<I> {
    /// Its kind.
    pub kind: ToleranceKind,
    /// Its name in the file (a frame's id, say); may be empty.
    pub name: String,
    /// The zone's size, mm, positive.
    pub value_mm: f64,
    /// The zone's shape.
    pub zone: Zone,
    /// The direction or orientation of the zone and the datum system it is relative to.
    pub zone_with_datum: Option<ZoneWithDatum>,
    /// Its zone's shape does not stay the same along the feature (RP 4.1 §6.9.2.3): said beside
    /// the form [`Zone::NonUniform`], and with no other.
    pub non_uniform: bool,
    /// Its projected zones (Ⓟ, RP 4.1 §6.9.2.2): one, or one for each hole of a pattern that
    /// projects from a feature of its own.
    pub projected: Vec<Projection<I>>,
    /// The runout definitions of this zone, in file order.
    pub runout: Vec<Runout<I>>,
    /// The intersection and orientation planes the zone lies by (RP 4.1 §6.9.2.1).
    pub affected_planes: Vec<AffectedPlane>,
    /// Its modifiers, each once: Ⓜ or Ⓛ, free state, tangent plane and the rest of RP 4.1
    /// Table 14.
    pub modifiers: Vec<ToleranceModifier>,
    /// The GPS filters of this frame alone, independent of the frames below it.
    pub filtration: Filtration,
    /// The unit the value holds for (RP 4.1 §6.9.6); none for the whole feature.
    pub per_unit: Option<PerUnit>,
    /// The shift of an unequally disposed zone (Ⓤ, RP 4.1 §6.9.4), mm: for ASME, the part of the
    /// zone outside the material.
    pub unequal_mm: Option<f64>,
    /// The most the value may grow to with Ⓜ or Ⓛ (`MAX`, RP 4.1 §6.9.5), mm.
    pub upper_limit_mm: Option<f64>,
    /// Primary, secondary and tertiary, as many as it has.
    pub datums: Vec<Compartment>,
    /// The toleranced items, at least one; none for a tolerance of the whole part
    /// ([`Pmi::overall`](super::Pmi::overall)).
    pub items: Vec<I>,
    /// How many of [`Self::items`] each element of the feature has, in their order, where a
    /// modifier takes the elements one by one (`EACH_RADIAL_ELEMENT`, `EACH_ELEMENT`,
    /// `INDIVIDUALLY`): two slots of two faces are `[2, 2]`. Empty where each item is an element
    /// of its own, and with any other modifier. An item that two elements share is in the items of
    /// each.
    pub element_sizes: Vec<usize>,
    /// The frames below this one in a composite tolerance (RP 4.1 §6.9.9, ASME Y14.5 composite
    /// position and profile): each is related to this frame as its lower frame, with its own
    /// items, datums and value. A chain of three frames is nested: the middle frame's `lower`
    /// holds the bottom one. Each frame is a geometric tolerance of its own and counts as one.
    pub lower: Vec<Tolerance<I>>,
}

impl<I> Tolerance<I> {
    /// A tolerance of `items` with a plain width as its zone and nothing else, to add to:
    /// `Tolerance { zone: Zone::Diameter, ..Tolerance::new(kind, 0.1, items) }`.
    #[must_use]
    pub const fn new(kind: ToleranceKind, value_mm: f64, items: Vec<I>) -> Self {
        Self {
            kind,
            name: String::new(),
            value_mm,
            zone: Zone::Width,
            zone_with_datum: None,
            non_uniform: false,
            projected: Vec::new(),
            runout: Vec::new(),
            affected_planes: Vec::new(),
            modifiers: Vec::new(),
            filtration: Filtration::None,
            per_unit: None,
            unequal_mm: None,
            upper_limit_mm: None,
            datums: Vec::new(),
            items,
            element_sizes: Vec::new(),
            lower: Vec::new(),
        }
    }

    /// The elements that a modifier takes one by one ([`Self::element_sizes`]); with no such
    /// modifier, all items as one. Sizes that are not those of the items count as none.
    #[must_use]
    pub fn elements(&self) -> Vec<&[I]> {
        self.elements_of(&self.items)
    }

    /// Its items, or `rest` where it has none.
    pub(crate) fn items_or<'a>(&'a self, rest: &'a [I]) -> &'a [I] {
        if self.items.is_empty() {
            rest
        } else {
            &self.items
        }
    }

    /// [`Self::elements`] of `items`, its own or those it is on where it has none.
    pub(crate) fn elements_of<'a>(&self, items: &'a [I]) -> Vec<&'a [I]> {
        if !self.modifiers.iter().any(ToleranceModifier::one_by_one) {
            return vec![items];
        }
        self.members(items)
    }

    /// `items` ([`Self::items_or`]) in its elements, each alone where it does not say them: the
    /// members of a group the tolerance is on.
    pub(crate) fn members<'a>(&self, items: &'a [I]) -> Vec<&'a [I]> {
        if self.items.is_empty() || !self.has_whole_elements() {
            return items.chunks(1).collect();
        }
        let mut left = items;
        let element = |&n: &usize| {
            let (element, rest) = left.split_at_checked(n)?;
            left = rest;
            Some(element)
        };
        self.element_sizes.iter().map_while(element).collect()
    }

    /// Whether [`Self::element_sizes`] say of every item which element it is of, and of no
    /// element without one.
    pub(super) fn has_whole_elements(&self) -> bool {
        let mut sizes = self.element_sizes.iter();
        let sum = sizes.try_fold(0_usize, |sum, n| sum.checked_add(*n).filter(|_| *n > 0));
        sum == Some(self.items.len()) && self.modifiers.iter().any(ToleranceModifier::one_by_one)
    }

    /// All datum dependencies, with the zone's after the frame's.
    pub(crate) fn compartments(&self) -> impl Iterator<Item = &Compartment> {
        let zone = self.zone_with_datum.iter().flat_map(|z| &z.datums);
        self.datums.iter().chain(zone)
    }

    /// Its material modifier, the first if it has both.
    #[must_use]
    pub fn material(&self) -> Option<Material> {
        self.modifiers.iter().find_map(ToleranceModifier::material)
    }

    /// This frame and every frame below it, each frame before the frames below it.
    #[must_use]
    pub fn frames(&self) -> Vec<&Self> {
        let mut out = vec![self];
        let mut k = 0;
        // A flat sweep, so a deep chain costs no recursion here.
        while let Some(at) = out.get(k).copied() {
            out.extend(at.lower.iter());
            k += 1;
        }
        out
    }
}

impl<I> Tolerance<I> {
    /// This frame and the frames below it with each item replaced by what `all` makes of it;
    /// refused with the first item `all` refuses.
    pub(super) fn map<J, X>(
        &self,
        all: &mut impl FnMut(&[I]) -> Result<Vec<J>, X>,
    ) -> Result<Tolerance<J>, X> {
        // An item may become several: they stay one element. One that becomes none is no element.
        let mut items = Vec::new();
        let mut element_sizes = Vec::new();
        for element in self.elements() {
            let element = all(element)?;
            if !element.is_empty() {
                element_sizes.push(element.len());
            }
            items.extend(element);
        }
        let one_by_one = self.modifiers.iter().any(ToleranceModifier::one_by_one);
        if !self.element_sizes.is_empty() && !self.has_whole_elements() {
            element_sizes.clone_from(&self.element_sizes);
        } else if !one_by_one || element_sizes.iter().all(|n| *n == 1) {
            element_sizes.clear();
        }
        Ok(Tolerance {
            kind: self.kind,
            name: self.name.clone(),
            value_mm: self.value_mm,
            zone: self.zone.clone(),
            zone_with_datum: self.zone_with_datum.clone(),
            non_uniform: self.non_uniform,
            projected: self
                .projected
                .iter()
                .map(|p| {
                    Ok(Projection {
                        length_mm: p.length_mm,
                        offset_mm: p.offset_mm,
                        from: all(&p.from)?,
                    })
                })
                .collect::<Result<_, _>>()?,
            runout: self
                .runout
                .iter()
                .map(|r| {
                    let reference = match &r.reference {
                        Some(d) => Some(RunoutReference {
                            name: d.name.clone(),
                            description: d.description.clone(),
                            relating: all(&d.relating)?,
                            related: all(&d.related)?,
                        }),
                        None => None,
                    };
                    Ok(Runout {
                        angle_rad: r.angle_rad,
                        reference,
                    })
                })
                .collect::<Result<_, X>>()?,
            affected_planes: self.affected_planes.clone(),
            modifiers: self.modifiers.clone(),
            filtration: self.filtration.clone(),
            per_unit: self.per_unit,
            unequal_mm: self.unequal_mm,
            upper_limit_mm: self.upper_limit_mm,
            datums: self.datums.clone(),
            items,
            element_sizes,
            lower: self
                .lower
                .iter()
                .map(|l| l.map(&mut *all))
                .collect::<Result<_, _>>()?,
        })
    }
}
