// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! What a record holds of a geometric tolerance beside its kind, value and datums (CAx-IF
//! recommended practice 4.1, RP 4.1): its modifiers and those of its datum references (§6.9.3,
//! §6.9.7), its zone with its projections and planes (§6.9.2), and its unit, shift and upper limit
//! (§6.9.4-6).
//!
//! Each function gives what a record holds of it. [`losses`](super::losses) asks the same
//! functions and names the rest, so what is neither held nor named cannot be. What contradicts
//! itself is not held whole: of Ⓜ and Ⓛ the first, no upper limit without either. So a tolerance
//! that was read has no [`Contradiction`](super::Contradiction) and can be written.

use std::collections::BTreeSet;

use scx_p21::exchange::{Instance, Param};

use super::held_zone::ContextUnits;
use super::losses::{
    MAX_TEXT, Room, defined_zone, members, modifiers, reference, representation, word,
};
use super::modifier::is_word;
use super::{
    AffectedPlane, DatumModifier, DatumValue, FileItem, PerUnit, Projection, Reader, Skip,
    ToleranceModifier, UnitSize, Why, Zone,
};

/// The most modifiers, projections and planes one record holds, more than the tables have: a
/// file's records share datum systems and zones, so without a bound it could ask for the product
/// of two of its counts.
pub(crate) const MAX_HELD: usize = 64;

/// A bare enumeration is accepted in either list. A typed one must name the enumeration
/// of its own attribute, even when both enumerations have the same word.
#[derive(Default)]
pub(super) struct ModifierWord<'a> {
    pub(super) word: &'a str,
    pub(super) wrong_type: Option<&'a str>,
}

impl<'a> ModifierWord<'a> {
    fn read(modifier: &'a Param, expected: &[&str]) -> Self {
        let Some(word) = word(modifier) else {
            return Self::default();
        };
        let wrong_type = match modifier {
            Param::Typed { name, .. } if !expected.contains(&name.as_str()) => Some(name.as_str()),
            _ => None,
        };
        Self { word, wrong_type }
    }

    pub(super) fn tolerance(m: &'a Param) -> Self {
        Self::read(m, &["GEOMETRIC_TOLERANCE_MODIFIER"])
    }

    /// The attribute is a select, `DATUM_REFERENCE_MODIFIER`. Its values are written by the type
    /// chosen, but a file that gives the select's own name names this attribute and no other.
    pub(super) fn datum(m: &'a Param) -> Self {
        let own = [
            "SIMPLE_DATUM_REFERENCE_MODIFIER",
            "DATUM_REFERENCE_MODIFIER",
        ];
        Self::read(m, &own)
    }

    pub(super) fn valued(v: &'a Instance) -> Self {
        let Some(kind) = v.params().first() else {
            return Self::default();
        };
        Self::read(kind, &["DATUM_REFERENCE_MODIFIER_TYPE"])
    }

    fn held(self) -> Option<&'a str> {
        (self.wrong_type.is_none() && is_word(self.word)).then_some(self.word)
    }
}

/// The modifiers the record of the tolerance `e` holds: those of its first [`MAX_HELD`] that have
/// a word, each once, a word of no table as it is; of Ⓜ and Ⓛ the first.
pub(super) fn held_modifiers(e: &Instance) -> Vec<ToleranceModifier> {
    let mut out: Vec<ToleranceModifier> = Vec::new();
    let words = modifiers(e)
        .iter()
        .take(MAX_HELD)
        .map(ModifierWord::tolerance);
    for m in words.filter_map(ModifierWord::held) {
        let m = ToleranceModifier::of(m);
        let second = m.material().is_some() && out.iter().any(|o| o.material().is_some());
        if !second && !out.contains(&m) {
            out.push(m);
        }
    }
    out
}

/// The `PROJECTED_ZONE_DEFINITION` attributes of `e`, its feature and its length, simple or
/// complex; none for any other entity.
pub(super) fn projection_params(e: &Instance) -> Option<&[Param]> {
    if e.is_complex() {
        return e.record("PROJECTED_ZONE_DEFINITION");
    }
    matches!(
        e.name(),
        "PROJECTED_ZONE_DEFINITION" | "PROJECTED_ZONE_DEFINITION_WITH_OFFSET"
    )
    .then(|| e.params().get(2..))
    .flatten()
}

/// The shape aspect the tolerance `e` is on, or the part's shape.
pub(super) fn toleranced(e: &Instance) -> Option<u64> {
    let own = e.record("GEOMETRIC_TOLERANCE");
    own.unwrap_or_else(|| e.params()).get(3)?.as_ref_id()
}

impl Reader<'_> {
    /// A positive length in mm.
    fn size(&self, p: Option<&Param>) -> Option<f64> {
        self.length(p).filter(|v| *v > 0.0)
    }

    /// Only this entity carries a datum modifier's kind and length.
    pub(super) fn valued_modifier(&self, m: &Param) -> Option<&Instance> {
        self.find(m.as_ref_id()?)
            .filter(|v| v.name() == "DATUM_REFERENCE_MODIFIER_WITH_VALUE")
    }

    /// The modifier `m` of a datum reference, where a record can hold it: a word, or a kind and
    /// its positive value.
    pub(super) fn datum_modifier(&self, m: &Param) -> Option<DatumModifier> {
        let Some(v) = self.valued_modifier(m) else {
            return ModifierWord::datum(m).held().map(DatumModifier::of);
        };
        Some(DatumModifier::Valued {
            kind: DatumValue::of(ModifierWord::valued(v).held()?),
            value_mm: self.size(v.params().get(1))?,
        })
    }

    /// The modifiers a record holds of the datum reference compartment or element `e`.
    /// They are looked at each time: [`Reader::looked_at`] has how many.
    pub(super) fn held_datum_modifiers(&self, e: &Instance) -> Vec<DatumModifier> {
        let mut out: Vec<DatumModifier> = Vec::new();
        for m in members(reference(e).get(1)).iter().take(MAX_HELD) {
            if let Some(m) = self.datum_modifier(m)
                && !(m.material().is_some() && out.iter().any(|o| o.material().is_some()))
                && !out.contains(&m)
            {
                out.push(m);
            }
        }
        out
    }

    /// How much of the datum reference compartment or element `e`, which names the datum
    /// `letters`, a record copies: itself, its modifiers and its letters, which may be long.
    pub(super) fn looked_at(e: &Instance, letters: &str) -> usize {
        let modifiers = members(reference(e).get(1)).len().min(MAX_HELD);
        1 + modifiers + letters.len() / MAX_TEXT
    }

    /// A size of an area. [`Self::measure`] checks the typed value against its unit, and those two say
    /// what it is. An entity that names a kind of measure too has to name that one.
    fn area_size(&self, p: &Param) -> Option<UnitSize> {
        let id = p.as_ref_id()?;
        let (v, _, angular) = self.measure(id).ok()?;
        let agrees = |name: &str| match name.strip_suffix("_MEASURE_WITH_UNIT") {
            Some("LENGTH" | "POSITIVE_LENGTH") => !angular,
            Some("PLANE_ANGLE" | "POSITIVE_PLANE_ANGLE") => angular,
            Some(_) => false,
            None => true,
        };
        let names = self.find(id)?.records().iter().map(|r| r.name.as_str());
        if !names.into_iter().all(agrees) || !v.is_finite() || v <= 0.0 {
            return None;
        }
        Some(if angular {
            UnitSize::Angle(v)
        } else {
            UnitSize::Length(v)
        })
    }

    /// The unit the value of the tolerance `e` holds for; none for no unit, and for one that
    /// cannot be read whole.
    pub(super) fn per_unit(&self, e: &Instance) -> Option<PerUnit> {
        let unit = e.record("GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT")?;
        let Some(area) = e.record("GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT") else {
            return self.size(unit.first()).map(PerUnit::Length);
        };
        let [first] = unit else { return None };
        // Only a circle or square can have no second size, as checked by from_area.
        let (kind, second) = match area {
            [kind] | [kind, Param::Unset | Param::Derived] => (kind, None),
            [kind, p] => (kind, Some(self.area_size(p)?)),
            _ => return None,
        };
        PerUnit::from_area(kind.as_enum()?, self.area_size(first)?, second)
    }

    /// The shift of the unequally disposed zone of the tolerance `e`.
    pub(super) fn unequal(&self, e: &Instance) -> Option<f64> {
        self.length(e.record("UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE")?.first())
    }

    /// The upper limit of the value of the tolerance `e`, where that has a material condition and
    /// is below it (`geometric_tolerance_with_maximum_tolerance` WR1, WR2).
    pub(super) fn upper_limit(&self, e: &Instance) -> Option<f64> {
        let limit = e.record("GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE")?;
        let limit = self.length(limit.first())?;
        let value = self.length(e.record("GEOMETRIC_TOLERANCE")?.get(2))?;
        let mut held = held_modifiers(e).into_iter();
        (limit > value && held.any(|m| m.material().is_some())).then_some(limit)
    }

    /// The items of the shape aspect `feature` the tolerance `e` is on, and how many of them each of
    /// its elements has where a modifier takes those one by one (`Tolerance::element_sizes`): the elements are the components of a group, each with
    /// all its items, and any other feature is one.
    pub(super) fn by_element(
        &self,
        e: &Instance,
        feature: u64,
        room: &mut Room,
    ) -> Why<(Vec<FileItem>, Vec<usize>)> {
        if !held_modifiers(e).iter().any(ToleranceModifier::one_by_one) {
            return Ok((self.items(feature, room)?, Vec::new()));
        }
        let group = self.get(feature)?.has("COMPOSITE_GROUP_SHAPE_ASPECT");
        let (mut items, mut sizes) = (Vec::new(), Vec::new());
        if group && !self.usages.contains_key(&feature) {
            let mut seen = BTreeSet::new();
            for element in self.components_within(feature, room)? {
                if seen.insert(element) {
                    let element = self.items(element, room)?;
                    sizes.push(element.len());
                    items.extend(element);
                }
            }
            if items.is_empty() {
                return Err(Skip::NoItems);
            }
        } else {
            items = self.items(feature, room)?;
            sizes.push(items.len());
        }
        if sizes.iter().all(|n| *n == 1) {
            sizes.clear();
        }
        Ok((items, sizes))
    }

    /// The last zone of this tolerance. A spherical area needs its oriented zone
    /// even if a plain zone follows it. The other zones still go to the losses.
    pub(super) fn held_zone(&self, id: u64) -> Option<u64> {
        let zones = self.zones.get(&id)?;
        if zones.len() > 1
            && self
                .find(id)?
                .record("GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT")
                .and_then(|a| a.first()?.as_enum())
                == Some("SPHERICAL")
            && let Some(&oriented) = zones.iter().rev().find(|&&z| {
                self.find(z)
                    .is_some_and(|e| e.has("ORIENTED_TOLERANCE_ZONE"))
            })
        {
            return Some(oriented);
        }
        zones.last().copied()
    }

    /// The shape of the `TOLERANCE_ZONE` `zone`; none where it leads to no form, to one that
    /// gives no name, or to a longer name than is kept.
    pub(super) fn form(&self, zone: u64) -> Option<Zone> {
        self.form_name(zone)
            .filter(|n| n.len() <= MAX_TEXT)
            .map(Zone::of)
    }

    /// The definitions of the `TOLERANCE_ZONE` `zone`, in file order.
    pub(super) fn zone_definitions(&self, zone: u64) -> &[u64] {
        self.definitions.get(&zone).map_or(&[], Vec::as_slice)
    }

    /// Whether a definition of `zone` says that it is not uniform, beside a form that says so too
    /// (the one AP242's rule `non_uniform_zone_definition_constraint` has it on).
    pub(super) fn non_uniform(&self, zone: u64) -> bool {
        self.form(zone) == Some(Zone::NonUniform)
            && self
                .zone_definitions(zone)
                .iter()
                .take(MAX_HELD)
                .filter_map(|d| self.find(*d))
                .any(|e| e.has("NON_UNIFORM_ZONE_DEFINITION"))
    }

    /// The offset is a length in its own unit, independent of the positive projected length.
    pub(super) fn projection_offset(&self, e: &Instance) -> Option<f64> {
        let own = e.record("PROJECTED_ZONE_DEFINITION_WITH_OFFSET")?;
        let offset = if e.is_complex() { own } else { own.get(4..)? };
        let [value] = offset else {
            return None;
        };
        let m = self.find(value.as_ref_id()?)?;
        if !m.has("LENGTH_MEASURE_WITH_UNIT") || m.has("PLANE_ANGLE_MEASURE_WITH_UNIT") {
            return None;
        }
        self.length(Some(value))
    }

    /// The projections of `zone` a record holds, by their definitions: those with a length and a
    /// feature that is read whole or names nothing at all. At most `left` aspects and items of
    /// their features are looked at.
    pub(super) fn projections(
        &self,
        zone: u64,
        left: &mut usize,
    ) -> Vec<(u64, Projection<FileItem>)> {
        let mut read = |d: u64| {
            let e = self.find(d).filter(|e| defined_zone(e) == Some(zone))?;
            let p = projection_params(e)?;
            let length_mm = self.size(p.get(1))?;
            let from = self.items_or_nothing(p.first()?.as_ref_id()?, left).ok()?;
            let projection = Projection {
                length_mm,
                offset_mm: self.projection_offset(e),
                from,
            };
            Some((d, projection))
        };
        let definitions = self.zone_definitions(zone).iter();
        definitions
            .take(MAX_HELD)
            .filter_map(|&d| read(d))
            .collect()
    }

    /// The planes `zone` lies by that a record holds, by their shape aspects: those given as a
    /// placement or as a line of two points. `units` has those of the contexts met before.
    pub(super) fn affected_planes(
        &self,
        zone: u64,
        units: &mut ContextUnits,
    ) -> Vec<(u64, AffectedPlane)> {
        let planes = self.planes.get(&zone).map_or(&[][..], Vec::as_slice).iter();
        planes
            .take(MAX_HELD)
            .filter_map(|&aspect| Some((aspect, self.affected_plane(aspect, units)?)))
            .collect()
    }

    fn affected_plane(&self, aspect: u64, units: &mut ContextUnits) -> Option<AffectedPlane> {
        let [item] = self.usages.get(&aspect)?.as_slice() else {
            return None;
        };
        let rep = self.find(*self.representations.get(&aspect)?.first()?)?;
        let context = representation(rep).get(2).and_then(Param::as_ref_id);
        let resolve = || Some(crate::units::resolve(self.ex, context, None).ok()?.units);
        let units = (*units.entry(context).or_insert_with(resolve))?;
        let geometry = scx_p21::part42::read::Reader::new(self.ex, units);
        let e = self.find(*item)?;
        match e.name() {
            "AXIS2_PLACEMENT_3D" => {
                let placement = geometry.placement(*item).ok()?;
                crate::geom::frame(&placement).map(AffectedPlane::Plane)
            }
            "POLYLINE" => {
                let [from, to] = members(e.params().get(1)) else {
                    return None;
                };
                let point = |p: &Param| geometry.point(p.as_ref_id()?).ok();
                let (from, to) = (point(from)?, point(to)?);
                (from != to).then_some(AffectedPlane::Line { from, to })
            }
            _ => None,
        }
    }
}
