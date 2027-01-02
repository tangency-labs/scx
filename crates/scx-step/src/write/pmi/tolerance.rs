// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! What a geometric tolerance says beside its kind, value and datums, written: its modifiers,
//! unit, shift and upper limit as records of the tolerance itself, its zone with its projections
//! and planes as entities on it (CAx-IF recommended practice 4.1 §6.9.2-7). The reading is
//! `pmi/held.rs`. A tolerance with none of it is written as before.

use std::borrow::Cow;

use scx_num::frame::Frame;
use scx_p21::exchange::{Param, Record as P21Record};
use scx_p21::protocol::Ap242Edition;

use super::super::{axis_item, construction, geometry, p42, r, refs, s};
use super::records::Check;
use super::{E, Out, PmiCause, R, centre, logical, real};
use crate::pmi::{
    AffectedPlane, Compartment, DatumModifier, DatumRef, On, PerUnit, Record, Tolerance,
    ToleranceModifier, UnitSize, Zone, ZoneDirection,
};

/// Keep the modifier of `(A-B)(M)` distinct from that of `A-B(M)`.
pub(super) fn compartment_name(c: &Compartment) -> String {
    let name = c
        .references
        .iter()
        .map(|d| with_modifiers(d.letters.clone(), &d.modifiers))
        .collect::<Vec<_>>()
        .join("-");
    if c.modifiers.is_empty() {
        name
    } else {
        with_modifiers(format!("({name})"), &c.modifiers)
    }
}

/// Append the modifiers of one reference in parentheses.
fn with_modifiers(mut name: String, modifiers: &[DatumModifier]) -> String {
    for m in modifiers {
        let word = match m {
            DatumModifier::MaximumMaterial => "M".to_owned(),
            DatumModifier::LeastMaterial => "L".to_owned(),
            DatumModifier::Valued { kind, value_mm } => format!("{} {value_mm:?}", kind.word()),
            m => m.word().to_owned(),
        };
        name.push('(');
        name.push_str(&word);
        name.push(')');
    }
    name
}

/// The first edition of AP242 whose long form has every word the frame `t` is written with, the
/// frames below it aside (their long forms: docs/research/100-step-pmi.md, "The editions of
/// AP242").
///
/// - A modifier: edition 1's enumeration has 15 of the 34 of RP 4.1, edition 2's all, and edition 4
///   ten more. Every edition has the 22 of a datum reference and the four kinds of value. A word of
///   none is not written ([`unwritten`]).
/// - Ⓐ on a centre: edition 4's rule has it on a `CENTRE_OF_SYMMETRY`, those of editions 2 and 3
///   on the feature itself (`geometric_tolerance_with_modifiers` WR1).
/// - A zone form: the rule `tolerance_zone_form_name_constraint` lists ten names in edition 1 and
///   nine more from edition 2 on. One of no table is in no edition's list, so none is asked for.
pub(super) fn first(t: &Tolerance<On>) -> Ap242Edition {
    use Ap242Edition::{First, Fourth, Second};
    let written = t.modifiers.iter().filter(|m| m.in_an_edition());
    let modifiers = written.map(|m| match m {
        ToleranceModifier::ContinuousFeatures
        | ToleranceModifier::DerivedFeature
        | ToleranceModifier::EachElement
        | ToleranceModifier::Individually
        | ToleranceModifier::OffsetZone
        | ToleranceModifier::SeparateZones
        | ToleranceModifier::Stock
        | ToleranceModifier::UnspecifiedAngularOffset
        | ToleranceModifier::UnspecifiedLinearOffset
        | ToleranceModifier::VariableAngle => Fourth,
        ToleranceModifier::CircleA if centre::only(&t.items) => Fourth,
        ToleranceModifier::MaximumMaterial
        | ToleranceModifier::LeastMaterial
        | ToleranceModifier::Reciprocity
        | ToleranceModifier::AnyCrossSection
        | ToleranceModifier::FreeState
        | ToleranceModifier::CommonZone
        | ToleranceModifier::MinorDiameter
        | ToleranceModifier::MajorDiameter
        | ToleranceModifier::PitchDiameter
        | ToleranceModifier::LineElement
        | ToleranceModifier::NotConvex
        | ToleranceModifier::Statistical
        | ToleranceModifier::TangentPlane
        | ToleranceModifier::EachRadialElement
        | ToleranceModifier::SeparateRequirement => First,
        _ => Second,
    });
    let zone = match t.zone {
        Zone::WithinSphere
        | Zone::WithinCone
        | Zone::WithinComplexSurface
        | Zone::BetweenCirclesOnACone
        | Zone::BetweenEqualCircles
        | Zone::BetweenEquidistantLines
        | Zone::BetweenNonEquidistantLines
        | Zone::BetweenEquidistantPlanes
        | Zone::BetweenNonEquidistantPlanes => Second,
        _ => First,
    };
    let direction = match t.zone_with_datum.as_ref().map(|z| z.direction) {
        Some(ZoneDirection::DirectedAngular | ZoneDirection::SymmetricalTo) => Fourth,
        Some(_) => Second,
        None => First,
    };
    let unit = match t.per_unit {
        Some(PerUnit::Cylindrical { .. } | PerUnit::Spherical { .. }) => Second,
        _ => First,
    };
    modifiers.fold(zone.max(direction).max(unit), Ord::max)
}

/// The modifiers of `t` and the frames below it that no edition of AP242 has a word for, each with
/// the letters of the datum reference it is of: a file with one would be in no edition, whatever it
/// says, so the tolerance is written without them.
pub(super) fn unwritten(t: &Tolerance<On>) -> Vec<(Option<&str>, &str)> {
    let mut out = Vec::new();
    for t in t.frames() {
        let own = t.modifiers.iter().filter(|m| !m.in_an_edition());
        out.extend(own.map(|m| (None, m.word())));
        for c in t.compartments() {
            let common = c.modifiers.iter().filter(|m| !m.in_an_edition());
            out.extend(common.map(|m| (Some(""), m.word())));
            for d in &c.references {
                let of_datum = d.modifiers.iter().filter(|m| !m.in_an_edition());
                out.extend(of_datum.map(|m| (Some(d.letters.as_str()), m.word())));
            }
        }
    }
    out
}

/// The references `all` with the modifiers an edition has.
pub(super) fn as_written(all: &[Compartment]) -> Cow<'_, [Compartment]> {
    let known = |d: &DatumRef| d.modifiers.iter().all(DatumModifier::in_an_edition);
    if all.iter().all(|c| {
        c.modifiers.iter().all(DatumModifier::in_an_edition) && c.references.iter().all(known)
    }) {
        return Cow::Borrowed(all);
    }
    let mut all = all.to_vec();
    for c in &mut all {
        c.modifiers.retain(DatumModifier::in_an_edition);
        for d in &mut c.references {
            d.modifiers.retain(DatumModifier::in_an_edition);
        }
    }
    Cow::Owned(all)
}

/// What a frame is on.
#[derive(Clone, Copy)]
pub(super) enum Toleranced<'a> {
    /// The feature of its items.
    Feature,
    /// The whole part.
    Part,
    /// The group of the faces without a tolerance of their own, these.
    Group(&'a [On]),
}

/// That the modifiers of `t` and what it is `on` go together by the rules of an edition of AP242
/// that has the modifiers.
pub(super) fn modifiers_fit(t: &Tolerance<On>, on: Toleranced<'_>) -> Check {
    let items = match on {
        Toleranced::Group(items) => items,
        Toleranced::Feature | Toleranced::Part => &t.items,
    };
    let no = |m: &ToleranceModifier| PmiCause::ModifierRule {
        word: m.word().to_owned(),
    };
    let mut each = t.modifiers.iter().filter(|m| m.one_by_one());
    let first = each.next();
    if let Some(second) = each.next() {
        return Err(no(second));
    }
    // The two that came with edition 4: a group has two components or more.
    let of_a_group = |m: &&ToleranceModifier| {
        matches!(
            m,
            ToleranceModifier::EachElement | ToleranceModifier::Individually
        )
    };
    if let Some(m) = first.filter(of_a_group)
        && t.elements_of(items).len() < 2
    {
        return Err(no(m));
    }
    // One element of several centres would be a group of them, each an element of its own.
    if let Some(m) = first
        && centre::only(items)
        && items.len() > 1
        && t.elements_of(items).len() < 2
    {
        return Err(no(m));
    }
    // Ⓐ is on one aspect of faces, or on one centre: not on a group of them, nor on the part.
    let derived = ToleranceModifier::CircleA;
    let group = match on {
        Toleranced::Feature => centre::only(items) && (items.len() > 1 || first.is_some()),
        Toleranced::Part | Toleranced::Group(_) => true,
    };
    if t.modifiers.contains(&derived) && group {
        return Err(no(&derived));
    }
    Ok(())
}

/// That what `t`, on `items`, is on is what `edition` has its modifiers on. Edition 4 turned a rule round and
/// added one (`geometric_tolerance_with_modifiers` WR1, WR3): Ⓐ is on a centre there, not on the
/// feature itself, and a modifier that takes elements one by one is on a group of them. So a
/// tolerance an earlier edition holds may be none of edition 4's.
pub(super) fn edition_fits(t: &Tolerance<On>, items: &[On], edition: Ap242Edition) -> Check {
    let wrong = |m: &&ToleranceModifier| match m {
        ToleranceModifier::CircleA => !centre::only(items),
        m => m.one_by_one() && t.elements_of(items).len() < 2,
    };
    match t.modifiers.iter().find(wrong) {
        Some(m) if edition >= Ap242Edition::Fourth => Err(PmiCause::ModifierRule {
            word: m.word().to_owned(),
        }),
        _ => Ok(()),
    }
}

fn word(word: &str) -> Param {
    Param::Enum(word.to_owned())
}

impl Out<'_, '_, '_> {
    /// The length `mm` in the file's unit.
    pub(super) fn length(&mut self, mm: f64) -> R<u64> {
        let (v, unit) = (self.length_of(mm), self.at.length);
        self.add(
            "LENGTH_MEASURE_WITH_UNIT",
            vec![Param::typed("LENGTH_MEASURE", real(v)), r(unit)],
        )
    }

    /// A datum reference's modifiers.
    pub(super) fn datum_modifiers(&mut self, modifiers: &[DatumModifier]) -> R<Param> {
        if modifiers.is_empty() {
            return Ok(Param::Unset);
        }
        let mut list = Vec::with_capacity(modifiers.len());
        for m in modifiers {
            list.push(match m {
                DatumModifier::Valued { kind, value_mm } => {
                    let value = self.length(*value_mm)?;
                    r(self.add(
                        "DATUM_REFERENCE_MODIFIER_WITH_VALUE",
                        vec![word(kind.word()), r(value)],
                    )?)
                }
                m => Param::typed("SIMPLE_DATUM_REFERENCE_MODIFIER", word(m.word())),
            });
        }
        Ok(Param::List(list))
    }

    /// The aspect the tolerance `t` is on: that of its items, or the group of one for each
    /// element where a modifier takes them one by one.
    pub(super) fn toleranced(&mut self, rec: Record, t: &Tolerance<On>) -> R<u64> {
        let elements = t.elements();
        let centres = centre::only(&t.items);
        if elements.len() < 2 || (centres && t.element_sizes.is_empty()) {
            return self.aspect(rec, &t.items);
        }
        let mut p = self.four("", !centres);
        if let Some(description) = p.get_mut(1) {
            *description = s("multiple elements");
        }
        let group = self.add("COMPOSITE_GROUP_SHAPE_ASPECT", p)?;
        for items in elements {
            let element = self.aspect(rec, items)?;
            self.relate(group, element)?;
        }
        Ok(group)
    }

    /// The records of `t` that make it more than its kind: none for a plain tolerance.
    pub(super) fn tolerance_records(&mut self, t: &Tolerance<On>) -> R<Vec<P21Record>> {
        let mut records = Vec::new();
        let written = t.modifiers.iter().filter(|m| m.in_an_edition());
        let words: Vec<_> = written.map(|m| word(m.word())).collect();
        if !words.is_empty() {
            records.push(P21Record::new(
                "GEOMETRIC_TOLERANCE_WITH_MODIFIERS",
                vec![Param::List(words)],
            ));
        }
        if let Some(limit) = t.upper_limit_mm {
            let limit = self.length(limit)?;
            records.push(P21Record::new(
                "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE",
                vec![r(limit)],
            ));
        }
        if let Some(unit) = t.per_unit {
            let (size, second) = unit.measures();
            let size = self.unit_size(size)?;
            records.push(P21Record::new(
                "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT",
                vec![r(size)],
            ));
            if let Some(area) = unit.area() {
                let second = match second {
                    Some(v) => r(self.unit_size(v)?),
                    None => Param::Unset,
                };
                records.push(P21Record::new(
                    "GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT",
                    vec![word(area), second],
                ));
            }
        }
        if let Some(shift) = t.unequal_mm {
            let shift = self.length(shift)?;
            records.push(P21Record::new(
                "UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE",
                vec![r(shift)],
            ));
        }
        Ok(records)
    }

    /// The zone of `t`, written as `tolerance`, with what is said of it; nothing for a plain
    /// width, which has no form.
    pub(super) fn zone(&mut self, rec: Record, t: &Tolerance<On>, tolerance: u64) -> R<()> {
        let Some(form) = t.zone.name() else {
            return Ok(());
        };
        let form = self.add("TOLERANCE_ZONE_FORM", vec![s(form)])?;
        let mut p = self.four("", false);
        p.extend([refs(&[tolerance]), r(form)]);
        let kind = if let Some(z) = &t.zone_with_datum {
            p.push(r(self.system(rec, &z.datums)?));
            self.zone_direction(z.direction, &mut p)?
        } else {
            "TOLERANCE_ZONE"
        };
        let zone = self.add(kind, p)?;
        for projection in &t.projected {
            let from = if projection.from.is_empty() {
                let p = self.four("", false);
                self.add("SHAPE_ASPECT", p)?
            } else {
                self.aspect(rec, &projection.from)?
            };
            let length = self.length(projection.length_mm)?;
            let mut p = vec![r(zone), refs(&[]), r(from), r(length)];
            let kind = if let Some(offset) = projection.offset_mm {
                p.push(r(self.length(offset)?));
                "PROJECTED_ZONE_DEFINITION_WITH_OFFSET"
            } else {
                "PROJECTED_ZONE_DEFINITION"
            };
            self.add(kind, p)?;
        }
        for runout in &t.runout {
            let angle = self.zone_angle(runout.angle_rad)?;
            let orientation = if let Some(d) = &runout.reference {
                let from = self.aspect(rec, &d.relating)?;
                let to = self.aspect(rec, &d.related)?;
                let description = d.description.as_deref().map_or(Param::Unset, s);
                let p = vec![s(&d.name), description, r(from), r(to)];
                let relation = self.add("SHAPE_ASPECT_RELATIONSHIP", p)?;
                self.add(
                    "RUNOUT_ZONE_ORIENTATION_REFERENCE_DIRECTION",
                    vec![r(angle), r(relation)],
                )?
            } else {
                self.add("RUNOUT_ZONE_ORIENTATION", vec![r(angle)])?
            };
            self.add(
                "RUNOUT_ZONE_DEFINITION",
                vec![r(zone), refs(&[]), r(orientation)],
            )?;
        }
        if t.non_uniform {
            self.add("NON_UNIFORM_ZONE_DEFINITION", vec![r(zone), refs(&[])])?;
        }
        for plane in &t.affected_planes {
            self.affected_plane(rec, zone, plane)?;
        }
        Ok(())
    }

    fn unit_size(&mut self, size: UnitSize) -> R<u64> {
        match size {
            UnitSize::Length(mm) => self.length(mm),
            UnitSize::Angle(rad) => self.zone_angle(rad),
        }
    }

    /// A plane angle in radians.
    fn zone_angle(&mut self, radians: f64) -> R<u64> {
        let angle = Param::typed("PLANE_ANGLE_MEASURE", real(radians));
        self.add("PLANE_ANGLE_MEASURE_WITH_UNIT", vec![angle, r(self.at.rad)])
    }

    /// The attributes following the zone's datum system in a simple instance.
    fn zone_direction(&mut self, direction: ZoneDirection, p: &mut Vec<Param>) -> R<&'static str> {
        use ZoneDirection as D;
        let (name, angle) = match direction {
            D::DirectedParallel => ("PARALLEL", None),
            D::DirectedPerpendicular => ("PERPENDICULAR", None),
            D::Including => ("INCLUDING", None),
            D::SymmetricalTo => ("SYMMETRICAL_TO", None),
            D::DirectedAngular => ("ANGULAR", None),
            D::OrientedParallel => ("PARALLEL", Some(Param::Unset)),
            D::OrientedPerpendicular => ("PERPENDICULAR", Some(Param::Unset)),
            D::OrientedAngular(v) => ("ANGULAR", Some(r(self.zone_angle(v)?))),
        };
        p.push(word(name));
        if let Some(angle) = angle {
            p.push(angle);
            Ok("ORIENTED_TOLERANCE_ZONE")
        } else {
            Ok("DIRECTED_TOLERANCE_ZONE")
        }
    }

    /// A plane `zone` lies by (§6.9.2.1, Figures 53 and 54): a shape aspect of the plane's
    /// placement, or of a line square to it, related to the zone.
    fn affected_plane(&mut self, rec: Record, zone: u64, plane: &AffectedPlane) -> R<()> {
        let (item, description) = match plane {
            AffectedPlane::Plane(frame) => (
                axis_item(self.w, "", frame)?,
                "representative plane element",
            ),
            AffectedPlane::Line { from, to } => {
                let ends = [p42::point(self.w, *from)?, p42::point(self.w, *to)?];
                (
                    self.add("POLYLINE", vec![s(""), refs(&ends)])?,
                    "representative line element",
                )
            }
        };
        let at = self.at;
        let shape = at.solid_rep.or(at.sheet_rep);
        let shape = shape.ok_or(E::Pmi((rec, PmiCause::NoItems)))?;
        let aspect = self.add(
            "SHAPE_ASPECT",
            vec![s(""), s(description), r(at.pds), logical(false)],
        )?;
        self.supplemental(shape, aspect, item)?;
        self.add(
            "SHAPE_ASPECT_RELATIONSHIP",
            vec![
                s("affected plane association"),
                Param::Unset,
                r(zone),
                r(aspect),
            ],
        )?;
        Ok(())
    }

    /// `item` as supplemental geometry beside the representation `shape`, and identified with
    /// `aspect` (RP 4.1 §5.1.4, §6.8).
    pub(super) fn supplemental(&mut self, shape: u64, aspect: u64, item: u64) -> R<()> {
        let supplemental = construction::supplemental(self.w, shape, self.at.ctx, &[item])?;
        self.done.supplemental += 1;
        self.add(
            "GEOMETRIC_ITEM_SPECIFIC_USAGE",
            vec![s(""), Param::Unset, r(aspect), r(supplemental), r(item)],
        )?;
        Ok(())
    }

    /// The z axis of `frame`: a point and a direction.
    pub(super) fn axis(&mut self, frame: &Frame) -> R<u64> {
        let point = p42::point(self.w, geometry::pt(frame.origin()))?;
        let along = p42::direction(self.w, geometry::arr(*frame.z()))?;
        self.add("AXIS1_PLACEMENT", vec![s("axis"), r(point), r(along)])
    }
}
