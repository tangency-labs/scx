// Written for solidcorex. Apache-2.0.
//! The records that use a product definition in another (ISO 10303-44 `assembly_component_usage`
//! and its subtypes): their attributes, the two usages a higher usage combines, and how much of
//! its component a usage is for.

use std::collections::{BTreeMap, BTreeSet};

use super::{
    Faults, Occurrence, OccurrenceKind, Result, bad, entity, not_a, occurrence_kind, reference,
};
use crate::P21Error;
use crate::error::EntityCause;
use crate::exchange::{Exchange, Instance, Param};
use crate::units;

/// The usages that give a component no place: one meant for later, of which nothing says yet
/// which assembly its component goes into, and a designator for a path of other usages.
const PLACELESS: [&str; 2] = [
    "MULTI_LEVEL_REFERENCE_DESIGNATOR",
    "PROMISSORY_USAGE_OCCURRENCE",
];
const HIGHER: &str = "SPECIFIED_HIGHER_USAGE_OCCURRENCE";
const QUANTIFIED: &str = "QUANTIFIED_ASSEMBLY_COMPONENT_USAGE";

/// The two usages a `SPECIFIED_HIGHER_USAGE_OCCURRENCE` combines. An assembly used twice has its
/// components placed twice, by one usage each: the higher usage is of one of these placements.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct HigherUsage {
    /// `upper_usage` (index into [`ProductStructure::occurrences`](super::ProductStructure)): the
    /// use of the assembly that has the component, itself a higher one where that is more than one
    /// level down. These never go round in a circle.
    pub upper: usize,
    /// `next_usage`, the use of the component in that assembly: no higher one.
    pub next: usize,
}

/// How much of its component a usage is for: the `quantity` of a
/// `QUANTIFIED_ASSEMBLY_COMPONENT_USAGE`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct UsageQuantity {
    /// How much, as the file writes it, in its unit: finite and above zero. `None` when it cannot
    /// be read, which [`ProductStructure::left_out`](super::ProductStructure::left_out) says of
    /// the usage: it is not known to be one.
    pub value: Option<f64>,
    /// Whether it is a number of pieces, and not a mass, a length or another measure: a
    /// `COUNT_MEASURE` whose unit has no factor (a `CONVERSION_BASED_UNIT` has one: a dozen).
    pub count: bool,
    /// The unit (entity id), as the file gives it: [`units::grams`] and [`units::length_mm`] read
    /// the size of one of a mass or a length. `None` when `$`.
    pub unit: Option<u64>,
}

impl UsageQuantity {
    /// Whether it is one piece, as a usage without a quantity is.
    #[must_use]
    pub fn is_one(&self) -> bool {
        self.count && self.value == Some(1.0)
    }

    /// Of a usage that says a quantity which cannot be read.
    pub(super) const UNREAD: Self = Self {
        value: None,
        count: false,
        unit: None,
    };
}

/// The kind of assembly occurrence `e` is, if it is one [`read`](super::read) takes. An instance
/// of several types is of the most specific one, whichever it lists first. A
/// `PROMISSORY_USAGE_OCCURRENCE` is none, as it places nothing yet, nor is a
/// `MULTI_LEVEL_REFERENCE_DESIGNATOR`, which names a path of other usages.
#[must_use]
pub fn occurrence_of(e: &Instance) -> Option<OccurrenceKind> {
    let mut kind = None;
    for r in e.records() {
        if PLACELESS.contains(&r.name.as_str()) {
            return None;
        }
        if let None | Some(OccurrenceKind::AssemblyComponentUsage) = kind {
            kind = occurrence_kind(&r.name).or(kind);
        }
    }
    kind
}

/// Whether `e` is a usage of any type: what a `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` gives it is
/// a component's place, not another shape of the assembly.
pub(super) fn is_usage(e: &Instance) -> bool {
    occurrence_of(e).is_some() || PLACELESS.iter().any(|name| e.has(name))
}

/// The attributes a usage inherits: `id, name, description, relating_product_definition,
/// related_product_definition`. An instance of several types has them in the record of the type
/// that declares them (ISO 10303-21 §12.2.5), a simple one all in its own; one of several types
/// that writes them all in its usage's is read too.
pub(super) fn attributes(e: &Instance) -> &[Param] {
    let own = || {
        let mut records = e.records().iter();
        records.find(|r| occurrence_kind(&r.name).is_some() && r.params.len() > 4)
    };
    e.record("PRODUCT_DEFINITION_RELATIONSHIP")
        .or_else(|| own().map(|r| r.params.as_slice()))
        .unwrap_or_else(|| e.params())
}

/// The `reference_designator` of a usage.
pub(super) fn reference_designator(e: &Instance) -> Option<String> {
    let of = match e.record("PRODUCT_DEFINITION_RELATIONSHIP") {
        Some(_) => e.record("ASSEMBLY_COMPONENT_USAGE")?.first(),
        None => attributes(e).get(5),
    };
    of?.as_str().map(str::to_owned)
}

/// The record of `e` that has the attributes type `name` declares itself, and where they start.
fn declared<'a>(e: &'a Instance, name: &str) -> Option<(&'a [Param], usize)> {
    Some((e.record(name)?, if e.is_complex() { 0 } else { 6 }))
}

/// How much of its component usage `#id` is for; `None` when it does not say.
pub(super) fn quantity(ex: &Exchange, id: u64, e: &Instance) -> Result<Option<UsageQuantity>> {
    let Some((p, at)) = declared(e, QUANTIFIED) else {
        return Ok(None);
    };
    let measure = reference(id, p, at)?;
    let m = entity(ex, measure)?;
    let p =
        units::measure_record(m).ok_or_else(|| not_a(ex, measure, "a measure with its unit"))?;
    // A measure item has its name before the two.
    let at = usize::from(!m.is_complex() && m.has("MEASURE_REPRESENTATION_ITEM"));
    let written = p.first();
    let value = written
        .and_then(Param::as_f64)
        .filter(|x| *x > 0.0)
        .ok_or_else(|| bad(measure, at, "a finite number above zero"))?;
    let unit = match p.get(1) {
        None | Some(Param::Unset | Param::Derived) => None,
        Some(unit) => {
            let unit =
                (unit.as_ref_id()).ok_or_else(|| bad(measure, at + 1, "an entity reference"))?;
            entity(ex, unit).map(|_| Some(unit))?
        }
    };
    Ok(Some(UsageQuantity {
        value: Some(value),
        count: matches!(written, Some(Param::Typed { name, .. }) if name == "COUNT_MEASURE")
            && !unit
                .and_then(|unit| ex.get(unit))
                .is_some_and(|unit| unit.has("CONVERSION_BASED_UNIT")),
        unit,
    }))
}

/// The kind of a usage and the definitions it relates (indices).
#[derive(Clone, Copy)]
pub(super) struct Ends {
    pub(super) kind: OccurrenceKind,
    pub(super) parent: usize,
    pub(super) child: usize,
}

/// The definitions (entity ids) that some `PRODUCT_DEFINITION_RELATIONSHIP` relates: the relating
/// one, then the related one.
fn related(ex: &Exchange) -> BTreeSet<(u64, u64)> {
    let ends = |e: &Instance| {
        let is = e.has("PRODUCT_DEFINITION_RELATIONSHIP")
            || e.has("MAKE_FROM_USAGE_OPTION")
            || is_usage(e);
        let p = is.then(|| attributes(e))?;
        Some((p.get(3)?.as_ref_id()?, p.get(4)?.as_ref_id()?))
    };
    ex.instances().filter_map(|(_, e)| ends(e)).collect()
}

/// `upper_usage` and `next_usage` (entity ids) of higher usage `#id`, which make one path from its
/// assembly to its component (ISO 10303-44, `WR2` to `WR5`); whether the upper one does so itself
/// is not asked. `WR4` lets one more relationship lead from the assembly of the next usage to the
/// component of the upper one: no such path is followed, and the fault says so. `joined` keeps
/// [`related`], once asked for.
fn combined(
    ex: &Exchange,
    usages: &BTreeMap<u64, Ends>,
    faults: &Faults,
    joined: &mut Option<BTreeSet<(u64, u64)>>,
    id: u64,
    of: Ends,
) -> Result<[u64; 2]> {
    let (p, at) = declared(entity(ex, id)?, HIGHER).unwrap_or_default();
    let usage = |index| -> Result<(u64, Ends)> {
        let usage = reference(id, p, index)?;
        let ends = faults.needed(ex, usages, usage, "an assembly usage")?;
        Ok((usage, ends))
    };
    let ((upper, above), (next, below)) = (usage(at)?, usage(at + 1)?);
    if below.kind == OccurrenceKind::SpecifiedHigherUsage {
        return Err(not_a(ex, next, "a usage one level down"));
    }
    if below.kind != OccurrenceKind::NextAssemblyUsage {
        return Err(not_a(ex, next, "NEXT_ASSEMBLY_USAGE_OCCURRENCE"));
    }
    if above.kind == OccurrenceKind::AssemblyComponentUsage {
        let expected = "NEXT_ASSEMBLY_USAGE_OCCURRENCE or SPECIFIED_HIGHER_USAGE_OCCURRENCE";
        return Err(not_a(ex, upper, expected));
    }
    if above.parent != of.parent {
        return Err(bad(id, 3, "the assembly its upper usage is in"));
    }
    if below.child != of.child {
        return Err(bad(id, 4, "the component of its next usage"));
    }
    if above.child != below.parent {
        let end = |usage: u64, at: usize| attributes(ex.get(usage)?).get(at)?.as_ref_id();
        let joined = joined.get_or_insert_with(|| related(ex));
        let bridged = end(next, 3).zip(end(upper, 4));
        let expected = if bridged.is_some_and(|ends| joined.contains(&ends)) {
            "a usage in the component of its upper usage itself, not in one related to it"
        } else {
            "a usage in the component of its upper usage"
        };
        return Err(bad(id, at + 1, expected));
    }
    Ok([upper, next])
}

/// The two usages (entity ids) each higher usage among `usages` combines. One whose usages are no
/// path from its assembly to its component is a fault of its own, as is one above which there is
/// such a one, or a circle.
pub(super) fn higher(
    ex: &Exchange,
    usages: &BTreeMap<u64, Ends>,
    faults: &mut Faults,
) -> BTreeMap<u64, [u64; 2]> {
    let is_higher = |e: &Ends| e.kind == OccurrenceKind::SpecifiedHigherUsage;
    let mut out = BTreeMap::new();
    let mut joined = None;
    // The higher usages that wait for the one above them, by that; and those decided, each with
    // what is wrong with it.
    let mut waiting: BTreeMap<u64, Vec<(u64, [u64; 2])>> = BTreeMap::new();
    let mut decided: Vec<(u64, Option<P21Error>)> = Vec::new();
    for (&id, &ends) in usages.iter().filter(|(_, e)| is_higher(e)) {
        match combined(ex, usages, faults, &mut joined, id, ends) {
            Ok(two @ [upper, _]) if usages.get(&upper).is_some_and(is_higher) => {
                waiting.entry(upper).or_default().push((id, two));
            }
            Ok(two) => {
                out.insert(id, two);
                decided.push((id, None));
            }
            Err(e) => decided.push((id, Some(e))),
        }
    }
    while let Some((id, fault)) = decided.pop() {
        for (below, two) in waiting.remove(&id).into_iter().flatten() {
            if fault.is_none() {
                out.insert(below, two);
            }
            // The fault itself, not the way to it: that may be as long as the file.
            decided.push((below, fault.clone()));
        }
        if let Some(e) = fault {
            faults.keep(id, Err::<(), _>(e));
        }
    }
    for (upper, below) in waiting {
        for (id, _) in below {
            let round = P21Error::entity(upper, EntityCause::Cycle);
            faults.keep(id, Err::<(), _>(round));
        }
    }
    out
}

/// The higher usages among `usages` that place their component themselves: of those that are no
/// path (not in `paths`), the ones whose component no other usage brings into the tree. Its
/// assembly is in the tree and says it has the component, which would be lost, or stand beside the
/// assembly as a root. `used` tells the definitions some usage places; those placed here are added.
///
/// Each definition is walked once, whatever stands on what.
pub(super) fn sole(
    usages: &BTreeMap<u64, Ends>,
    paths: &BTreeMap<u64, [u64; 2]>,
    used: &mut [bool],
) -> BTreeSet<u64> {
    let mut out = BTreeSet::new();
    let (mut below, mut broken) = (vec![Vec::new(); used.len()], vec![Vec::new(); used.len()]);
    let mut only = vec![false; used.len()];
    for (&id, of) in usages {
        if of.kind != OccurrenceKind::SpecifiedHigherUsage {
            if let Some(b) = below.get_mut(of.parent) {
                b.push(of.child);
            }
        } else if !paths.contains_key(&id)
            && let Some(b) = broken.get_mut(of.parent)
        {
            b.push((id, of.child));
            if let (Some(o), Some(false)) = (only.get_mut(of.child), used.get(of.child)) {
                *o = true;
            }
        }
    }
    if broken.iter().all(Vec::is_empty) {
        return out;
    }
    let children = |d: usize| below.get(d).map_or(&[][..], Vec::as_slice);
    // What the usages place from the roots, those last that a broken one names.
    let mut reached = vec![false; used.len()];
    let reach = |from: usize, reached: &mut Vec<bool>| {
        let (mut todo, mut met) = (vec![from], Vec::new());
        while let Some(d) = todo.pop() {
            if let Some(r) = reached.get_mut(d)
                && !core::mem::replace(r, true)
            {
                met.push(d);
                todo.extend(children(d));
            }
        }
        met
    };
    let roots = |last: bool| {
        let of = used.iter().zip(&only).enumerate();
        of.filter(move |(_, (used, only))| !**used && **only == last)
            .map(|(d, _)| d)
    };
    let mut assemblies = Vec::new();
    for root in roots(false) {
        assemblies.extend(reach(root, &mut reached));
    }
    let mut placed = vec![false; used.len()];
    let mut last = roots(true).collect::<Vec<_>>().into_iter();
    loop {
        while let Some(d) = assemblies.pop() {
            for &(id, child) in broken.get(d).map_or(&[][..], Vec::as_slice) {
                let Some(here) = placed.get_mut(child) else {
                    continue;
                };
                // Of several that name it each says a place of its own.
                if *here || reached.get(child) == Some(&false) {
                    *here = true;
                    out.insert(id);
                    assemblies.extend(reach(child, &mut reached));
                }
            }
        }
        // One whose assembly is nowhere, or below itself, is a root all the same.
        let Some(root) = last.next() else { break };
        assemblies.extend(reach(root, &mut reached));
    }
    for (u, placed) in used.iter_mut().zip(placed) {
        *u |= placed;
    }
    out
}

impl Occurrence {
    /// Whether it places a component of its own. A higher usage does not: it names a placement
    /// that two others make. One that names none ([`Occurrence::higher`] is `None`) does.
    #[must_use]
    pub fn is_placement(&self) -> bool {
        self.kind != OccurrenceKind::SpecifiedHigherUsage || self.higher.is_none()
    }
}
