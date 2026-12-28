// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The element-level validation properties of semantic PMI (CAx-IF recommended practice 4.1
//! §10.1.2): what a file states of each dimension, tolerance and datum it carries, in a
//! `pmi validation property` on the element itself. The writer states the area of the faces and
//! the length of the edges an element names and, for a tolerance, its datum references; [`stated`]
//! reads them back in millimetres, for a caller to check against the bodies it built.
//!
//! Not read, because they describe a presentation or a text and not geometry the bodies hold:
//! `number of PMI presentation elements`, `equivalent unicode string` and the tessellated
//! figures NIST's files add for presentation elements.

use std::collections::BTreeMap;
use std::collections::btree_map::Entry;

use scx_p21::Exchange;
use scx_p21::exchange::Param;
use scx_p21::product::representation_params;
use scx_p21::units::length_mm;

use super::property::{Listed, target};
use crate::units::scaled;
use crate::validation::scale;

/// What a file states of one PMI element.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Stated {
    /// The element: the entity its property is defined on (a `DATUM`, a dimension or a
    /// geometric tolerance).
    pub entity: u64,
    /// `affected area`: the area of the faces it names, mm^2.
    pub area: Option<f64>,
    /// `affected curve length`: the length of the edges it names, mm.
    pub length: Option<f64>,
    /// `datum references`: a tolerance's datums as the file lists them (`A,B,C`; `none`).
    pub datum_references: Option<String>,
}

/// The element-level `pmi validation property` of each element of `ex` that states any of the
/// three figures, in file order of the properties; an element with several properties has them
/// merged, the first figure of a name kept. An area or a length in a unit whose size the file does
/// not state ([`length_mm`]) is no figure. A property on a `PRODUCT_DEFINITION_SHAPE` is the
/// part's own ([`counts`](super::counts)). A property is one by its name or its description. Of a
/// file whose properties list over a million items together, a property that would pass that is
/// not read.
#[must_use]
pub fn stated(ex: &Exchange) -> Vec<Stated> {
    let mut out: Vec<Stated> = Vec::new();
    // Where each element is in `out`.
    let mut places: BTreeMap<u64, usize> = BTreeMap::new();
    let mut listed = Listed::new();
    for (_, link) in ex.in_id_order().iter() {
        let Some(link) = link.record("PROPERTY_DEFINITION_REPRESENTATION") else {
            continue;
        };
        let (Some(property), Some(rep)) = (
            link.first().and_then(Param::as_ref_id),
            link.get(1).and_then(Param::as_ref_id),
        ) else {
            continue;
        };
        let is_element = |s: &u64| {
            let e = ex.get(*s);
            e.is_some_and(|e| !e.has("PRODUCT_DEFINITION_SHAPE"))
        };
        let Some(entity) = target(ex, property).filter(is_element) else {
            continue;
        };
        let rep = ex.get(rep).and_then(representation_params);
        let Some(items) = listed.items(rep.unwrap_or_default()) else {
            continue;
        };
        let mut found = Stated {
            entity,
            ..Stated::default()
        };
        let mut datums = None;
        for item in items.iter().filter_map(Param::as_ref_id) {
            let Some(e) = ex.get(item) else { continue };
            if let Some(d) = e.record("DESCRIPTIVE_REPRESENTATION_ITEM") {
                if d.first().and_then(Param::as_str) == Some("datum references") {
                    datums = d.get(1).and_then(Param::as_str);
                }
                continue;
            }
            let Some(m) = e.record("MEASURE_REPRESENTATION_ITEM") else {
                continue;
            };
            // A simple item is (name, value, unit); a complex one keeps its name in
            // REPRESENTATION_ITEM and its value and unit in MEASURE_WITH_UNIT.
            let (name, value, unit) = if e.is_complex() {
                let w = e.record("MEASURE_WITH_UNIT");
                (
                    e.record("REPRESENTATION_ITEM").and_then(|r| r.first()),
                    w.and_then(|w| w.first()),
                    w.and_then(|w| w.get(1)),
                )
            } else {
                (m.first(), m.get(1), m.get(2))
            };
            let (Some(name), Some(Param::Typed { name: kind, .. }), Some(unit)) = (
                name.and_then(Param::as_str),
                value,
                unit.and_then(Param::as_ref_id),
            ) else {
                continue;
            };
            let Some(v) = value.and_then(Param::as_f64) else {
                continue;
            };
            match (name, kind.as_str()) {
                ("affected area", "AREA_MEASURE") => {
                    found.area = found
                        .area
                        .or_else(|| scale(ex, unit, 2).and_then(|s| scaled(v, s)));
                }
                ("affected curve length", "LENGTH_MEASURE") => {
                    found.length = found
                        .length
                        .or_else(|| length_mm(ex, unit).and_then(|s| scaled(v, s)));
                }
                _ => {}
            }
        }
        found.datum_references = datums.map(str::to_owned);
        if found.area.is_none() && found.length.is_none() && found.datum_references.is_none() {
            continue;
        }
        match places.entry(entity) {
            Entry::Occupied(place) => {
                if let Some(s) = out.get_mut(*place.get()) {
                    s.area = s.area.or(found.area);
                    s.length = s.length.or(found.length);
                    s.datum_references = s.datum_references.take().or(found.datum_references);
                }
            }
            Entry::Vacant(place) => {
                place.insert(out.len());
                out.push(found);
            }
        }
    }
    out
}
