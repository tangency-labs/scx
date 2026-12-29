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
use std::sync::Arc;

use scx_p21::Exchange;
use scx_p21::exchange::Param;
use scx_p21::units::length_mm;

use super::property::{Checks, checks};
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
    /// `datum references`: a tolerance's datums as the file lists them (`A,B,C`; `none`). Elements
    /// that one item states them of share the text.
    pub datum_references: Option<Arc<str>>,
}

/// The element-level `pmi validation property` of each element of `ex` that states any of the
/// three figures, in the order of the ids of the links that give the properties their values, whatever
/// `DATA` section each is in; an element with several properties has them merged, the first figure of
/// a name kept. An area or a length in a unit whose size the file does
/// not state ([`length_mm`]) is no figure. A property on a `PRODUCT_DEFINITION_SHAPE` is the
/// part's own ([`counts`](super::counts)). A property is one by its name or its description. The
/// properties of a file may list a million items together, or as many as it has entities: one that
/// would pass that is in [`Checks::left_out`], and its element is missing or lacks what that property states.
#[must_use]
pub fn stated(ex: &Exchange) -> Checks<Stated> {
    stated_by(ex, |text| Arc::from(text))
}

/// [`stated`], with `copy` making the text of an item to keep. Many properties may name one item, and
/// its text can be as long as the file, so an item is copied once, and only where an element keeps it.
fn stated_by(ex: &Exchange, mut copy: impl FnMut(&str) -> Arc<str>) -> Checks<Stated> {
    // The text of each item kept.
    let mut texts: BTreeMap<u64, Arc<str>> = BTreeMap::new();
    // Where each element is in `out`.
    let mut places: BTreeMap<u64, usize> = BTreeMap::new();
    let element = |id| (!ex.get(id)?.has("PRODUCT_DEFINITION_SHAPE")).then_some(id);
    checks(ex, element, |given, out: &mut Vec<Stated>| {
        let entity = given.on;
        let mut found = Stated {
            entity,
            ..Stated::default()
        };
        let mut datums = None;
        for item in given.items.iter().filter_map(Param::as_ref_id) {
            let Some(e) = ex.get(item) else { continue };
            if let Some(d) = e.record("DESCRIPTIVE_REPRESENTATION_ITEM") {
                if d.first().and_then(Param::as_str) == Some("datum references") {
                    datums = d.get(1).and_then(Param::as_str).map(|text| (item, text));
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
        if found.area.is_none() && found.length.is_none() && datums.is_none() {
            return true;
        }
        let place = *places.entry(entity).or_insert(out.len());
        if place == out.len() {
            out.push(Stated {
                entity,
                ..Stated::default()
            });
        }
        if let Some(s) = out.get_mut(place) {
            s.area = s.area.or(found.area);
            s.length = s.length.or(found.length);
            if let (None, Some((item, text))) = (&s.datum_references, datums) {
                let text = texts.entry(item).or_insert_with(|| copy(text));
                s.datum_references = Some(Arc::clone(text));
            }
        }
        true
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::fmt::Write as _;

    use super::*;

    /// The elements of a file where the property of each link is of one of `of`, all with one
    /// representation, and how many bytes were copied for them.
    fn copied(of: &[u64]) -> (Vec<Stated>, usize) {
        let mut text = String::from(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
             FILE_NAME('t','',(''),(''),'','','');\nFILE_SCHEMA(('AP242'));\nENDSEC;\nDATA;\n\
             #1=REPRESENTATION('',(#2),$);\n\
             #2=DESCRIPTIVE_REPRESENTATION_ITEM('datum references','A,B,C');\n\
             #10=DATUM('','',$,.F.,'A');\n#11=DATUM('','',$,.F.,'B');\n#12=DATUM('','',$,.F.,'C');\n",
        );
        for (id, of) in (100..).step_by(2).zip(of) {
            write!(
                text,
                "#{id}=PROPERTY_DEFINITION('p','pmi validation property',#{of});\n\
                 #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#1);\n",
                id + 1
            )
            .unwrap();
        }
        text += "ENDSEC;\nEND-ISO-10303-21;\n";
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let mut bytes = 0;
        let read = stated_by(&ex, |s| {
            bytes += s.len();
            Arc::from(s)
        });
        assert_eq!(read.left_out, []);
        (read.stated, bytes)
    }

    #[test]
    fn a_text_many_links_name_is_copied_once() {
        for (of, elements) in [(&[10, 10, 10, 10], 1), (&[10, 11, 12, 11], 3)] {
            let (stated, bytes) = copied(of);
            assert_eq!((stated.len(), bytes), (elements, "A,B,C".len()));
            let texts = stated.iter().map(|s| s.datum_references.as_ref().unwrap());
            assert!(texts.clone().all(|t| &**t == "A,B,C"));
            let first = stated[0].datum_references.as_ref().unwrap();
            assert!(texts.clone().all(|t| Arc::ptr_eq(t, first)));
        }
    }
}
