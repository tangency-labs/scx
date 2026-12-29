// Written for solidcorex. Apache-2.0.
//! What took a scan, in the coordinates and length unit of the scan's representation.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::frame::Frame;
use scx_p21::part42::read::Reader;
use scx_p21::units::Units;
use scx_p21::{Exchange, Instance, Param};

use super::item::{ListedMesh, MeshKind};
use super::pieces::Form;

/// One `SCANNER_BASIC_PROPERTIES` record of a [scan](MeshKind::Scan).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Scanner {
    /// The scanner record's entity id.
    pub entity: u64,
    /// Its name as a representation item.
    pub name: String,
    /// The device's `scanner_identification`.
    pub identification: String,
    /// Where the device was during acquisition, in the scan's own frame, in millimetres.
    /// The points already have scan coordinates. This frame describes the device alone.
    pub location: Frame,
    /// The stated uncertainty in millimetres, where given.
    pub uncertainty: Option<f64>,
}

/// The references in `scanner_info`, separate from the clouds in `scanned_points`.
fn references(scan: &Instance) -> impl Iterator<Item = u64> + '_ {
    Form::Scan
        .attributes(scan)
        .get(0)
        .and_then(Param::as_list)
        .unwrap_or_default()
        .iter()
        .filter_map(Param::as_ref_id)
}

/// A property belongs to one scan only if all references to it agree. Count even scans
/// that no representation lists. Repeated references from one scan count once (a SET).
pub(super) fn attach(ex: &Exchange, listed: &mut [ListedMesh]) {
    if !listed.iter().any(|m| m.kind == MeshKind::Scan) {
        return;
    }
    let mut owners = BTreeMap::new();
    for (id, scan) in ex.instances().filter(|(_, e)| e.has("SCAN_3D_MODEL")) {
        for property in references(scan) {
            let owner = owners.entry(property).or_insert(Some(id));
            if *owner != Some(id) {
                *owner = None;
            }
        }
    }
    for m in listed.iter_mut().filter(|m| m.kind == MeshKind::Scan) {
        let (Ok(mm), Some(scan)) = (m.mm, ex.get(m.entity)) else {
            continue;
        };
        let ids: BTreeSet<_> = references(scan)
            .filter(|id| owners.get(id).copied().flatten() == Some(m.entity))
            .collect();
        let reader = Reader::new(
            ex,
            Units {
                len: mm,
                ..Units::default()
            },
        );
        m.scanners = ids
            .into_iter()
            .filter_map(|id| scanner(ex, &reader, id, mm))
            .collect();
    }
}

/// The number `p` is, and none where it is of a type: a measure in a measure is no length, whatever
/// the outer one says.
fn plain(p: &Param) -> Option<f64> {
    p.as_f64().filter(|_| !matches!(p, Param::Typed { .. }))
}

/// Whether `p` names a point or a direction with three numbers.
fn spatial(ex: &Exchange, p: &Param) -> bool {
    let numbers = p.as_ref_id().and_then(|id| ex.get(id)?.params().get(1));
    numbers
        .and_then(Param::as_list)
        .is_some_and(|all| all.len() == 3 && all.iter().all(|p| plain(p).is_some()))
}

/// Leave a record the report can name if any of its attributes cannot be read.
fn scanner(ex: &Exchange, reader: &Reader<'_>, entity: u64, mm: f64) -> Option<Scanner> {
    let e = ex.get(entity)?;
    let fields = e.record("SCANNER_BASIC_PROPERTIES")?;
    let (name, fields) = if e.is_complex() {
        // An unknown partial record would be lost if we marked the whole instance read.
        if e.records().len() != 3 || !e.record("SCANNER_PROPERTY")?.is_empty() {
            return None;
        }
        let [name] = e.record("REPRESENTATION_ITEM")? else {
            return None;
        };
        (name, fields)
    } else {
        fields.split_first()?
    };
    let [identification, at, uncertainty] = fields else {
        return None;
    };
    let at = at.as_ref_id()?;
    // Only an omitted direction may use the default axis.
    let [_, point, z, x] = ex.get(at)?.params() else {
        return None;
    };
    // The placement reader makes up a third coordinate that is not there.
    let direction = |p: &Param| *p == Param::Unset || spatial(ex, p);
    if !(spatial(ex, point) && direction(z) && direction(x)) {
        return None;
    }
    let location = crate::geom::frame(&reader.placement(at).ok()?)?;
    let uncertainty = match uncertainty {
        Param::Unset => None,
        value => {
            let number = match value {
                Param::Typed { name, value } => {
                    if name != "POSITIVE_LENGTH_MEASURE" && name != "LENGTH_MEASURE" {
                        return None;
                    }
                    &**value
                }
                value => value,
            };
            let length = plain(number)? * mm;
            if !length.is_finite() || length <= 0.0 {
                return None;
            }
            Some(length)
        }
    };
    Some(Scanner {
        entity,
        name: name.as_str()?.to_owned(),
        identification: identification.as_str()?.to_owned(),
        location,
        uncertainty,
    })
}
