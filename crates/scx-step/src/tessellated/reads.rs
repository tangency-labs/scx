// Written for solidcorex. Apache-2.0.
//! The listed items of a file read, with their looks and layers ([`read`]), and what has been
//! read so far where a solid or set that stood for others does not read ([`Reads`]).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::Document;
use scx_num::budget::Stop;
use scx_p21::Exchange;

use super::facets::Reader;
use super::item::{ImportedMesh, ListedMesh};
use super::pieces::Form;
use super::{TessellatedError, is_item};
use crate::presentation::{Presentation, presentation};

/// Reads each of `listed` ([`Imported::meshes`](crate::Imported::meshes)) in millimetres
/// within `doc`, with its look and layers, in the same order. The limits of a read ([`Reader`])
/// are for all of them together. One that does not read says why and the rest are read, until
/// `stop` is set: every one after that is [`TessellatedError::Cancelled`].
///
/// An item beside a solid, shell, wire or set that has it is not in `listed`. Where that then
/// does not read, for the others leave too little of the limits, [`import`](crate::import) reads
/// the item by itself; this does not, as it reads `listed` alone.
#[must_use]
pub fn read(
    ex: &Exchange,
    listed: &[ListedMesh],
    doc: &Document,
    stop: &Stop,
) -> Vec<ImportedMesh> {
    if listed.is_empty() {
        return Vec::new();
    }
    Reads::new(ex, doc, stop, &presentation(ex), None).of(listed)
}

/// The items of a file read so far, with one budget.
pub(crate) struct Reads<'a> {
    ex: &'a Exchange,
    doc: &'a Document,
    stop: &'a Stop,
    reader: Reader<'a>,
    /// The names of the layers each item is on, in the order of the layers.
    layers: BTreeMap<u64, Vec<Arc<str>>>,
    invisible: &'a BTreeSet<u64>,
    /// Those kept, by entity id, each as it was listed.
    kept: BTreeMap<u64, (ListedMesh, ImportedMesh)>,
}

impl<'a> Reads<'a> {
    pub(crate) fn new(
        ex: &'a Exchange,
        doc: &'a Document,
        stop: &'a Stop,
        look: &'a Presentation,
        max_scan_points: Option<usize>,
    ) -> Self {
        let Presentation {
            styles,
            layers,
            invisible,
            ..
        } = look;
        let mut on: BTreeMap<u64, Vec<Arc<str>>> = BTreeMap::new();
        for layer in layers {
            let name: Arc<str> = layer.name.as_str().into();
            for &item in &layer.items {
                if !ex.get(item).is_some_and(is_item) {
                    continue;
                }
                let names = on.entry(item).or_default();
                if names.last().is_none_or(|last| !Arc::ptr_eq(last, &name)) {
                    names.push(Arc::clone(&name));
                }
            }
        }
        let styles = styles.iter().map(|(&id, s)| (id, Arc::new(s.clone())));
        Self {
            ex,
            doc,
            stop,
            reader: Reader::styled(ex, styles.collect(), max_scan_points),
            layers: on,
            invisible,
            kept: BTreeMap::new(),
        }
    }

    /// Reads `m`.
    fn one(&mut self, m: &ListedMesh) -> ImportedMesh {
        let link = self.ex.get(m.entity).and_then(|e| Form::of(e).link(e));
        let mesh = if self.stop.is_set() {
            Err(TessellatedError::Cancelled { entity: m.entity })
        } else {
            m.mm.map_err(|fault| TessellatedError::Units {
                representation: m.representation,
                fault,
            })
            .and_then(|mm| self.reader.read(m.entity, mm, self.doc))
        };
        ImportedMesh {
            entity: m.entity,
            name: m.name.clone(),
            kind: m.kind.clone(),
            representation: m.representation,
            of: m.of,
            link,
            style: self.reader.style(&[Some(m.entity), link]),
            layers: self.layers.get(&m.entity).cloned().unwrap_or_default(),
            invisible: self.invisible.contains(&m.entity),
            scanners: Arc::clone(&m.scanners),
            mesh,
        }
    }

    /// Reads and keeps `listed`, and says whether one of `holders` does not read: solids, shells,
    /// wires and sets that others listed beside them are left out for.
    pub(crate) fn fail(&mut self, listed: &[ListedMesh], holders: &BTreeSet<u64>) -> bool {
        if holders.is_empty() {
            return false;
        }
        for m in listed {
            self.reads(m.clone());
        }
        let fails = |id| {
            self.kept
                .get(id)
                .is_some_and(|(_, read)| read.mesh.is_err())
        };
        !self.stop.is_set() && holders.iter().any(fails)
    }

    /// Whether `m` reads: as it was kept, else read and kept now.
    pub(super) fn reads(&mut self, m: ListedMesh) -> bool {
        if let Some((_, read)) = self.kept.get(&m.entity) {
            return read.mesh.is_ok();
        }
        let read = self.one(&m);
        let reads = read.mesh.is_ok();
        self.kept.insert(m.entity, (m, read));
        reads
    }

    /// How item `id` was listed where it is kept.
    pub(super) fn listed(&self, id: u64) -> Option<&ListedMesh> {
        self.kept.get(&id).map(|(listed, _)| listed)
    }

    /// Each of `listed`: as it was kept, else read now.
    pub(crate) fn of(mut self, listed: &[ListedMesh]) -> Vec<ImportedMesh> {
        let each = |m: &ListedMesh| match self.kept.remove(&m.entity) {
            Some((_, mut read)) => {
                // A holder can be read before the final list assigns its scanner records.
                read.scanners = Arc::clone(&m.scanners);
                read
            }
            None => self.one(m),
        };
        listed.iter().map(each).collect()
    }
}
