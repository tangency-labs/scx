// Written for solidcorex. Apache-2.0.
//! External `CharacteristicItemId` references in QIF 3.0 results.

use std::collections::BTreeMap;

use super::error::{Malformed, ReadError};
use super::tree::{At, Tree, Wrong, xml_space};
use super::{ReadOptions, Results};
use crate::Uuid;

/// One supplied document's characteristic items, indexed by their local numbers.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ItemDocument {
    document: Uuid,
    kinds: BTreeMap<u32, String>,
}

impl ItemDocument {
    /// The document's own `QPId`.
    #[must_use]
    pub const fn document(&self) -> &Uuid {
        &self.document
    }
}

/// Read the document identifier and the kinds of the items under
/// `Characteristics/CharacteristicItems`. A document without items can still be
/// distinguished from one the caller did not supply. No plan or model is required.
///
/// Only the items are looked at: neither their nominals, nor whether something that is no item
/// has the number of one, which QIF does not allow.
///
/// White space round an identifier is what XML calls so. A no-break space is part of it, and
/// makes it invalid.
///
/// It takes no stop. [`ReadOptions`]' limits bound this one document, not all that a caller
/// reads: whoever reads many bounds their sum, and looks at a stop between two.
///
/// # Errors
///
/// [`ReadError`] for invalid QIF XML, a reader limit, a missing or invalid document
/// or item identifier, or a repeated identifier or item list.
pub fn item_document(bytes: &[u8], options: &ReadOptions) -> Result<ItemDocument, ReadError> {
    let text = super::xml::decode(bytes, options.limits.bytes)?;
    let tree = Tree::read_with(
        &text,
        &options.limits,
        xml_space,
        |parent, name| match parent {
            "QIFDocument" => matches!(name, "QPId" | "Characteristics"),
            "Characteristics" => name == "CharacteristicItems",
            "CharacteristicItems" => name.ends_with("CharacteristicItem"),
            _ => false,
        },
    )?;
    items(tree.root()).map_err(|w| tree.place(w))
}

fn items(root: At<'_, '_>) -> Result<ItemDocument, Wrong> {
    let document = root
        .only("QPId")?
        .ok_or_else(|| root.wrong(Malformed::Missing("QPId")))?
        .uuid()?;
    let mut kinds = BTreeMap::new();
    if let Some(characteristics) = root.only("Characteristics")?
        && let Some(list) = characteristics.only("CharacteristicItems")?
    {
        for item in list.children() {
            if let Some(kind) = item.name().strip_suffix("CharacteristicItem")
                && kinds.insert(item.id()?, kind.to_owned()).is_some()
            {
                return Err(item.wrong(Malformed::RepeatedId));
            }
        }
    }
    Ok(ItemDocument { document, kinds })
}

/// One measurement's requested external target and the result of checking it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ExternalItem<'a> {
    /// The result set's number.
    pub set: u32,
    /// The measurement's number in the results document.
    pub measurement: u32,
    /// The requested document's `QPId`, independent of its number in the report.
    pub document: &'a Uuid,
    /// The requested item number (`xId`) in that document.
    pub item: u32,
    /// Only [`ItemResolution::Resolved`] establishes a link.
    pub resolution: ItemResolution<'a>,
}

/// What the supplied documents establish for one external characteristic item.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ItemResolution<'a> {
    /// One supplied document has the identifier, one of its items the number, and the kinds
    /// agree. The item's own nominal is not looked at.
    Resolved {
        /// The shared QIF kind, such as `Diameter`.
        kind: &'a str,
    },
    /// The named item measures a different characteristic.
    OtherKind {
        /// The measurement's kind.
        expected: &'a str,
        /// The item's kind.
        actual: &'a str,
    },
    /// No supplied document has the requested identifier.
    MissingDocument,
    /// Several supplied documents have that identifier, even if their contents agree.
    RepeatedDocument,
    /// The document was supplied but has no characteristic item with this number.
    MissingItem,
}

impl Results {
    /// Check each external characteristic item in result set and measurement order.
    /// Local items were checked by [`results`](super::results()). Only the documents
    /// supplied here are searched. A plan instance, value or verdict cannot supply a link.
    ///
    /// A measurement that was not read has no answer here, whatever it refers to: it is in
    /// [`Results::skipped`]. So a report is checked in full only if both are looked at.
    ///
    /// It takes no stop and has no limit of its own: it looks each supplied document and each
    /// measurement up once.
    #[must_use]
    pub fn resolve_external_items<'a>(
        &'a self,
        supplied: &'a [ItemDocument],
    ) -> Vec<ExternalItem<'a>> {
        let mut by_id = BTreeMap::new();
        for doc in supplied {
            by_id
                .entry(&doc.document)
                .and_modify(|entry| *entry = None)
                .or_insert(Some(doc));
        }
        let mut out = Vec::new();
        for set in &self.sets {
            for measurement in &set.measurements {
                let item = &measurement.requirement.item;
                let Some(document) = &item.document else {
                    continue;
                };
                let resolution = match by_id.get(document) {
                    None => ItemResolution::MissingDocument,
                    Some(None) => ItemResolution::RepeatedDocument,
                    Some(Some(doc)) => match doc.kinds.get(&item.id) {
                        None => ItemResolution::MissingItem,
                        Some(kind) if kind == &measurement.kind => {
                            ItemResolution::Resolved { kind }
                        }
                        Some(actual) => ItemResolution::OtherKind {
                            expected: &measurement.kind,
                            actual,
                        },
                    },
                };
                out.push(ExternalItem {
                    set: set.id,
                    measurement: measurement.id,
                    document,
                    item: item.id,
                    resolution,
                });
            }
        }
        out
    }
}
