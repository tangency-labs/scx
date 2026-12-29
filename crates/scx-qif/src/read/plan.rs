// Written for solidcorex. Apache-2.0.
//! The plan an inspection names, among documents the caller supplies (QIF 3.0
//! `QPIdFullReferenceType`, `PlanType` and `VersionType`).

mod choices;

pub use choices::{
    ActionMethod, PlanAction, PlanChoices, PlanFile, PlanScope, PlanWriteError, RuleCheck,
    RuleFinding, RuleReference, UnreadPlanForm, plan_file,
};

use std::collections::{BTreeMap, BTreeSet};

use super::error::{Malformed, ReadError};
use super::tree::{At, Tree, Wrong, id, xml_space};
use super::{PlanReference, ReadOptions};
use crate::Uuid;

/// One document available to [resolve a plan reference](PlanReference::resolve).
/// A document with no plan still tells the caller that the file was supplied.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PlanDocument {
    document: Uuid,
    plan: Option<Plan>,
}

impl PlanDocument {
    /// The document's own `QPId`.
    #[must_use]
    pub const fn document(&self) -> &Uuid {
        &self.document
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Plan {
    instance: Option<Uuid>,
    definition: Definition,
}

/// A plan or a set of rules as it is compared.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Definition {
    elements: Vec<Element>,
    /// The numbers it refers to in its own document that nothing in it has.
    outside: BTreeSet<u32>,
}

// A flat comparison of the Plan subtree. Keep the child counts so even a move between
// groups that leaves the order of the actions unchanged changes the definition.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Element {
    name: String,
    attributes: Vec<(String, String)>,
    text: String,
    children: usize,
}

/// Read a document once for use with any number of result sets. Keep its `QPId` and
/// `Plan`, identifying external targets by document identifier. No address is opened.
///
/// It takes no stop. [`ReadOptions`]' limits bound this one document, not all that a caller
/// reads: whoever reads many bounds their sum, and looks at a stop between two.
///
/// # Errors
///
/// [`ReadError`] for a document outside the reader's limits, invalid XML, a missing or
/// ambiguous document identifier, a repeated plan, an invalid instance identifier or a
/// plan without exactly one plan root. This is not schema validation.
pub fn plan_document(bytes: &[u8], options: &ReadOptions) -> Result<PlanDocument, ReadError> {
    let text = super::xml::decode(bytes, options.limits.bytes)?;
    let keep = |parent: &str, name: &str| match parent {
        "QIFDocument" => matches!(name, "QPId" | "Plan" | "ExternalQIFReferences"),
        "ExternalQIFDocument" => name == "QPId",
        _ => true,
    };
    let tree = Tree::read_with(&text, &options.limits, xml_space, keep)?;
    document(tree.root()).map_err(|w| tree.place(w))
}

fn document(root: At<'_, '_>) -> Result<PlanDocument, Wrong> {
    let document = root
        .only("QPId")?
        .ok_or_else(|| root.wrong(Malformed::Missing("QPId")))?
        .uuid()?;
    let plan = match root.only("Plan")? {
        Some(at) => Some(plan(at, &super::results::others(root)?)?),
        None => None,
    };
    Ok(PlanDocument { document, plan })
}

fn plan(at: At<'_, '_>, others: &BTreeMap<u32, Uuid>) -> Result<Plan, Wrong> {
    let mut roots = at.children().filter(|c| {
        matches!(
            c.name(),
            "OrderedPlanRoot"
                | "UnorderedPlanRoot"
                | "PartiallyOrderedPlanRoot"
                | "OneOfPlanRoot"
                | "PickSomePlanRoot"
        )
    });
    if roots.next().is_none() {
        return Err(at.wrong(Malformed::Missing("PlanRoot")));
    }
    if let Some(second) = roots.next() {
        return Err(second.wrong(Malformed::Repeated("PlanRoot")));
    }
    Ok(Plan {
        instance: instance(at)?,
        definition: definition(at, others)?,
    })
}

fn instance(at: At<'_, '_>) -> Result<Option<Uuid>, Wrong> {
    Ok(match at.only("Version")? {
        Some(version) => version
            .only("ThisInstanceQPId")?
            .map(At::uuid)
            .transpose()?,
        None => None,
    })
}

fn definition(at: At<'_, '_>, others: &BTreeMap<u32, Uuid>) -> Result<Definition, Wrong> {
    let document = |number: &str| {
        let number = id(number).ok_or(Malformed::Id)?;
        let other = others.get(&number);
        other.ok_or(Malformed::Missing("ExternalQIFDocument"))
    };
    let mut definition = Vec::new();
    let (mut named, mut held) = (BTreeSet::new(), BTreeSet::new());
    let mut pending = vec![at];
    while let Some(e) = pending.pop() {
        let start = pending.len();
        pending.extend(e.children());
        let mut attributes = e.attributes().to_vec();
        attributes.sort_unstable();
        held.extend(e.number());
        // With xId the text is a local number for another document. The same number
        // in two files can mean different documents, and two numbers can mean one.
        // asmPathXId makes the same of asmPathId.
        if let Some(path) = e.given("asmPathId") {
            if e.given("asmPathXId").is_some() {
                let other = document(path).map_err(|what| e.wrong(what))?;
                for (_, value) in attributes.iter_mut().filter(|(n, _)| n == "asmPathId") {
                    *value = other.as_str().to_ascii_lowercase();
                }
            } else {
                named.extend(id(path));
            }
        }
        let text = if let Some(target) = e.given("xId") {
            id(target).ok_or_else(|| e.wrong(Malformed::Id))?;
            let other = document(e.text()).map_err(|what| e.wrong(what))?;
            other.as_str().to_ascii_lowercase()
        } else if matches!(e.name(), "ThisInstanceQPId" | "ItemQPId" | "DocumentQPId") {
            e.text().to_ascii_lowercase()
        } else {
            // Every reference of the schema's plan is an element whose name ends so.
            if e.name().ends_with("Id") {
                named.extend(id(e.text()));
            }
            e.text().to_owned()
        };
        definition.push(Element {
            name: e.name().to_owned(),
            attributes,
            text,
            children: pending.len() - start,
        });
    }
    Ok(Definition {
        elements: definition,
        outside: named.difference(&held).copied().collect(),
    })
}

/// What the supplied documents establish for one result set.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PlanResolution {
    /// One plan, with all the documents that agree on it.
    Resolved {
        /// `Plan/Version/ThisInstanceQPId`. Only a plan in this file can have none.
        instance: Option<Uuid>,
        /// The distinct document identifiers, in identifier order.
        documents: Vec<Uuid>,
        /// The numbers of what the plan refers to outside itself, as `101` for a
        /// characteristic item, where several documents agree. Each document gives its own
        /// numbers, so the copies may mean different things by one; that is not looked at.
        /// Empty for one document, and for what is named by document identifier (`xId`).
        unchecked: Vec<u32>,
    },
    /// No plan is selected, even if some of the documents agree.
    Unresolved {
        /// The documents that contain the requested plan, in identifier order.
        candidates: Vec<Uuid>,
        /// All the problems found, including any disagreement between the candidates.
        findings: Vec<PlanFinding>,
    },
}

/// Why a plan reference could not be resolved.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum PlanFinding {
    /// This named document was not supplied.
    MissingDocument(Uuid),
    /// More than one supplied document has this identifier.
    RepeatedDocument(Uuid),
    /// This named document has no plan, or its plan does not have the requested identifier.
    NoSuchPlan(Uuid),
    /// No documents were named and none supplied has the requested plan instance.
    UnknownInstance,
    /// The candidates carry different definitions of the same instance.
    Conflict,
}

impl PlanReference {
    /// Resolve this reference from a result set in `here` ([`Results::document`](super::Results::document)).
    /// Supply that document too for [`ThisFile`](Self::ThisFile). An instance with no document
    /// identifiers is sought in all supplied documents. Otherwise only the documents named
    /// count, each once, and every one must supply that instance.
    ///
    /// Agreement compares the QIF elements of `Plan` in order, their unqualified attributes
    /// and their text as read, ignoring attribute order and case in persistent identifiers.
    /// References with `xId` or `asmPathXId` compare by document identifier and target number.
    /// Local numbers compare as written. This checks the plan definition, including the
    /// version and action references. It does not check the objects they point to; the
    /// numbers of those outside the plan are in [`PlanResolution::Resolved`]. White space
    /// round a text counts where the schema has a string (a work instruction, a description),
    /// and nowhere else. It is space, tab and line ends, as in XML: a no-break space is part of
    /// the text everywhere.
    ///
    /// It takes no stop and has no limit of its own: each supplied document is looked up, and
    /// each candidate compared once with the first, so the work grows with what is supplied.
    #[must_use]
    pub fn resolve(&self, here: &Uuid, supplied: &[PlanDocument]) -> PlanResolution {
        let (item, mut wanted): (_, BTreeSet<_>) = match self {
            Self::ThisFile => (None, BTreeSet::from([here])),
            Self::Instance { item, documents } => (Some(item), documents.iter().collect()),
        };
        let unscoped = wanted.is_empty();
        let mut by_id = BTreeMap::new();
        for doc in supplied {
            if !unscoped && !wanted.contains(&doc.document) {
                continue;
            }
            if unscoped && doc.plan.as_ref().and_then(|p| p.instance.as_ref()) == item {
                wanted.insert(&doc.document);
            }
            by_id
                .entry(&doc.document)
                .and_modify(|entry| *entry = None)
                .or_insert(Some(doc));
        }
        let mut findings = Vec::new();
        if wanted.is_empty() {
            findings.push(PlanFinding::UnknownInstance);
        }
        let mut candidates = Vec::new();
        let mut first = None;
        let mut conflict = false;
        for id in wanted {
            let doc = match by_id.get(id) {
                None => {
                    findings.push(PlanFinding::MissingDocument(id.clone()));
                    continue;
                }
                Some(None) => {
                    findings.push(PlanFinding::RepeatedDocument(id.clone()));
                    continue;
                }
                Some(Some(doc)) => doc,
            };
            let Some(plan) = doc
                .plan
                .as_ref()
                .filter(|p| item.is_none() || p.instance.as_ref() == item)
            else {
                findings.push(PlanFinding::NoSuchPlan(id.clone()));
                continue;
            };
            candidates.push(id.clone());
            if let Some(other) = first {
                conflict |= plan != other;
            } else {
                first = Some(plan);
            }
        }
        if conflict {
            findings.push(PlanFinding::Conflict);
        }
        if let Some(plan) = first
            && findings.is_empty()
        {
            return PlanResolution::Resolved {
                instance: plan.instance.clone(),
                unchecked: if candidates.len() > 1 {
                    plan.definition.outside.iter().copied().collect()
                } else {
                    Vec::new()
                },
                documents: candidates,
            };
        }
        PlanResolution::Unresolved {
            candidates,
            findings,
        }
    }
}
