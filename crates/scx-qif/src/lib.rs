// Written for solidcorex. Apache-2.0.
//! QIF 3.0 (ISO 23952:2020) documents: XML that joins a part's model, what is required of it
//! and what was measured.
//!
//! - [`write`](write()): a header, the units (mm or inches, and radians) and one part with its
//!   surfaces, curves, vertices, edges, loops, faces, shells and bodies.
//! - [`Requirements`]: the part's PMI ([`scx_step::pmi`]) as features, datums,
//!   datum targets and characteristics with their designators and identifiers.
//! - [`read::model`]: the bodies, checked by `scx-step`'s build, their identifiers and the part's
//!   PMI from a document of any system.
//! - [`read::results`]: measured characteristics, each with its value in mm or radians, its
//!   verdict and the requirement it answers. The devices permitted by the item, those
//!   used by the reading and its manufacturing process are separate local links.
//!   A simple study keeps its reported status apart from the availability of its inputs.
//! - [`read::item_document`]: supply documents to [`read::Results::resolve_external_items`]
//!   to check each external characteristic item's kind against its measurement.
//! - [`read::plan_document`]: supply documents to [`read::PlanReference::resolve`] to check
//!   which ones carry the plan a result set names.
//! - [`read::plan_file`]: read the rule roles, methods and resource choices of a plan.
//!   Change a method's fixture and write the document or select the plan's dependencies.
//! - [`Uuid`]: the persistent identifiers (`QPId`) of the document, the part and its entities.
//!   The kernel makes none: the caller hands them in ([`Identified`]).
//!
//! The names and rules are the schemas' (`QIFDocument.xsd` 3.0.0 and what it includes, the
//! DMSC's free publication). Where their text leaves a convention open, the module that depends
//! on it says how it was settled.
//!
//! **Checking a document against the schemas.** They are not in this repository. The DMSC
//! publishes them with the standard (qifstandards.org) under the Boost Software License 1.0 in
//! `github.com/QualityInformationFramework/qif-community`; the unchanged files are
//! `bindings/CPP-Kramer/schema/*.xsdOrig`. With the application schemas (`QIF*.xsd`) in
//! `QIFApplications/`, the others in `QIFLibrary/` and the W3C's signature schema:
//!
//! ```text
//! SCX_QIF_OUT=<folder> cargo test -p scx-qif
//! xmllint --noout --schema QIFApplications/QIFDocument.xsd <folder>/*.qif
//! ```
//!
//! Modules, bottom to top: `uuid`, `time`, `error`, `write`, `read`.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod error;
pub mod read;
mod time;
mod uuid;
mod write;

pub use error::{
    LeftOut, LostIdentifier, LostRequirement, NoElement, Omission, QifError, RequirementCause,
    Unsaid,
};
pub use uuid::Uuid;
pub use write::{
    Body, EntityId, Header, Identified, LengthUnit, Mark, Part, Requirements, Written, write,
};

/// The namespace of every QIF 3 element.
pub const NAMESPACE: &str = "http://qifstandards.org/xsd/qif3";

/// The version of the schemas written (`versionQIF`).
pub const VERSION: &str = "3.0.0";
