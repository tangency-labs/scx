// Written for solidcorex. Apache-2.0.
//! The readers.
//!
//! A document is hostile input. Its XML is read within fixed limits (`xml`) into a flat list
//! of the elements a reader asks for (`tree`), never more than [`MAX_ELEMENTS`]; what a reader
//! does not ask for is checked for its syntax and passed over. A count the document states is
//! never believed. Nothing recurses.
//!
//! Modules, bottom to top: `error`, `xml`, `tree`, `units`, `results`, `plan`, `items`; `document`,
//! `agree`,
//! `geometry`, `covers`, `requirements`, `model`.

mod agree;
mod covers;
mod document;
mod error;
mod geometry;
mod items;
mod model;
mod placed;
mod plan;
mod requirements;
mod results;
mod tree;
mod units;
mod xml;

use scx_p21::units::Units;

pub use document::{LoopGap, NotRead, Unread};
pub use error::{Malformed, Position, ReadError, XmlFault, XmlLimit};
pub use items::{ExternalItem, ItemDocument, ItemResolution, item_document};
pub use model::{Model, ModelBody, model};
pub use plan::{
    ActionMethod, PlanAction, PlanChoices, PlanDocument, PlanFile, PlanFinding, PlanResolution,
    PlanScope, PlanWriteError, RuleCheck, RuleFinding, RuleReference, UnreadPlanForm,
    plan_document, plan_file,
};
pub use results::{
    Calibration, CalibrationMaster, Characteristic, Component, DeviceId, DeviceIssue, Measurement,
    MeasurementDevice, PlanReference, ProcessId, Quantity, Reference, Requirement, ResourceError,
    ResourceRole, ResultSet, Results, SimpleStudy, SimpleStudyPlan, Skipped, Status, StudyInput,
    StudyInputs, StudyPlanReference, Unreadable, results,
};
pub use tree::{MAX_ELEMENTS, MAX_WORK};
pub use xml::{MAX_ATTRIBUTES, MAX_BYTES, MAX_DEPTH, MAX_NAME, MAX_NODES};

/// How a document is read.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct ReadOptions {
    /// The units of the values of a document that states no primary unit, which the schemas
    /// allow without saying what then holds. With `None` such a value is
    /// [`Unreadable::Unit`] or [`Unread::Unit`]. The document's own units always win.
    pub assume_units: Option<Units>,
    /// How [`model`](model()) builds the bodies. The units and what a closed surface is come from
    /// the document and [`assume_units`](Self::assume_units), not from here.
    pub build: scx_step::ReadOptions,
    /// What a document may ask for.
    pub limits: Limits,
}

/// What a document may ask for, all of it together. The defaults are this module's constants.
///
/// These are counts, not memory: a document at the defaults, which allow for the largest real
/// ones, can take several GiB. For a file from an untrusted source set them lower, `bytes` first,
/// to what the program expects.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Limits {
    /// The most bytes, [`MAX_BYTES`]. Checked before anything is read.
    pub bytes: usize,
    /// The most nodes, read or passed over, [`MAX_NODES`].
    pub nodes: usize,
    /// The most elements kept in memory, [`MAX_ELEMENTS`].
    pub elements: usize,
    /// The most steps to follow references, [`MAX_WORK`].
    pub work: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            bytes: MAX_BYTES,
            nodes: MAX_NODES,
            elements: MAX_ELEMENTS,
            work: MAX_WORK,
        }
    }
}
