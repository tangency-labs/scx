// Written for solidcorex. Apache-2.0.
//! The readers.
//!
//! A document is hostile input. Its XML is read within fixed limits (`xml`) into a flat list
//! of the elements a reader asks for (`tree`), never more than [`MAX_ELEMENTS`]; what a reader
//! does not ask for is checked for its syntax and passed over. A count the document states is
//! never believed. Nothing recurses.
//!
//! Modules, bottom to top: `error`, `xml`, `tree`, `units`, `results`; `document`,
//! `geometry`, `requirements`, `model`.

mod document;
mod error;
mod geometry;
mod model;
mod requirements;
mod results;
mod tree;
mod units;
mod xml;

pub use document::Unread;
pub use error::{Malformed, Position, ReadError, XmlFault, XmlLimit};
pub use model::{Model, ModelBody, NotRead, model};
pub use results::{
    Component, Measurement, Quantity, Reference, Requirement, ResultSet, Results, Skipped, Status,
    Unreadable, results,
};
pub use tree::{MAX_ELEMENTS, MAX_WORK};
pub use xml::{MAX_ATTRIBUTES, MAX_BYTES, MAX_DEPTH, MAX_NAME, MAX_NODES};
