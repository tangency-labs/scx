// Written for solidcorex (issue #430).
//! The external files a part is defined or documented by, as the file names them.
//!
//! An assembly may be spread over several files: a structure file holds the products and their
//! placements, and each part's geometry is in a file of its own that the structure file names.
//! The records are those of the CAx-IF recommended practices for external references
//! (version 3.1, sections 5.2, 6.1 and 6.2):
//!
//! - a `DOCUMENT_FILE`, given to a part by an `APPLIED_DOCUMENT_REFERENCE` (or AP203's
//!   `CC_DESIGN_SPECIFICATION_REFERENCE`) or listed by the part's
//!   `PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS`;
//! - its name and folder, an `APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT` and its
//!   `EXTERNAL_SOURCE`; with none, or an empty name, the source's text and then the document's
//!   own id stand for the name (the practices' section 5.2.3.1);
//! - its version, an `APPLIED_IDENTIFICATION_ASSIGNMENT` in the role `version` (section 5.2.2);
//! - a managed document (section 6.2): the part's reference is to a `DOCUMENT` that a
//!   `DOCUMENT_PRODUCT_EQUIVALENCE` makes a product, whose definition lists the files.
//!
//! # What each link may join
//!
//! A link is read only where both its ends are of the kinds it is for; with any other end it says
//! nothing of documents. A **document** is an instance with a `DOCUMENT`, `DOCUMENT_FILE` or
//! `DOCUMENT_WITH_CLASS` record. A **product** is a `PRODUCT`, a version or a definition of one;
//! it is a **managed document** where an equivalence says so, else a **part**.
//!
//! | Link | From | To | Says |
//! |---|---|---|---|
//! | `APPLIED_DOCUMENT_REFERENCE`, `CC_DESIGN_SPECIFICATION_REFERENCE` | document | product (the ends either way round) | the document is given to the product and all its definitions |
//! | `PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS` | definition | documents | they are given to that definition |
//! | `DOCUMENT_PRODUCT_EQUIVALENCE` | document | product | the product is that managed document: the files given to it are the parts' the document is given to |
//! | `APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT` | name and source | documents | where the file is |
//! | `APPLIED_IDENTIFICATION_ASSIGNMENT` | version | documents | the file's version |
//! | `DOCUMENT_REPRESENTATION_TYPE` | `physical` | document | it is no file |
//! | a property `external definition` | document | representation | the file defines that shape |
//! | a property `document property` | document | representation | the file's data format |
//! | `PRODUCT_DEFINITION_SHAPE` | part's definition | representation, by either link below | that is the part's shape |
//! | any other property, whatever its name | part's definition, or its `PRODUCT_DEFINITION_SHAPE` | representation, by `SHAPE_DEFINITION_REPRESENTATION` alone | that is the part's shape |
//!
//! A property is joined to its representation by a `PROPERTY_DEFINITION_REPRESENTATION` or a
//! `SHAPE_DEFINITION_REPRESENTATION`. Representations joined by plain relationships are one
//! shape. A document reference to anything else (an occurrence, a shape, a tolerancing
//! context) gives no part a file.
//!
//! [`named`] gives each file of a whole assembly once, with the parts that name it.
//!
//! **Nothing here opens a file.** The names are text a stranger wrote. [`ExternalFile::location`]
//! gives the text unchanged, and says when following it would leave the folder of the file that
//! names it ([`Location::Marked`]): what to open is the caller's decision.
//!
//! **Do not trust the text**, marked or not. A caller that opens a [`Location::Below`] resolves it
//! against the folder first and checks that the result is still in it, since a link there may lead
//! elsewhere. One that shows any of these texts bounds its length and escapes it as for any
//! foreign text: only control characters are marked, not those that are invisible or turn the
//! direction of writing.
//!
//! The files the caller did read are joined into one assembly by [`join`](join::join), and
//! [`write_files`](crate::write::write_files) writes an assembly this way.
//!
//! A document that states it is physical (a printout) is no file and is not listed. The
//! REFERENCE section of a Part 21 edition 3 file, which names single entities of other files,
//! is handled separately by [`points`] for deliveries of Cartesian points, directions and placements.

pub mod join;
pub mod points;

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap};
use std::rc::Rc;

use scx_p21::exchange::{Exchange, InIdOrder, Instance, Param};
use scx_p21::product::{ProductStructure, Representation, representation_params};

use crate::products::{Part, ProductTree, Related};
use crate::report::ImportWarning;

/// The most references to external files one read follows: past it the rest are left out
/// ([`ImportWarning::ExternalFilesLeftOut`]). A document of `n` files that `m` parts share is
/// `n * m` of them, so a small file can ask for very many.
pub const MAX_EXTERNAL_FILES: usize = 100_000;

/// The most bytes of text the external files of one read hold together, for the same reason: one
/// long name shared by many parts is copied for each.
pub const MAX_EXTERNAL_TEXT: usize = 1 << 24;

/// A file outside this one that a part refers to. Its texts are the file's own, unchanged.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExternalFile {
    /// The `DOCUMENT_FILE`, or a `DOCUMENT` or `DOCUMENT_WITH_CLASS` that is located (entity id).
    pub document: u64,
    /// The document's own id, which often repeats the name.
    pub id: String,
    /// The version of the file, not of the part; empty: not said.
    pub version: String,
    /// The file's name.
    pub name: String,
    /// The folder or address it is in, relative to the file that names it; empty: the same
    /// folder.
    pub folder: String,
    /// What the document is, its `DOCUMENT_TYPE` (`geometry`, `drawing`, ...); empty: not said.
    pub kind: String,
    /// The data format the file states for it (`STEP AP242`, ...); empty: not said.
    pub format: String,
    /// Whether the file says that this document is the part's shape, not only something about
    /// the part: a property `external definition` of the document, whose representation is this
    /// part's shape or no part's.
    pub defines_shape: bool,
}

/// Where an [`ExternalFile`] says it is.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Location {
    /// A relative path that stays, as written, in or below the folder of the file that names
    /// it. (A link in that folder may still lead elsewhere: only a file system can say.)
    Below(String),
    /// Text that is not such a path. Opening it could reach any place the program can.
    Marked {
        /// The text, unchanged.
        text: String,
        /// What is wrong with it.
        why: Mark,
    },
}

impl Location {
    /// The text, marked or not.
    #[must_use]
    pub fn text(&self) -> &str {
        match self {
            Self::Below(text) | Self::Marked { text, .. } => text,
        }
    }

    /// What is wrong with the text, if anything.
    #[must_use]
    pub const fn mark(&self) -> Option<Mark> {
        match self {
            Self::Below(_) => None,
            Self::Marked { why, .. } => Some(*why),
        }
    }
}

/// Why a location is not a plain path below the folder of the file that names it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Mark {
    /// It names no file: it is blank, or a folder (`parts/`, `.`).
    Unnamed,
    /// It holds a control character, or a colon that is neither a drive's nor a scheme's.
    Odd,
    /// An address with a scheme (`http:`, `file:`).
    Address,
    /// It starts at a root, a drive, a server or a home folder.
    Absolute,
    /// It has a step up (`..`), also one written `%2e%2e`.
    Climbs,
    /// A step of it is a device's name to Windows (`NUL`, `COM1`), which opens the device in any
    /// folder and with any extension. Marked on every system, so that a file reads the same.
    Device,
}

impl Mark {
    /// The mark's stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Unnamed => "step_external_unnamed",
            Self::Odd => "step_external_odd",
            Self::Address => "step_external_address",
            Self::Absolute => "step_external_absolute",
            Self::Climbs => "step_external_climbs",
            Self::Device => "step_external_device",
        }
    }
}

impl ExternalFile {
    /// Where the file is said to be: its folder and its name, joined with a `/` where the folder
    /// does not end in a separator, else unchanged. Marked where the whole, the folder alone or
    /// the name alone is not a plain path below the folder of the file that names it (a caller's
    /// path type may drop the folder before a name that is absolute).
    #[must_use]
    pub fn location(&self) -> Location {
        let (folder, name) = (self.folder.as_str(), self.name.as_str());
        let text = if folder.trim().is_empty() {
            name.to_owned()
        } else if folder.ends_with(['/', '\\']) || name.is_empty() {
            format!("{folder}{name}")
        } else {
            format!("{folder}/{name}")
        };
        let why = [name, folder, text.as_str()]
            .into_iter()
            .find_map(mark)
            .or_else(|| is_folder(name).then_some(Mark::Unnamed));
        match why {
            Some(why) => Location::Marked { text, why },
            None => Location::Below(text),
        }
    }
}

/// A file a product tree names, once, with who uses it ([`named`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Named<'a> {
    /// The file, as the first part that names it has it.
    pub file: &'a ExternalFile,
    /// The parts that name it (indices into [`ProductTree::parts`]), in order.
    pub parts: Vec<usize>,
    /// How many instances those parts have in the assembly.
    pub uses: usize,
}

/// The files `tree` names, each location once, in the order first met: what a caller has to
/// find. Two locations are one file where their texts are the same ([`Location::text`]).
#[must_use]
pub fn named(tree: &ProductTree) -> Vec<Named<'_>> {
    let mut uses = vec![0_usize; tree.parts.len()];
    for i in &tree.instances {
        if let Some(n) = uses.get_mut(i.part) {
            *n += 1;
        }
    }
    let mut out: Vec<Named<'_>> = Vec::new();
    let mut at: BTreeMap<String, usize> = BTreeMap::new();
    for ((p, part), uses) in tree.parts.iter().enumerate().zip(uses) {
        for file in &part.external_files {
            let new = out.len();
            let k = *at.entry(file.location().text().to_owned()).or_insert(new);
            if k == new {
                out.push(Named {
                    file,
                    parts: Vec::new(),
                    uses: 0,
                });
            }
            // A part may name one file through two documents.
            if let Some(n) = out.get_mut(k).filter(|n| n.parts.last() != Some(&p)) {
                n.parts.push(p);
                n.uses += uses;
            }
        }
    }
    out
}

/// Whether `name` ends in no file's name: it is blank, or its last step is nothing or a `.`.
fn is_folder(name: &str) -> bool {
    let name = unescaped(name);
    let last = name.rsplit(['/', '\\']).next().unwrap_or_default();
    last.trim_matches(|c: char| c == '.' || c.is_whitespace())
        .is_empty()
}

/// What makes `text` something other than a relative path without a step up.
fn mark(text: &str) -> Option<Mark> {
    // A reader of addresses undoes the escapes before it walks the path.
    let plain = unescaped(text);
    if text.chars().chain(plain.chars()).any(char::is_control) {
        return Some(Mark::Odd);
    }
    let plain = plain.trim();
    if plain.starts_with(['/', '\\']) {
        return Some(Mark::Absolute);
    }
    let mut steps = plain.split(['/', '\\']);
    if let Some((scheme, _)) = plain.split_once(':') {
        let letters = scheme.starts_with(|c: char| c.is_ascii_alphabetic())
            && scheme
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || matches!(c, '+' | '-' | '.'));
        return Some(match (letters, scheme.len()) {
            (true, 1) => Mark::Absolute,
            (true, _) => Mark::Address,
            _ => Mark::Odd,
        });
    }
    // `~` and `~name` are home folders to a shell.
    if plain.starts_with('~') {
        return Some(Mark::Absolute);
    }
    // Some systems drop the dots and spaces a step ends with, so `.. ` and `...` climb too.
    let climbs = |s: &str| s.trim().len() >= 2 && s.chars().all(|c| c == '.' || c.is_whitespace());
    if steps.clone().any(climbs) {
        return Some(Mark::Climbs);
    }
    steps.any(device).then_some(Mark::Device)
}

/// `text` with its escapes undone (`%2e`, and those of a character of several bytes in UTF-8, one
/// after the other). An escape that is part of no such character stays as it is.
fn unescaped(text: &str) -> String {
    use core::fmt::Write as _;
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some((before, from)) = rest.split_once('%') {
        out.push_str(before);
        // The bytes of the escapes that follow one another here.
        let mut bytes = Vec::new();
        let mut after = Some(from);
        rest = from;
        while let Some((byte, next)) = after.and_then(escaped) {
            bytes.push(byte);
            rest = next;
            after = next.strip_prefix('%');
        }
        if bytes.is_empty() {
            out.push('%');
        }
        for chunk in bytes.utf8_chunks() {
            out.push_str(chunk.valid());
            for byte in chunk.invalid() {
                write!(out, "%{byte:02X}").ok();
            }
        }
    }
    out.push_str(rest);
    out
}

/// The byte whose two digits `text` starts with, and the rest.
fn escaped(text: &str) -> Option<(u8, &str)> {
    let digits = text
        .get(..2)
        .filter(|h| h.bytes().all(|b| b.is_ascii_hexdigit()))?;
    Some((u8::from_str_radix(digits, 16).ok()?, text.get(2..)?))
}

/// Whether Windows takes the step `step` of a path for a device: its name up to the first dot,
/// less the spaces at its end, in any case.
pub(crate) fn device(step: &str) -> bool {
    let name = step.split('.').next().unwrap_or_default().trim();
    let is = |n: &str| name.eq_ignore_ascii_case(n);
    if ["con", "prn", "aux", "nul", "conin$", "conout$"]
        .into_iter()
        .any(is)
    {
        return true;
    }
    // COM and LPT with one digit, a superscript one too.
    let mut chars = name.chars();
    let number = chars.next_back();
    let port = chars.as_str();
    (port.eq_ignore_ascii_case("com") || port.eq_ignore_ascii_case("lpt"))
        && number.is_some_and(|c| c.is_ascii_digit() || matches!(c, '\u{b9}' | '\u{b2}' | '\u{b3}'))
}

/// A record that gives documents to parts.
enum Given<'a> {
    /// A definition and the documents it lists.
    Listed(u64, &'a [Param]),
    /// A document and the items it is given to.
    Reference(u64, &'a [Param]),
}

/// The records about documents, by the entity they are about.
#[derive(Default)]
struct Records<'a> {
    /// What gives documents to parts, of both forms, in the order of the records.
    given: Vec<Given<'a>>,
    /// Each document's name and folder, and whether their role says that this is what they are:
    /// the first that does, else the first with no role.
    located: BTreeMap<u64, (bool, &'a str, &'a str)>,
    /// The roles and the sources' texts met: many records may share one, and its text may be
    /// long, so each is read once.
    roles: BTreeMap<u64, Role>,
    sources: BTreeMap<u64, &'a str>,
    /// Each document's version: the first given.
    revised: BTreeMap<u64, &'a str>,
    /// The products, versions or definitions that are a document
    /// (`DOCUMENT_PRODUCT_EQUIVALENCE`), by document.
    versions: BTreeMap<u64, Vec<u64>>,
    /// The product versions and their products.
    formations: Vec<(u64, u64)>,
    /// The documents stated to be physical.
    physical: BTreeSet<u64>,
    /// The properties of documents: the property, its name and the document.
    properties: BTreeMap<u64, (&'a str, u64)>,
    /// The representations of properties: the property, its representation, and whether it is
    /// one as a shape (a `SHAPE_DEFINITION_REPRESENTATION`).
    represented: Vec<(u64, u64, bool)>,
}

fn id(p: &[Param], at: usize) -> Option<u64> {
    p.get(at).and_then(Param::as_ref_id)
}

/// The string at `at`, plain or typed (`IDENTIFIER('...')`), empty where there is none.
fn text(p: &[Param], at: usize) -> &str {
    let p = match p.get(at) {
        Some(Param::Typed { value, .. }) => Some(&**value),
        p => p,
    };
    p.and_then(Param::as_str).unwrap_or_default()
}

/// The attributes `e` has from its supertype `name`: a complex instance keeps them in a record of
/// that name, a simple one before its own, in `p`.
fn inherited<'a>(e: &'a Instance, name: &str, p: &'a [Param]) -> &'a [Param] {
    e.record(name).unwrap_or(p)
}

/// What an `IDENTIFICATION_ROLE` says an identification is.
#[derive(Clone, Copy, PartialEq)]
enum Role {
    /// Nothing: no role, or a blank one.
    Unsaid,
    /// Where a digital file is: the role of section 5.2.3.2, also as section 6.2's example
    /// misspells it, and those of section 6.3.6.1.
    Location,
    /// The version of a file (section 5.2.2.2).
    Version,
    /// Anything else, such as a number in a data management system.
    Other,
}

impl Role {
    fn of(name: &str) -> Self {
        let name = name.trim();
        let is = |names: &[&str]| names.iter().any(|n| name.eq_ignore_ascii_case(n));
        if name.is_empty() {
            Self::Unsaid
        } else if is(&[
            "external document id and location",
            "exernal document id and location",
            "url",
            "ftp",
            "technical data package",
        ]) {
            Self::Location
        } else if is(&["version"]) {
            Self::Version
        } else {
            Self::Other
        }
    }
}

/// Every instance of the file, by id. [`Exchange::get`] goes through the DATA sections one by one,
/// and a file may have very many; here the sections are gone through once.
struct All<'a>(InIdOrder<'a>);

impl<'a> All<'a> {
    fn get(&self, e: u64) -> Option<&'a Instance> {
        match &self.0 {
            InIdOrder::One(all) => {
                let at = all.binary_search_by_key(&e, |i| i.0).ok()?;
                all.get(at).map(|i| &i.1)
            }
            InIdOrder::Merged(all) => {
                let at = all.binary_search_by_key(&e, |i| i.0).ok()?;
                all.get(at).map(|i| i.1)
            }
        }
    }
}

/// The record of `e` called `name`: a simple instance's, or a complex one's part.
fn of<'a>(ex: &All<'a>, e: u64, name: &str) -> Option<&'a [Param]> {
    ex.get(e).and_then(|i| i.record(name))
}

/// The document's own attributes, where `e` is a document. A complex instance has them in its
/// `DOCUMENT` record.
pub(crate) fn document(e: &Instance) -> Option<&[Param]> {
    ["DOCUMENT", "DOCUMENT_FILE", "DOCUMENT_WITH_CLASS"]
        .iter()
        .find_map(|name| e.record(name))
}

/// Whether `#e` is a document.
fn is_document(ex: &All<'_>, e: u64) -> bool {
    ex.get(e).and_then(document).is_some()
}

/// Whether `#e` has a record of one of `names`.
fn is_one_of(ex: &All<'_>, e: u64, names: &[&str]) -> bool {
    ex.get(e).is_some_and(|i| names.iter().any(|n| i.has(n)))
}

const PRODUCT: &[&str] = &["PRODUCT"];
const VERSION: &[&str] = &[
    "PRODUCT_DEFINITION_FORMATION",
    "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE",
];
const VIEW: &[&str] = &[
    "PRODUCT_DEFINITION",
    "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS",
];

/// Whether `#e` is a product, a version or a definition of one.
fn is_product(ex: &All<'_>, e: u64) -> bool {
    [PRODUCT, VERSION, VIEW]
        .iter()
        .any(|names| is_one_of(ex, e, names))
}

/// Whether `#e` is a representation: it lists items. The links to one (a
/// `SHAPE_DEFINITION_REPRESENTATION` and its like) are named alike and list none.
/// [`representation_params`] knows a simple instance by the end of its name, which two subtypes
/// of `SHAPE_REPRESENTATION` do not have; their attributes start the same.
fn is_representation(ex: &All<'_>, e: u64) -> bool {
    let own = |i| {
        representation_params(i)
            .or_else(|| i.record("SHAPE_REPRESENTATION_WITH_PARAMETERS"))
            .or_else(|| i.record("TESSELLATED_SHAPE_REPRESENTATION_WITH_ACCURACY_PARAMETERS"))
    };
    ex.get(e)
        .and_then(own)
        .and_then(|p| p.get(1))
        .is_some_and(|items| items.as_list().is_some())
}

impl<'a> Records<'a> {
    fn new(ex: &All<'a>) -> Self {
        let mut out = Self::default();
        for (e, i) in ex.0.iter() {
            for r in i.records() {
                out.record(ex, e, i, &r.name, &r.params);
            }
        }
        out
    }

    /// The role the identification with the attributes `own` is in.
    fn role(&mut self, ex: &All<'a>, own: &[Param]) -> Role {
        let Some(r) = id(own, 1) else {
            return Role::Unsaid;
        };
        *self.roles.entry(r).or_insert_with(|| {
            Role::of(of(ex, r, "IDENTIFICATION_ROLE").map_or("", |r| text(r, 0)))
        })
    }

    /// The text of the `EXTERNAL_SOURCE` `s`, empty where it is blank.
    fn source(&mut self, ex: &All<'a>, s: u64) -> &'a str {
        self.sources.entry(s).or_insert_with(|| {
            let own = of(ex, s, "EXTERNAL_SOURCE").or_else(|| of(ex, s, "KNOWN_SOURCE"));
            let source = text(own.unwrap_or(&[]), 0);
            if source.trim().is_empty() { "" } else { source }
        })
    }

    fn record(&mut self, ex: &All<'a>, e: u64, i: &'a Instance, name: &str, p: &'a [Param]) {
        match name {
            "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS" => {
                // A complex instance keeps the inherited attributes in a record of their own.
                let at = if i.is_complex() { 0 } else { 4 };
                if let Some(list) = p.get(at).and_then(Param::as_list) {
                    self.given.push(Given::Listed(e, list));
                }
            }
            "APPLIED_DOCUMENT_REFERENCE" | "CC_DESIGN_SPECIFICATION_REFERENCE" => {
                let d = id(inherited(i, "DOCUMENT_REFERENCE", p), 0);
                if let (Some(d), Some(items)) = (d, p.last().and_then(Param::as_list)) {
                    self.given.push(Given::Reference(d, items));
                }
            }
            "APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT" => {
                let own = inherited(i, "IDENTIFICATION_ASSIGNMENT", p);
                let stated = match self.role(ex, own) {
                    Role::Unsaid => false,
                    Role::Location => true,
                    Role::Version | Role::Other => return,
                };
                // The source is the one attribute of the record between the two.
                let source = i
                    .record("EXTERNAL_IDENTIFICATION_ASSIGNMENT")
                    .map_or_else(|| id(p, 2), |r| id(r, 0));
                let folder = source.map_or("", |s| self.source(ex, s));
                let (name, folder) = match text(own, 0) {
                    n if n.trim().is_empty() => (folder, ""),
                    n => (n, folder),
                };
                if name.is_empty() {
                    return;
                }
                let items = p.last().and_then(Param::as_list).unwrap_or(&[]);
                let items = items.iter().filter_map(Param::as_ref_id);
                for d in items.filter(|d| is_document(ex, *d)) {
                    let at = (stated, name, folder);
                    let known = self.located.entry(d).or_insert(at);
                    if stated && !known.0 {
                        *known = at;
                    }
                }
            }
            "APPLIED_IDENTIFICATION_ASSIGNMENT" => {
                let own = inherited(i, "IDENTIFICATION_ASSIGNMENT", p);
                if self.role(ex, own) != Role::Version {
                    return;
                }
                let version = text(own, 0);
                let items = p.last().and_then(Param::as_list).unwrap_or(&[]);
                let items = items.iter().filter_map(Param::as_ref_id);
                for d in items.filter(|d| is_document(ex, *d)) {
                    self.revised.entry(d).or_insert(version);
                }
            }
            "DOCUMENT_PRODUCT_EQUIVALENCE" => {
                let own = inherited(i, "DOCUMENT_PRODUCT_ASSOCIATION", p);
                let d = id(own, 2).filter(|d| is_document(ex, *d));
                let product = id(own, 3).filter(|e| is_product(ex, *e));
                if let (Some(d), Some(version)) = (d, product) {
                    self.versions.entry(d).or_default().push(version);
                }
            }
            "PRODUCT_DEFINITION_FORMATION"
            | "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE" => {
                let product = id(p, 2).filter(|e| is_one_of(ex, *e, PRODUCT));
                self.formations.extend(product.map(|product| (e, product)));
            }
            "DOCUMENT_REPRESENTATION_TYPE" => {
                if text(p, 0).eq_ignore_ascii_case("physical") {
                    self.physical
                        .extend(id(p, 1).filter(|d| is_document(ex, *d)));
                }
            }
            // The subtype for shapes has the same attributes; in a complex instance its record
            // is empty.
            "PROPERTY_DEFINITION" | "PRODUCT_DEFINITION_SHAPE" => {
                let name = text(p, 0);
                if !matches!(name, DEFINITION | PROPERTY) {
                    return;
                }
                if let Some(d) = id(p, 2).filter(|d| is_document(ex, *d)) {
                    self.properties.insert(e, (name, d));
                }
            }
            "PROPERTY_DEFINITION_REPRESENTATION" | "SHAPE_DEFINITION_REPRESENTATION" => {
                let rep = id(p, 1).filter(|e| is_representation(ex, *e));
                if let (Some(property), Some(rep)) = (id(p, 0), rep) {
                    let shape = i.has("SHAPE_DEFINITION_REPRESENTATION");
                    self.represented.push((property, rep, shape));
                }
            }
            _ => {}
        }
    }
}

/// The property that says a document is a shape's definition.
const DEFINITION: &str = "external definition";
/// The property that says something about a document itself.
const PROPERTY: &str = "document property";

/// The data format `rep` states: its descriptive item `data format`.
fn format<'a>(ex: &All<'a>, rep: u64) -> Option<&'a str> {
    let items = representation_params(ex.get(rep)?)?.get(1)?.as_list()?;
    items.iter().filter_map(Param::as_ref_id).find_map(|i| {
        let e = ex.get(i)?;
        let own = e.record("DESCRIPTIVE_REPRESENTATION_ITEM")?;
        // The value is the item's last attribute, after the name it inherits.
        let name = text(inherited(e, "REPRESENTATION_ITEM", own), 0);
        (name == "data format").then(|| text(own, own.len().saturating_sub(1)))
    })
}

/// Each representation of `structure` that is one shape with an earlier one, with the first of
/// them: the shapes the walk of the bodies finds from any one of them.
fn joined(structure: &ProductStructure, related: &Related) -> BTreeMap<u64, u64> {
    let representations = &structure.representations;
    let first_of = |(at, r): (usize, &Representation)| {
        let first = representations.get(related.group(at))?.entity;
        (first != r.entity).then_some((r.entity, first))
    };
    let all = representations.iter().enumerate();
    all.filter_map(first_of).collect()
}

/// Gives each part of `parts` the external files the file names for it, in the order of the
/// records that give them (by entity id, as everything a read lists): a warning where the limits
/// left some out, and the managed documents that gave a part a file.
pub(crate) fn fill(
    ex: &Exchange,
    structure: &ProductStructure,
    related: &Related,
    parts: &mut [Part],
) -> (Option<ImportWarning>, BTreeSet<u64>) {
    let ex = &All(ex.in_id_order());
    let records = Records::new(ex);
    if records.given.is_empty() {
        return (None, BTreeSet::new());
    }
    let mut part_of: BTreeMap<u64, usize> = BTreeMap::new();
    // The definitions of each product version and each product: a document may be given to those.
    let mut below: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
    let mut above: BTreeMap<u64, u64> = records.formations.iter().copied().collect();
    for (at, part) in parts.iter().enumerate() {
        part_of.insert(part.definition, at);
        let version = ex.get(part.definition).and_then(|i| {
            id(
                i.record("PRODUCT_DEFINITION").unwrap_or_else(|| i.params()),
                2,
            )
        });
        // Only a version is one, whatever a definition names, and only a product a product.
        let Some(version) = version.filter(|v| is_one_of(ex, *v, VERSION)) else {
            continue;
        };
        below.entry(version).or_default().push(part.definition);
        let product = ex.get(version).and_then(|i| {
            // A complex instance's first record may be a subtype's.
            let own = i.record("PRODUCT_DEFINITION_FORMATION");
            id(own.unwrap_or_else(|| i.params()), 2)
        });
        above.insert(part.definition, version);
        if let Some(product) = product.filter(|p| is_one_of(ex, *p, PRODUCT)) {
            above.insert(version, product);
            below.entry(product).or_default().push(part.definition);
        }
    }
    // The definitions that are documents, not parts: their files are the parts' they are given to.
    let versions: BTreeSet<u64> = records.versions.values().flatten().copied().collect();
    let mut documents: BTreeSet<u64> = versions
        .iter()
        .filter_map(|v| below.get(v))
        .flatten()
        .copied()
        .collect();
    // An equivalence may also name a definition itself.
    documents.extend(versions);
    let mut formats: BTreeMap<u64, &str> = BTreeMap::new();
    // The shapes each document is stated to define, and the definitions' own shapes.
    let mut defining: BTreeMap<u64, BTreeSet<u64>> = BTreeMap::new();
    for (name, d) in records.properties.values() {
        if *name == DEFINITION {
            defining.entry(*d).or_default();
        }
    }
    let mut shapes: BTreeMap<u64, BTreeSet<u64>> = BTreeMap::new();
    for (property, rep, shape) in &records.represented {
        if let Some((DEFINITION, d)) = records.properties.get(property) {
            defining.entry(*d).or_default().insert(*rep);
            continue;
        }
        // Its PRODUCT_DEFINITION_SHAPE is the part's shape however it is linked. A plain
        // PROPERTY_DEFINITION, of the part or of its shape, is a shape only where the link says
        // so: any other property (a mass, a validation property) has a representation too.
        let shape_of = |property| of(ex, property, "PRODUCT_DEFINITION_SHAPE");
        let of_what = |property| {
            shape_of(property)
                .filter(|p| !p.is_empty())
                .or_else(|| of(ex, property, "PROPERTY_DEFINITION"))
                .and_then(|p| id(p, 2))
        };
        if !shape && shape_of(*property).is_none() {
            continue;
        }
        let of_part = |d: &u64| part_of.contains_key(d) && !documents.contains(d);
        let first = of_what(*property);
        let part = first.filter(of_part).or_else(|| {
            first
                .filter(|f| shape_of(*f).is_some())
                .and_then(of_what)
                .filter(of_part)
        });
        if let Some(definition) = part {
            shapes.entry(definition).or_default().insert(*rep);
        }
    }
    // Representations joined by plain relationships are one shape, so each stands for all it is
    // joined to.
    if !defining.is_empty() {
        let same = joined(structure, related);
        for reps in defining.values_mut().chain(shapes.values_mut()) {
            *reps = reps
                .iter()
                .map(|r| same.get(r).copied().unwrap_or(*r))
                .collect();
        }
    }
    // A shape of no part does not say whose the document is.
    let of_parts: BTreeSet<u64> = shapes.values().flatten().copied().collect();
    for reps in defining.values_mut() {
        reps.retain(|r| of_parts.contains(r));
    }
    // Each representation is read once, however many properties share it.
    let mut stated: BTreeMap<u64, Option<&str>> = BTreeMap::new();
    for (property, rep, _) in &records.represented {
        if let Some((PROPERTY, d)) = records.properties.get(property)
            && let Some(f) = *stated.entry(*rep).or_insert_with(|| format(ex, *rep))
        {
            formats.entry(*d).or_insert(f);
        }
    }
    // The documents given to each definition, version or product, by either form of record, with
    // the record's place among them: where a managed document's files are found. Only what names
    // an entity is kept, once, since a list may be gone through for each reference to it.
    let mut given_to: BTreeMap<u64, Vec<(usize, u64)>> = BTreeMap::new();
    // The document and what it is given to, of a reference's two ends; `None` where they are not
    // a document and a product. The practices' own section 6.2 writes them the other way round.
    let ends = |first: u64, item: u64| {
        [(first, item), (item, first)]
            .into_iter()
            .find(|(d, to)| is_document(ex, *d) && is_product(ex, *to))
    };
    if !documents.is_empty() {
        for (at, given) in records.given.iter().enumerate() {
            match given {
                Given::Listed(definition, docs) => {
                    let docs = docs.iter().filter_map(Param::as_ref_id);
                    given_to
                        .entry(*definition)
                        .or_default()
                        .extend(docs.map(|d| (at, d)));
                }
                Given::Reference(first, items) => {
                    for item in items.iter().filter_map(Param::as_ref_id) {
                        if let Some((d, to)) = ends(*first, item) {
                            given_to.entry(to).or_default().push((at, d));
                        }
                    }
                }
            }
        }
    }
    let mut under: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
    if !documents.is_empty() {
        for (&e, &of) in &above {
            under.entry(of).or_default().push(e);
        }
    }
    let managed = Managed {
        above,
        under,
        given_to,
    };
    let mut fill = Fill {
        ex,
        records: &records,
        formats,
        defining: defining.into_iter().map(|(d, r)| (d, r.into())).collect(),
        shapes: shapes.into_iter().map(|(d, r)| (d, r.into())).collect(),
        given: BTreeSet::new(),
        managed: BTreeSet::new(),
        steps: 0,
        bytes: 0,
        full: false,
    };
    for given in &records.given {
        if fill.full {
            break;
        }
        match given {
            Given::Listed(definition, docs) => {
                let Some(&at) = part_of.get(definition) else {
                    continue;
                };
                if documents.contains(definition) {
                    continue;
                }
                for d in docs.iter().filter_map(Param::as_ref_id) {
                    if fill.full {
                        break;
                    }
                    fill.document(d, at, &managed, parts);
                }
            }
            Given::Reference(first, items) => {
                for item in items.iter().filter_map(Param::as_ref_id) {
                    let Some((d, to)) = ends(*first, item) else {
                        continue;
                    };
                    let one = [to];
                    let to = below.get(&to).map_or(&one[..], Vec::as_slice);
                    for t in to {
                        if fill.full {
                            break;
                        }
                        // A document's own files are the parts' it is given to. Passing over it
                        // is a step too: very many references may name its product.
                        if documents.contains(t) {
                            fill.step();
                        } else if let Some(at) = part_of.get(t) {
                            fill.document(d, *at, &managed, parts);
                        }
                    }
                }
            }
        }
    }
    let left_out = fill.full.then_some(ImportWarning::ExternalFilesLeftOut {
        limit: MAX_EXTERNAL_FILES,
    });
    (left_out, fill.managed)
}

/// Where a managed document's files are found.
struct Managed {
    /// The version each definition is of, and the product each version is of.
    above: BTreeMap<u64, u64>,
    /// The other way round.
    under: BTreeMap<u64, Vec<u64>>,
    /// The documents given to each product, version and definition, each with its record's place
    /// among those that give documents.
    given_to: BTreeMap<u64, Vec<(usize, u64)>>,
}

impl Managed {
    /// The documents given to any of `entities`, in the order of the records.
    fn files(&self, entities: &BTreeSet<u64>) -> impl Iterator<Item = u64> + '_ {
        let mut lists: Vec<&[(usize, u64)]> = entities
            .iter()
            .filter_map(|e| self.given_to.get(e).map(Vec::as_slice))
            .collect();
        // The first record of each list not yet taken, the earliest on top.
        let mut firsts: BinaryHeap<Reverse<(usize, usize)>> = lists
            .iter()
            .enumerate()
            .filter_map(|(l, list)| Some(Reverse((list.first()?.0, l))))
            .collect();
        core::iter::from_fn(move || {
            let Reverse((_, l)) = firsts.pop()?;
            let list = lists.get_mut(l)?;
            let (first, rest) = list.split_first()?;
            *list = rest;
            firsts.extend(rest.first().map(|next| Reverse((next.0, l))));
            Some(first.1)
        })
    }
}

struct Fill<'a> {
    ex: &'a All<'a>,
    records: &'a Records<'a>,
    formats: BTreeMap<u64, &'a str>,
    /// The parts' shapes each document is stated to define; empty: it does not say whose.
    defining: BTreeMap<u64, Rc<BTreeSet<u64>>>,
    /// Each part's own shapes, by its definition.
    shapes: BTreeMap<u64, Rc<BTreeSet<u64>>>,
    /// The (part, document) pairs given.
    given: BTreeSet<(usize, u64)>,
    /// The managed documents that gave a part a file.
    managed: BTreeSet<u64>,
    steps: usize,
    bytes: usize,
    full: bool,
}

impl Fill<'_> {
    /// Gives the part at `at` the document `d`: the file it is, or the files of the managed
    /// document it is, those of all its entities in the one order of the records that give them.
    fn document(&mut self, d: u64, at: usize, managed: &Managed, parts: &mut [Part]) {
        self.file(d, at, parts);
        let Some(entities) = self.entities(d, managed) else {
            return;
        };
        for f in managed.files(&entities) {
            if self.full {
                return;
            }
            self.file(f, at, parts);
            if self.given.contains(&(at, f)) {
                self.managed.insert(d);
            }
        }
    }

    /// The products, versions and definitions that are the managed document `d`: those its
    /// equivalences name, what each is a version or a definition of, and the versions and
    /// definitions of each. Each is a step; `None` past the limit, since the first of the files
    /// is known only from all of them.
    fn entities(&mut self, d: u64, managed: &Managed) -> Option<BTreeSet<u64>> {
        let mut all = BTreeSet::new();
        for &named in self.records.versions.get(&d).into_iter().flatten() {
            if !self.step() {
                return None;
            }
            all.insert(named);
            let version = managed.above.get(&named);
            all.extend(version);
            all.extend(version.and_then(|v| managed.above.get(v)));
            for &version in managed.under.get(&named).into_iter().flatten() {
                if !self.step() {
                    return None;
                }
                all.insert(version);
                for &definition in managed.under.get(&version).into_iter().flatten() {
                    if !self.step() {
                        return None;
                    }
                    all.insert(definition);
                }
            }
        }
        Some(all)
    }

    /// Counts one step; `false` past the limit.
    fn step(&mut self) -> bool {
        self.steps += 1;
        self.full |= self.steps > MAX_EXTERNAL_FILES;
        !self.full
    }

    /// Whether the document `d` is stated to define the shape of `definition`; `None` where the
    /// limit is met before that is known. The shorter of the document's shapes and the part's is
    /// looked through for each of the document's parts, so each look is a step.
    fn defines(&mut self, d: u64, definition: u64) -> Option<bool> {
        let Some(stated) = self.defining.get(&d).cloned() else {
            return Some(false);
        };
        if stated.is_empty() {
            return Some(true);
        }
        let own = self.shapes.get(&definition).cloned().unwrap_or_default();
        let (few, many) = if own.len() < stated.len() {
            (own, stated)
        } else {
            (stated, own)
        };
        for rep in few.iter() {
            if many.contains(rep) {
                return Some(true);
            }
            if !self.step() {
                return None;
            }
        }
        Some(false)
    }

    /// Gives the part at `at` the file `d`, if `d` is one.
    fn file(&mut self, d: u64, at: usize, parts: &mut [Part]) {
        if !self.step() || self.records.physical.contains(&d) {
            return;
        }
        let Some(e) = self.ex.get(d) else { return };
        let Some(own) = document(e) else { return };
        let (name, folder) = match self.records.located.get(&d) {
            Some(&(_, name, folder)) => (name, folder),
            // A document that is not a file and is located nowhere is only a title.
            None if e.has("DOCUMENT_FILE") => (text(own, 0), ""),
            None => return,
        };
        if self.given.contains(&(at, d)) {
            return;
        }
        let kind = id(own, 3).map_or("", |k| {
            text(of(self.ex, k, "DOCUMENT_TYPE").unwrap_or(&[]), 0)
        });
        let format = self.formats.get(&d).copied().unwrap_or_default();
        let version = self.records.revised.get(&d).copied().unwrap_or_default();
        let bytes = [text(own, 0), version, name, folder, kind, format]
            .iter()
            .map(|t| t.len())
            .sum::<usize>();
        if self.bytes + bytes > MAX_EXTERNAL_TEXT {
            self.full = true;
            return;
        }
        if let Some(part) = parts.get_mut(at) {
            // A file whose look at the shapes was cut short is left out, not given half read.
            let Some(defines_shape) = self.defines(d, part.definition) else {
                return;
            };
            self.bytes += bytes;
            self.given.insert((at, d));
            part.external_files.push(ExternalFile {
                document: d,
                id: text(own, 0).to_owned(),
                version: version.to_owned(),
                name: name.to_owned(),
                folder: folder.to_owned(),
                kind: kind.to_owned(),
                format: format.to_owned(),
                defines_shape,
            });
        }
    }
}
