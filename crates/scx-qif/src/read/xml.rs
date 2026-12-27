// Written for solidcorex. Apache-2.0.
//! A document's XML, read with quick-xml and held to what a hostile file may not do.
//!
//! quick-xml finds the tags, checks that they pair up, resolves the namespaces and replaces the
//! five predefined entities. It reads more than XML 1.0 allows and has no bound on most of what
//! it reads, so this module adds:
//!
//! - bounds on the document's bytes, its depth, an element's attributes, a name's length and the
//!   nodes in all ([`MAX_BYTES`] and the others);
//! - no document type, and so no entity a document declares itself: nothing a reference stands
//!   for is longer than the reference;
//! - the end: a document cut off inside an element is refused, and so is one without a root,
//!   with a second one, or with text beside it;
//! - names, characters, `<` in a value and `]]>` in text, which quick-xml takes as they are;
//! - the same attribute under two prefixes, and namespaces by their values: quick-xml compares
//!   them as they are spelled, with their references in them;
//! - the declaration's parts, their order and their values.
//!
//! The text is borrowed; nothing recurses, and what is passed over is checked like the rest.

use std::borrow::Cow;

use quick_xml::XmlVersion;
use quick_xml::errors::{Error, IllFormedError, SyntaxError};
use quick_xml::escape::{EscapeError, resolve_predefined_entity};
use quick_xml::events::attributes::Attribute;
use quick_xml::events::{BytesStart, Event as Raw};
use quick_xml::name::{NamespaceError, QName, ResolveResult};
use quick_xml::reader::NsReader;

use super::error::{Position, ReadError, XmlFault, XmlLimit};
use crate::NAMESPACE;
use crate::write::is_character;

/// The most bytes a document may have, unless its reader's caller says otherwise
/// ([`Limits::bytes`](super::Limits::bytes)): 1 GiB.
pub const MAX_BYTES: usize = 1 << 30;
/// The deepest elements may be nested; the root is at depth 1.
pub const MAX_DEPTH: usize = 256;
/// The most attributes of one element, its namespace declarations among them.
pub const MAX_ATTRIBUTES: usize = 256;
/// The longest name of an element, attribute, entity, instruction or namespace, in bytes and with
/// its prefix.
pub const MAX_NAME: usize = 1024;
/// The most nodes of a document: elements, attributes, runs of text, references, comments and
/// instructions together.
pub const MAX_NODES: usize = 1 << 24;

/// One step through a document.
pub(super) enum Event<'a> {
    Start(Element<'a>),
    End,
    /// A piece of text: references and CDATA sections are pieces of their own.
    Text(Cow<'a, str>),
}

/// A start tag.
pub(super) struct Element<'a> {
    /// Whether it is in QIF's namespace.
    pub ours: bool,
    /// Its name without the prefix.
    pub name: &'a str,
    /// Its attributes without a prefix, and their values.
    pub given: Vec<(String, String)>,
    /// Where it starts, in bytes.
    pub at: usize,
}

/// Reads one document's text, event by event.
pub(super) struct Reader<'a> {
    text: &'a str,
    inner: NsReader<&'a [u8]>,
    depth: usize,
    nodes: usize,
    most_nodes: usize,
    root_seen: bool,
    /// Where the piece of markup read last starts.
    place: usize,
}

type R<T> = Result<T, XmlFault>;

/// The text of a document's bytes: UTF-8, borrowed as it is, or UTF-16 in either byte order,
/// told by its mark or by how `<` is written.
///
/// # Errors
///
/// [`XmlFault::Limit`] for more than `most` bytes, [`XmlFault::Encoding`] for UTF-32, and
/// [`XmlFault::Syntax`] for bytes that are not in their encoding.
pub(super) fn decode(bytes: &[u8], most: usize) -> Result<Cow<'_, str>, ReadError> {
    let fault = |at, fault| ReadError::Xml { at, fault };
    let wrong = |valid: &str| {
        let what = XmlFault::Syntax("bytes that are not in the document's encoding");
        fault(Position::of(valid, valid.len()), what)
    };
    if bytes.len() > most {
        return Err(fault(Position::START, XmlFault::Limit(XmlLimit::Bytes)));
    }
    let utf16 = |bytes: &[u8], unit: fn([u8; 2]) -> u16| {
        let (pairs, odd) = bytes.as_chunks::<2>();
        let mut text = String::new();
        for c in char::decode_utf16(pairs.iter().map(|p| unit(*p))) {
            match c {
                Ok(c) => text.push(c),
                Err(_) => return Err(wrong(&text)),
            }
        }
        if odd.is_empty() {
            Ok(Cow::Owned(text))
        } else {
            Err(wrong(&text))
        }
    };
    match bytes {
        [0, 0, 0xFE, 0xFF, ..]
        | [0xFF, 0xFE, 0, 0, ..]
        | [0, 0, 0, b'<', ..]
        | [b'<', 0, 0, 0, ..] => Err(fault(
            Position::START,
            XmlFault::Encoding("UTF-32".to_owned()),
        )),
        [0xFE, 0xFF, ..] | [0, b'<', ..] => utf16(bytes, u16::from_be_bytes),
        [0xFF, 0xFE, ..] | [b'<', 0, ..] => utf16(bytes, u16::from_le_bytes),
        _ => match str::from_utf8(bytes) {
            Ok(text) => Ok(Cow::Borrowed(text)),
            Err(_) => Err(wrong(bytes.utf8_chunks().next().map_or("", |c| c.valid()))),
        },
    }
}

impl<'a> Reader<'a> {
    /// A reader of `text`, which [`decode`] made.
    pub fn new(text: &'a str, most_nodes: usize) -> Self {
        // quick-xml passes over the mark without counting it.
        let text = text.strip_prefix('\u{FEFF}').unwrap_or(text);
        let mut inner = NsReader::from_str(text);
        let config = inner.config_mut();
        config.expand_empty_elements = true;
        config.check_comments = true;
        Self {
            text,
            inner,
            depth: 0,
            nodes: 0,
            most_nodes,
            root_seen: false,
            place: 0,
        }
    }

    /// The text read, without its byte order mark.
    pub const fn text(&self) -> &'a str {
        self.text
    }

    /// The next event, or `None` after the whole document.
    pub fn next_event(&mut self) -> Result<Option<Event<'a>>, ReadError> {
        self.step().map_err(|fault| ReadError::Xml {
            at: Position::of(self.text, self.place),
            fault,
        })
    }

    /// Reads on past the end of the element just started, with everything in it.
    pub fn skip_element(&mut self) -> Result<(), ReadError> {
        let outside = self.depth.saturating_sub(1);
        while self.depth > outside {
            if self.next_event()?.is_none() {
                break;
            }
        }
        Ok(())
    }

    /// How many bytes are read.
    fn at(&self) -> usize {
        usize::try_from(self.inner.buffer_position()).unwrap_or(usize::MAX)
    }

    fn count(&mut self, nodes: usize) -> R<()> {
        self.nodes = self.nodes.saturating_add(nodes);
        if self.nodes > self.most_nodes {
            Err(XmlFault::Limit(XmlLimit::Nodes))
        } else {
            Ok(())
        }
    }

    fn step(&mut self) -> R<Option<Event<'a>>> {
        loop {
            let at = self.at();
            self.place = at;
            let event = self.inner.read_event().map_err(|e| fault(&e))?;
            // What the event was read from: its characters are checked here, once each.
            let raw = self.text.get(at..self.at()).unwrap_or_default();
            if !raw.chars().all(is_character) {
                return Err(XmlFault::Syntax("a character no document may hold"));
            }
            match event {
                Raw::Start(e) => return self.start(&e, at, raw).map(|e| Some(Event::Start(e))),
                Raw::End(_) => {
                    self.depth = self.depth.saturating_sub(1);
                    return Ok(Some(Event::End));
                }
                Raw::Text(t) => {
                    self.count(1)?;
                    if raw.contains("]]>") {
                        return Err(XmlFault::Syntax("`]]>` in text"));
                    }
                    if self.depth > 0 {
                        return Ok(Some(Event::Text(t.xml10_content())));
                    }
                    if !raw.bytes().all(is_space) {
                        return Err(OUTSIDE);
                    }
                }
                Raw::CData(t) => {
                    self.count(1)?;
                    self.inside()?;
                    return Ok(Some(Event::Text(t.xml10_content())));
                }
                Raw::GeneralRef(r) => {
                    self.count(1)?;
                    self.inside()?;
                    if let Some(c) = r.resolve_char_ref().map_err(|e| fault(&e))? {
                        if !is_character(c) {
                            return Err(XmlFault::Syntax("a reference to no character"));
                        }
                        return Ok(Some(Event::Text(Cow::Owned(c.to_string()))));
                    }
                    name(&r)?;
                    let named = resolve_predefined_entity(&r).ok_or_else(|| entity(&r))?;
                    return Ok(Some(Event::Text(Cow::Borrowed(named))));
                }
                Raw::Comment(_) => self.count(1)?,
                Raw::PI(i) => {
                    self.count(1)?;
                    name(i.target())?;
                    if i.target().eq_ignore_ascii_case("xml") {
                        return Err(XmlFault::Syntax("an XML declaration out of its place"));
                    }
                }
                Raw::Decl(_) => {
                    if at != 0 {
                        return Err(XmlFault::Syntax("an XML declaration out of its place"));
                    }
                    declaration(raw)?;
                }
                Raw::DocType(_) => return Err(XmlFault::DocumentType),
                // quick-xml only says that there is no more.
                Raw::Eof if self.depth > 0 => return Err(XmlFault::End),
                Raw::Eof if !self.root_seen => return Err(XmlFault::End),
                Raw::Eof => return Ok(None),
                // Not given: empty elements are expanded into a start and an end.
                Raw::Empty(_) => return Err(XmlFault::Syntax("markup that is not known")),
            }
        }
    }

    fn inside(&self) -> R<()> {
        if self.depth > 0 { Ok(()) } else { Err(OUTSIDE) }
    }

    fn start(&mut self, e: &BytesStart<'_>, at: usize, raw: &'a str) -> R<Element<'a>> {
        if self.depth == 0 && self.root_seen {
            return Err(OUTSIDE);
        }
        self.root_seen = true;
        if self.depth >= MAX_DEPTH {
            return Err(XmlFault::Limit(XmlLimit::Depth));
        }
        self.depth += 1;
        // The name as the document's own text, which outlives the event.
        let full = raw
            .strip_prefix('<')
            .and_then(|r| r.get(..e.name().into_inner().len()))
            .filter(|n| *n == e.name().into_inner())
            .ok_or(XmlFault::Syntax("a tag without a name"))?;
        name(full)?;
        if full.starts_with("xmlns:") {
            return Err(PREFIX);
        }
        if !apart(raw) {
            return Err(XmlFault::Syntax("no space between two attributes"));
        }
        let resolver = self.inner.resolver();
        let ours = match resolver.resolve_element(QName(full)).0 {
            ResolveResult::Bound(n) => namespace(n.into_inner())? == NAMESPACE,
            ResolveResult::Unbound => false,
            ResolveResult::Unknown(_) => return Err(PREFIX),
        };
        let mut given = Vec::new();
        let mut prefixed: Vec<(Cow<'_, str>, String)> = Vec::new();
        let mut count = 1;
        for a in e.attributes() {
            count += 1;
            if count > MAX_ATTRIBUTES + 1 {
                return Err(XmlFault::Limit(XmlLimit::Attributes));
            }
            let a = a.map_err(|_| XmlFault::Syntax("an attribute is malformed or given twice"))?;
            name(a.key.into_inner())?;
            if a.value.contains('<') {
                return Err(XmlFault::Syntax("`<` in an attribute's value"));
            }
            let value = a
                .normalized_value(XmlVersion::Explicit1_0)
                .map_err(|e| fault(&e))?;
            if !value.chars().all(is_character) {
                return Err(XmlFault::Syntax("a reference to no character"));
            }
            if a.key.as_namespace_binding().is_some() {
                length(&value)?;
                if value.is_empty() && a.key.into_inner() != "xmlns" {
                    return Err(XmlFault::Syntax("a prefix declared for no namespace"));
                }
                // quick-xml refuses these two where they are spelled without a reference.
                if value != a.value && RESERVED.contains(&value.as_ref()) {
                    return Err(BINDING);
                }
                continue;
            }
            let (bound, local) = resolver.resolve_attribute(a.key);
            match bound {
                ResolveResult::Unbound => {
                    given.push((local.into_inner().to_owned(), value.into_owned()));
                }
                ResolveResult::Bound(n) => {
                    let named = (namespace(n.into_inner())?, local.into_inner().to_owned());
                    if prefixed.contains(&named) {
                        return Err(XmlFault::Syntax("an attribute is malformed or given twice"));
                    }
                    prefixed.push(named);
                }
                ResolveResult::Unknown(_) => return Err(PREFIX),
            }
        }
        self.count(count)?;
        Ok(Element {
            ours,
            name: full.split_once(':').map_or(full, |(_, local)| local),
            given,
            at,
        })
    }
}

const OUTSIDE: XmlFault = XmlFault::Syntax("content outside the root element");
const PREFIX: XmlFault = XmlFault::Syntax("a prefix no declaration binds");
const BINDING: XmlFault = XmlFault::Syntax("a namespace declaration XML does not allow");
const DECLARATION: XmlFault = XmlFault::Syntax("an XML declaration is malformed");

/// The namespaces that no declaration binds to another prefix (NS §3).
const RESERVED: [&str; 2] = [
    "http://www.w3.org/XML/1998/namespace",
    "http://www.w3.org/2000/xmlns/",
];

/// The name of the namespace that a declaration spells `raw`: its value, as of any attribute.
fn namespace(raw: &str) -> R<Cow<'_, str>> {
    let declared = Attribute {
        key: QName("xmlns"),
        value: Cow::Borrowed(raw),
    };
    let name = declared
        .normalized_value(XmlVersion::Explicit1_0)
        .map_err(|e| fault(&e))?;
    length(&name)?;
    Ok(name)
}

/// Whether white space or the tag's end follows each value of a start tag.
fn apart(tag: &str) -> bool {
    let mut quote = None;
    let mut closed = false;
    for b in tag.bytes() {
        if closed && !is_space(b) && !matches!(b, b'/' | b'>') {
            return false;
        }
        closed = quote == Some(b);
        if closed {
            quote = None;
        } else if quote.is_none() && matches!(b, b'"' | b'\'') {
            quote = Some(b);
        }
    }
    true
}

const fn is_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\r' | b'\n')
}

fn entity(name: &str) -> XmlFault {
    // As much of it as says which: the name is the document's.
    XmlFault::Entity(name.chars().take(64).collect())
}

/// Checks the XML declaration `raw` (§2.8): version 1.0, then perhaps an encoding [`decode`]
/// reads, and then perhaps whether the document stands alone, `yes` or `no`.
fn declaration(raw: &str) -> R<()> {
    let mut rest = raw
        .strip_prefix("<?xml")
        .and_then(|r| r.strip_suffix("?>"))
        .ok_or(DECLARATION)?;
    let mut parts = ["version", "encoding", "standalone"].into_iter();
    let mut first = true;
    loop {
        let part = rest.trim_start_matches(SPACES);
        if part.is_empty() {
            break;
        }
        let (name, after) = part.split_once('=').ok_or(DECLARATION)?;
        let name = name.trim_end_matches(SPACES);
        let after = after.trim_start_matches(SPACES);
        let quote = after.chars().next().filter(|c| matches!(c, '"' | '\''));
        let (value, after) = quote
            .and_then(|q| after.get(1..)?.split_once(q))
            .ok_or(DECLARATION)?;
        // White space before each, the version always, and each once in its turn.
        if part.len() == rest.len()
            || first && name != "version"
            || !parts.any(|known| known == name)
        {
            return Err(DECLARATION);
        }
        first = false;
        match name {
            "version" => version(value)?,
            "encoding" => encoding(value)?,
            _ if matches!(value, "yes" | "no") => {}
            _ => return Err(DECLARATION),
        }
        rest = after;
    }
    if first { Err(DECLARATION) } else { Ok(()) }
}

const SPACES: [char; 4] = [' ', '\t', '\r', '\n'];

fn version(value: &str) -> R<()> {
    // A document of another 1.x is read as 1.0 (§2.8).
    if value
        .strip_prefix("1.")
        .is_some_and(|minor| !minor.is_empty() && minor.bytes().all(|b| b.is_ascii_digit()))
    {
        Ok(())
    } else {
        Err(XmlFault::Syntax("an XML version that is not 1.0"))
    }
}

fn encoding(name: &str) -> R<()> {
    let known = [
        "UTF-8", "US-ASCII", "ASCII", "UTF-16", "UTF-16LE", "UTF-16BE",
    ];
    if known.iter().any(|k| name.eq_ignore_ascii_case(k)) {
        Ok(())
    } else {
        Err(XmlFault::Encoding(name.chars().take(64).collect()))
    }
}

const fn length(name: &str) -> R<()> {
    if name.len() > MAX_NAME {
        Err(XmlFault::Limit(XmlLimit::Name))
    } else {
        Ok(())
    }
}

/// Checks a name (§2.3, NS §4): one or two parts with a colon between them.
fn name(full: &str) -> R<()> {
    length(full)?;
    let part = |p: &str| {
        let mut chars = p.chars();
        chars.next().is_some_and(begins_name) && chars.all(continues_name)
    };
    let good = match full.split_once(':') {
        Some((prefix, local)) => part(prefix) && part(local),
        None => part(full),
    };
    if good {
        Ok(())
    } else {
        Err(XmlFault::Syntax("a name with a character it may not have"))
    }
}

/// `NameStartChar` without the colon.
const fn begins_name(c: char) -> bool {
    matches!(c,
        'A'..='Z' | '_' | 'a'..='z'
        | '\u{C0}'..='\u{D6}' | '\u{D8}'..='\u{F6}' | '\u{F8}'..='\u{2FF}'
        | '\u{370}'..='\u{37D}' | '\u{37F}'..='\u{1FFF}' | '\u{200C}'..='\u{200D}'
        | '\u{2070}'..='\u{218F}' | '\u{2C00}'..='\u{2FEF}' | '\u{3001}'..='\u{D7FF}'
        | '\u{F900}'..='\u{FDCF}' | '\u{FDF0}'..='\u{FFFD}' | '\u{10000}'..='\u{EFFFF}')
}

/// `NameChar` without the colon.
const fn continues_name(c: char) -> bool {
    begins_name(c)
        || matches!(c,
            '-' | '.' | '0'..='9' | '\u{B7}' | '\u{300}'..='\u{36F}' | '\u{203F}'..='\u{2040}')
}

/// quick-xml's error as this crate's: its own types stay inside, so that another version of it
/// is no change of the interface.
fn fault(e: &Error) -> XmlFault {
    match e {
        Error::Syntax(SyntaxError::InvalidBangMarkup) => {
            XmlFault::Syntax("`<!` that starts no comment and no CDATA section")
        }
        // The input ended inside a tag, a comment or another piece of markup.
        Error::Syntax(_) => XmlFault::End,
        Error::IllFormed(IllFormedError::UnclosedReference) => {
            XmlFault::Syntax("`&` without a reference")
        }
        Error::IllFormed(
            IllFormedError::UnmatchedEndTag(_) | IllFormedError::MismatchedEndTag { .. },
        ) => XmlFault::Syntax("an end tag that does not close the element open"),
        Error::IllFormed(_) => XmlFault::Syntax("markup that is not well-formed"),
        Error::InvalidAttr(_) => XmlFault::Syntax("an attribute is malformed or given twice"),
        Error::Escape(EscapeError::UnrecognizedEntity(_, name)) => entity(name),
        Error::Escape(_) => XmlFault::Syntax("a reference that is not well-formed"),
        Error::Namespace(NamespaceError::TooManyBindings(_)) => {
            XmlFault::Limit(XmlLimit::Attributes)
        }
        Error::Namespace(NamespaceError::TooDeeplyNested(_)) => XmlFault::Limit(XmlLimit::Depth),
        Error::Namespace(_) => BINDING,
        Error::Io(_) | Error::Encoding(_) => XmlFault::Syntax("text that cannot be read"),
    }
}

#[cfg(test)]
#[path = "xml_tests.rs"]
mod tests;
