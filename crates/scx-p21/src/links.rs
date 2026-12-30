// Written for solidcorex.
//! Entity links across Part 21 exchanges (§9 ANCHOR and §10 REFERENCE).
//!
//! [`anchors`] and [`references`] read the sections without binding them. [`Resolver`]
//! follows a local reference through the exchanges the caller supplies. Document keys
//! and fragments match exactly, with no path handling, URI decoding or I/O.
//! An empty document in `<#name>` means the exchange containing the reference.
//!
//! The original sections stay on the exchange for writing. This view concerns entity
//! names (`#n`). It leaves value names (`@n`) and signatures alone. Only an anchor
//! whose entire item is a single `#n` can supply an entity. Tags after the item
//! (`<tip>=#42{unit:'mm'};`) don't change what it names, and are not listed here.
//!
//! This is a view of the well-formed assignments, not a check of the syntax. Of tags only the
//! braces are looked at, so `<tip>=#42{junk};` names `#42` too. An entry that is no assignment of
//! the section's kind is left out, and an id is not repeated for standing in one.
//!
//! # Work
//!
//! Nothing here takes a budget or a stop: the caller limits the work by the exchanges it hands in,
//! whose size [`Limits`](crate::Limits) bounds as they are read.
//!
//! - [`Resolver::new`] goes through the two sections of each exchange once, however many keys the
//!   exchange (the same one in memory) stands under, sorts their names, and binds each reference to
//!   its anchor once. It compares at most about the bytes of those sections, and of the keys, times
//!   the logarithm of how many names there are. It keeps an entry of fixed size for each reference
//!   and borrows every name.
//! - [`Resolver::resolve`] finds the caller's key, and from there on compares numbers alone: at most
//!   [`MAX_HOPS`] references, for each a search among the ids of the exchange's references and one
//!   among its instances. How long a name in a file is does not matter to it.
//! - [`Resolver::new`] also sorts the ids of the instances of an exchange that was put together or
//!   changed by hand, with two DATA sections or more. One that was read has them sorted. So no
//!   lookup does.
//! - [`Resolver::into_root`] finds the caller's key once for all lookups from that document.
//!   [`Found::resolve`] goes on from an entity found there, and compares numbers alone too.
//!
//! ```
//! use std::collections::BTreeMap;
//! use scx_p21::{Exchange, links::Resolver};
//!
//! fn target_id(caller: &Exchange, part: &Exchange) -> Option<u64> {
//!     let files = BTreeMap::from([("root.stp", caller), ("part.stp", part)]);
//!     let resolver = Resolver::new(files);
//!     // For #91=<part.stp#tip>, look up <tip> in part.stp alone.
//!     resolver.resolve("root.stp", 91).ok().map(|target| target.id)
//! }
//! ```

use std::collections::{BTreeMap, BTreeSet};

use crate::{Exchange, Instance};

/// A name exported by an ANCHOR section.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Anchor<'a> {
    /// Text between the angle brackets.
    pub name: &'a str,
    /// The local entity name, or `None` for an item other than a single entity name.
    pub id: Option<u64>,
}

/// An entity name supplied by a REFERENCE section.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Reference<'a> {
    /// Local name on the left of the equals sign.
    pub id: u64,
    /// Text before the fragment separator.
    pub document: &'a str,
    /// Text after the separator, if present.
    pub fragment: Option<&'a str>,
}

/// The exchange and local DATA instance at the end of a reference chain.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Target<'a> {
    /// Key in the caller's map.
    pub document: &'a str,
    /// Id within that exchange.
    pub id: u64,
    /// The instance in that exchange, without copying or renumbering it.
    pub instance: &'a Instance,
}

/// An entity that a [`Root`] found ([`Root::find`]), with the exchanges it was found in. So what it
/// names is looked up in those and no others, whatever names they have in another map.
#[derive(Clone, Copy)]
pub struct Found<'s, 'a> {
    target: Target<'a>,
    resolver: &'s Resolver<'a>,
    /// Where its document stands among those of the resolver.
    at: usize,
}

impl<'s, 'a> Found<'s, 'a> {
    /// The entity.
    #[must_use]
    pub const fn target(&self) -> Target<'a> {
        self.target
    }

    /// The entity that this one calls `#id`: an instance names others by the ids of its own exchange.
    /// Like [`Root::find`], but from its document. It follows up to [`MAX_HOPS`] references of its
    /// own, and the finding's source is `id`.
    pub fn resolve(&self, id: u64) -> Result<Self, Finding<'s>> {
        let document = self.target.document;
        let unknown = Finding {
            source: id,
            document,
            id,
            problem: Problem::MissingDocument(document),
        };
        self.resolver.follow_from(self.at, unknown)
    }
}

/// Why one reference could not be bound. Other references can still be resolved.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Finding<'a> {
    /// The id the caller asked about.
    pub source: u64,
    /// The exchange at the failed step.
    pub document: &'a str,
    /// Local id at that step.
    pub id: u64,
    /// What stopped the search.
    pub problem: Problem<'a>,
}

/// A failure to resolve an entity link.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Problem<'a> {
    /// This document key was not supplied.
    MissingDocument(&'a str),
    /// The resource has no non-empty fragment naming an anchor.
    MissingFragment,
    /// No anchor with this name.
    MissingAnchor(&'a str),
    /// More than one anchor with this name, even if they agree.
    RepeatedAnchor(&'a str),
    /// The anchor does not identify a single entity.
    NotEntity(&'a str),
    /// No such local name.
    MissingInstance,
    /// A REFERENCE id is defined twice or also names a DATA instance. (Of an id that two
    /// DATA sections define, the instance is the first, as [`Exchange::get`] finds it.)
    RepeatedId,
    /// This reference has already been followed in this search. A cycle of more than
    /// [`MAX_HOPS`] references is [`Self::TooDeep`].
    Cycle,
    /// Following another reference would exceed [`MAX_HOPS`].
    TooDeep,
}

/// Maximum number of REFERENCE entries followed by one [`Resolver::resolve`].
pub const MAX_HOPS: usize = 64;

/// The exchanges supplied by the caller, their references bound. Build once for any number of
/// lookups (the [module](self)'s Work).
pub struct Resolver<'a> {
    /// By key.
    documents: Vec<Document<'a>>,
    files: Vec<File<'a>>,
}

/// A key of the caller's map, and which of the files it stands for.
struct Document<'a> {
    key: &'a str,
    file: usize,
}

/// An exchange, once for all the keys it stands under.
struct File<'a> {
    exchange: &'a Exchange,
    /// By id, each id once.
    references: Vec<(u64, Bound<'a>)>,
}

/// Where a reference leads, found once.
#[derive(Clone, Copy)]
enum Bound<'a> {
    /// To this id, in the document at this place of [`Resolver::documents`], or in its own (which
    /// of a file's keys that is depends on the lookup).
    To { document: Option<usize>, id: u64 },
    /// Nowhere.
    Not(Problem<'a>),
}

/// What an anchor's name stands for.
#[derive(Clone, Copy)]
enum Named {
    Entity(u64),
    Other,
    /// More than one anchor has the name. Never choose a winner according to file order.
    Repeated,
}

/// The entry of `list`, sorted by name, that is `name`. `compared` is told the most bytes each
/// comparison reads.
fn find<'l, T>(
    list: &'l [T],
    of: impl Fn(&T) -> &str,
    name: &str,
    compared: &mut impl FnMut(usize),
) -> Option<(usize, &'l T)> {
    let at = list
        .binary_search_by(|entry| {
            let entry = of(entry);
            compared(entry.len().min(name.len()));
            entry.cmp(name)
        })
        .ok()?;
    Some((at, list.get(at)?))
}

/// The anchors of `exchange` by name, each name once.
fn named<'a>(exchange: &'a Exchange, compared: &mut impl FnMut(usize)) -> Vec<(&'a str, Named)> {
    let mut list: Vec<_> = anchors(exchange)
        .map(|a| (a.name, a.id.map_or(Named::Other, Named::Entity)))
        .collect();
    list.sort_unstable_by(|(a, _), (b, _)| {
        compared(a.len().min(b.len()));
        a.cmp(b)
    });
    list.dedup_by(|(later, _), (first, what)| {
        compared(later.len().min(first.len()));
        let same = later == first;
        if same {
            *what = Named::Repeated;
        }
        same
    });
    list
}

impl<'a> Resolver<'a> {
    /// Index the names within each exchange separately, and bind each reference.
    pub fn new(exchanges: BTreeMap<&'a str, &'a Exchange>) -> Self {
        Self::counted(exchanges, &mut |_| ())
    }

    /// [`Self::new`], telling `compared` the most bytes that each comparison of two names reads (the
    /// tests count them).
    fn counted(
        exchanges: BTreeMap<&'a str, &'a Exchange>,
        compared: &mut impl FnMut(usize),
    ) -> Self {
        // An exchange that stands under several keys is one file. Its address tells that alone:
        // no order of addresses is seen outside.
        let mut places = BTreeMap::new();
        let mut each: Vec<&'a Exchange> = Vec::new();
        let documents: Vec<_> = exchanges
            .into_iter()
            .map(|(key, exchange)| {
                let file = *places
                    .entry(core::ptr::from_ref(exchange))
                    .or_insert_with(|| {
                        each.push(exchange);
                        each.len() - 1
                    });
                Document { key, file }
            })
            .collect();
        for ex in &each {
            ex.sections.prepare();
        }
        let names: Vec<_> = each.iter().map(|ex| named(ex, compared)).collect();
        let files = each
            .iter()
            .enumerate()
            .map(|(own, &exchange)| {
                let mut list: Vec<_> = references(exchange).map(|r| (r.id, Some(r))).collect();
                list.sort_unstable_by_key(|(id, _)| *id);
                list.dedup_by(|(later, _), (first, reference)| {
                    let same = later == first;
                    if same {
                        *reference = None;
                    }
                    same
                });
                let references = list
                    .into_iter()
                    .map(|(id, reference)| {
                        let bound = reference.map_or(Bound::Not(Problem::RepeatedId), |r| {
                            bind(r, own, &documents, &names, compared).unwrap_or_else(Bound::Not)
                        });
                        (id, bound)
                    })
                    .collect();
                File {
                    exchange,
                    references,
                }
            })
            .collect();
        Self { documents, files }
    }

    /// This with `document` found once, for any number of lookups that start there; `None` for a
    /// key not supplied.
    pub fn into_root(self, document: &str) -> Option<Root<'a>> {
        self.rooted(document, &mut |_| ())
    }

    /// [`Self::into_root`], telling `compared` as [`Self::counted`] does.
    fn rooted(self, document: &str, compared: &mut impl FnMut(usize)) -> Option<Root<'a>> {
        let (at, d) = find(&self.documents, |d| d.key, document, compared)?;
        let file = d.file;
        Some(Root {
            resolver: self,
            at,
            file,
        })
    }

    /// Look up an entity by its local id. Follow references iteratively, including
    /// an anchor that names another reference. A DATA id is local to its exchange.
    pub fn resolve<'s>(
        &'s self,
        document: &'s str,
        source: u64,
    ) -> Result<Target<'a>, Finding<'s>> {
        self.follow(document, source, &mut |_| ())
    }

    /// [`Self::resolve`], telling `compared` as [`Self::counted`] does.
    fn follow<'s>(
        &'s self,
        document: &'s str,
        source: u64,
        compared: &mut impl FnMut(usize),
    ) -> Result<Target<'a>, Finding<'s>> {
        let unknown = Finding {
            source,
            document,
            id: source,
            problem: Problem::MissingDocument(document),
        };
        let (at, _) = find(&self.documents, |d| d.key, document, compared).ok_or(unknown)?;
        Ok(self.follow_from(at, unknown)?.target)
    }

    /// Follows the reference `unknown` names as its source, from the document at `at` of
    /// [`Self::documents`]; `unknown` itself where there is none. It compares numbers alone.
    fn follow_from<'s>(
        &'s self,
        mut at: usize,
        unknown: Finding<'s>,
    ) -> Result<Found<'s, 'a>, Finding<'s>> {
        let source = unknown.source;
        let mut seen = BTreeSet::new();
        let mut id = source;
        loop {
            let Some((key, file)) = self
                .documents
                .get(at)
                .and_then(|d| Some((d.key, self.files.get(d.file)?)))
            else {
                return Err(unknown);
            };
            let finding = |problem| Finding {
                source,
                document: key,
                id,
                problem,
            };
            let instance = file.exchange.get(id);
            let bound = file
                .references
                .binary_search_by_key(&id, |(id, _)| *id)
                .ok()
                .and_then(|k| file.references.get(k));
            let Some((_, bound)) = bound else {
                return instance
                    .map(|instance| Found {
                        target: Target {
                            document: key,
                            id,
                            instance,
                        },
                        resolver: self,
                        at,
                    })
                    .ok_or_else(|| finding(Problem::MissingInstance));
            };
            if instance.is_some() || matches!(bound, Bound::Not(Problem::RepeatedId)) {
                return Err(finding(Problem::RepeatedId));
            }
            if !seen.insert((at, id)) {
                return Err(finding(Problem::Cycle));
            }
            if seen.len() > MAX_HOPS {
                return Err(finding(Problem::TooDeep));
            }
            match *bound {
                Bound::Not(problem) => return Err(finding(problem)),
                Bound::To { document, id: next } => {
                    at = document.unwrap_or(at);
                    id = next;
                }
            }
        }
    }
}

/// A [`Resolver`] and the one document that lookups start in, found once by its key
/// ([`Resolver::into_root`]). A lookup compares no names.
pub struct Root<'a> {
    resolver: Resolver<'a>,
    /// The document, among those of the resolver: of an exchange under several keys, the one
    /// asked for.
    at: usize,
    file: usize,
}

impl<'a> Root<'a> {
    fn references(&self) -> &[(u64, Bound<'a>)] {
        let file = self.resolver.files.get(self.file);
        file.map_or(&[], |f| f.references.as_slice())
    }

    /// The local ids its REFERENCE section gives, in id order, each once (also one defined twice,
    /// whose lookup is [`Problem::RepeatedId`]).
    pub fn ids(&self) -> impl DoubleEndedIterator<Item = u64> + ExactSizeIterator + '_ {
        self.references().iter().map(|(id, _)| *id)
    }

    /// Whether its REFERENCE section gives `id`: one search among the ids.
    #[must_use]
    pub fn gives(&self, id: u64) -> bool {
        let list = self.references();
        list.binary_search_by_key(&id, |(id, _)| *id).is_ok()
    }

    /// [`Resolver::resolve`] from this document.
    pub fn resolve(&self, source: u64) -> Result<Target<'a>, Finding<'_>> {
        Ok(self.find(source)?.target)
    }

    /// [`Self::resolve`], with the way on to what the entity names.
    pub fn find(&self, source: u64) -> Result<Found<'_, 'a>, Finding<'_>> {
        let document = self.resolver.documents.get(self.at).map_or("", |d| d.key);
        let unknown = Finding {
            source,
            document,
            id: source,
            problem: Problem::MissingDocument(document),
        };
        self.resolver.follow_from(self.at, unknown)
    }
}

/// Where `reference`, of the file at `own`, leads: `names` are the anchors of each file.
fn bind<'a>(
    reference: Reference<'a>,
    own: usize,
    documents: &[Document<'_>],
    names: &[Vec<(&'a str, Named)>],
    compared: &mut impl FnMut(usize),
) -> Result<Bound<'a>, Problem<'a>> {
    let missing = Problem::MissingDocument(reference.document);
    let (document, file) = if reference.document.is_empty() {
        (None, own)
    } else {
        let (at, d) = find(documents, |d| d.key, reference.document, compared).ok_or(missing)?;
        (Some(at), d.file)
    };
    let name = reference
        .fragment
        .filter(|s| !s.is_empty())
        .ok_or(Problem::MissingFragment)?;
    let anchors = names.get(file).ok_or(missing)?;
    let (_, (_, what)) =
        find(anchors, |(name, _)| *name, name, compared).ok_or(Problem::MissingAnchor(name))?;
    match *what {
        Named::Entity(id) => Ok(Bound::To { document, id }),
        Named::Other => Err(Problem::NotEntity(name)),
        Named::Repeated => Err(Problem::RepeatedAnchor(name)),
    }
}

/// Named anchors in file order, including repeated names.
pub fn anchors(exchange: &Exchange) -> impl Iterator<Item = Anchor<'_>> {
    entries(exchange.anchor.as_deref().unwrap_or_default()).filter_map(|(left, right)| {
        let Token::Resource(name) = left else {
            return None;
        };
        let id = if let Token::Id(id) = right {
            Some(id)
        } else {
            None
        };
        Some(Anchor { name, id })
    })
}

/// Entity references in file order, before any lookup.
pub fn references(exchange: &Exchange) -> impl Iterator<Item = Reference<'_>> {
    entries(exchange.reference.as_deref().unwrap_or_default()).filter_map(|(left, right)| {
        let (Token::Id(id), Token::Resource(resource)) = (left, right) else {
            return None;
        };
        let (document, fragment) = resource
            .split_once('#')
            .map_or((resource, None), |(doc, name)| (doc, Some(name)));
        Some(Reference {
            id,
            document,
            fragment,
        })
    })
}

#[derive(Clone, Copy)]
enum Token<'a> {
    Resource(&'a str),
    Id(u64),
    Equals,
    /// `{`, which begins a tag.
    Open,
    /// `}`, which ends it.
    Close,
    End,
    Other,
}

/// Read whole assignments only. A compound value must never bind to its first #id.
/// Tags (`{name:value}`, §9) may follow the value; they hold no tag themselves.
fn entries(mut text: &str) -> impl Iterator<Item = (Token<'_>, Token<'_>)> {
    core::iter::from_fn(move || {
        loop {
            let mut fields = [Token::Other; 3];
            let mut slots = fields.iter_mut();
            let mut extra = false;
            let mut in_tag = false;
            loop {
                let t = token(&mut text)?;
                if matches!(t, Token::End) {
                    break;
                }
                if let Some(slot) = slots.next() {
                    *slot = t;
                    continue;
                }
                match (in_tag, t) {
                    (false, Token::Open) => in_tag = true,
                    (true, Token::Close) => in_tag = false,
                    (true, Token::Open) | (false, _) => extra = true,
                    (true, _) => {}
                }
            }
            if let [key, Token::Equals, value] = fields {
                let whole = !extra && !in_tag;
                return Some((key, if whole { value } else { Token::Other }));
            }
        }
    })
}

/// Skip comments and consume quoted text as a unit, including semicolons and
/// doubled apostrophes (two adjacent quoted spans). As in the exchange reader,
/// `<...>` is one resource.
fn token<'a>(text: &mut &'a str) -> Option<Token<'a>> {
    loop {
        *text = text.trim_ascii_start();
        if let Some(comment) = text.strip_prefix("/*") {
            *text = comment.split_once("*/")?.1;
        } else {
            break;
        }
    }
    let c = text.chars().next()?;
    *text = text.get(c.len_utf8()..)?;
    Some(match c {
        '=' => Token::Equals,
        '{' => Token::Open,
        '}' => Token::Close,
        ';' => Token::End,
        '<' => {
            let (name, rest) = text.split_once('>')?;
            *text = rest;
            Token::Resource(name)
        }
        '#' => {
            let rest = text.trim_start_matches(|c: char| c.is_ascii_digit());
            let digits = text.get(..text.len() - rest.len())?;
            *text = rest;
            digits.parse().map_or(Token::Other, Token::Id)
        }
        '\'' | '"' => {
            *text = text.split_once(c)?.1;
            Token::Other
        }
        _ => Token::Other,
    })
}

#[cfg(test)]
mod tests;
