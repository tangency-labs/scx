// Written for solidcorex (scx#561). Apache-2.0.
//! [`Nets`] as a text, for a caller to save with its design.
//!
//! [`Nets::to_text`] writes all that a [`Nets`] has, and [`Nets::from_text`] gives the same again:
//! the records, the anchors, the nets, what names a record from outside, the lists and the header
//! of the file. The anchors are entity ids of that file, and [`Nets::file`] says which it was.
//!
//! **What the caller saves beside it.** The kernel does not know the caller's design. So for each
//! anchor ([`Nets::anchors`]) the caller saves its own lasting name of the item, by which it finds
//! the item after edits. Two anchors may lead to one item by then, as after a merge of two faces:
//! the kernel cannot see that, and writes both requirements on it.
//!
//! **A text that does not read** is not to be thrown away: a later version may have written it
//! ([`LoadError::Version`]), or it is longer than the limits given. A caller keeps it with the
//! design as it is.
//!
//! **The text is no STEP file.** A net ends at its anchors, and those are not in it. It begins with
//! a line of its own and not with `ISO-10303-21;`, so that no reader takes it for a model. That
//! line has the version of the text and a check value of all that follows, whatever its line ends.
//! What follows is in the syntax of part 21, as [`scx_p21`] writes and reads it: the records in one
//! DATA section, the lists in a second, and in the HEADER one record for each other thing, before
//! those of the file's own header.
//!
//! | Record | What it says |
//! |---|---|
//! | `FILE(count, digest)` | [`FileId`], the first record |
//! | `NET(root, groups, records, anchors, missing)` | a [`Net`], in the order of the roots |
//! | `ANCHOR(id, kind, ...)` | an [`Anchor`] with what it has |
//! | `NAMED(record, anchors)` | what [`Nets::named_by`] gives |
//! | `LEFT_OUT(root, limit)` | a [`LeftOut`] |
//! | `INFINITE(section, id, place, sign)` | a real that is infinite, by the place among those of its record. Part 21 has no form for one, so the record has 0 there. |
//! | `SOURCE(early, anchor, reference, count)` | [`Source`] and [`Nets::reported`]; what follows is the header of the file |
//!
//! [`Net::edition`] and [`Nets::bytes`] are not in the text: they are found again from the records.
//!
//! **Reading** checks that the text is whole, that each entry is one of these and that every record
//! and anchor a net has is there. What the records say is not looked at, as in [`super::read`]. The
//! check value finds damage and no intent: who changes a text can make it fit. Such a text can say
//! what it likes of the file it is from, as a STEP file can.

use core::fmt;
use core::hash::Hasher;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_base::hash::FixedHasher;
use scx_num::error::ErrorKind;
use scx_p21::exchange::{Instance, Param, Record};
use scx_p21::protocol::Ap242Edition;
use scx_p21::{DataSection, Exchange, Limits, P21Error, Parsed, Unwatched, Warning};

use super::graph::size;
use super::{Anchor, LeftOut, Limit, Net, Nets, PartRecord, PmiEntity, Source, UseRecord};
use crate::pmi;
use crate::unused::editions::Editions;
use crate::unused::refs;

/// How a text of saved nets begins, before its version.
const BEGINS: &str = "SCX-STEP-NETS ";

/// The version of the text that this one writes, and the newest it reads.
const VERSION: u32 = 1;

/// The longest text that [`Nets::text_limits`] lets [`Nets::from_text`] read, in bytes.
const MAX_BYTES: usize = 64 << 20;

/// The check value of the lines of `text`, however they end.
fn check_value(text: &str) -> u64 {
    let mut to = FixedHasher::default();
    text.lines().for_each(|line| to.write(line.as_bytes()));
    to.finish()
}

/// Which file entity ids are of ([`Nets::file`]).
///
/// Two files with the same records under the same ids and the same header are one here, whatever
/// their blanks and comments. It tells files apart and proves nothing: it is no check value and no
/// signature.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct FileId {
    /// How many entities it has.
    pub entities: usize,
    /// A number made from its header and all its entities, the same on every machine.
    pub digest: u64,
}

impl FileId {
    /// That of the file `ex`.
    #[must_use]
    pub fn of(ex: &Exchange) -> Self {
        let mut to = FixedHasher::default();
        for r in &ex.header.records {
            digest_record(r, &mut to);
        }
        let mut entities = 0;
        for (id, e) in ex.instances() {
            entities += 1;
            to.write_u64(id);
            to.write_usize(e.records().len());
            for r in e.records() {
                digest_record(r, &mut to);
            }
        }
        Self {
            entities,
            digest: to.finish(),
        }
    }
}

fn digest_record(r: &Record, to: &mut FixedHasher) {
    to.write(r.name.as_bytes());
    to.write_usize(r.params.len());
    for p in &r.params {
        digest(p, to);
    }
}

/// Each value with a number for its kind before it, so that no two are the same words.
fn digest(p: &Param, to: &mut FixedHasher) {
    let mut text = |kind: u64, text: &str| {
        to.write_u64(kind);
        to.write(text.as_bytes());
    };
    match p {
        Param::Unset => to.write_u64(0),
        Param::Derived => to.write_u64(1),
        Param::Int(i) => {
            to.write_u64(2);
            to.write_u64(i.cast_unsigned());
        }
        Param::Real(x) => {
            to.write_u64(3);
            to.write_u64(x.to_bits());
        }
        Param::Str(s) => text(4, s),
        Param::Enum(s) => text(5, s),
        Param::Binary(s) => text(6, s),
        Param::Ref(id) => {
            to.write_u64(7);
            to.write_u64(*id);
        }
        Param::List(l) => {
            to.write_u64(8);
            to.write_usize(l.len());
            for p in l {
                digest(p, to);
            }
        }
        Param::Typed { name, value } => {
            text(9, name);
            digest(value, to);
        }
    }
}

/// Why a text gives no [`Nets`] ([`Nets::from_text`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum LoadError {
    /// It does not begin as one of [`Nets::to_text`] does.
    NotNets,
    /// A later version of this crate wrote it.
    Version {
        /// The version of the text.
        found: u32,
    },
    /// It is not in the syntax of part 21, or beyond a limit of its reader. Lines are counted from
    /// the one after the first.
    Text(P21Error),
    /// It is not as it was written: its check value is another.
    Changed,
    /// Its reader had to pass over a part of it.
    Damaged(Warning),
    /// Its sections are not the two that [`Nets::to_text`] writes.
    Sections,
    /// An entry is not as [`Nets::to_text`] writes one, or comes twice or out of order. At the
    /// number of them, one is missing at the end.
    Entry {
        /// Which, counted from 0.
        at: usize,
    },
    /// A net or an entry names a record or an anchor that is not there.
    Missing {
        /// Its entity id.
        id: u64,
    },
    /// A record of a net names one that the net does not have: neither among its records nor among
    /// its anchors, nor as one that the file did not have.
    Outside {
        /// The root of the net.
        root: u64,
        /// What is named, by its entity id.
        id: u64,
    },
    /// The records of the nets name more, those that several nets have counted for each, than the
    /// limits have bytes.
    Work,
    /// Something is two of a record of a net, an anchor and a record the file did not have.
    Both {
        /// Its entity id.
        id: u64,
    },
}

impl LoadError {
    /// The class of the error (01 §5).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Version { .. } => ErrorKind::Unsupported,
            Self::Text(e) => e.kind(),
            Self::Work => ErrorKind::Exhausted,
            Self::NotNets
            | Self::Changed
            | Self::Sections
            | Self::Damaged(_)
            | Self::Entry { .. }
            | Self::Missing { .. }
            | Self::Outside { .. }
            | Self::Both { .. } => ErrorKind::Refused,
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotNets => "saved_nets_not_nets",
            Self::Version { .. } => "saved_nets_version",
            Self::Text(_) => "saved_nets_text",
            Self::Changed => "saved_nets_changed",
            Self::Damaged(_) => "saved_nets_damaged",
            Self::Sections => "saved_nets_sections",
            Self::Entry { .. } => "saved_nets_entry",
            Self::Missing { .. } => "saved_nets_missing",
            Self::Outside { .. } => "saved_nets_outside",
            Self::Work => "saved_nets_work",
            Self::Both { .. } => "saved_nets_both",
        }
    }
}

impl fmt::Display for LoadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotNets => f.write_str("the text is not one of saved nets"),
            Self::Version { found } => write!(
                f,
                "the saved nets are of version {found}, and {VERSION} is the newest this one reads"
            ),
            Self::Text(_) => f.write_str("the text of the saved nets does not read"),
            Self::Changed => f.write_str("the text of the saved nets is not as it was written"),
            Self::Damaged(_) => f.write_str("the text of the saved nets is damaged"),
            Self::Sections => f.write_str("the text of the saved nets has other sections"),
            Self::Entry { at } => {
                write!(f, "entry {at} of the saved nets is not as it was written")
            }
            Self::Missing { id } => write!(f, "#{id} is missing in the saved nets"),
            Self::Outside { root, id } => write!(
                f,
                "the saved net of #{root} names #{id} and does not have it"
            ),
            Self::Work => f.write_str("the saved nets share more than the limits allow"),
            Self::Both { id } => {
                write!(f, "#{id} is two things in the saved nets")
            }
        }
    }
}

impl std::error::Error for LoadError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Text(e) => Some(e),
            _ => None,
        }
    }
}

impl From<P21Error> for LoadError {
    fn from(e: P21Error) -> Self {
        Self::Text(e)
    }
}

impl Nets {
    /// These as a text, for [`Nets::from_text`] to read again.
    ///
    /// The records are written as they are, one with an infinite value too, which no STEP file can
    /// have. A text of more than 64 MiB is read again only with limits of the caller's own
    /// ([`Self::text_limits`]).
    ///
    /// # Errors
    ///
    /// Where a record has something that part 21 has no form for, as a name with a blank. None that
    /// was read from a file does.
    pub fn to_text(&self) -> Result<String, P21Error> {
        let mut table = vec![Record::new(
            "FILE",
            vec![
                Param::Int(count(self.file.entities)),
                Param::Binary(format!("0{:016X}", self.file.digest)),
            ],
        )];
        table.extend(self.given.iter().map(|net| {
            let what = net.what.iter().map(|w| Param::Str((**w).to_owned()));
            let params = vec![
                Param::Ref(net.root),
                Param::List(what.collect()),
                ids(&net.records),
                ids(&net.anchors),
                ids(&net.missing),
            ];
            Record::new("NET", params)
        }));
        table.extend(self.anchors.iter().map(|(id, anchor)| {
            let mut params = vec![Param::Ref(*id)];
            params.extend(anchor_params(anchor));
            Record::new("ANCHOR", params)
        }));
        table.extend(
            self.named
                .iter()
                .map(|(record, by)| Record::new("NAMED", vec![Param::Ref(*record), ids(by)])),
        );
        table.extend(self.left_out.iter().map(|out| {
            let over = LIMITS.iter().find(|l| l.0 == out.over).map_or("", |l| l.1);
            Record::new("LEFT_OUT", vec![Param::Ref(out.root), word(over)])
        }));

        let mut header = self.exchange.header.records.clone();
        finite(&mut header, Place::HEADER, &mut table);
        let mut section = |section: &DataSection, name: &'static str| {
            let mut all = section.instances().to_vec();
            for (id, e) in &mut all {
                finite(records_of(e), Place { name, id: *id }, &mut table);
            }
            DataSection::new(Some(section_params(name).to_vec()), all).0
        };
        let records = self.exchange.sections.iter();
        let mut sections: Vec<_> = records.map(|s| section(s, RECORDS)).collect();
        sections.push(section(&self.lists, LISTS));
        let Source {
            ends_early,
            anchor_section,
            reference_section,
        } = self.source;
        let flags = [ends_early, anchor_section, reference_section];
        let flags = flags.map(|flag| word(if flag { "T" } else { "F" }));
        let mut source = flags.to_vec();
        source.push(Param::Int(count(self.reported)));
        table.push(Record::new("SOURCE", source));
        table.extend(header);

        let mut ex = Exchange::default();
        ex.header.records = table;
        ex.sections = sections.into();
        let text = scx_p21::write(&ex)?;
        Ok(format!(
            "{BEGINS}{VERSION} {:016X}\n{text}",
            check_value(&text)
        ))
    }

    /// Limits for [`Self::from_text`] that an ordinary machine can hold: a text of 64 MiB, which
    /// [`scx_p21::parse::PEAK_PER_BYTE`] puts at 2 GiB of memory while it is read.
    #[must_use]
    pub fn text_limits() -> Limits {
        let mut limits = Limits::default().with_memory(MAX_BYTES * scx_p21::parse::PEAK_PER_BYTE);
        limits.bytes = MAX_BYTES;
        limits
    }

    /// The nets that [`Nets::to_text`] wrote as `text`. `limits` are those of its reader, for the
    /// whole of `text`: [`Self::text_limits`], or a caller's own. The work grows with the text and
    /// with [`Limits::bytes`], which is also the most references that are followed, those of a
    /// record that several nets have for each of them.
    ///
    /// # Errors
    ///
    /// [`LoadError`], where it is not such a text, not a whole one or beyond `limits`.
    pub fn from_text(text: &str, limits: Limits) -> Result<Self, LoadError> {
        if text.len() > limits.bytes {
            // The same refusal that the reader gives, before any of the text is gone through.
            scx_p21::parse_with(text, limits, &Unwatched)?;
        }
        let (first, text) = text.split_once('\n').ok_or(LoadError::NotNets)?;
        let first = first.trim_end().strip_prefix(BEGINS);
        let mut words = first.ok_or(LoadError::NotNets)?.split(' ');
        let found = words.next().and_then(|v| v.parse().ok());
        let found: u32 = found.ok_or(LoadError::NotNets)?;
        if found != VERSION {
            return Err(LoadError::Version { found });
        }
        let value = (words.next(), words.next());
        if value != (Some(format!("{:016X}", check_value(text)).as_str()), None) {
            return Err(LoadError::Changed);
        }
        let Parsed {
            mut exchange,
            warnings,
        } = scx_p21::parse_with(text, limits, &Unwatched)?;
        let of = |s: &DataSection, name: &str| s.params.as_deref() == Some(&section_params(name));
        let [records, lists] = &mut *exchange.sections else {
            return Err(LoadError::Sections);
        };
        let others = exchange.anchor.is_some()
            || exchange.reference.is_some()
            || !exchange.signatures.is_empty();
        if others || !of(records, RECORDS) || !of(lists, LISTS) {
            return Err(LoadError::Sections);
        }
        let (records, lists) = (core::mem::take(records), core::mem::take(lists));
        // The context of a list can be in a net too, and has its id in both.
        let mut twice = BTreeSet::new();
        for warning in warnings {
            let both = |id: &u64| lists.get(*id).is_some() && records.get(*id).is_some();
            match warning {
                Warning::DuplicateId { id } if twice.insert(id) && both(&id) => {}
                warning => return Err(LoadError::Damaged(warning)),
            }
        }

        let mut header = core::mem::take(&mut exchange.header.records);
        let source = header.iter().position(|r| r.name == "SOURCE");
        let missing = LoadError::Entry { at: header.len() };
        let mut own = header.split_off(source.ok_or(missing)?).into_iter();
        let from = own.next().and_then(|r| source_of(&r.params));
        let (source, reported) = from.ok_or(LoadError::Entry { at: header.len() })?;
        let mut own: Vec<Record> = own.collect();
        let file = header.first().and_then(file_of);
        let mut out = Self::none(file.ok_or(LoadError::Entry { at: 0 })?, source);
        out.reported = reported;
        let mut words = BTreeMap::new();
        let mut infinite = BTreeMap::new();
        for (at, entry) in header.iter().enumerate().skip(1) {
            let taken = out.take(entry, at, &mut words, &mut infinite);
            taken.ok_or(LoadError::Entry { at })?;
        }
        put_back(&mut own, Place::HEADER, &mut infinite);
        let mut section = |mut section: DataSection, name| {
            section.params = None;
            if infinite.is_empty() {
                return section;
            }
            let mut all = section.instances().to_vec();
            for (id, e) in &mut all {
                put_back(records_of(e), Place { name, id: *id }, &mut infinite);
            }
            DataSection::new(None, all).0
        };
        out.exchange.header.records = own;
        out.exchange.sections = vec![section(records, RECORDS)].into();
        out.lists = section(lists, LISTS);
        if let Some((_, at)) = infinite.into_values().min_by_key(|v| v.1) {
            return Err(LoadError::Entry { at });
        }
        out.complete()?;
        out.closed(limits.bytes)?;
        Ok(out)
    }

    /// Takes one entry of the table; `None` where it is not one.
    fn take(
        &mut self,
        entry: &Record,
        at: usize,
        words: &mut BTreeMap<String, Arc<str>>,
        infinite: &mut Infinite,
    ) -> Option<()> {
        match (entry.name.as_str(), entry.params.as_slice()) {
            (
                "NET",
                [
                    Param::Ref(root),
                    Param::List(what),
                    records,
                    anchors,
                    missing,
                ],
            ) => {
                if self.given.last().is_some_and(|last| last.root >= *root) {
                    return None;
                }
                let what = what.iter().map(|w| {
                    let word = w.as_str()?;
                    let known = words.entry(word.to_owned());
                    Some(Arc::clone(known.or_insert_with(|| word.into())))
                });
                self.given.push(Net {
                    root: *root,
                    what: what.collect::<Option<_>>()?,
                    records: ascending(records)?,
                    anchors: ascending(anchors)?,
                    missing: ascending(missing)?,
                    edition: None,
                });
            }
            ("ANCHOR", [Param::Ref(id), anchor @ ..]) => {
                let twice = self.anchors.insert(*id, anchor_of(anchor)?);
                return twice.is_none().then_some(());
            }
            ("NAMED", [Param::Ref(record), by]) => {
                let twice = self.named.insert(*record, ascending(by)?);
                return twice.is_none().then_some(());
            }
            ("LEFT_OUT", [Param::Ref(root), Param::Enum(over)]) => {
                let over = LIMITS.iter().find(|l| l.1 == over)?.0;
                if self.left_out.last().is_some_and(|last| last.root >= *root) {
                    return None;
                }
                self.left_out.push(LeftOut { root: *root, over });
            }
            (
                "INFINITE",
                [
                    Param::Enum(name),
                    Param::Ref(id),
                    Param::Int(k),
                    Param::Enum(sign),
                ],
            ) => {
                let name = [HEADER, RECORDS, LISTS].into_iter().find(|n| n == name)?;
                let value = match sign.as_str() {
                    "PLUS" => f64::INFINITY,
                    "MINUS" => f64::NEG_INFINITY,
                    _ => return None,
                };
                let place = (Place { name, id: *id }, usize::try_from(*k).ok()?);
                return infinite.insert(place, (value, at)).is_none().then_some(());
            }
            _ => return None,
        }
        Some(())
    }

    /// Whether everything a net names is there, and the edition of each.
    fn complete(&mut self) -> Result<(), LoadError> {
        let names = Editions::new();
        let records = self.exchange.instances();
        let records: Vec<_> = records.map(|(id, e)| (id, names.all(e))).collect();
        let sizes = self.exchange.instances().map(|(_, e)| size(e).1);
        self.bytes = sizes.sum();
        let find = |id: u64| {
            let at = records.binary_search_by_key(&id, |r| r.0);
            let found = at.ok().and_then(|at| records.get(at));
            found.ok_or(LoadError::Missing { id })
        };
        let anchors = &self.anchors;
        let known = |ids: &[u64]| match ids.iter().find(|id| !anchors.contains_key(id)) {
            Some(id) => Err(LoadError::Missing { id: *id }),
            None => Ok(()),
        };
        for net in &mut self.given {
            let mut both = Some((Ap242Edition::First, Ap242Edition::Fourth));
            for id in &net.records {
                let of = both.zip(find(*id)?.1);
                both = of.map(|(a, b)| (a.0.max(b.0), a.1.min(b.1)));
            }
            if net.records.binary_search(&net.root).is_err() {
                return Err(LoadError::Missing { id: net.root });
            }
            known(&net.anchors)?;
            let there = |id: &&u64| find(**id).is_ok() || anchors.contains_key(id);
            if let Some(id) = net.missing.iter().find(there) {
                return Err(LoadError::Both { id: *id });
            }
            net.edition = both.and_then(|(first, last)| (first <= last).then_some(first));
        }
        for (record, by) in &self.named {
            find(*record)?;
            known(by)?;
        }
        if let Some(id) = anchors.keys().find(|id| find(**id).is_ok()) {
            return Err(LoadError::Both { id: *id });
        }
        Ok(())
    }

    /// Whether each net has all that its records name, as [`read`](super::read) gives them: what a
    /// net needs of an edition or of the caller's items is told from its own lists. Of all nets
    /// together `most` references are followed.
    fn closed(&self, most: usize) -> Result<(), LoadError> {
        let records = self.exchange.instances();
        let missing = self.given.iter().flat_map(|net| &net.missing);
        let mut ids: Vec<u64> = records.map(|(id, _)| id).collect();
        ids.extend(self.anchors.keys().chain(missing));
        ids.sort_unstable();
        ids.dedup();
        let place = |id: &u64| ids.binary_search(id).ok();
        // What each names, by place and once, however often a list repeats it.
        let mut names: Vec<Vec<usize>> = vec![Vec::new(); ids.len()];
        // The records that name something that is nowhere, with that.
        let mut nowhere = BTreeMap::new();
        for (id, e) in self.exchange.instances() {
            let Some(at) = place(&id) else { continue };
            let params = e.records().iter().flat_map(|r| &r.params);
            let mut to = Vec::new();
            for id in params.flat_map(refs) {
                match place(&id) {
                    Some(there) => to.push(there),
                    None => {
                        nowhere.entry(at).or_insert(id);
                    }
                }
            }
            to.sort_unstable();
            to.dedup();
            if let Some(names) = names.get_mut(at) {
                *names = to;
            }
        }
        let mut left = most;
        // The last net that has each.
        let mut last: Vec<Option<usize>> = vec![None; ids.len()];
        for (n, net) in self.given.iter().enumerate() {
            let outside = |id: u64| LoadError::Outside { root: net.root, id };
            let all = net.records.iter().chain(&net.anchors).chain(&net.missing);
            for at in all.filter_map(place) {
                if let Some(last) = last.get_mut(at) {
                    *last = Some(n);
                }
            }
            for at in net.records.iter().filter_map(place) {
                if let Some(id) = nowhere.get(&at) {
                    return Err(outside(*id));
                }
                let names = names.get(at).map_or(&[][..], Vec::as_slice);
                left = left.checked_sub(names.len()).ok_or(LoadError::Work)?;
                let not_in = |to: &&usize| last.get(**to) != Some(&Some(n));
                if let Some(id) = names.iter().find(not_in).and_then(|to| ids.get(*to)) {
                    return Err(outside(*id));
                }
            }
        }
        Ok(())
    }
}

const HEADER: &str = "HEADER";
const RECORDS: &str = "RECORDS";
const LISTS: &str = "LISTS";

/// What a section of the text has in its `DATA`.
fn section_params(name: &str) -> [Param; 2] {
    [Param::Str(name.to_owned()), Param::List(Vec::new())]
}

/// The `FILE` of a text.
fn file_of(entry: &Record) -> Option<FileId> {
    let ("FILE", [Param::Int(entities), Param::Binary(digest)]) =
        (entry.name.as_str(), entry.params.as_slice())
    else {
        return None;
    };
    let digits = digest.strip_prefix('0').filter(|d| d.len() == 16)?;
    Some(FileId {
        entities: usize::try_from(*entities).ok()?,
        digest: u64::from_str_radix(digits, 16).ok()?,
    })
}

/// What a `SOURCE` says: the source, and how many records the import report counts.
fn source_of(params: &[Param]) -> Option<(Source, usize)> {
    let [early, anchor, reference, Param::Int(reported)] = params else {
        return None;
    };
    let flag = |p: &Param| match p.as_enum()? {
        "T" => Some(true),
        "F" => Some(false),
        _ => None,
    };
    let source = Source {
        ends_early: flag(early)?,
        anchor_section: flag(anchor)?,
        reference_section: flag(reference)?,
    };
    Some((source, usize::try_from(*reported).ok()?))
}

/// A record of the text: the section it is in and its entity id there.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Place {
    name: &'static str,
    id: u64,
}

impl Place {
    /// All records of the header are one place.
    const HEADER: Self = Self {
        name: HEADER,
        id: 0,
    };
}

/// The infinite reals by their record and their place among its reals, with the entry that says so.
type Infinite = BTreeMap<(Place, usize), (f64, usize)>;

fn records_of(e: &mut Instance) -> &mut [Record] {
    match e {
        Instance::Simple(r) => core::slice::from_mut(r),
        Instance::Complex(parts) => parts,
    }
}

/// Calls `each` with every real of `records`, in their order.
fn reals(records: &mut [Record], each: &mut dyn FnMut(&mut f64)) {
    fn within(p: &mut Param, each: &mut dyn FnMut(&mut f64)) {
        match p {
            Param::Real(x) => each(x),
            Param::List(l) => l.iter_mut().for_each(|p| within(p, each)),
            Param::Typed { value, .. } => within(value, each),
            _ => {}
        }
    }
    for p in records.iter_mut().flat_map(|r| &mut r.params) {
        within(p, each);
    }
}

/// Puts 0 for each infinite real of `records`, which are at `of`, and an entry into `table` that
/// says so.
fn finite(records: &mut [Record], of: Place, table: &mut Vec<Record>) {
    let mut k = 0;
    reals(records, &mut |x| {
        if x.is_infinite() {
            let sign = if *x > 0.0 { "PLUS" } else { "MINUS" };
            let place = vec![
                word(of.name),
                Param::Ref(of.id),
                Param::Int(count(k)),
                word(sign),
            ];
            table.push(Record::new("INFINITE", place));
            *x = 0.0;
        }
        k += 1;
    });
}

/// Undoes [`finite`], with the entries used taken out of `infinite`.
fn put_back(records: &mut [Record], of: Place, infinite: &mut Infinite) {
    if infinite.range((of, 0)..=(of, usize::MAX)).next().is_none() {
        return;
    }
    let mut k = 0;
    reals(records, &mut |x| {
        if x.to_bits() == 0
            && let Some((value, _)) = infinite.remove(&(of, k))
        {
            *x = value;
        }
        k += 1;
    });
}

fn count(n: usize) -> i64 {
    i64::try_from(n).unwrap_or(i64::MAX)
}

fn word(name: &str) -> Param {
    Param::Enum(name.to_owned())
}

fn ids(ids: &[u64]) -> Param {
    Param::List(ids.iter().copied().map(Param::Ref).collect())
}

/// The entity ids of a list, if they are ascending and nothing else is in it.
fn ascending(list: &Param) -> Option<Vec<u64>> {
    let ids = list.as_list()?.iter().map(Param::as_ref_id);
    let ids: Vec<u64> = ids.collect::<Option<_>>()?;
    ids.is_sorted_by(|a, b| a < b).then_some(ids)
}

const LIMITS: [(Limit, &str); 3] = [
    (Limit::Nets, "NETS"),
    (Limit::Records, "RECORDS"),
    (Limit::Bytes, "BYTES"),
];

/// An anchor in a `ANCHOR`, after its id.
fn anchor_params(anchor: &Anchor) -> Vec<Param> {
    let one = |kind: &str, id: u64| vec![word(kind), Param::Ref(id)];
    match *anchor {
        Anchor::Part { definition, record } => {
            let record = match record {
                PartRecord::Product => "PRODUCT",
                PartRecord::Version => "VERSION",
                PartRecord::Definition => "DEFINITION",
                PartRecord::Shape => "SHAPE",
                PartRecord::Representation => "REPRESENTATION",
            };
            vec![word("PART"), Param::Ref(definition), word(record)]
        }
        Anchor::Occurrence { usage, record } => {
            let record = match record {
                UseRecord::Usage => "USAGE",
                UseRecord::Shape => "SHAPE",
                UseRecord::Placement => "PLACEMENT",
            };
            vec![word("OCCURRENCE"), Param::Ref(usage), word(record)]
        }
        Anchor::Body(id) => one("BODY", id),
        Anchor::Mesh(id) => one("MESH", id),
        Anchor::Face(id) => one("FACE", id),
        Anchor::Edge(id) => one("EDGE", id),
        Anchor::Vertex(id) => one("VERTEX", id),
        Anchor::Construction(id) => one("CONSTRUCTION", id),
        Anchor::Curves(id) => one("CURVES", id),
        Anchor::Pmi {
            shape,
            record,
            entity,
        } => {
            let (kind, k) = match record {
                pmi::Record::Datum(k) => ("DATUM", k),
                pmi::Record::Dimension(k) => ("DIMENSION", k),
                pmi::Record::Tolerance(k) => ("TOLERANCE", k),
                pmi::Record::Target(k) => ("TARGET", k),
                pmi::Record::Note(k) => ("NOTE", k),
                pmi::Record::General(k) => ("GENERAL", k),
                pmi::Record::Overall(k) => ("OVERALL", k),
                pmi::Record::Unspecified(k) => ("UNSPECIFIED", k),
                pmi::Record::Surface(k) => ("SURFACE", k),
            };
            let entity = match entity {
                PmiEntity::Own => word("OWN"),
                PmiEntity::Datum => word("DATUM"),
                PmiEntity::Lower(k) => Param::Int(count(k)),
            };
            vec![
                word("PMI"),
                Param::Ref(shape),
                word(kind),
                Param::Int(count(k)),
                entity,
            ]
        }
        Anchor::File(id) => one("FILE", id),
        Anchor::List => vec![word("LIST")],
    }
}

/// The anchor that [`anchor_params`] wrote as `params`.
fn anchor_of(params: &[Param]) -> Option<Anchor> {
    let place = |k: &i64| usize::try_from(*k).ok();
    let (kind, rest) = params.split_first()?;
    Some(match (kind.as_enum()?, rest) {
        ("PART", [Param::Ref(definition), Param::Enum(record)]) => Anchor::Part {
            definition: *definition,
            record: match record.as_str() {
                "PRODUCT" => PartRecord::Product,
                "VERSION" => PartRecord::Version,
                "DEFINITION" => PartRecord::Definition,
                "SHAPE" => PartRecord::Shape,
                "REPRESENTATION" => PartRecord::Representation,
                _ => return None,
            },
        },
        ("OCCURRENCE", [Param::Ref(usage), Param::Enum(record)]) => Anchor::Occurrence {
            usage: *usage,
            record: match record.as_str() {
                "USAGE" => UseRecord::Usage,
                "SHAPE" => UseRecord::Shape,
                "PLACEMENT" => UseRecord::Placement,
                _ => return None,
            },
        },
        ("BODY", [Param::Ref(id)]) => Anchor::Body(*id),
        ("MESH", [Param::Ref(id)]) => Anchor::Mesh(*id),
        ("FACE", [Param::Ref(id)]) => Anchor::Face(*id),
        ("EDGE", [Param::Ref(id)]) => Anchor::Edge(*id),
        ("VERTEX", [Param::Ref(id)]) => Anchor::Vertex(*id),
        ("CONSTRUCTION", [Param::Ref(id)]) => Anchor::Construction(*id),
        ("CURVES", [Param::Ref(id)]) => Anchor::Curves(*id),
        ("PMI", [Param::Ref(shape), Param::Enum(kind), Param::Int(k), entity]) => Anchor::Pmi {
            shape: *shape,
            record: match (kind.as_str(), place(k)?) {
                ("DATUM", k) => pmi::Record::Datum(k),
                ("DIMENSION", k) => pmi::Record::Dimension(k),
                ("TOLERANCE", k) => pmi::Record::Tolerance(k),
                ("TARGET", k) => pmi::Record::Target(k),
                ("NOTE", k) => pmi::Record::Note(k),
                ("GENERAL", k) => pmi::Record::General(k),
                ("OVERALL", k) => pmi::Record::Overall(k),
                ("UNSPECIFIED", k) => pmi::Record::Unspecified(k),
                ("SURFACE", k) => pmi::Record::Surface(k),
                _ => return None,
            },
            entity: match entity {
                Param::Enum(own) if own == "OWN" => PmiEntity::Own,
                Param::Enum(datum) if datum == "DATUM" => PmiEntity::Datum,
                Param::Int(k) => PmiEntity::Lower(place(k)?),
                _ => return None,
            },
        },
        ("FILE", [Param::Ref(id)]) => Anchor::File(*id),
        ("LIST", []) => Anchor::List,
        _ => return None,
    })
}
