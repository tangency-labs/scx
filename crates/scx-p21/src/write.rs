// Derived from solidcore `solidcore/crates/solidcore-step/src/write.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8 (its own origin: SolidCraft's `crates/step`,
// MIT OR Apache-2.0).
// Upstream record (verbatim from that file): Writing ISO 10303-21: a DATA section built
// entity by entity, and [`crate::geom`] curves and surfaces as ISO 10303-42 entities.
// Identical geometric entities are written once and shared, as the reader shares them;
// topological ones are distinct ([`Writer::add_distinct`]). [`topology`] writes a schema 4
// record's solids.
// Changes: only the Part 21 layer of that file moves here (its Part 42 geometry is
// `crate::part42::write`; `topology` and `product` go with the body mapping to `scx-step`).
// `param` and `params` write the whole parameter model, refusing (was writing `0.` and
// counting, `non_finite`) a real that is not finite and checking names, enumerations and
// binaries against §5.4. `Writer::new`, `Writer::add`, `Writer::add_distinct` and
// `Writer::add_complex` (now `Instance::complex` passed to `Writer::add`) build a
// `DataSection` of `Instance` values, `Writer::finish` in place of `Writer::data` and
// `Writer::file`; the shared-instance map hashes with `FixedState` (was the seeded default).
// `write`, `write_into`, `instance`, `entity`, `record`, `checked`, `section` and `raw` are new:
// the whole exchange is written, every section and HEADER record as read.
// `Writer::len` and `Writer::is_empty` count the instances added; `Writer::next_id`,
// `Writer::get` and `at` are new. An entity's short name is refused (scx#292): it reads back long.
// Long parameter lists can poll for cancellation during validation and final output.
//! Writing an exchange structure (ISO 10303-21:2016 §5 to §11).
//!
//! What [`write`] gives reads back as the same [`Exchange`]: `parse(write(x)) == x` for
//! every exchange `write` accepts and the parser's default limits of size and count
//! ([`Limits`](crate::parse::Limits)) take. One record or instance per line.

use std::collections::HashMap;

use scx_base::hash::FixedState;

use crate::error::{P21Error, Refusal, Unwritable};
use crate::exchange::{DataSection, Exchange, Instance, Param, Record};
use crate::text;
use crate::units::LengthUnit;

type Count = Result<usize, Failure>;

enum Failure {
    Value(Unwritable),
    Cancelled,
}

impl From<Unwritable> for Failure {
    fn from(value: Unwritable) -> Self {
        Self::Value(value)
    }
}

/// Only a bad value belongs to an instance.
fn at(id: Option<u64>) -> impl Fn(Failure) -> P21Error {
    move |failure| match failure {
        Failure::Value(cause) => Refusal::Unwritable { id, cause }.into(),
        Failure::Cancelled => P21Error::Cancelled,
    }
}

/// A checked name.
fn checked(name: &str, o: &mut String) -> Result<(), Unwritable> {
    if !text::keyword_ok(name) {
        return Err(Unwritable::BadKeyword(name.to_string()));
    }
    o.push_str(name);
    Ok(())
}

/// The bytes a parameter takes at least in a text of [`write`]: what solidcore's reader asks. The
/// parser here reads any that follows the grammar.
const BYTES_PER_PARAM: usize = 4;

/// The ordinary writer specialises the same code with a constant false stop.
fn never() -> bool {
    false
}

/// How the parameters are laid out and when to stop.
#[derive(Clone, Copy)]
enum Layout<S> {
    /// With nothing between them but the commas.
    Close(S),
    /// With blanks after each that is shorter than [`BYTES_PER_PARAM`].
    Wide(S),
}

impl<S: Fn() -> bool> Layout<S> {
    fn check(&self) -> Result<(), Failure> {
        let (Self::Close(stopped) | Self::Wide(stopped)) = self;
        if stopped() {
            return Err(Failure::Cancelled);
        }
        Ok(())
    }
}

/// Writes `p` and says how many parameters it is, as the parser counts them: itself and all in it.
fn param(p: &Param, how: Layout<impl Fn() -> bool + Copy>, o: &mut String) -> Count {
    use core::fmt::Write as _;
    let start = o.len();
    let mut count = 1;
    match p {
        Param::Int(i) => {
            write!(o, "{i}").ok();
        }
        Param::Real(x) => text::real_into(*x, o)?,
        Param::Str(s) => text::encode(s, o),
        Param::Enum(e) => {
            if !text::enumeration_ok(e) {
                return Err(Unwritable::BadEnumeration(e.clone()).into());
            }
            o.push('.');
            o.push_str(e);
            o.push('.');
        }
        Param::Ref(r) => {
            write!(o, "#{r}").ok();
        }
        Param::List(v) => {
            o.push('(');
            count += params(v, how, o)?;
            o.push(')');
        }
        Param::Typed { name, value } => {
            checked(name, o)?;
            o.push('(');
            count += param(value, how, o)?;
            o.push(')');
        }
        Param::Binary(b) => {
            if !text::binary_ok(b) {
                return Err(Unwritable::BadBinary(b.clone()).into());
            }
            o.push('"');
            o.push_str(b);
            o.push('"');
        }
        Param::Unset => o.push('$'),
        Param::Derived => o.push('*'),
    }
    if matches!(how, Layout::Wide(_)) {
        let short = (count * BYTES_PER_PARAM).saturating_sub(o.len() - start);
        o.extend(core::iter::repeat_n(' ', short));
    }
    Ok(count)
}

/// Writes `v` and says how many parameters they are ([`param`]).
fn params(v: &[Param], how: Layout<impl Fn() -> bool + Copy>, o: &mut String) -> Count {
    let mut count = 0;
    for (i, p) in v.iter().enumerate() {
        if i > 0 {
            o.push(',');
        }
        count += param(p, how, o)?;
        // A single list can hold an entire scan. Its nested triples are short.
        if (i + 1).is_multiple_of(4096) {
            how.check()?;
        }
    }
    Ok(count)
}

fn record(r: &Record, how: Layout<impl Fn() -> bool + Copy>, o: &mut String) -> Count {
    checked(&r.name, o)?;
    o.push('(');
    let count = params(&r.params, how, o)?;
    o.push(')');
    Ok(count)
}

/// A record of an instance. A HEADER record is no entity and keeps a short name, as it is read.
fn entity(r: &Record, how: Layout<impl Fn() -> bool + Copy>, o: &mut String) -> Count {
    if let Some(long) = text::short_for(&r.name) {
        return Err(Unwritable::ShortName {
            name: r.name.clone(),
            long,
        }
        .into());
    }
    record(r, how, o)
}

/// An instance's text after `#id=`, without its `;`.
fn instance(e: &Instance, how: Layout<impl Fn() -> bool + Copy>, o: &mut String) -> Count {
    how.check()?;
    match e {
        Instance::Simple(r) => entity(r, how, o),
        Instance::Complex(parts) => {
            if parts.is_empty() {
                return Err(Unwritable::EmptyComplex.into());
            }
            let mut count = 0;
            o.push('(');
            for r in parts {
                count += entity(r, how, o)?;
            }
            o.push(')');
            Ok(count)
        }
    }
}

/// A section kept as text.
fn raw(name: &str, body: &str, o: &mut String) {
    o.push_str(name);
    o.push(';');
    o.push_str(body);
    o.push_str("ENDSEC;\n");
}

fn section(
    s: &DataSection,
    how: Layout<impl Fn() -> bool + Copy>,
    o: &mut String,
) -> Result<usize, P21Error> {
    use core::fmt::Write as _;
    let mut count = 0;
    o.push_str("DATA");
    if let Some(p) = &s.params {
        o.push('(');
        count += params(p, how, o).map_err(at(None))?;
        o.push(')');
    }
    o.push_str(";\n");
    for (id, e) in s.instances() {
        write!(o, "#{id}=").ok();
        count += instance(e, how, o).map_err(at(Some(*id)))?;
        o.push_str(";\n");
    }
    o.push_str("ENDSEC;\n");
    Ok(count)
}

/// `ex` as Part 21 text.
///
/// solidcore's reader, and this one's before it read two-byte parameters, take no more parameters
/// than one for every four bytes. A text with more, such as a mesh of short numbers, is written
/// with blanks after its short parameters, so that they read it.
pub fn write(ex: &Exchange) -> Result<String, P21Error> {
    write_with(ex, never)
}

/// [`write`] checking for a stop before each instance and after every 4096
/// entries of a parameter list, including on the padded pass. A final check
/// covers the last partial block. No partial text is returned.
pub fn write_with(ex: &Exchange, stopped: impl Fn() -> bool) -> Result<String, P21Error> {
    let mut o = String::new();
    format_into(ex, &mut o, &stopped)?;
    if stopped() {
        return Err(P21Error::Cancelled);
    }
    Ok(o)
}

/// [`write`] appending to `o`. On an error, `o` holds what was written before it.
pub fn write_into(ex: &Exchange, o: &mut String) -> Result<(), P21Error> {
    format_into(ex, o, never)
}

fn format_into(
    ex: &Exchange,
    o: &mut String,
    stopped: impl Fn() -> bool + Copy,
) -> Result<(), P21Error> {
    let start = o.len();
    let count = laid_out(ex, Layout::Close(stopped), o)?;
    // perf: a text that dense, and no other, is written twice.
    if count > (o.len() - start) / BYTES_PER_PARAM {
        o.truncate(start);
        laid_out(ex, Layout::Wide(stopped), o)?;
    }
    Ok(())
}

/// Writes `ex` and says how many parameters it has ([`param`]).
fn laid_out(
    ex: &Exchange,
    how: Layout<impl Fn() -> bool + Copy>,
    o: &mut String,
) -> Result<usize, P21Error> {
    let mut count = 0;
    o.push_str("ISO-10303-21;\nHEADER;\n");
    for r in &ex.header.records {
        count += record(r, how, o).map_err(at(None))?;
        o.push_str(";\n");
    }
    o.push_str("ENDSEC;\n");
    if let Some(a) = &ex.anchor {
        raw("ANCHOR", a, o);
    }
    if let Some(r) = &ex.reference {
        raw("REFERENCE", r, o);
    }
    for s in &ex.sections {
        count += section(s, how, o)?;
    }
    o.push_str("END-ISO-10303-21;\n");
    for s in &ex.signatures {
        raw("SIGNATURE", s, o);
    }
    Ok(count)
}

/// A DATA section under construction. Instances are numbered from 1 in the order they are
/// added; [`Writer::add`] of an instance whose text is that of an earlier one returns the
/// earlier one's id, so identical geometry is written once and shared.
///
/// Every instance is checked as it is added, so a value with no Part 21 form is refused at
/// the call that gave it.
///
/// It also holds the unit its lengths are to be stated in, for who makes the instances
/// ([`Writer::length`], [`crate::part42::write`]). An instance that is added is written as it is.
#[derive(Clone, Debug, Default)]
pub struct Writer {
    unit: LengthUnit,
    instances: Vec<(u64, Instance)>,
    shared: HashMap<String, u64, FixedState>,
    text: String,
}

impl Writer {
    /// An empty section.
    pub fn new() -> Self {
        Self::default()
    }

    /// An empty section whose lengths are stated in `unit`.
    pub fn in_unit(unit: LengthUnit) -> Self {
        Self {
            unit,
            ..Self::default()
        }
    }

    /// The unit lengths are stated in.
    pub const fn length_unit(&self) -> LengthUnit {
        self.unit
    }

    /// The length `mm`, millimetres, in the unit lengths are stated in.
    pub fn length(&self, mm: f64) -> f64 {
        mm / self.unit.mm()
    }

    /// The area `mm2`, square millimetres, in the square of that unit.
    pub fn area(&self, mm2: f64) -> f64 {
        let mm = self.unit.mm();
        mm2 / (mm * mm)
    }

    /// The volume `mm3`, cubic millimetres, in the cube of that unit.
    pub fn volume(&self, mm3: f64) -> f64 {
        let mm = self.unit.mm();
        mm3 / (mm * mm * mm)
    }

    /// The id the next instance gets.
    fn next_id(&self) -> u64 {
        self.instances.len() as u64 + 1
    }

    /// Add `e`, or return the id of an earlier instance with the same text.
    pub fn add(&mut self, e: Instance) -> Result<u64, P21Error> {
        let id = self.next_id();
        self.text.clear();
        instance(&e, Layout::Close(never), &mut self.text).map_err(at(Some(id)))?;
        if let Some(&old) = self.shared.get(self.text.as_str()) {
            return Ok(old);
        }
        self.shared.insert(self.text.clone(), id);
        self.instances.push((id, e));
        Ok(id)
    }

    /// Add `e` as an instance of its own, even when an earlier one has the same text
    /// (topology: two faces on one surface are two faces).
    pub fn add_distinct(&mut self, e: Instance) -> Result<u64, P21Error> {
        self.add_distinct_with(e, never)
    }

    /// [`Self::add_distinct`] checking for a stop before formatting, after
    /// every 4096 entries of a parameter list and before committing the
    /// instance. Cancellation consumes no id.
    pub fn add_distinct_with(
        &mut self,
        e: Instance,
        stopped: impl Fn() -> bool,
    ) -> Result<u64, P21Error> {
        let id = self.next_id();
        self.text.clear();
        instance(&e, Layout::Close(&stopped), &mut self.text).map_err(at(Some(id)))?;
        if stopped() {
            return Err(P21Error::Cancelled);
        }
        self.instances.push((id, e));
        Ok(id)
    }

    /// The instance `#id` added so far.
    pub fn get(&self, id: u64) -> Option<&Instance> {
        let at = usize::try_from(id).ok()?.checked_sub(1)?;
        self.instances.get(at).map(|(_, e)| e)
    }

    /// How many instances.
    pub fn len(&self) -> usize {
        self.instances.len()
    }

    /// Whether none is added.
    pub fn is_empty(&self) -> bool {
        self.instances.is_empty()
    }

    /// The section, with its parameters.
    pub fn finish(self, params: Option<Vec<Param>>) -> DataSection {
        // The ids are 1, 2, ... in order: nothing is repeated.
        DataSection::new(params, self.instances).0
    }
}
