// Derived from solidcore `solidcore/crates/solidcore-record/src/step/p21.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8 (its own origin: SolidCraft's `crates/step`,
// MIT OR Apache-2.0).
// Upstream record (verbatim from that file): ISO 10303-21 ("Part 21") exchange structure
// parser: the HEADER and the DATA section's entity instances, simple (`#1=NAME(...)`) and
// complex (`#2=(A(...) B(...))`), with the string escapes decoded (`\X\hh`, `\X2\…\X0\`,
// `\X4\…\X0\`, `\S\c`, `\\`). Written from the public ISO 10303-21 specification.
// Changes: the parser only; the data model is `crate::exchange` and the text tokens
// `crate::text`. The limits and their arithmetic (`MAX_BYTES`, `BYTES_PER_PARAM`,
// `BYTES_PER_RECORD`, `MAX_COUNT`, `MAX_DEPTH`, `MAX_COMPLEX_PARTS`, `PEAK_PER_BYTE`,
// `Limits::for_bytes`, `Limits::at_density`, `Limits::for_text`, `check_memory`) are kept
// (but `BYTES_PER_PARAM` is 2, the pin's 4: a file of two-byte parameters is read), the
// limits a public options value (`Limits`, `Limits::with_memory`) in place of `parse_with`,
// `parse_with_max_bytes` and `parse_with_budget`; the lexer's rules are kept: keywords read in
// upper case, the lenient numbers (`1.`, `1.E-3`, `e`), a number with no digit or an integer
// beyond i64 refused, line breaks in a string skipped, a malformed HEADER record skipped to the
// next line that starts with a keyword, the first definition of a repeated id kept, a leading
// byte order mark skipped, `Progress` asked every 4096 instances. Every fn is rewritten on the
// new model: `Lexer::line` counts on from the last count, forward or back, in a plain field (was a
// `Cell`, recounting from the start on a step back),
// `Lexer::ws`, `Lexer::eat`, `Lexer::expect`, `Lexer::keyword`, `Lexer::number`,
// `Lexer::string`, `Lexer::param`, `Lexer::list_rest`, `Lexer::record`,
// `Lexer::next_header_line`, `Lexer::fail`, `Lexer::peek`, `parse_limited` (now `parse_with`
// and `Lexer::header`, `Lexer::data`, `Lexer::raw_section`, `Lexer::section_keyword`,
// `Lexer::instance`, `Lexer::enumeration`, `Lexer::binary`, `Lexer::reference`, `Lexer::count`,
// `Lexer::warn_page`, `parse`). What is new: every HEADER record is kept, not only the three
// the pin read; each DATA section is kept with its parameters; a complex instance of one part
// stays complex; ANCHOR, REFERENCE and SIGNATURE sections are kept as text, their end the
// whole word `ENDSEC` outside strings, comments and resources, as the pin's since #23771 (it
// first skipped to the first `ENDSEC;` in the raw text, even one inside a
// string); a typed parameter holds exactly one parameter (§5.5); a binary is checked (§5.4);
// an enumeration is letters, digits and `_` (the pin read to the next `.`); keywords other than
// the section and end keywords may not hold `-`; a complex instance needs a part (§5.5, the
// pin read `#1=();`); an id defined again in a later DATA section is reported; errors and
// warnings are typed.
// New helpers: `at_most_max_count`, `id_of`, `Lexer::peek_at`, `Lexer::push` (how a list grows,
// so that dense text stays within `PEAK_PER_BYTE`); `Limits::default` and
// `Unwatched`'s `read` and `stop` (the `Progress` that never stops) take the place of the pin's
// constant limits and `Option<&dyn Progress>`. A file without its end is read as far as its
// records are whole where the caller asks (`ParseOptions`, `parse_as`, `number_of`,
// `Lexer::fail_at_end`, `Lexer::missing_end`, `Lexer::at_end`, `Lexer::may_end`,
// `Lexer::is_cut_short`, `Lexer::whole_so_far`, `missing`, `names`); the pin refuses it, as
// `parse` does.
//! Reading an exchange structure (ISO 10303-21:2016 §5 to §11).
//!
//! Input is hostile: the text's size, the instance, record and parameter counts, the
//! nesting depth and the parts of a complex instance are capped ([`Limits`]); nothing is
//! allocated from a count read out of the file; every refusal is a [`P21Error`], never a
//! panic.
//!
//! Where the standard is strict and writers in use are not, the reader follows the writers:
//! keywords and enumerations in lower case read in upper case (§6.3 allows only capitals), a
//! real may omit the digits after its point or before it (`1.`, `.5`) or write its exponent
//! as `e` (§6.4.2), and an integer token beyond `i64` is refused rather than read as a real.
//!
//! A text without its end is refused, unless the caller asks for the records it holds whole
//! ([`ParseOptions::taking_cut_off`]): the exchange then says so ([`Exchange::ends_early`]).

use std::collections::HashSet;

use scx_base::hash::FixedState;

use crate::error::{Counted, Limit, P21Error, Refusal, Syntax, Warning};
use crate::exchange::{DataSection, EndsEarly, Exchange, Header, Instance, Param, Record};
use crate::text;

/// The longest text read by default, in bytes.
pub const MAX_BYTES: usize = 512 << 20;

/// The fewest bytes a parameter takes in a file: one character and its comma (`1,`), or the two
/// parentheses of a list. No text that follows the grammar holds more.
const BYTES_PER_PARAM: usize = 2;

/// The fewest bytes an instance or record takes in a file of real data.
const BYTES_PER_RECORD: usize = 16;

/// The largest count on any target: on 32-bit targets the default size limit would allow
/// counts whose storage does not fit in the address space.
const MAX_COUNT: usize = if cfg!(target_pointer_width = "32") {
    20_000_000
} else {
    usize::MAX
};

/// `n`, at most [`MAX_COUNT`] (a no-op on 64-bit targets).
const fn at_most_max_count(n: usize) -> usize {
    if n < MAX_COUNT { n } else { MAX_COUNT }
}

/// The deepest parameter nesting read.
const MAX_DEPTH: usize = 64;

/// The most parts of one complex instance.
const MAX_COMPLEX_PARTS: usize = 64;

/// What a parse's memory is estimated at before it starts, per byte of text: at its peak, for the
/// data. No limit an allocator is held to.
///
/// A text of nothing but short parameters comes closest: `Lexer::push` keeps the storage of its
/// lists within this. A HEADER can take more, its records not being counted: of nothing but
/// records like `A();` a little more, of nothing but lines that are skipped about twice this.
pub const PEAK_PER_BYTE: usize = 32;

/// Twice a parameter's storage for the fewest bytes of text it takes: what `Lexer::push` allows.
const _: () = assert!(2 * size_of::<Param>() <= PEAK_PER_BYTE * BYTES_PER_PARAM);

/// How many instances are read between two questions to the [`Progress`].
const PROGRESS_EVERY: usize = 4096;

/// What a parse refuses beyond.
///
/// The default reads a text of up to [`MAX_BYTES`], with as many instances, records and
/// parameters as a text of that size holds. [`Limits::for_bytes`] raises them together.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Limits {
    /// The longest text, in bytes.
    pub bytes: usize,
    /// The most instances (a repeated id counts again).
    pub instances: usize,
    /// The most records.
    pub records: usize,
    /// The most parameters, header and data, at every depth.
    pub params: usize,
    /// The memory the caller can spare for the reading, in bytes, held against an estimate made
    /// before the parse ([`PEAK_PER_BYTE`]) and not while it runs: a text whose reading would
    /// take more ([`PEAK_PER_BYTE`] times its length) is refused before anything is read.
    pub memory: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Self::at_density(MAX_BYTES)
    }
}

impl Limits {
    /// The limits for a text of up to `max_bytes` (never below the defaults), the counts in
    /// proportion: a file of a real density is read whenever its size is.
    #[must_use]
    pub fn for_bytes(max_bytes: usize) -> Self {
        Self::at_density(max_bytes.max(MAX_BYTES))
    }

    /// These limits, refusing a text whose reading would take more than `memory` bytes.
    #[must_use]
    pub fn with_memory(self, memory: usize) -> Self {
        Self { memory, ..self }
    }

    /// The limits for a text of up to `bytes`, the counts at the densest a file can be.
    fn at_density(bytes: usize) -> Self {
        Self {
            bytes,
            instances: at_most_max_count(bytes / BYTES_PER_RECORD),
            records: at_most_max_count(bytes / BYTES_PER_RECORD),
            params: at_most_max_count(bytes / BYTES_PER_PARAM),
            memory: usize::MAX,
        }
    }

    /// These limits for a text of `len` bytes: the counts no more than a text of that length
    /// holds, so the memory a parse takes follows the text it reads.
    fn for_text(self, len: usize) -> Self {
        let own = Self::at_density(len);
        Self {
            instances: self.instances.min(own.instances),
            records: self.records.min(own.records),
            params: self.params.min(own.params),
            ..self
        }
    }
}

/// Whether reading a text of `len` bytes fits in `memory` bytes; [`Limit::NeedsMemory`],
/// naming [`PEAK_PER_BYTE`] times `len`, when it does not. A caller can ask before it reads
/// the file.
pub fn check_memory(len: usize, memory: usize) -> Result<(), P21Error> {
    let needed = len.saturating_mul(PEAK_PER_BYTE);
    if needed > memory {
        return Err(Limit::NeedsMemory {
            needed,
            available: memory,
        }
        .into());
    }
    Ok(())
}

/// Someone waiting for a long parse: told how far it is, and able to stop it. Asked every
/// 4096 instances; neither answer changes what is read.
pub trait Progress {
    /// Whether to stop at this check.
    fn stop(&self) -> bool;
    /// `done` of `total` bytes are read.
    fn read(&self, done: usize, total: usize);
}

/// A [`Progress`] that never stops and hears nothing.
#[derive(Clone, Copy, Debug, Default)]
pub struct Unwatched;

impl Progress for Unwatched {
    fn stop(&self) -> bool {
        false
    }
    fn read(&self, _done: usize, _total: usize) {}
}

/// A read exchange, with what the read passed over.
#[derive(Clone, Debug, PartialEq)]
pub struct Parsed {
    /// The exchange.
    pub exchange: Exchange,
    /// What was skipped or normalised, in the order met.
    pub warnings: Vec<Warning>,
}

/// Read `text` under the default [`Limits`].
pub fn parse(text: &str) -> Result<Parsed, P21Error> {
    parse_with(text, Limits::default(), &Unwatched)
}

/// Read `text` under `limits`, telling `progress` how far it is.
pub fn parse_with(text: &str, limits: Limits, progress: &dyn Progress) -> Result<Parsed, P21Error> {
    parse_as(text, &ParseOptions::default().within(limits), progress)
}

/// What the caller decides about a parse. The default is [`parse`]'s.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct ParseOptions {
    /// What the parse refuses beyond.
    pub limits: Limits,
    /// Take the whole records of a text that ends before `END-ISO-10303-21;` (a download that
    /// stopped, a disk that filled up), in place of refusing it. Only the end may be missing:
    /// a syntax error that no further text could mend is refused as ever, also where it stands
    /// last, and so is a text that ends before its first whole instance.
    /// [`Exchange::ends_early`] says that the text ended early and how much of what its records
    /// name is missing; whether that is still a part is the caller's to decide. A whole text
    /// reads the same with the option and without.
    ///
    /// After `END-ISO-10303-21;` no record can be missing: a signature or comment the text ends
    /// within is then ignored ([`Warning::TextAfterEnd`]) and the text does not end early.
    pub cut_off: bool,
}

impl ParseOptions {
    /// These options, refusing beyond `limits`.
    #[must_use]
    pub const fn within(mut self, limits: Limits) -> Self {
        self.limits = limits;
        self
    }

    /// These options, taking the whole records of a text without its end
    /// ([`Self::cut_off`]).
    #[must_use]
    pub const fn taking_cut_off(mut self) -> Self {
        self.cut_off = true;
        self
    }
}

/// Read `text` as `options` say, telling `progress` how far it is.
pub fn parse_as(
    text: &str,
    options: &ParseOptions,
    progress: &dyn Progress,
) -> Result<Parsed, P21Error> {
    let limits = options.limits;
    if text.len() > limits.bytes {
        return Err(Limit::TooLarge {
            bytes: text.len(),
            limit: limits.bytes,
        }
        .into());
    }
    check_memory(text.len(), limits.memory)?;
    let limits = limits.for_text(text.len());
    // Some writers start the file with a UTF-8 byte order mark.
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut lx = Lexer {
        s: text.as_bytes(),
        i: 0,
        counted: (0, 0),
        limits,
        params: 0,
        records: 0,
        instances: 0,
        warnings: Vec::new(),
        progress,
        cut_off: options.cut_off,
        mendable: false,
        ended: None,
        given: &[],
    };
    let mut exchange = lx.exchange()?;
    if let Some(line) = lx.ended {
        let (references, records) = missing(&exchange, lx.given);
        let early = EndsEarly {
            line,
            references,
            records,
        };
        exchange.ends_early = Some(early);
        lx.warnings.push(Warning::EndsEarly(early));
    }
    Ok(Parsed {
        exchange,
        warnings: lx.warnings,
    })
}

struct Lexer<'a> {
    s: &'a [u8],
    i: usize,
    /// The last position a line was counted to and the newlines before it.
    counted: (usize, usize),
    limits: Limits,
    params: usize,
    records: usize,
    instances: usize,
    warnings: Vec<Warning>,
    progress: &'a dyn Progress,
    /// Whether a text without its end is read as far as its records are whole.
    cut_off: bool,
    /// Whether the last refusal met is the end of the text's doing: more text could have mended
    /// it. Every refusal says so where it is made ([`Lexer::fail`], [`Lexer::fail_at_end`],
    /// [`Lexer::missing_end`]).
    mendable: bool,
    /// The line the text ended early on, once it did: before its end keyword.
    ended: Option<usize>,
    /// The whole entries of the REFERENCE section read last, also of one the text ended in.
    given: &'a [u8],
}

/// How many references of `ex` name an instance that neither it has nor a REFERENCE section
/// names (its own, or the entries `given` whole of one the text ended in), and how many
/// different instances those are. All that was read is looked at: the header, the ANCHOR
/// section, the DATA sections' parameters and instances. A SIGNATURE section holds no
/// references, and none is read before the end keyword.
fn missing(ex: &Exchange, given: &[u8]) -> (usize, usize) {
    let mut have = HashSet::with_hasher(FixedState);
    have.extend(ex.instances().map(|(id, _)| id));
    // A name of the REFERENCE section stands for an instance of another file.
    have.extend(ex.reference.iter().flat_map(|r| names(r.as_bytes())));
    have.extend(names(given));
    let mut references = 0_usize;
    let mut gone = HashSet::with_hasher(FixedState);
    let mut refer = |id: u64| {
        if !have.contains(&id) {
            references += 1;
            gone.insert(id);
        }
    };
    let anchor = ex.anchor.iter().flat_map(|a| names(a.as_bytes()));
    anchor.for_each(&mut refer);
    let header = ex.header.records.iter().flat_map(|r| &r.params);
    let sections = ex
        .sections
        .iter()
        .filter_map(|s| s.params.as_ref())
        .flatten();
    let instances = ex
        .instances()
        .flat_map(|(_, e)| e.records())
        .flat_map(|r| &r.params);
    // The parser nests no deeper than `MAX_DEPTH`; a list of the values still to look at needs
    // no recursion at all.
    let mut open: Vec<&Param> = Vec::new();
    for param in header.chain(sections).chain(instances) {
        open.push(param);
        while let Some(p) = open.pop() {
            match p {
                Param::Ref(id) => refer(*id),
                Param::List(items) => open.extend(items),
                Param::Typed { value, .. } => open.push(value),
                _ => {}
            }
        }
    }
    (references, gone.len())
}

/// The instance names (`#12`) in the text of an ANCHOR or REFERENCE section, but for what
/// [`Lexer::raw_section`] passes over: strings, binaries, resources (`<...>`) and comments.
fn names(section: &[u8]) -> impl Iterator<Item = u64> {
    /// What of `s` stands after the first `end`.
    fn after<'s>(s: &'s [u8], end: &[u8]) -> &'s [u8] {
        let at = s.windows(end.len()).position(|w| w == end);
        at.and_then(|at| s.get(at + end.len()..)).unwrap_or(&[])
    }
    let mut rest = section;
    core::iter::from_fn(move || {
        while let Some((&c, left)) = rest.split_first() {
            rest = match (c, left) {
                (b'\'' | b'"', _) => after(left, &[c]),
                (b'<', _) => after(left, b">"),
                (b'/', [b'*', comment @ ..]) => after(comment, b"*/"),
                (b'#', _) => {
                    let digits = left.iter().take_while(|c| c.is_ascii_digit()).count();
                    let (name, left) = left.split_at_checked(digits).unwrap_or((left, &[]));
                    rest = left;
                    if let Some(id) = id_of(name) {
                        return Some(id);
                    }
                    continue;
                }
                _ => left,
            };
        }
        None
    })
}

/// An instance name's digits as an id.
fn id_of(digits: &[u8]) -> Option<u64> {
    core::str::from_utf8(digits).ok()?.parse().ok()
}

/// The number `t` is, of the characters a number is written in (§6.4.1, §6.4.2).
fn number_of(t: &str) -> Result<Param, Syntax> {
    // A number has a digit before its exponent; a lone `.` or `+.` would otherwise read
    // as 0 through the `1.` fix-up below.
    let mantissa = t.split(['E', 'e']).next().unwrap_or("");
    if !mantissa.bytes().any(|c| c.is_ascii_digit()) {
        return Err(Syntax::BadNumber(t.to_string()));
    }
    if !t.contains(['.', 'E', 'e']) {
        return match t.parse::<i64>() {
            Ok(i) => Ok(Param::Int(i)),
            // An integer is a count or an index: one beyond i64 is refused, not rounded
            // into a real.
            Err(e)
                if matches!(
                    e.kind(),
                    core::num::IntErrorKind::PosOverflow | core::num::IntErrorKind::NegOverflow
                ) =>
            {
                Err(Syntax::IntegerOutOfRange(t.to_string()))
            }
            Err(_) => Err(Syntax::BadNumber(t.to_string())),
        };
    }
    // `1.` and `1.E-3` are Part 21; Rust's reader wants a digit after the point.
    let fixed;
    let x = if t.ends_with('.') || t.contains(".E") || t.contains(".e") {
        fixed = {
            let f = t.replace(".E", ".0E").replace(".e", ".0e");
            if f.ends_with('.') { f + "0" } else { f }
        };
        fixed.parse::<f64>()
    } else {
        t.parse::<f64>()
    };
    match x {
        Ok(x) => Ok(Param::Real(x)),
        Err(_) => Err(Syntax::BadNumber(t.to_string())),
    }
}

impl Lexer<'_> {
    /// The line of the current position, counted from 1. Counting goes on from the last
    /// count, forward or back, so it costs the distance between the two positions: the lines
    /// of a run of skipped header records, each asked at its error and again at its start,
    /// cost one pass in all.
    fn line(&mut self) -> usize {
        #[allow(clippy::naive_bytecount)] // std only
        fn newlines(b: &[u8]) -> usize {
            b.iter().filter(|c| **c == b'\n').count()
        }
        let (at, before) = self.counted;
        let n = if self.i >= at {
            before + newlines(self.s.get(at..self.i).unwrap_or(&[]))
        } else {
            before.saturating_sub(newlines(self.s.get(self.i..at).unwrap_or(&[])))
        };
        self.counted = (self.i, n);
        n + 1
    }

    /// Refuses the text for `cause`, which nothing after it could mend.
    fn fail<T>(&mut self, cause: Syntax) -> Result<T, P21Error> {
        self.fail_at_end(false, cause)
    }

    /// Refuses the text for `cause`; `mendable` says whether only its end is wrong.
    fn fail_at_end<T>(&mut self, mendable: bool, cause: Syntax) -> Result<T, P21Error> {
        self.mendable = mendable;
        Err(P21Error::syntax(self.line(), cause))
    }

    /// Refuses the text because it ends here, between two records or sections.
    fn missing_end<T>(&mut self) -> Result<T, P21Error> {
        self.mendable = true;
        Err(Refusal::MissingEnd.into())
    }

    /// Whether nothing is left, or only a `/` that may begin a comment, so that any token may
    /// still follow.
    fn at_end(&self) -> bool {
        matches!(self.s.get(self.i..), Some(b"" | b"/"))
    }

    /// Whether a text the caller takes cut short ends here, in place of a record or parameter:
    /// it is then none too many ([`Limits`]).
    fn may_end(&self) -> bool {
        self.cut_off && self.at_end()
    }

    /// Whether the text's end is all that is wrong where `e` was met, and the caller takes a
    /// text cut short ([`ParseOptions::cut_off`]).
    fn is_cut_short(&self, e: &P21Error) -> bool {
        self.cut_off && self.mendable && matches!(e, P21Error::Refused(_))
    }

    /// `read`, or `None` where the text ended within it and the caller takes the records before
    /// that ([`ParseOptions::cut_off`]).
    fn whole_so_far<T>(&mut self, read: Result<T, P21Error>) -> Result<Option<T>, P21Error> {
        match read {
            Err(e) if self.is_cut_short(&e) => {
                self.i = self.s.len();
                self.ended = Some(self.line());
                Ok(None)
            }
            read => read.map(Some),
        }
    }

    fn peek(&self) -> Option<u8> {
        self.s.get(self.i).copied()
    }

    fn peek_at(&self, ahead: usize) -> Option<u8> {
        self.s.get(self.i + ahead).copied()
    }

    /// Skip white space and comments (§5.6).
    fn ws(&mut self) -> Result<(), P21Error> {
        loop {
            match self.peek() {
                Some(c) if c.is_ascii_whitespace() => self.i += 1,
                Some(b'/') if self.peek_at(1) == Some(b'*') => {
                    let rest = self.s.get(self.i + 2..).unwrap_or(&[]);
                    match rest.windows(2).position(|w| w == b"*/") {
                        Some(p) => self.i += p + 4,
                        None => return self.fail_at_end(true, Syntax::UnterminatedComment),
                    }
                }
                _ => return Ok(()),
            }
        }
    }

    fn eat(&mut self, c: u8) -> Result<bool, P21Error> {
        self.ws()?;
        if self.peek() == Some(c) {
            self.i += 1;
            Ok(true)
        } else {
            Ok(false)
        }
    }

    fn expect(&mut self, c: u8) -> Result<(), P21Error> {
        if self.eat(c)? {
            Ok(())
        } else {
            self.fail_at_end(self.at_end(), Syntax::Expected(char::from(c)))
        }
    }

    /// A keyword (§6.3), upper case: an entity or type name, `!` first for a user-defined one.
    fn keyword(&mut self) -> Result<String, P21Error> {
        self.ws()?;
        let st = self.i;
        if self.peek() == Some(b'!') {
            self.i += 1;
        }
        let first = self.i;
        if self
            .peek()
            .is_some_and(|c| c.is_ascii_alphabetic() || c == b'_')
        {
            while self
                .peek()
                .is_some_and(|c| c.is_ascii_alphanumeric() || c == b'_')
            {
                self.i += 1;
            }
        }
        if self.i == first {
            self.i = st;
            // A `!` begins a user-defined name.
            let mendable = self.at_end() || self.s.get(st..) == Some(b"!");
            return self.fail_at_end(mendable, Syntax::ExpectedKeyword);
        }
        let k = self.s.get(st..self.i).unwrap_or(&[]);
        Ok(String::from_utf8_lossy(k).to_ascii_uppercase())
    }

    /// A section or end keyword: letters, digits, `_` and `-` (`END-ISO-10303-21`).
    fn section_keyword(&mut self) -> Result<String, P21Error> {
        self.ws()?;
        let st = self.i;
        while self
            .peek()
            .is_some_and(|c| c.is_ascii_alphanumeric() || c == b'_' || c == b'-')
        {
            self.i += 1;
        }
        if self.i == st {
            return self.fail_at_end(self.at_end(), Syntax::ExpectedKeyword);
        }
        let k = self.s.get(st..self.i).unwrap_or(&[]);
        Ok(String::from_utf8_lossy(k).to_ascii_uppercase())
    }

    /// An integer or real (§6.4.1, §6.4.2).
    fn number(&mut self) -> Result<Param, P21Error> {
        let st = self.i;
        while self
            .peek()
            .is_some_and(|c| c.is_ascii_digit() || matches!(c, b'+' | b'-' | b'.' | b'E' | b'e'))
        {
            self.i += 1;
        }
        let t = core::str::from_utf8(self.s.get(st..self.i).unwrap_or(&[])).unwrap_or("");
        match number_of(t) {
            Ok(x) => Ok(x),
            // Cut short where a digit, or a point and a digit, makes it a number.
            Err(cause) => {
                let mendable = self.peek().is_none()
                    && (number_of(&format!("{t}0")).is_ok()
                        || number_of(&format!("{t}.0")).is_ok());
                self.fail_at_end(mendable, cause)
            }
        }
    }

    /// A string after its opening apostrophe (§6.4.3), decoded.
    fn string(&mut self) -> Result<String, P21Error> {
        let st = self.i;
        let mut raw: Vec<u8> = Vec::new();
        let mut from = self.i;
        loop {
            match self.peek() {
                None => return self.fail_at_end(true, Syntax::UnterminatedString),
                Some(b'\'') if self.peek_at(1) == Some(b'\'') => {
                    raw.extend_from_slice(self.s.get(from..=self.i).unwrap_or(&[]));
                    self.i += 2;
                    from = self.i;
                }
                // A lone apostrophe ends the string only where a string can end: before `,` or
                // `)` (past blanks and comments) or at the end of the input. Anywhere else it is
                // one the writer did not double (`'Brut d'usinage'`, pin #23091), kept as text.
                // A well-formed file never has a lone apostrophe there, so it reads the same.
                Some(b'\'') if !self.string_may_end_at(self.i + 1) => self.i += 1,
                Some(b'\'') => {
                    // The closing apostrophe is not part of the text.
                    raw.extend_from_slice(self.s.get(from..self.i).unwrap_or(&[]));
                    self.i += 1;
                    break;
                }
                // Line breaks are not part of the text (§5.6).
                Some(b'\n' | b'\r') => {
                    raw.extend_from_slice(self.s.get(from..self.i).unwrap_or(&[]));
                    self.i += 1;
                    from = self.i;
                }
                Some(_) => self.i += 1,
            }
        }
        let mut out = String::with_capacity(raw.len());
        let found = text::decode(&raw, &mut out);
        if let Some(page) = found.unsupported_page {
            let here = self.i;
            self.i = st;
            let line = self.line();
            self.i = here;
            self.warnings
                .push(Warning::UnsupportedCodePage { line, page });
        }
        Ok(out)
    }

    /// An enumeration after its first `.` (§6.4.5).
    fn enumeration(&mut self) -> Result<Param, P21Error> {
        let st = self.i;
        while self
            .peek()
            .is_some_and(|c| c.is_ascii_alphanumeric() || c == b'_')
        {
            self.i += 1;
        }
        let v = String::from_utf8_lossy(self.s.get(st..self.i).unwrap_or(&[])).to_ascii_uppercase();
        if self.peek() != Some(b'.') || !text::enumeration_ok(&v) {
            let mendable = self.peek().is_none() && text::enumeration_ok(&v);
            return self.fail_at_end(mendable, Syntax::BadEnumeration);
        }
        self.i += 1;
        Ok(Param::Enum(v))
    }

    /// A binary after its opening `"` (§6.4.6).
    fn binary(&mut self) -> Result<Param, P21Error> {
        let st = self.i;
        while self.peek().is_some_and(|c| c != b'"') {
            self.i += 1;
        }
        let v = String::from_utf8_lossy(self.s.get(st..self.i).unwrap_or(&[])).to_ascii_uppercase();
        if self.peek() != Some(b'"') {
            let mendable = v.is_empty() || text::binary_ok(&v);
            return self.fail_at_end(mendable, Syntax::Expected('"'));
        }
        if !text::binary_ok(&v) {
            return self.fail(Syntax::BadBinary(v));
        }
        self.i += 1;
        Ok(Param::Binary(v))
    }

    /// An instance name after its `#` (§6.4.4).
    fn reference(&mut self) -> Result<u64, P21Error> {
        let st = self.i;
        while self.peek().is_some_and(|c| c.is_ascii_digit()) {
            self.i += 1;
        }
        if let Some(id) = id_of(self.s.get(st..self.i).unwrap_or(&[])) {
            return Ok(id);
        }
        let mendable = self.i == st && self.peek().is_none();
        self.fail_at_end(mendable, Syntax::BadReference)
    }

    /// Whether the byte at or after `j`, past blanks and `/* */` comments, can follow a
    /// string: `,`, `)` or the end of the input. Reads ahead without moving.
    fn string_may_end_at(&self, mut j: usize) -> bool {
        loop {
            match self.s.get(j) {
                None | Some(b',' | b')') => return true,
                Some(c) if c.is_ascii_whitespace() => j += 1,
                Some(b'/') if self.s.get(j + 1) == Some(&b'*') => {
                    let rest = self.s.get(j + 2..).unwrap_or(&[]);
                    match rest.windows(2).position(|w| w == b"*/") {
                        Some(p) => j += p + 4,
                        None => return true,
                    }
                }
                Some(_) => return false,
            }
        }
    }

    /// Counts one parameter against the limit.
    fn count_param(&mut self) -> Result<(), P21Error> {
        if self.params >= self.limits.params {
            return Err(Limit::TooMany {
                what: Counted::Params,
                limit: self.limits.params,
            }
            .into());
        }
        self.params += 1;
        Ok(())
    }

    fn param(&mut self, depth: usize) -> Result<Param, P21Error> {
        if depth > MAX_DEPTH {
            // Of a list this deep only its end may still come.
            return self.fail_at_end(self.at_end(), Syntax::NestedTooDeeply { limit: MAX_DEPTH });
        }
        // Only the option looks for the end first: without it a limit is met before a comment
        // that has no end.
        if self.cut_off {
            self.ws()?;
        }
        if !self.may_end() {
            self.count_param()?;
        }
        self.ws()?;
        let Some(c) = self.peek() else {
            return self.fail_at_end(true, Syntax::UnexpectedEnd);
        };
        match c {
            b'$' => {
                self.i += 1;
                Ok(Param::Unset)
            }
            b'*' => {
                self.i += 1;
                Ok(Param::Derived)
            }
            b'\'' => {
                self.i += 1;
                Ok(Param::Str(self.string()?))
            }
            b'"' => {
                self.i += 1;
                self.binary()
            }
            b'#' => {
                self.i += 1;
                Ok(Param::Ref(self.reference()?))
            }
            b'.' if self
                .peek_at(1)
                .is_some_and(|c| c.is_ascii_alphabetic() || c == b'_') =>
            {
                self.i += 1;
                self.enumeration()
            }
            b'(' => {
                self.i += 1;
                Ok(Param::List(self.list_rest(depth + 1)?))
            }
            c if c.is_ascii_digit() || matches!(c, b'+' | b'-' | b'.') => self.number(),
            c if c.is_ascii_alphabetic() || c == b'_' || c == b'!' => {
                let read = self.typed(depth);
                // At the deepest level its value is past the limit, whatever follows.
                self.mendable &= depth < MAX_DEPTH;
                read
            }
            c => self.fail_at_end(self.at_end(), Syntax::Unexpected(char::from(c))),
        }
    }

    /// A typed parameter (§5.5 `TYPED_PARAMETER`).
    fn typed(&mut self, depth: usize) -> Result<Param, P21Error> {
        let name = self.keyword()?;
        self.expect(b'(')?;
        if self.eat(b')')? {
            return self.fail(Syntax::TypedArity(name));
        }
        let value = self.param(depth + 1)?;
        if !self.eat(b')')? {
            return self.fail_at_end(self.at_end(), Syntax::TypedArity(name));
        }
        Ok(Param::Typed {
            name,
            value: Box::new(value),
        })
    }

    /// Parameters after an opening `(` up to and including the `)`.
    fn list_rest(&mut self, depth: usize) -> Result<Vec<Param>, P21Error> {
        let mut v = Vec::new();
        if self.eat(b')')? {
            return Ok(v);
        }
        loop {
            let p = self.param(depth)?;
            let more = self.eat(b',')?;
            self.push(&mut v, p, more);
            if !more {
                self.expect(b')')?;
                return Ok(v);
            }
        }
    }

    /// Adds `p` to the list `v`, with `more` to follow or none. A full list doubles, but takes no
    /// more room than the text left can fill, and one that ends takes room for `p` alone. So a
    /// list read has room for at most twice what it holds, and the old and new storage of one
    /// that grows for no more than twice what the whole text can hold.
    fn push(&self, v: &mut Vec<Param>, p: Param, more: bool) {
        if v.len() == v.capacity() {
            let left = self.s.len().saturating_sub(self.i) / BYTES_PER_PARAM;
            let room = if more { v.len().max(3).min(left) } else { 0 };
            v.reserve_exact(room + 1);
        }
        v.push(p);
    }

    fn record(&mut self) -> Result<Record, P21Error> {
        if self.records >= self.limits.records && !self.may_end() {
            return Err(Limit::TooMany {
                what: Counted::Records,
                limit: self.limits.records,
            }
            .into());
        }
        self.records += 1;
        let name = text::long_name(self.keyword()?);
        self.expect(b'(')?;
        let params = if name == "FILL_AREA_STYLE" && self.eat(b',')? {
            // KOMPAS-3D can leave the name out before the fill styles aggregate (pin #24884):
            // it reads as the blank name it stands for.
            self.count_param()?;
            self.ws()?;
            if self.peek() != Some(b'(') {
                return self.fail_at_end(self.at_end(), Syntax::Expected('('));
            }
            let styles = self.param(1)?;
            self.expect(b')')?;
            vec![Param::Str(String::new()), styles]
        } else {
            self.list_rest(1)?
        };
        Ok(Record { name, params })
    }

    /// Where the next line after `from` that starts with a keyword begins.
    fn next_header_line(&self, from: usize) -> Option<usize> {
        let rest = self.s.get(from..)?;
        let mut at = rest.iter().position(|&c| c == b'\n')? + 1;
        loop {
            let line = at
                + rest
                    .get(at..)?
                    .iter()
                    .take_while(|c| matches!(c, b' ' | b'\t' | b'\r'))
                    .count();
            if rest.get(line)?.is_ascii_uppercase() {
                return Some(from + line);
            }
            at += rest.get(at..)?.iter().position(|&c| c == b'\n')? + 1;
        }
    }

    /// The HEADER section after `HEADER;` (§8).
    fn header(&mut self) -> Result<Header, P21Error> {
        let mut header = Header::default();
        loop {
            self.ws()?;
            let start = self.i;
            if self.peek().is_none() {
                return self.missing_end();
            }
            // A header without its `ENDSEC;` must not read the DATA section as header
            // records to skip.
            if self.section_keyword().as_deref() == Ok("DATA") {
                self.i = start;
                return self.fail(Syntax::HeaderWithoutEndsec);
            }
            self.i = start;
            let record = (|| {
                if self.section_keyword()? == "ENDSEC" {
                    self.expect(b';')?;
                    return Ok(None);
                }
                self.i = start;
                let name = self.keyword()?;
                self.expect(b'(')?;
                let params = self.list_rest(1)?;
                self.expect(b';')?;
                Ok(Some(Record { name, params }))
            })();
            match record {
                Ok(Some(r)) => header.records.push(r),
                Ok(None) => return Ok(header),
                // The header only describes the file, and other systems read past a record
                // that does not parse: skip to the next line that starts with a keyword. A
                // limit is never skipped.
                Err(P21Error::Refused(Refusal::Syntax { cause, .. })) => {
                    let Some(next) = self.next_header_line(start) else {
                        self.i = start;
                        let line = self.line();
                        return Err(P21Error::syntax(line, cause));
                    };
                    self.i = start;
                    let line = self.line();
                    self.warnings
                        .push(Warning::SkippedHeaderRecord { line, cause });
                    self.i = next;
                }
                Err(e) => return Err(e),
            }
        }
    }

    /// Count an instance against the limit and ask the progress watcher.
    fn count(&mut self) -> Result<(), P21Error> {
        if self.instances.is_multiple_of(PROGRESS_EVERY) {
            if self.progress.stop() {
                return Err(P21Error::Cancelled);
            }
            self.progress.read(self.i, self.s.len());
        }
        // A repeated id's records were read too, so it counts as an instance.
        if self.instances >= self.limits.instances {
            return Err(Limit::TooMany {
                what: Counted::Instances,
                limit: self.limits.instances,
            }
            .into());
        }
        self.instances += 1;
        Ok(())
    }

    /// One instance after its `#` (§5.5 `ENTITY_INSTANCE`).
    fn instance(&mut self) -> Result<(u64, Instance), P21Error> {
        let id = self.reference()?;
        self.expect(b'=')?;
        let instance = if self.eat(b'(')? {
            let mut parts = Vec::new();
            while !self.eat(b')')? {
                if parts.len() >= MAX_COMPLEX_PARTS {
                    return self.fail_at_end(
                        self.at_end(),
                        Syntax::TooManyParts {
                            limit: MAX_COMPLEX_PARTS,
                        },
                    );
                }
                parts.push(self.record()?);
            }
            // At least one part (§5.5 `SIMPLE_RECORD_LIST`).
            if parts.is_empty() {
                return self.fail(Syntax::ExpectedKeyword);
            }
            parts.shrink_to_fit();
            Instance::Complex(parts)
        } else {
            Instance::Simple(self.record()?)
        };
        self.expect(b';')?;
        self.count()?;
        Ok((id, instance))
    }

    /// The next instance of a DATA section, or `None` for the `ENDSEC;` that ends it.
    fn data_entry(&mut self) -> Result<Option<(u64, Instance)>, P21Error> {
        self.ws()?;
        match self.peek() {
            Some(b'#') => {
                self.i += 1;
                self.instance().map(Some)
            }
            None => self.missing_end(),
            Some(_) => {
                let k = self.section_keyword()?;
                if k != "ENDSEC" {
                    let mendable = self.peek().is_none() && "ENDSEC".starts_with(&k);
                    return self.fail_at_end(mendable, Syntax::UnexpectedKeyword(k));
                }
                self.expect(b';')?;
                Ok(None)
            }
        }
    }

    /// A DATA section after `DATA` (§11.1).
    fn data(&mut self) -> Result<DataSection, P21Error> {
        let params = if self.eat(b'(')? {
            Some(self.list_rest(1)?)
        } else {
            None
        };
        self.expect(b';')?;
        let mut instances = Vec::new();
        loop {
            let read = self.data_entry();
            match self.whole_so_far(read)? {
                Some(Some(instance)) => instances.push(instance),
                Some(None) | None => break,
            }
        }
        let (section, repeated) = DataSection::new(params, instances);
        self.warnings
            .extend(repeated.into_iter().map(|id| Warning::DuplicateId { id }));
        Ok(section)
    }

    /// An ANCHOR, REFERENCE or SIGNATURE section after its keyword: the text between `;` and
    /// the `ENDSEC;` that ends it. The terminator is a whole word, in any case, with white
    /// space or comments allowed before its `;`; one inside a string, comment or resource
    /// identifier (`<...>`) is data, as is a word that only contains it (`NOT_ENDSEC`).
    fn raw_section(&mut self, name: &str) -> Result<String, P21Error> {
        self.expect(b';')?;
        let st = self.i;
        let unterminated =
            |lx: &mut Self| lx.fail_at_end(true, Syntax::UnterminatedSection(name.to_string()));
        loop {
            self.ws()?;
            let Some(c) = self.peek() else {
                return unterminated(self);
            };
            match c {
                b'\'' | b'"' | b'<' => {
                    let end = if c == b'<' { b'>' } else { c };
                    self.i += 1;
                    loop {
                        let Some(next) = self.peek() else {
                            return unterminated(self);
                        };
                        self.i += 1;
                        // A doubled apostrophe is one inside the string.
                        if next == end {
                            if c == b'\'' && self.peek() == Some(end) {
                                self.i += 1;
                            } else {
                                break;
                            }
                        }
                    }
                }
                c if is_section_word(c) => {
                    let word = self.i;
                    while self.peek().is_some_and(is_section_word) {
                        self.i += 1;
                    }
                    if self
                        .s
                        .get(word..self.i)
                        .is_some_and(|w| w.eq_ignore_ascii_case(b"ENDSEC"))
                        && self.eat(b';')?
                    {
                        let body = self.s.get(st..word).unwrap_or(&[]);
                        return Ok(String::from_utf8_lossy(body).into_owned());
                    }
                }
                b';' => {
                    self.i += 1;
                    if name == "REFERENCE" {
                        self.given = self.s.get(st..self.i).unwrap_or(&[]);
                    }
                }
                _ => self.i += 1,
            }
        }
    }

    /// One section into `ex` (`header`: whether the HEADER section is read); whether another
    /// may follow, so `false` once `END-ISO-10303-21;` is read.
    fn section(&mut self, ex: &mut Exchange, header: &mut bool) -> Result<bool, P21Error> {
        self.ws()?;
        if self.peek().is_none() {
            return self.missing_end();
        }
        let kw = self.section_keyword()?;
        match kw.as_str() {
            "HEADER" if !*header => {
                self.expect(b';')?;
                ex.header = self.header()?;
                *header = true;
            }
            "DATA" => {
                let section = self.data()?;
                ex.sections.push(section);
            }
            "ANCHOR" => ex.anchor = Some(self.raw_section("ANCHOR")?),
            "REFERENCE" => {
                // A second section takes the place of the first.
                self.given = &[];
                ex.reference = Some(self.raw_section("REFERENCE")?);
            }
            "END-ISO-10303-21" => {
                self.expect(b';')?;
                return Ok(false);
            }
            _ => {
                let sections = ["DATA", "ANCHOR", "REFERENCE", "END-ISO-10303-21"];
                let begins = sections.iter().any(|s| s.starts_with(&kw))
                    || !*header && "HEADER".starts_with(&kw);
                let mendable = self.peek().is_none() && begins;
                return self.fail_at_end(mendable, Syntax::UnexpectedKeyword(kw));
            }
        }
        Ok(true)
    }

    fn exchange(&mut self) -> Result<Exchange, P21Error> {
        let Ok(magic) = self.section_keyword() else {
            return Err(Refusal::NotStep.into());
        };
        if magic != "ISO-10303-21" || !self.eat(b';')? {
            return Err(Refusal::NotStep.into());
        }
        let mut ex = Exchange::default();
        let mut header = false;
        while self.ended.is_none() {
            let read = self.section(&mut ex, &mut header);
            if self.whole_so_far(read)? == Some(false) {
                break;
            }
        }
        // Nothing whole came before the end: there is nothing to take.
        if self.ended.is_some() && ex.is_empty() {
            return Err(Refusal::MissingEnd.into());
        }
        // Instance names are unique across the exchange (§11.1): a name defined again in a later
        // section is kept, as read, and reported.
        self.warnings.extend(
            ex.sections
                .fill()
                .into_iter()
                .map(|id| Warning::DuplicateId { id }),
        );
        loop {
            match self.signature() {
                Ok(Some(text)) => ex.signatures.push(text),
                Ok(None) => break,
                // Every record is read, so the text did not end early: what it ends within is
                // text after the end.
                Err(e) if self.is_cut_short(&e) => break,
                Err(e) => return Err(e),
            }
        }
        if self.peek().is_some() {
            let line = self.line();
            self.warnings.push(Warning::TextAfterEnd { line });
        }
        Ok(ex)
    }

    /// The next SIGNATURE section after the end keyword (§14), or `None` where the text ends or
    /// goes on with something else. That, or a section that does not read, is left unread.
    fn signature(&mut self) -> Result<Option<String>, P21Error> {
        self.ws()?;
        let at = self.i;
        if self.section_keyword().as_deref() == Ok("SIGNATURE") {
            let read = self.raw_section("SIGNATURE");
            if read.is_err() {
                self.i = at;
            }
            return read.map(Some);
        }
        self.i = at;
        Ok(None)
    }
}

/// A byte of a word in a skipped section: a keyword, a user-defined name (`!`) or an
/// instance name's digits, so `ENDSEC` inside `NOT_ENDSEC` or `X-ENDSEC` is not the end.
fn is_section_word(c: u8) -> bool {
    c.is_ascii_alphanumeric() || matches!(c, b'_' | b'-' | b'!')
}
