// Written for solidcorex. Apache-2.0.
//! What a run gives its inputs to, and the rules it checks.

use core::fmt::{Debug, Write};
use std::collections::BTreeSet;
use std::hash::BuildHasher;
use std::time::Duration;

use scx_base::hash::FixedState;
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::budget::Stop;
use scx_p21::exchange::Exchange;
use scx_p21::units::Units;
use scx_step::pmi;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{Import, ReadOptions};

use crate::mutate::Changes;

/// One entry of the readers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Target {
    /// `scx_p21::parse`; what it reads is written and read again.
    Parse,
    /// `scx_step::import`: the read and the build of every body.
    Import,
    /// `scx_step::pmi::read` and the counts beside it.
    Pmi,
    /// `scx_step::import`, `scx_step::write::write_bodies`, and the read of what that wrote.
    Rewrite,
    /// No reader: an input that says how to fail, for the harness's own tests.
    Trap,
}

/// A rule of the readers that an input broke.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Broken {
    /// The rule, and the kind of the refusal that broke it: the finding's name.
    pub rule: String,
    /// What was found.
    pub detail: String,
}

impl Broken {
    /// What scx wrote is not read: one finding for each kind of refusal.
    fn refused(rule: &str, why: &impl Debug) -> Self {
        Self {
            rule: format!("{rule}-{}", shape(why)),
            detail: format!("{why:?}"),
        }
    }

    fn other(rule: &str, detail: String) -> Self {
        Self {
            rule: rule.to_owned(),
            detail,
        }
    }
}

impl Target {
    /// Every target a run takes when none is named: every one but [`Target::Trap`].
    pub const ALL: [Self; 4] = [Self::Parse, Self::Import, Self::Pmi, Self::Rewrite];

    /// Its name on the command line.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Parse => "parse",
            Self::Import => "import",
            Self::Pmi => "pmi",
            Self::Rewrite => "rewrite",
            Self::Trap => "trap",
        }
    }

    /// The target of a name.
    #[must_use]
    pub fn of(name: &str) -> Option<Self> {
        Self::ALL
            .into_iter()
            .chain([Self::Trap])
            .find(|t| t.name() == name)
    }

    /// The changes its inputs are given.
    #[must_use]
    pub const fn changes(self) -> Changes {
        match self {
            Self::Parse | Self::Trap => Changes::All,
            Self::Import | Self::Pmi | Self::Rewrite => Changes::Values,
        }
    }

    /// How long a call may take before its stop flag is set, for the targets that take one:
    /// building a body is real work, and a caller ends it that way.
    #[must_use]
    pub const fn stop_after(self) -> Option<Duration> {
        match self {
            Self::Parse | Self::Pmi | Self::Trap => None,
            Self::Import | Self::Rewrite => Some(Duration::from_secs(10)),
        }
    }

    /// How long a call may take at all; one still running is a finding. For the readers without
    /// a stop flag that is far more than a text of this size needs, and for the others the time
    /// left after the flag is set.
    #[must_use]
    pub const fn give_up_after(self) -> Duration {
        match self {
            Self::Parse | Self::Pmi => Duration::from_secs(5),
            Self::Import | Self::Rewrite => Duration::from_secs(20),
            Self::Trap => Duration::from_secs(1),
        }
    }

    /// Runs the target on `text`: what the answer held.
    ///
    /// # Errors
    ///
    /// The rule the answer broke.
    pub fn run(self, text: &str, stop: &Stop) -> Result<Answer, Broken> {
        let mut seen = Answer::default();
        if self == Self::Trap {
            return trap(text).map(|()| seen);
        }
        let parsed = match scx_p21::parse(text) {
            Ok(p) => p,
            Err(e) => {
                seen.note(&e);
                return Ok(seen);
            }
        };
        let ex = &parsed.exchange;
        match self {
            Self::Parse => {
                seen.each(&parsed.warnings);
                read_again(ex)?;
            }
            Self::Pmi => product_data(ex, &mut seen),
            Self::Import => {
                import(ex, stop, &mut seen);
            }
            Self::Rewrite => rewrite(ex, stop, &mut seen)?,
            Self::Trap => {}
        }
        Ok(seen)
    }
}

/// `parse(write(x)) == x` for every exchange `write` accepts (`scx_p21::write`).
fn read_again(ex: &Exchange) -> Result<(), Broken> {
    let Ok(text) = scx_p21::write(ex) else {
        return Ok(());
    };
    let back = scx_p21::parse(&text).map_err(|e| Broken::refused("written-refused", &e))?;
    // An id the file gave twice is warned of again.
    if back.exchange != *ex {
        return Err(Broken::other("written-reads-otherwise", String::new()));
    }
    Ok(())
}

fn product_data(ex: &Exchange, seen: &mut Answer) {
    let read = pmi::read(ex);
    for p in &read.parts {
        seen.each(&p.pmi.datums);
        seen.each(&p.pmi.dimensions);
        seen.each(&p.pmi.tolerances);
        seen.each(&p.pmi.targets);
        seen.each(&p.pmi.notes);
        seen.each(&p.pmi.general);
        seen.each(&p.pmi.overall);
        seen.each(&p.pmi.unspecified);
        for note in &p.pmi.notes {
            seen.note(&note.symbol());
        }
    }
    seen.each(&read.skipped);
    let checked = pmi::counts::check(ex, &read);
    seen.each(&checked.mismatches);
    seen.each(&checked.left_out);
    let drawn = pmi::symbols::drawn(ex);
    seen.each(&drawn.symbols);
    seen.each(&drawn.skipped);
    let checks = pmi::elements::stated(ex);
    seen.each(&checks.stated);
    seen.each(&checks.left_out);
}

/// The options that reach the most code. Each acts only where the read or build without it is
/// refused or faulted, so a sound body takes the same way as under the defaults.
fn options() -> ReadOptions {
    let mut opts = ReadOptions::default();
    opts.assume_units = Some(Units::default());
    opts.close_gaps = true;
    opts.heal = true;
    opts.surfaces_of_refused = true;
    opts
}

fn import(ex: &Exchange, stop: &Stop, seen: &mut Answer) -> Option<Import> {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    match scx_step::import(ex, &options(), &mut plain.cx_stopping(&doc, stop)) {
        Err(e) => {
            seen.note(&e);
            None
        }
        Ok(got) => {
            seen.each(&got.read.skipped);
            seen.each(&got.read.report.warnings);
            seen.each(&got.unbuilt);
            for b in &got.built {
                seen.each(&b.notes);
                seen.each(&b.findings.list);
                seen.note(&b.kind);
            }
            Some(got)
        }
    }
}

/// What scx writes of a body it built is an exchange it reads, with a body in it.
fn rewrite(ex: &Exchange, stop: &Stop, seen: &mut Answer) -> Result<(), Broken> {
    let Some(got) = import(ex, stop, seen) else {
        return Ok(());
    };
    let bodies: Vec<Body<'_>> = got
        .built
        .iter()
        .map(|b| Body::new(&b.name, &b.body))
        .collect();
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let made = write_bodies(
        "Part",
        &bodies,
        &WriteOptions::default(),
        &mut plain.cx_stopping(&doc, stop),
    );
    let file = match made {
        Ok(w) => w.into_parts().0,
        Err(e) => {
            seen.note(&e);
            return Ok(());
        }
    };
    let back = scx_p21::parse(&file.text).map_err(|e| Broken::refused("written-refused", &e))?;
    if !back.warnings.is_empty() || back.exchange != file.exchange {
        let detail = format!("warnings: {:?}", back.warnings);
        return Err(Broken::other("written-reads-otherwise", detail));
    }
    let read = scx_step::read(&back.exchange, &ReadOptions::default())
        .map_err(|e| Broken::refused("written-not-read", &e))?;
    if read.bodies.is_empty() || !read.skipped.is_empty() {
        let detail = format!("{} bodies, {:?}", read.bodies.len(), read.skipped);
        return Err(Broken::other("written-body-skipped", detail));
    }
    import(&back.exchange, stop, seen);
    Ok(())
}

/// Fails as `text` says, once for each way a run has to notice.
fn trap(text: &str) -> Result<(), Broken> {
    fn down(n: u64) -> u64 {
        std::hint::black_box(if n == 0 { 0 } else { down(n - 1) + n })
    }
    // Simulate a replay setup error, including when a cut first exposes this exact input.
    if text == "EXIT2" {
        std::process::exit(2);
    }
    let holds = |word: &str| text.contains(word);
    assert!(!holds("PANIC"), "asked for");
    if holds("STACK") {
        down(u64::MAX / 2);
    }
    let mut held = Vec::new();
    while holds("MEMORY") {
        held.push(std::hint::black_box(vec![1u8; 1 << 24]));
    }
    while holds("HANG") {
        std::hint::spin_loop();
    }
    if holds("RULE") {
        return Err(Broken::other("trap", "asked for".to_owned()));
    }
    Ok(())
}

/// What an answer held: a number for each error, warning, skip and note, its figures and quoted
/// names left out, so two of one kind are one.
#[derive(Clone, Debug, Default)]
pub struct Answer(pub BTreeSet<u64>);

impl Answer {
    fn each(&mut self, all: &[impl Debug]) {
        for what in all {
            self.note(what);
        }
    }

    fn note(&mut self, what: &impl Debug) {
        self.0.insert(FixedState.hash_one(shape(what)));
    }
}

/// The names in `what`, without its figures and quoted texts.
fn shape(what: &impl Debug) -> String {
    let mut shape = Shape::default();
    // An error here is the shape's own: it is full.
    let _ = write!(shape, "{what:?}");
    shape.text
}

/// The letters of a `Debug` text outside quotes, up to a length a file name can have.
#[derive(Default)]
struct Shape {
    text: String,
    quoted: bool,
    number: bool,
}

impl Write for Shape {
    fn write_str(&mut self, s: &str) -> core::fmt::Result {
        for c in s.chars() {
            if c == '"' {
                self.quoted = !self.quoted;
            }
            // A number goes with its exponent (`1e-7`).
            self.number = c.is_ascii_digit() || (self.number && matches!(c, '.' | 'e' | '-'));
            if self.quoted || self.number || !c.is_ascii_alphabetic() {
                continue;
            }
            if self.text.len() >= 120 {
                return Err(core::fmt::Error);
            }
            self.text.push(c);
        }
        Ok(())
    }
}
