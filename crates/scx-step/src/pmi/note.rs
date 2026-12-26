// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! Text notes: what a drawing says in words, on the part, a feature of it or another record.

use super::part::Record;
use super::symbol::{Symbol, SymbolError};

/// A text note (CAx-IF recommended practice 4.1 §7.4, `semantic text`): text a person reads and
/// a system keeps editable.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Note<I> {
    /// Its lines, at least one, in order.
    pub lines: Vec<Line>,
    /// What it is on.
    pub on: NoteOn<I>,
}

/// One line of a note.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Line {
    /// The name of the variable that holds it in its system; may be empty.
    pub name: String,
    /// Its text, as given, without a line break (the writer makes two lines of one with it).
    pub text: String,
}

/// What a note is on.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum NoteOn<I> {
    /// The whole part, such as its general notes.
    Part,
    /// A feature: its items, at least one.
    Items(Vec<I>),
    /// Another record of the same part. A note on a frame of a composite tolerance is on that
    /// tolerance. Never a note, nor a general tolerance ([`Record::General`]): that is a property
    /// itself, and no property is on another.
    Record(Record),
}

impl<I> Note<I> {
    /// A note of `text`, one unnamed line for each of its lines.
    #[must_use]
    pub fn new(text: &str, on: NoteOn<I>) -> Self {
        Self {
            lines: text
                .split('\n')
                .map(|line| Line {
                    name: String::new(),
                    text: line.to_owned(),
                })
                .collect(),
            on,
        }
    }

    /// Its text: the lines, a line break between two.
    #[must_use]
    pub fn text(&self) -> String {
        let lines: Vec<&str> = self.lines.iter().map(|l| l.text.as_str()).collect();
        lines.join("\n")
    }

    /// A surface texture or weld symbol as a note of its text.
    ///
    /// # Errors
    /// As [`Symbol::text`].
    pub fn of_symbol(symbol: &Symbol, on: NoteOn<I>) -> Result<Self, SymbolError> {
        Ok(Self {
            lines: vec![Line {
                name: String::new(),
                text: symbol.text()?,
            }],
            on,
        })
    }

    /// The surface texture or weld symbol it is, or why its text cannot be read as one; `None`
    /// for a note that does not start as one.
    #[must_use]
    pub fn symbol(&self) -> Option<Result<Symbol, SymbolError>> {
        let first = self.lines.first()?;
        Symbol::is_one(&first.text).then(|| Symbol::parse(&self.text()))
    }
}
