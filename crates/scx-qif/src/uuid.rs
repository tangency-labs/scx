// Written for solidcorex. Apache-2.0.
//! Persistent identifiers.

use std::cmp::Ordering;
use std::fmt;
use std::hash::{Hash, Hasher};

use crate::error::QifError;

/// The characters of a UUID's text.
const LENGTH: usize = 36;

/// A UUID as QIF writes it (`QPIdType`): 32 hexadecimal digits of either case, in groups of 8,
/// 4, 4, 4 and 12 with a hyphen between two groups. The text is kept letter for letter; two
/// that differ only in case are equal (RFC 9562 §4).
#[derive(Clone, Debug)]
pub struct Uuid(String);

impl Uuid {
    /// The identifier `text` writes.
    ///
    /// # Errors
    ///
    /// [`QifError::Uuid`] for any other text.
    pub fn new(text: impl Into<String>) -> Result<Self, QifError> {
        let text = text.into();
        let good = text.len() == LENGTH
            && text.bytes().enumerate().all(|(k, c)| match k {
                8 | 13 | 18 | 23 => c == b'-',
                _ => c.is_ascii_hexdigit(),
            });
        if good {
            Ok(Self(text))
        } else {
            Err(QifError::Uuid(text))
        }
    }

    /// Its text.
    #[must_use]
    pub fn as_str(&self) -> &str {
        &self.0
    }

    fn folded(&self) -> impl Iterator<Item = u8> + '_ {
        self.0.bytes().map(|c| c.to_ascii_lowercase())
    }
}

impl PartialEq for Uuid {
    fn eq(&self, other: &Self) -> bool {
        self.0.eq_ignore_ascii_case(&other.0)
    }
}

impl Eq for Uuid {}

impl PartialOrd for Uuid {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Uuid {
    fn cmp(&self, other: &Self) -> Ordering {
        self.folded().cmp(other.folded())
    }
}

impl Hash for Uuid {
    fn hash<H: Hasher>(&self, state: &mut H) {
        for c in self.folded() {
            state.write_u8(c);
        }
    }
}

impl fmt::Display for Uuid {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}
