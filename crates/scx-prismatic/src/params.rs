// Written for solidcorex. Apache-2.0.
//! [`Params`] as canonical records (R24), and the [`Feature`] tag.

use scx_num::error::ErrorKind;
use scx_record::{Magic, Record, Tag};

use crate::error::Caused;

/// The magic of a feature's parameter record: `SCXF`.
#[allow(clippy::unwrap_used)] // Four ASCII letters: checked when the constant is evaluated.
pub const MAGIC: Magic = Magic::new(*b"SCXF").unwrap();

/// A feature, by name: the tag on every parameter record and the feature of every step.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Feature {
    /// Extrude or extend up to the next body (`FE2`).
    ToNext,
    /// A hole: simple, counterbored or countersunk (`FE6a`).
    Hole,
    /// A pocket (`FE6a`).
    Pocket,
    /// An extruded cut (`FE6a`).
    ExtrudeCut,
    /// A pattern of an instance (`FE6b`).
    Pattern,
}

impl Feature {
    /// The feature's stable name: lowercase letters, digits and `_`.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::ToNext => "to_next",
            Self::Hole => "hole",
            Self::Pocket => "pocket",
            Self::ExtrudeCut => "extrude_cut",
            Self::Pattern => "pattern",
        }
    }

    const ALL: [Self; 5] = [
        Self::ToNext,
        Self::Hole,
        Self::Pocket,
        Self::ExtrudeCut,
        Self::Pattern,
    ];
}

impl Tag for Feature {
    const RECORD: &'static str = "feature";

    // Codes 1, 2 and 7 to 11 named the features that moved to scx-gears, scx-plastic and
    // scx-surfacing (FS1, 12-02), each with its own header now. They are not reused, so these
    // five keep the bytes they had.
    fn code(self) -> u8 {
        match self {
            Self::ToNext => 0,
            Self::Hole => 3,
            Self::Pocket => 4,
            Self::ExtrudeCut => 5,
            Self::Pattern => 6,
        }
    }

    fn from_code(code: u8) -> Option<Self> {
        Self::ALL.into_iter().find(|f| f.code() == code)
    }

    fn name(self) -> &'static str {
        Self::name(self)
    }

    fn from_name(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|f| Self::name(*f) == name)
    }
}

/// A feature's parameters: a [`Record`] of plain values (numbers, tags, ids, lists), each of
/// which writes one way (R24). A feature's parameter type implements this and nothing else
/// about it is the crate's concern.
pub trait Params: Record {
    /// The feature these parameters belong to.
    const FEATURE: Feature;
}

/// Why parameters did not encode or decode.
pub type ParamError = scx_record::ParamError<Feature>;

impl Caused for ParamError {
    fn kind(&self) -> ErrorKind {
        Self::kind(self)
    }

    fn name(&self) -> &'static str {
        Self::name(self)
    }
}

/// A feature's parameters in their one canonical spelling: the [`MAGIC`] header, the
/// feature's tag, then the record. Equal parameters give equal bytes (so `Canonical` is a
/// map key); every byte string that decodes encodes back to itself.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Canonical(scx_record::Canonical);

impl Canonical {
    /// The canonical record of `params`.
    ///
    /// # Errors
    ///
    /// [`ParamError::Write`] when a value cannot be written.
    pub fn of<P: Params>(params: &P) -> Result<Self, ParamError> {
        scx_record::Canonical::encode(MAGIC, P::FEATURE, params).map(Self)
    }

    /// The bytes.
    #[must_use]
    pub fn bytes(&self) -> &[u8] {
        self.0.bytes()
    }

    /// The feature the record names, if the header and tag are intact.
    ///
    /// # Errors
    ///
    /// [`ParamError::Read`] for a bad header, version or tag.
    pub fn feature(bytes: &[u8]) -> Result<Feature, ParamError> {
        scx_record::Canonical::tag(MAGIC, bytes)
    }

    /// The parameters of `bytes`: exactly one record of `P`, no bytes left over.
    ///
    /// # Errors
    ///
    /// [`ParamError::Read`] for anything that is not the canonical bytes of a `P`,
    /// [`ParamError::Feature`] for another feature's record.
    pub fn decode<P: Params>(bytes: &[u8]) -> Result<P, ParamError> {
        scx_record::Canonical::decode_with(MAGIC, P::FEATURE, bytes)
    }
}
