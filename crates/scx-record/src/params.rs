// Written for solidcorex. Apache-2.0.
//! Canonical feature-parameter envelopes: a [`Magic`] header, a [`Tag`], and a [`Record`]
//! payload, shared by feature family crates (R24).

use core::fmt;

use scx_num::error::ErrorKind;

use crate::{Magic, ReadError, Reader, Record, Sink, Source, Tag, WriteError, Writer};

/// Why feature parameters did not encode or decode.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ParamError<F> {
    /// A value cannot be written (a NaN, an infinity, a list over `u32::MAX`).
    Write(WriteError),
    /// The bytes are not a canonical record of these parameters.
    Read(ReadError),
    /// The record is another feature's.
    Feature {
        /// The feature the bytes name.
        found: F,
        /// The feature asked for.
        expected: F,
    },
}

impl<F> ParamError<F> {
    /// What the caller can do about it.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Write(e) => e.kind(),
            Self::Read(e) => e.kind(),
            Self::Feature { .. } => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Write(e) => e.name(),
            Self::Read(e) => e.name(),
            Self::Feature { .. } => "wrong_feature",
        }
    }
}

impl<F: Tag> fmt::Display for ParamError<F> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Write(e) => write!(f, "parameters not written: {e}"),
            Self::Read(e) => write!(f, "parameters not read: {e}"),
            Self::Feature { found, expected } => write!(
                f,
                "parameters of {} given to {}",
                found.name(),
                expected.name()
            ),
        }
    }
}

impl<F: Tag + fmt::Debug> std::error::Error for ParamError<F> {}

impl<F> scx_brep::Located for ParamError<F> {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Read(c0) => c0.loci(),
            Self::Write(..) | Self::Feature { .. } => Vec::new(),
        }
    }
}

/// A feature's parameters in their one canonical spelling: a [`Magic`] header, a feature
/// [`Tag`], then the [`Record`]. Equal parameters give equal bytes (so `Canonical` is a map
/// key); every byte string that decodes encodes back to itself.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Canonical {
    bytes: Vec<u8>,
}

impl Canonical {
    /// The canonical record of `params` under `magic` and `feature`.
    ///
    /// # Errors
    ///
    /// [`ParamError::Write`] when a value cannot be written.
    pub fn encode<F: Tag, P: Record>(
        magic: Magic,
        feature: F,
        params: &P,
    ) -> Result<Self, ParamError<F>> {
        let mut w = Writer::new();
        w.header(magic);
        w.tag(feature);
        params.put(&mut w).map_err(ParamError::Write)?;
        Ok(Self { bytes: w.finish() })
    }

    /// The bytes.
    #[must_use]
    pub fn bytes(&self) -> &[u8] {
        &self.bytes
    }

    /// The feature tag the record names under `magic`, if the header and tag are intact.
    ///
    /// # Errors
    ///
    /// [`ParamError::Read`] for a bad header, version or tag.
    pub fn tag<F: Tag>(magic: Magic, bytes: &[u8]) -> Result<F, ParamError<F>> {
        let mut r = Reader::new(bytes);
        r.header(magic).map_err(ParamError::Read)?;
        r.tag::<F>().map_err(ParamError::Read)
    }

    /// The parameters of `bytes` under `magic` and `expected`: exactly one record of `P`, no
    /// bytes left over.
    ///
    /// # Errors
    ///
    /// [`ParamError::Read`] for anything that is not the canonical bytes of a `P`,
    /// [`ParamError::Feature`] for another feature's record.
    pub fn decode_with<F: Tag + PartialEq, P: Record>(
        magic: Magic,
        expected: F,
        bytes: &[u8],
    ) -> Result<P, ParamError<F>> {
        let mut r = Reader::new(bytes);
        r.header(magic).map_err(ParamError::Read)?;
        let found = r.tag::<F>().map_err(ParamError::Read)?;
        if found != expected {
            return Err(ParamError::Feature { found, expected });
        }
        let params = P::take(&mut r).map_err(ParamError::Read)?;
        r.finish().map_err(ParamError::Read)?;
        Ok(params)
    }
}
