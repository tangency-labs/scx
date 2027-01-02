// Written for solidcorex. Apache-2.0.
//! The binary encoding: fixed-width little-endian integers, `f64` as its IEEE bits, a tag
//! as one byte, a magic as its four bytes (63 §7.2).
//!
//! Every byte string either reads as exactly one value or is refused, so a value's bytes
//! are its only spelling: `encode(decode(x)) == x` for every `x` that decodes.
//!
//! The pin's reader (`topology/database_io.rs`, READ for its lessons only) emulates an
//! iostream, with sticky state bits to test and `clear()`, and `Option` per extracted field;
//! here each read returns `Result` and is chained with `?`.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::units::Resolution;

use crate::error::{ReadCause, ReadError, WriteCause, WriteError};
use crate::tag::Tag;
use crate::wire::{Magic, OWED, OWED_WIDE_SINCE, Sink, Source, WrittenBy};

/// Writes a record's bytes.
#[derive(Debug, Clone, Default)]
pub struct Writer {
    out: Vec<u8>,
    depth: u32,
}

impl Writer {
    /// An empty writer.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            out: Vec::new(),
            depth: 0,
        }
    }

    /// The bytes written.
    #[must_use]
    pub fn finish(self) -> Vec<u8> {
        self.out
    }
}

impl Sink for Writer {
    fn at(&self) -> usize {
        self.out.len()
    }

    fn magic(&mut self, magic: Magic) {
        self.out.extend_from_slice(&magic.bytes());
    }

    fn u8(&mut self, v: u8) {
        self.out.push(v);
    }

    fn u16(&mut self, v: u16) {
        self.out.extend_from_slice(&v.to_le_bytes());
    }

    fn u32(&mut self, v: u32) {
        self.out.extend_from_slice(&v.to_le_bytes());
    }

    fn u64(&mut self, v: u64) {
        self.out.extend_from_slice(&v.to_le_bytes());
    }

    fn f64(&mut self, v: f64) -> Result<(), WriteError> {
        if !v.is_finite() {
            return Err(WriteError::new(self.at(), WriteCause::NonFinite));
        }
        self.out.extend_from_slice(&v.to_bits().to_le_bytes());
        Ok(())
    }

    fn tag<T: Tag>(&mut self, t: T) {
        self.out.push(t.code());
    }

    fn owed(&mut self, owed: Owed) {
        self.u16(owed.record_code());
    }

    fn depth(&mut self) -> &mut u32 {
        &mut self.depth
    }

    fn line(&mut self) {}
}

/// Never set: the stop flag of a reader given none.
static NEVER: Stop = Stop::new();

/// Reads a record from its bytes.
#[derive(Debug, Clone)]
pub struct Reader<'a> {
    bytes: &'a [u8],
    pos: usize,
    version: Option<u16>,
    by: WrittenBy,
    resolution: Resolution,
    depth: u32,
    budget: Budget,
    stop: &'a Stop,
}

impl<'a> Reader<'a> {
    /// A reader at the start of `bytes`.
    #[must_use]
    pub const fn new(bytes: &'a [u8]) -> Self {
        Self {
            bytes,
            pos: 0,
            version: None,
            by: WrittenBy::Unstated,
            resolution: Resolution::DEFAULT,
            depth: 0,
            budget: Budget::unlimited(),
            stop: &NEVER,
        }
    }

    /// The same reader, of a record written by `by` ([`WrittenBy`]).
    #[must_use]
    pub const fn written_by(mut self, by: WrittenBy) -> Self {
        self.by = by;
        self
    }

    /// The same reader, whose proofs and fits work within `budget` and end when `stop` is set.
    /// Not yet within the budget nor ended by `stop`: path sweeps, tapered walls and the
    /// check of a stored blend net ([`scx_surface::blend::BlendNet::from_parts`]). Reading the
    /// numbers themselves charges nothing and does not look at `stop`.
    #[must_use]
    pub const fn within(mut self, budget: Budget, stop: &'a Stop) -> Self {
        self.budget = budget;
        self.stop = stop;
        self
    }

    /// The same reader, reading into a model of `resolution` ([`Source::resolution`]).
    #[must_use]
    pub const fn into_model(mut self, resolution: Resolution) -> Self {
        self.resolution = resolution;
        self
    }

    /// The next `N` bytes, or [`ReadCause::Truncated`] at the field's start.
    #[inline]
    fn take<const N: usize>(&mut self) -> Result<[u8; N], ReadError> {
        let chunk = self
            .bytes
            .get(self.pos..)
            .and_then(<[u8]>::first_chunk::<N>)
            .ok_or_else(|| ReadError::new(self.pos, ReadCause::Truncated))?;
        self.pos += N;
        Ok(*chunk)
    }
}

impl Source for Reader<'_> {
    fn work(&mut self) -> (&mut Budget, &Stop) {
        (&mut self.budget, self.stop)
    }

    fn at(&self) -> usize {
        self.pos
    }

    fn remaining(&self) -> usize {
        self.bytes.len().saturating_sub(self.pos)
    }

    fn version(&self) -> Option<u16> {
        self.version
    }

    fn writer(&self) -> WrittenBy {
        self.by
    }

    fn set_version(&mut self, version: u16) {
        self.version = Some(version);
    }

    fn resolution(&self) -> Resolution {
        self.resolution
    }

    fn magic(&mut self, magic: Magic) -> Result<(), ReadError> {
        let at = self.pos;
        if self.take::<4>()? == magic.bytes() {
            Ok(())
        } else {
            Err(ReadError::new(at, ReadCause::BadMagic))
        }
    }

    fn u8(&mut self) -> Result<u8, ReadError> {
        let [b] = self.take::<1>()?;
        Ok(b)
    }

    fn u16(&mut self) -> Result<u16, ReadError> {
        self.take().map(u16::from_le_bytes)
    }

    fn u32(&mut self) -> Result<u32, ReadError> {
        self.take().map(u32::from_le_bytes)
    }

    fn u64(&mut self) -> Result<u64, ReadError> {
        self.take().map(u64::from_le_bytes)
    }

    fn f64(&mut self) -> Result<f64, ReadError> {
        let at = self.pos;
        let v = f64::from_bits(u64::from_le_bytes(self.take()?));
        if v.is_finite() {
            Ok(v)
        } else {
            Err(ReadError::new(at, ReadCause::NonFinite))
        }
    }

    fn tag<T: Tag>(&mut self) -> Result<T, ReadError> {
        let at = self.pos;
        let [found] = self.take::<1>()?;
        T::from_code(found).ok_or_else(|| {
            ReadError::new(
                at,
                ReadCause::BadTag {
                    record: T::RECORD,
                    found: found.into(),
                },
            )
        })
    }

    fn owed(&mut self) -> Result<Owed, ReadError> {
        let at = self.pos;
        let found = if self.version.is_some_and(|v| v < OWED_WIDE_SINCE) {
            self.u8()?.into()
        } else {
            self.u16()?
        };
        Owed::from_record_code(found).ok_or_else(|| {
            ReadError::new(
                at,
                ReadCause::BadTag {
                    record: OWED,
                    found,
                },
            )
        })
    }

    fn depth(&mut self) -> &mut u32 {
        &mut self.depth
    }

    fn line(&mut self) {}

    fn finish(self) -> Result<(), ReadError> {
        if self.pos == self.bytes.len() {
            Ok(())
        } else {
            Err(ReadError::new(self.pos, ReadCause::Trailing))
        }
    }
}
