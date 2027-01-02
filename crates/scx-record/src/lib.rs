// Written for solidcorex. Apache-2.0.
//! solidcorex layer 6: the record format (research 63 §7), bytes and text, no files.
//!
//! This is solidcorex's own format, versioned from 1 ([`FORMAT_VERSION`]). The pin's
//! records are read by `scx-import-sc`, not here (04, 11-27).
//!
//! # Records of published versions
//!
//! Every later scx release will read scx's own binary and text records written by published
//! releases from format 37 onward, preserving their recorded meaning. If a documented safety
//! limit prevents reading, or the meaning cannot be preserved, scx will refuse the record and
//! name the reason. Dropping support for an old format is not such an exception.
//!
//! - 0.1.0 wrote format 37. Restoring a body keeps what it was, its faults too.
//! - Ids are part of the recorded meaning: a body reads back with the ids its regions, shells, faces,
//!   edges and vertices had, deleted slots included, whichever of these formats it was saved in. An id
//!   is only valid within that one body's record; it is not a name across edits.
//! - A smooth round of equal area or unimodal saved before format 40 keeps the section it had, which
//!   can stand a little outside a face that bends towards it (#3382), also when it is moved, mirrored,
//!   scaled or saved again ([`Fullness::Saved`](scx_surface::blend::Fullness::Saved)). New
//!   sections use the corrected rule.
//! - The safety limits are [`Limits`] and how deep surfaces may lie in each other: 32. 0.1.0
//!   could write 33 (32 blends, each on the one before, over a plane). Such a record is refused,
//!   [`ReadCause::TooDeep`]; from 0.2.0 on the writers stop at 32 too.
//! - A change of [`FORMAT_VERSION`] comes with a record of the new format, written by the
//!   version that is published, in both encodings under `tests/data`, and a test of what it
//!   holds and of its ids (`tests/body.rs`, format 40's sections in `scx-blend`'s `tests/saved_smooth.rs`).
//!
//! # The primitives (63 RE1, RE4)
//!
//! A record writes itself once to a [`Sink`] and reads itself once from a [`Source`]. Each
//! has two encodings:
//!
//! - binary, [`Writer`] and [`Reader`]: little-endian fixed-width integers, `f64` as its
//!   IEEE bits, a tag as one byte;
//! - text, [`TextWriter`] and [`TextReader`]: one word per field, `f64` as Rust's shortest
//!   round-trip `Display`, a tag as its variant's word.
//!
//! Both keep every bit, and both are canonical: each value has one spelling in each, and any
//! other input is refused. So `encode(decode(x)) == x` for every `x` of the current
//! [`FORMAT_VERSION`] that decodes, and binary → text → binary gives the same bytes. A record of an
//! older version is written again in the current one, so its bytes change.
//!
//! - A top-level record opens with a [`Magic`] and the version ([`Sink::header`]); a
//!   newer version is [`ReadCause::BadVersion`], kind `Unsupported`.
//! - An enum is a [`Tag`], mapped by exhaustive matches; an unknown tag is refused.
//! - The proof a record owes is its kind's number in two bytes ([`Sink::owed`]), one byte before
//!   format 42; in text its word. A number no kind has is refused.
//! - A list is its length, then its items ([`Sink::list`]).
//! - A table by id keeps its ids (01 §2.2): live records, and runs of deleted slots as
//!   counts ([`Sink::slots`]).
//! - A NaN or an infinity is refused on both sides (63 D1).
//!
//! # Geometry (63 RE2)
//!
//! [`Record`] writes and reads every curve and surface kind a body holds ([`scx_curve::Curve`],
//! [`scx_curve::Curve2`], [`scx_surface::Surface`], their NURBS kinds and the frames),
//! nested in a larger record. A read value is rebuilt by its type's checked constructor,
//! whose refusal is the cause ([`ReadCause::Frame`], [`ReadCause::Curve`],
//! [`ReadCause::Surface`]); every bit is kept, frames' axes and rational NURBS points
//! included.
//!
//! # Bodies (63 RE3)
//!
//! [`encode`] and [`write_text`] write a [`Brep`](scx_brep::Brep) as the record [`BODY`]: its
//! tables by id, each record's constructor inputs and nothing derived. [`decode`] and
//! [`read_text`] read one back through a [`Draft`](scx_brep::Draft) and its `finish`, so every
//! decoded body is checked, and a refusal is [`ReadCause::Invalid`] with the finish cause.
//!
//! One check is only as strong as the record's own claim: whether the closed shells' sides
//! hold (each shell facing away from its material). A body that claimed it
//! ([`Brep::sides_hold`](scx_brep::Brep::sides_hold)) is checked for it on read, and so is a
//! record of before format version 26, which says nothing; a claim that fails is refused, never
//! read again without it. A body that claimed nothing reads back claiming nothing, its sides
//! unchecked: **a successful read may return a body whose shell is inside out, with
//! `sides_hold()` false**. False says nothing of the sides either way. A caller that needs them
//! must look at `sides_hold()` before it relies on them, and where it is false finish the body
//! with the check (`edit().finish`) or decline it.
//!
//! # Blends (80 BL20)
//!
//! [`Record`] also writes and reads a [`Blend`](scx_surface::blend::Blend): its supports (surface,
//! side, rail), spine, size and section, rebuilt by `Blend::new`.
//!
//! # Errors
//!
//! A read fails with [`ReadError`], the byte offset and a typed, kinded [`ReadCause`]
//! (63 X13). There is no sticky state: each read returns `Result`, chained with `?`.
//! Refusing heals nothing (01 §1.1).
//!
//! # Caching bodies (SC-CACHE)
//!
//! A client that keeps bodies between runs stores their [`encode`] bytes keyed by
//! `scx_epoch::KEY`: this crate's [`FORMAT_VERSION`] plus the results epoch, a digest of the
//! source that computes the bodies. A stored key that differs in either part means replay
//! (evaluate again), as with no cache; a body that does not write ([`WriteCause::NoRecord`])
//! is not stored but replayed. The epoch says only "the same sources", nothing about
//! compatibility beyond that. The key lives in a crate of its own, which no kernel crate
//! depends on, so a change to one kernel crate rebuilds no other.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod binary;
mod blend;
mod body;
mod draft;
mod error;
mod extrusion;
mod generator;
mod geom;
mod offset;
mod params;
mod revolution;
mod sweep;
mod tag;
mod text;
mod wire;

pub use binary::{Reader, Writer};
pub use body::{
    BODY, Limits, decode, decode_within, decode_written_by, encode, read_text, read_text_within,
    read_text_written_by, write_text,
};
pub use error::{ReadCause, ReadError, WriteCause, WriteError};
pub use geom::Record;
pub use params::{Canonical, ParamError};
pub use tag::Tag;
pub use text::{TextReader, TextWriter};
pub use wire::{FORMAT_VERSION, HISTORY, Magic, Sink, Source, WrittenBy};
