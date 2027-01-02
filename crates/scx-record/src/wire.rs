// Written for solidcorex. Apache-2.0.
//! The two traits every record is written and read through, once for both encodings.
//!
//! A record type writes itself to any [`Sink`] and reads itself from any [`Source`], so its
//! field order is stated once and the binary and text encodings cannot drift apart. The
//! primitives are the methods; tags, flags, lists, tables and the header are provided on
//! top of them, the same for both encodings.
//!
//! Every list entry and table entry takes at least one byte on the wire (a record is never
//! empty), so a count larger than the input left is [`Truncated`](ReadCause::Truncated)
//! before anything is allocated.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::units::Resolution;

use crate::error::{ReadCause, ReadError, WriteCause, WriteError};
use crate::tag::{SlotKind, Tag};

/// The most items a read makes room for on a count's word alone.
pub(crate) const ROOM: usize = 1024;

/// The format version this crate writes, and the newest it reads (63 §7.2). Adding a record
/// kind or a field is a new version (01 §7.4). Decoding that depends on the version is a
/// `match` on [`Source::header`]'s answer at the record boundary, never threaded through
/// field reads; the one field whose old bytes mean different things by version, a led
/// support's (row PF6768), asks the source ([`Source::version`]).
///
/// The reader takes every version from 1 to this one, so a number is taken only by a layout
/// that lands on main, in the order they land and with none skipped: a skipped one would be
/// read as the layout before it.
///
/// - 1: the first format.
/// - 2: adds the screw sweep's surface kind (pin #23522, #23561). A version 1 record is
///   read unchanged: version 2 only adds a tag, so the layout is the same.
/// - 3: adds the blend face that stores its net (row PF729). The kind versions 1 and 2 wrote
///   is still read, its net built again; later ones write only the new one.
/// - 4: adds the directions a NURBS surface repeats in (row PF717), a tag before its form.
///   Earlier versions wrote none, so their closed nets read back without a period.
/// - 5: adds the offset sheet's surface kind (pin `OffsetDefinition::to_record`). Earlier
///   versions wrote none (an offset was `NoRecord`), so their layout is the same.
/// - 6: adds the procedural surface of revolution's kind (row PF1086). Earlier versions
///   wrote none (a revolution was `NoRecord`), so their layout is the same.
/// - 7: adds the boost line pcurve kind (a hyperbola's seam on its revolved spline). Earlier
///   versions wrote none (it was `NoRecord`), so their layout is the same.
/// - 8: adds the blend face continued past its section's feet (`blend_across`, PF1203): the
///   blend face's fields, then its `t` range. Earlier versions wrote none (no such face
///   existed), so their layout is the same.
/// - 9: adds the path sweep a transform has placed (row PF1484): its motion's own tag, then
///   the placement, the placed net and its bound. Earlier versions wrote none (it was
///   `NoRecord`), so their layout is the same.
/// - 10: adds the drafted wall's surface kind (row PF1498, a tapered extrusion's wall).
///   Earlier versions wrote none (it was `NoRecord`), so their layout is the same.
/// - 11: adds a revolution's line and conic generators (row PF1509; the generator kind's
///   code for a NURBS curve stays 0) and the extrusion's surface kind (row PF1510). Earlier
///   versions wrote neither (they were `NoRecord`), so their layout is the same.
/// - 12: adds the revolution net's blend face (`blend_revolved`, ruled 12-06 "exact rational
///   rounds, amended"): the blend face's fields, then its run, then its `t` range past the
///   feet if any. Earlier versions wrote none (a round of the class had the Hermite net), so
///   their layout is the same, and their nets read back as the Hermite nets they are.
/// - 13: adds the coarsened blend face (`blend_coarse`, row PF2287): the blend face's fields
///   (its certified net), then the reserve it was coarsened with, then its `t` range past the
///   feet if any; the coarse net is made again from the two. Earlier versions wrote none (no
///   net was coarsened), so their layout is the same.
/// - 14: adds the joined spine's blend face (`blend_spined`, row PF2406): the spine's pieces
///   past its own curve, then one of the four blend faces above, whose blend's spine is the
///   own curve. Earlier versions wrote none (a joined spine was one NURBS curve), so their
///   layout is the same, and their blends read back with that curve as their spine.
/// - 15: adds the features a body's operations left out as thinner than the resolution
///   (`Brep::removed`, row PF2820): after the vertex table, a list of each one's way out
///   (`removal`), area and volume bound. The first version whose body layout differs: an
///   earlier body has no list and reads with none (it left nothing out that it recorded).
/// - 16: adds the removal tag 3, `rounded` (row PF3962: a narrow flat a round asked across
///   it took whole, `Removal::Rounded`). Earlier versions wrote none (no such removal
///   existed), so their layout is the same.
/// - 17: adds the path sweep's net form (`path_net`, row PF4175): a path sweep, placed or
///   not, written with its placement, net, bound and why its fit stopped, the net proved on
///   read rather than fitted again. Earlier versions wrote a path sweep as its definition
///   (`path`) or, placed, with its placed net (`placed_path`); both still read, so the
///   layout of what they wrote is the same.
/// - 18: adds a body's notes (`Brep::noted`, row PF3476): after the removed list, a list of
///   the sampled decisions and retries the body's operations took, each a `note` tag
///   (`sampled` or `decided`) and its `owed` kind, each once. The second version whose body
///   layout differs: an earlier body has no list and reads with none.
/// - 19: adds a net's canal (`canal`, row PF4452): after a NURBS surface's knots, the canal
///   a pin record's exact round was proved on (its spine, map and radius), proved again on
///   read (dropped, the net kept, where the proof refuses). Earlier versions wrote none (no net carried one), so their layout is the same.
/// - 20: adds the blend size tag 6, `chords` (row PF4992: a chamfer held by its feet's
///   straight distances from the spine, `Size::Chords`). Earlier versions wrote none (no
///   such size existed), so their layout is the same.
/// - 21: records a support's lead (row PF5550: the face a chamfer held from the edge rolled
///   off, `Support::lead`), after its rail, behind the side tags 2 and 3 (`front_led`,
///   `back_led`); and writes `Size::Chords` as the size tag 7, `chords_led`. Earlier versions
///   wrote neither, so their layout is the same; but version 20's `chords` (tag 6) wrote no
///   lead, so a held chamfer of it is refused (`ReadCause::UnledChords`) rather than read as
///   another definition.
/// - 22: adds the sweep carry tag 3, `parallel_start` (row PF5873: a parallel profile twisted
///   and scaled about the path's start tangent, as every carry is). Tag 1, `parallel`, keeps
///   its meaning (about the drawn normal) and reads as `Carry::ParallelAboutNormal`; no sweep
///   writes it now. Earlier versions wrote no tag 3, so their layout is the same.
/// - 23: a `blend_across` face's `t` range may lie within the section's feet on a side (row
///   PF6214: a face trimmed across its section, its net restricted to its part). Earlier
///   versions wrote only ranges past both feet, so their layout and meaning are the same.
/// - 24: records every lead of a support (row PF6336: a link led past both its ends,
///   `Support::leads`, row PF6113), behind the side tags 4 and 5 (`front_leads`,
///   `back_leads`): after the rail, the list of the faces rolled off. Versions 21 to 23 wrote
///   only the first, behind tags 2 and 3. Under 21 and 22 a support held at most one
///   (`Support::lead`; the list came at version 23), so theirs is read as a list of one (row
///   PF6768). A version 23 record does not say whether there were more, so its led support is
///   refused (`ReadCause::FirstLeadOnly`) rather than read as another definition, unless the
///   caller states who wrote it and that proves the lead the only one ([`WrittenBy`]); so are the
///   two tags in a record of any other version, or of none stated. A support with no lead
///   reads as before.
/// - 25: records the analytic surface a support stands for (row PF6347: a NURBS or procedural
///   support the plan proved a quadric, `Support::standing_for`, an input of the blend's exact
///   class) and the scope it was proved over (a uv box and an accuracy), after the rail, behind
///   the side tags 6 to 9 (`front_standing`, `back_standing`, `front_leads_standing`,
///   `back_leads_standing`; a led one's list follows it). The claim is proved again on read
///   (`ReadCause::StandIn`). Earlier versions wrote none, so their layout is the same, and a
///   support of theirs reads standing for nothing.
/// - 26: adds whether a body's closed shells' sides hold (`Brep::sides_hold`, row PF6359):
///   after the notes list, a `bool`. A body that claims they hold is finished with the
///   orientation check, so the claim is proved on read; one that does not is finished
///   without it, as [`Draft::finish_unoriented`](scx_brep::Draft::finish_unoriented) made it,
///   and reads back claiming nothing. The third version whose body layout differs: an
///   earlier body has no flag and is read as before, with the orientation check.
/// - 27: adds the contacts a body's removed features were collapsed into (`Brep::removed_on`, row
///   PF6251): after the sides flag, a list of each one's index in the removed list, the contact's
///   kind (a piece of a line, tag 0, the only one) and its figures (the piece's two ends), and the
///   edges along it. The fourth version whose body layout differs: an earlier body has no list and
///   reads with none (its features name no contact, and are kept as they are).
/// - 28: adds the blend size tags 9 and 10, `law_along` and `ball_law_along` (row PF5833: a
///   varying law read along its edge's arc length, `Law::arc_length`), the law's fields then
///   its map's interval, normalisation and table. Earlier versions wrote none (no law had a
///   map), so their layout is the same. Size tag 8 is row PF1992's.
/// - 31: a path sweep's net form (`path_net`) may run on past its path's ends (row PF7718: a
///   wall a round or a chamfer along a side edge carried on, kept as its support): the range of `u` is its net's
///   domain. Earlier versions wrote only the path's own range, so their layout and meaning are
///   the same. Versions 29 and 30 were never written
///   ([`UNKNOWN_VERSIONS`]).
/// - 33: adds the basis tag 7, `several` (row PF7569: an edge, vertex or use that owes more than
///   one proof, `Basis::Several`), with the list of its proofs, each how it is owed and its
///   `owed` kind. Earlier versions wrote the leading one alone, so their layout is the same and
///   their records read as they were written. Version 32 is reserved as 29 and 30 are.
/// - 34: records more of each lead, behind the side tags 10 and 11 (`front_leads_sided`,
///   `back_leads_sided`) and, on a support standing for a surface, 12 and 13
///   (`front_leads_sided_standing`, `back_leads_sided_standing`), whose list holds a chain per lead: its length, then each lead of it
///   outermost first (row PF1992: `RolledOff::before`, a roll-on piece that rolls on again).
///   Each lead of a chain has the side of its seam its face lies on after the seam's interval
///   (row PF5695: `RolledOff::fin`, a sense), and after the lead whether its seam ends at a
///   vertex a station passes through (row PF5629: `RolledOff::vertex`) and, if so, the
///   station's spine parameter and whether the vertex is the seam span's end. The stretch of
///   the spine a lead holds on is a bound below and one above, each there or not (row PF1992:
///   `RolledOff::on`); versions 24 to 33 wrote one bound and which side of it. Versions
///   21 to 33 wrote no side: they defined it as away from the spine's point, so it is read from
///   the blend (`Blend::with_lead_sides`), and only a support read with no spine is refused
///   (`ReadCause::UnsidedLead`). A
///   chamfer held from the edge on a link whose faces turn tangent at an end has the size tag 8,
///   `chords_narrowing`, its two distances followed by which ends those are (row PF5703:
///   `Blend::narrows`); no earlier version's chamfer narrowed, so its tag 7 names none.
/// - 35: a removed feature names the proof its volume lacks (`Removed::owed`, row PF7597): after
///   its figures, whether there is one and its `owed` kind. The fifth version whose body layout
///   differs. An earlier body does not say, and an amount in it may be short or its area sampled:
///   its features read with their figures and `legacy_removed`, but one taken whole by a round, which
///   is exact.
/// - 36: a net may state which of its sides are points (the `pole_points` head, row PF7215): for each
///   side nothing, the point, or that it is one to rounding in a net first saved earlier. Earlier versions
///   wrote none, so their layout is the same; their nets keep every number, and such sides are read as
///   the kernel of that time read them, as an estimate.
/// - 37: adds the blend size tag 11, `angled` (row PF9077: a chamfer's distance and angle held at
///   every station, `Size::Angled`): the distance, the angle and which support they are held at.
///   Earlier versions wrote none, so their layout is the same.
/// - 38: adds the runs of crossings noted at a body's vertices (`Vertex::crossing_runs`, #652):
///   last, a list of each such vertex's index and its runs, each the point, the two cylinder walls
///   and how far their crossing runs beside the point where they are also tangent. The sixth
///   version whose body layout differs: an earlier body has no list and reads with none.
/// - 39: adds the fullness tag 2, `lead_in` (`Fullness::LeadIn`), then the lead-in's length. Earlier
///   versions wrote none, so their layout is the same.
/// - 40: adds the fullness tags 3 and 4, `equal_area_held` and `unimodal_held` (`Fullness::EqualArea`
///   and `Fullness::Unimodal`, held in between their supports, #3382). Tags 0 and 1 are the sections
///   scx up to 0.6.0 defined, in every version, this one too (`Fullness::Saved`): a body saved then
///   keeps them when it is saved again. The layout is the same.
/// - 41: adds the surface kind 17, `blend_hold_line` (`SurfaceKind::BlendHoldLine`), a round held
///   on a sharp edge (`scx_surface::blend::HoldLine`, #4362). Earlier versions wrote none, so
///   their layout is the same, and the kind is refused under their headers.
/// - 42: the code of an owed proof ([`Owed`]) takes two bytes in binary, where it took one: the
///   first 256 were used up (row PF13705). The seventh version whose body layout differs, and only
///   in bytes: text names a proof by its word, as it did. The codes given before are the same numbers.
/// - 43: adds the surface kind 18, `blend_hold_envelope` (`SurfaceKind::BlendHoldEnvelope`), a
///   round held on a sharp edge whose sections are the rolling-ball envelope's characteristic
///   circles (`HoldSection::Envelope`, #4848). Kind 17 (`blend_hold_line`, since version 41) keeps
///   its great-arc section (`HoldSection::GreatCircle`) so faces saved under versions 41–42 read
///   back with their original shape and stay great-arc when rewritten; kind 18 is refused under
///   headers older than 43.
///   Also of 43: a chamfer held from its edge (size tags 7 and 11, `Size::Chords` and `Size::Angled`) may have
///   a conic section (#5046). Earlier versions wrote such a size with a chord alone, and a conic between
///   two fixed offsets (tag 2), which reads as it was written. The layout is the same, and the pair is
///   refused under their headers.
pub const FORMAT_VERSION: u16 = 43;

/// The first format version whose binary form holds an [`Owed`]'s code in two bytes.
pub(crate) const OWED_WIDE_SINCE: u16 = 42;

/// What a refusal of an owed proof's code or word names.
pub(crate) const OWED: &str = "owed";

/// Versions below [`FORMAT_VERSION`] this reader does not know, none of them ever written: 29 (set
/// aside for row PF1992, whose format is 34) and 32 (row PF7730) stay unused, and 30 is reserved for
/// row PF5361. A record of one is [`ReadCause::BadVersion`], kind `Unsupported`. A row that writes one
/// of them takes its number off this list.
pub(crate) const UNKNOWN_VERSIONS: [u16; 3] = [29, 30, 32];

/// Who wrote a record, where the caller knows it. A record names its format version, not the
/// code that wrote it, and under format version 23 the two decide different things: a support
/// held a list of leads and recorded its first alone (row PF6768).
///
/// The caller states it before the read, from what it knows of where the record came from (a
/// design's own frozen body, say). It must rest on something other than the record: naming a
/// writer that is not the record's can read a support with a lead missing, which is another
/// shape, with no error and no warning. It is never inferred from the bytes. A read that was
/// refused is never tried again with another writer: the refusal says nothing about who wrote
/// the record.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum WrittenBy {
    /// Nothing is known: a one-lead support of version 23 is refused
    /// ([`ReadCause::FirstLeadOnly`]).
    #[default]
    Unstated,
    /// The caller's word that scx main's own blend operations made every led support in the
    /// record, and a build of main wrote it. That a main build wrote the file is not enough: a
    /// program that gave a support leads by its own call of `Support::led_by` is not covered.
    /// It covers format versions 21 and 22 from 816effca3b on, and version 23 up to
    /// 9b90592fe9, the last commit before version 24. A build of any other branch is not
    /// covered: some wrote version 23 and made leads in other ways.
    ///
    /// At every commit of main from 80d0a2d6ab (where a support first held several leads) to
    /// 9b90592fe9, a support led past its spine's start and past its far end was given the
    /// lead past the start first, and nothing else gave a support two. So a first lead that
    /// is not past the start is the only one, and is read. A first lead past the start may
    /// have had a second, and stays refused.
    ///
    /// Every other check of the read is the same. A record edited since is not one main wrote:
    /// a lead past the start changed to one past the far end is not found out, here or in any
    /// version's record.
    ScxMain,
}

/// The four bytes that open a top-level record and say which record it is: ASCII letters
/// and digits, so the text encoding writes them as a word.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Magic(pub(crate) [u8; 4]);

impl Magic {
    /// The magic `bytes`, if all four are ASCII letters or digits.
    #[must_use]
    pub const fn new(bytes: [u8; 4]) -> Option<Self> {
        let [a, b, c, d] = bytes;
        if a.is_ascii_alphanumeric()
            && b.is_ascii_alphanumeric()
            && c.is_ascii_alphanumeric()
            && d.is_ascii_alphanumeric()
        {
            Some(Self(bytes))
        } else {
            None
        }
    }

    /// Its four bytes.
    #[must_use]
    pub const fn bytes(self) -> [u8; 4] {
        self.0
    }

    /// Its word: the four bytes as text.
    #[must_use]
    pub fn word(&self) -> &str {
        // Four ASCII letters or digits, checked by `new`.
        core::str::from_utf8(&self.0).unwrap_or_default()
    }
}

/// The magic of a history record (`scx-fates`): `SCXH`. The magics of the format are kept
/// where this crate can see them all, so no two records share one.
pub const HISTORY: Magic = Magic(*b"SCXH");

/// Where a record writes itself: the binary [`Writer`](crate::Writer) or the
/// [`TextWriter`](crate::TextWriter).
pub trait Sink {
    /// The output's length so far, in bytes.
    fn at(&self) -> usize;
    /// Write a magic.
    fn magic(&mut self, magic: Magic);
    /// Write a byte.
    fn u8(&mut self, v: u8);
    /// Write a `u16`.
    fn u16(&mut self, v: u16);
    /// Write a `u32`.
    fn u32(&mut self, v: u32);
    /// Write a `u64`.
    fn u64(&mut self, v: u64);
    /// Write a finite `f64`, exactly. A NaN or an infinity is refused
    /// ([`WriteCause::NonFinite`]) and nothing is written.
    fn f64(&mut self, v: f64) -> Result<(), WriteError>;
    /// Write an enum's tag.
    fn tag<T: Tag>(&mut self, t: T);
    /// Write the proof a record owes: its code ([`Owed::record_code`]) as a `u16`, in text its word
    /// ([`Owed::record_word`]).
    fn owed(&mut self, owed: Owed);
    /// How many surfaces the next field lies inside, kept by [`Surface`](scx_surface::Surface)'s
    /// record alone; 0 in a new sink.
    fn depth(&mut self) -> &mut u32;
    /// Start the next field on a new line. Layout only: binary writes nothing, and the
    /// reader states the same breaks with [`Source::line`].
    fn line(&mut self);

    /// Write a top-level record's header: `magic` and [`FORMAT_VERSION`].
    fn header(&mut self, magic: Magic) {
        self.magic(magic);
        self.u16(FORMAT_VERSION);
    }

    /// Write a flag.
    fn bool(&mut self, v: bool) {
        self.tag(v);
    }

    /// Write a count: a `u32`, refused over `u32::MAX` ([`WriteCause::TooLong`]).
    fn count(&mut self, len: usize) -> Result<(), WriteError> {
        let n = u32::try_from(len)
            .map_err(|_| WriteError::new(self.at(), WriteCause::TooLong { len }))?;
        self.u32(n);
        Ok(())
    }

    /// Write a list: its length, then each item through `put`.
    fn list<T>(
        &mut self,
        items: &[T],
        mut put: impl FnMut(&mut Self, &T) -> Result<(), WriteError>,
    ) -> Result<(), WriteError> {
        self.count(items.len())?;
        for item in items {
            put(self, item)?;
        }
        Ok(())
    }

    /// Write a table by id (01 §2.2): its length (the next id), then each live record
    /// through `put` and each run of deleted slots as one count. Each entry starts a line.
    fn slots<'r, R: 'r, I>(
        &mut self,
        slots: I,
        mut put: impl FnMut(&mut Self, &R) -> Result<(), WriteError>,
    ) -> Result<(), WriteError>
    where
        I: IntoIterator<Item = Option<&'r R>>,
        I::IntoIter: ExactSizeIterator,
    {
        let slots = slots.into_iter();
        let len = slots.len();
        let total = u32::try_from(len)
            .map_err(|_| WriteError::new(self.at(), WriteCause::TooLong { len }))?;
        self.u32(total);
        let mut run = 0u32;
        for slot in slots {
            match slot {
                None => run += 1,
                Some(record) => {
                    if run > 0 {
                        gap(self, run);
                        run = 0;
                    }
                    self.line();
                    self.tag(SlotKind::Live);
                    put(self, record)?;
                }
            }
        }
        if run > 0 {
            gap(self, run);
        }
        Ok(())
    }
}

/// A run of `run` deleted slots.
fn gap<S: Sink + ?Sized>(sink: &mut S, run: u32) {
    sink.line();
    sink.tag(SlotKind::Gap);
    sink.u32(run);
}

/// Where a record reads itself from: the binary [`Reader`](crate::Reader) or the
/// [`TextReader`](crate::TextReader).
///
/// Every method either reads its field and moves past it, or fails with the offset of the
/// field. Nothing is sticky: after a failure the error is the answer and the source is
/// dropped.
///
/// An implementation outside this crate also has to keep what decides an old record's one-lead
/// support (row PF6768), three methods with no default: [`Source::version`] and
/// [`Source::set_version`], the version [`Source::header`] read, and [`Source::writer`], who
/// wrote the record. One that knows no writer answers [`WrittenBy::Unstated`], and one that
/// keeps no version `None`: both refuse what is not proved.
pub trait Source {
    /// The offset of the next field, in bytes.
    fn at(&self) -> usize;
    /// The bytes left.
    fn remaining(&self) -> usize;
    /// The format version the record's header named ([`Source::header`]), for the fields whose
    /// bytes mean different things by version. `None` before a header is read, and in a record
    /// read without one: its version is not known, and no field may assume it.
    fn version(&self) -> Option<u16>;
    /// Who wrote the record, as the caller stated it.
    fn writer(&self) -> WrittenBy;
    /// Keep the version [`Source::header`] read, for [`Source::version`].
    fn set_version(&mut self, version: u16);
    /// The resolution of the model the record is read into: a claim the record makes of how
    /// near two shapes lie is proved again within its tolerances, not the writer's.
    /// [`Resolution::DEFAULT`] where the reader was given none.
    fn resolution(&self) -> Resolution;
    /// Read `magic`, refusing anything else ([`ReadCause::BadMagic`]).
    fn magic(&mut self, magic: Magic) -> Result<(), ReadError>;
    /// Read a byte.
    fn u8(&mut self) -> Result<u8, ReadError>;
    /// Read a `u16`.
    fn u16(&mut self) -> Result<u16, ReadError>;
    /// Read a `u32`.
    fn u32(&mut self) -> Result<u32, ReadError>;
    /// Read a `u64`.
    fn u64(&mut self) -> Result<u64, ReadError>;
    /// Read an `f64`, exactly, refusing a NaN or an infinity ([`ReadCause::NonFinite`]).
    fn f64(&mut self) -> Result<f64, ReadError>;
    /// Read an enum's tag, refusing one that names no variant.
    fn tag<T: Tag>(&mut self) -> Result<T, ReadError>;
    /// Read the proof a record owes ([`Sink::owed`]). Before format 42 its code is one byte; a record
    /// read without a header is taken as written in the newest form. A code or word of no kind is
    /// refused where it stands, as a tag is, under the name `owed`.
    fn owed(&mut self) -> Result<Owed, ReadError>;
    /// How many surfaces the next field lies inside, kept by [`Surface`](scx_surface::Surface)'s
    /// record alone; 0 in a new source.
    fn depth(&mut self) -> &mut u32;
    /// The next field starts on a new line, as the writer's [`Sink::line`].
    fn line(&mut self);
    /// The record is over: refuse anything after it ([`ReadCause::Trailing`]).
    fn finish(self) -> Result<(), ReadError>;
    /// The budget and the stop flag a value proved or fitted again on reading works within.
    fn work(&mut self) -> (&mut Budget, &Stop);

    /// Read a top-level record's header: `magic`, then the version, refused when it is 0
    /// or newer than [`FORMAT_VERSION`], or one of [`UNKNOWN_VERSIONS`]. Returns the version, for the record's `match`.
    fn header(&mut self, magic: Magic) -> Result<u16, ReadError> {
        self.magic(magic)?;
        let at = self.at();
        match self.u16()? {
            found @ 1..=FORMAT_VERSION if !UNKNOWN_VERSIONS.contains(&found) => {
                self.set_version(found);
                Ok(found)
            }
            found => Err(ReadError::new(at, ReadCause::BadVersion { found })),
        }
    }

    /// Read a flag.
    fn bool(&mut self) -> Result<bool, ReadError> {
        self.tag()
    }

    /// Read an `f64` that says nothing: a field the value has no number for (one left out, or
    /// one its kind does not have), which the writer writes as `+0.0`. Anything else there is
    /// not the writer's ([`ReadCause::NonCanonical`] of `record`), so that the value has one
    /// spelling.
    fn unused_f64(&mut self, record: &'static str) -> Result<(), ReadError> {
        let at = self.at();
        if self.f64()?.to_bits() == 0 {
            Ok(())
        } else {
            Err(ReadError::new(at, ReadCause::NonCanonical { record }))
        }
    }

    /// Read a count of entries that each take at least one byte: refused as
    /// [`ReadCause::Truncated`] when the input has fewer bytes left.
    fn count(&mut self) -> Result<usize, ReadError> {
        let at = self.at();
        let n = self.u32()? as usize;
        if n > self.remaining() {
            return Err(ReadError::new(at, ReadCause::Truncated));
        }
        Ok(n)
    }

    /// Read a list: its length, then each item through `take`.
    fn list<T>(
        &mut self,
        mut take: impl FnMut(&mut Self) -> Result<T, ReadError>,
    ) -> Result<Vec<T>, ReadError> {
        let n = self.count()?;
        // an item is larger in memory than on the wire: room grows as items are read
        let mut out = Vec::with_capacity(n.min(ROOM));
        for _ in 0..n {
            out.push(take(self)?);
        }
        Ok(out)
    }

    /// Read a table by id (01 §2.2): its length, then live records through `take` and
    /// runs of deleted slots, each run at least 1, never two in a row, and none past the
    /// table's end ([`ReadCause::BadRun`]). A table longer than `limit` slots is refused
    /// before anything is allocated ([`ReadCause::TooMany`]): a run costs a few bytes here
    /// and a slot each in memory. `take` is given the record's id.
    fn slots<R>(
        &mut self,
        limit: u32,
        mut take: impl FnMut(&mut Self, u32) -> Result<R, ReadError>,
    ) -> Result<Vec<Option<R>>, ReadError> {
        let at = self.at();
        let count = self.u32()?;
        if count > limit {
            return Err(ReadError::new(at, ReadCause::TooMany { count, limit }));
        }
        let total = count as usize;
        let mut out = Vec::with_capacity(total.min(ROOM));
        let mut after_gap = false;
        while out.len() < total {
            self.line();
            let at = self.at();
            match self.tag()? {
                SlotKind::Live => {
                    // below `count`
                    let id = u32::try_from(out.len()).unwrap_or(count);
                    out.push(Some(take(self, id)?));
                    after_gap = false;
                }
                SlotKind::Gap => {
                    let run = self.u32()? as usize;
                    if run == 0 || after_gap || run > total - out.len() {
                        return Err(ReadError::new(at, ReadCause::BadRun));
                    }
                    out.resize_with(out.len() + run, || None);
                    after_gap = true;
                }
            }
        }
        Ok(out)
    }
}
