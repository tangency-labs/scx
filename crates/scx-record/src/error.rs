// Written for solidcorex. Apache-2.0.
//! Why bytes or text did not read as a record, and why a value could not be written.
//!
//! [`ReadError`] is a context frame (01 §5.1): it adds the offset where reading stopped and
//! prints only that; [`ReadError::cause`] (and `source()`) is the typed [`ReadCause`]. The
//! kind is computed from the cause, never stored (research 62 §10, 63 X13). There is no
//! state to clear: a failed read returns its error and the reader is not used again.

use core::fmt;

use scx_brep::{FaceId, FinishCause};
use scx_curve::CurveError;
use scx_num::error::ErrorKind;
use scx_num::frame::FrameError;
use scx_surface::blend::{BlendError, LawError, NetError, SectionError, Unmapped};
use scx_surface::{ProceduralError, StandInError, SurfaceError};

/// Bytes or text that did not read: where, and why.
#[derive(Debug, Clone, PartialEq)]
pub struct ReadError {
    /// The byte offset into the input where the failing field starts (for text, the offset
    /// of the token or separator that failed; for a truncation, where more was needed).
    pub at: usize,
    /// Why.
    pub cause: ReadCause,
}

impl ReadError {
    /// The error `cause` at byte `at`.
    #[must_use]
    pub const fn new(at: usize, cause: ReadCause) -> Self {
        Self { at, cause }
    }

    /// The error in face `face` of a body: a net not proved is refused by its face.
    pub(crate) fn in_face(mut self, face: FaceId) -> Self {
        if let ReadCause::Surface(e) = &self.cause
            && let SurfaceError::Procedural(ProceduralError::BlendNet(
                cause @ NetError::NotProved { .. },
            )) = &**e
        {
            self.cause = ReadCause::NotCertified {
                face,
                cause: Box::new(*cause),
            };
        }
        self
    }

    /// What the caller does next: the cause's kind.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        self.cause.kind()
    }

    /// The cause's stable name.
    #[must_use]
    pub fn name(&self) -> &'static str {
        self.cause.name()
    }
}

impl fmt::Display for ReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "record unreadable at byte {}", self.at)
    }
}

impl std::error::Error for ReadError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.cause)
    }
}

/// Why a record did not read. Each cause has its own kind (63 X13).
///
/// A geometry record is rebuilt by its type's own checked constructor, and a value that
/// constructor refuses is the constructor's cause, framed: [`ReadCause::Frame`],
/// [`ReadCause::Curve`], [`ReadCause::Surface`], whose kind is the cause's and whose
/// `source()` is it. The curve and surface causes are boxed, so a [`ReadError`] stays at
/// 32 bytes.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ReadCause {
    /// The input ends inside a field, or a list or table claims more entries than the input
    /// has left. [`ErrorKind::Refused`].
    Truncated,
    /// The input goes on after the record ends. [`ErrorKind::Refused`]: a record is the whole
    /// input, so that `encode(decode(x)) == x` for every `x` that decodes.
    Trailing,
    /// The record does not start with the magic its reader asked for. [`ErrorKind::Refused`]:
    /// the bytes are not this record.
    BadMagic,
    /// The format version is not one this reader knows. A version newer than
    /// [`FORMAT_VERSION`](crate::FORMAT_VERSION), or one reserved below it, is
    /// [`ErrorKind::Unsupported`] (valid data from another writer); version 0, which no writer writes, is [`ErrorKind::Refused`].
    BadVersion {
        /// The version found.
        found: u16,
    },
    /// A tag byte names no variant of its enum, or the code of an owed proof no kind
    /// ([`Sink::owed`](crate::Sink::owed)). [`ErrorKind::Refused`]. There is no
    /// `Unknown` variant to read it into (research 57 F2).
    BadTag {
        /// The enum the tag picks a variant of ([`Tag::RECORD`](crate::Tag::RECORD)), or `owed`.
        record: &'static str,
        /// The number found: a tag's byte, or an owed proof's code.
        found: u16,
    },
    /// A text token is not the canonical spelling of what was expected: not a number, a
    /// number with a sign, a leading zero or a non-shortest digit string, an unknown name,
    /// or the wrong separator. [`ErrorKind::Refused`].
    BadToken {
        /// What was expected: a type (`"u32"`, `"f64"`), an enum ([`Tag::RECORD`](crate::Tag::RECORD))
        /// or `"separator"`.
        expected: &'static str,
    },
    /// A number is a NaN or an infinity. [`ErrorKind::Refused`]: no record stores one
    /// (63 D1).
    NonFinite,
    /// A run of deleted slots is empty, follows another run, or passes the end of its table.
    /// [`ErrorKind::Refused`]: runs are written whole, so each spelling of a table is the
    /// only one.
    BadRun,
    /// A table claims more slots than its reader allows. [`ErrorKind::Exhausted`]: a run of
    /// deleted slots costs a few bytes on the wire and a slot each in memory, so the reader
    /// takes a cap.
    TooMany {
        /// The slots claimed.
        count: u32,
        /// The cap.
        limit: u32,
    },
    /// A surface is read inside more others than the format's cap for it: an offset's base, a
    /// blend's support or a face it rolled off, each of which may be another offset or blend.
    /// [`ErrorKind::Exhausted`]: a level costs a byte on the wire and a frame each of the stack.
    TooDeep {
        /// The cap.
        limit: u32,
    },
    /// A frame's axes as read are not a frame ([`Frame::from_axes`]): its cause.
    ///
    /// [`Frame::from_axes`]: scx_num::frame::Frame::from_axes
    Frame(FrameError),
    /// A curve as read does not build: its constructor's cause (a NURBS curve's as
    /// [`CurveError::Nurbs`]).
    Curve(Box<CurveError>),
    /// A surface as read does not build: its constructor's cause (a NURBS surface's as
    /// [`SurfaceError::Nurbs`]).
    Surface(Box<SurfaceError>),
    /// A blend face's stored net, claimed certified, is not proved against its definition:
    /// the proof's cause. [`ErrorKind::Refused`]: the net is not built again in its place.
    NotCertified {
        /// The face.
        face: FaceId,
        /// [`NetError::NotProved`].
        cause: Box<NetError>,
    },
    /// A blend as read does not build: [`Blend::new`]'s cause.
    ///
    /// [`Blend::new`]: scx_surface::blend::Blend::new
    Blend(Box<BlendError>),
    /// A blend's section as read does not build: [`Rho::new`]'s or [`LeadIn::new`]'s cause.
    ///
    /// [`Rho::new`]: scx_surface::blend::Rho::new
    /// [`LeadIn::new`]: scx_surface::blend::LeadIn::new
    Section(Box<SectionError>),
    /// A blend's size law as read does not build: [`Law::new`]'s cause.
    ///
    /// [`Law::new`]: scx_surface::blend::Law::new
    Law(Box<LawError>),
    /// A blend's size law's arc-length map as read is no table (row PF5833):
    /// [`ArcLengthMap::from_table`]'s cause. [`ErrorKind::Refused`].
    ///
    /// [`ArcLengthMap::from_table`]: scx_surface::blend::ArcLengthMap::from_table
    LawMap(Unmapped),
    /// A value spelled in a form its writer never picks for it: a rational NURBS record in
    /// the homogeneous form whose homogeneous points are also each point times its weight,
    /// rounded, which the writer spells by its points; or a conic chamfer's size with ends it narrows
    /// to, which only a straight one has. [`ErrorKind::Refused`]: each value has
    /// one spelling.
    NonCanonical {
        /// The record ([`Tag::RECORD`](crate::Tag::RECORD) of its kind).
        record: &'static str,
    },
    /// An interval's ends are inverted (`min > max`): no [`Extent1d`] holds them.
    /// [`ErrorKind::Refused`].
    ///
    /// [`Extent1d`]: scx_num::extent1d::Extent1d
    BadInterval,
    /// A chamfer held from the edge (`Size::Chords`) of format version 20, which wrote no
    /// support's lead (`Support::lead`, row `PF5550`): a support led across a seam reads back
    /// as one that is not, another definition of the same face (its stations, and whether its
    /// net may be certified, differ), and the bytes do not tell which was written. Refused,
    /// sampled or certified, so a cache replays the operation. [`ErrorKind::Refused`].
    UnledChords,
    /// A support led off another face (`Support::leads`) spelled as format versions 21 to 23
    /// wrote it, its first lead alone (row `PF6336`), in a record not of version 21 or 22,
    /// whose supports held at most one (row `PF6768`): at version 23 a support led past both
    /// its ends (row `PF6113`) wrote the same bytes as one led past the first, and is another
    /// definition of the same face, so the bytes do not tell which was written.
    /// Where the caller states the writer ([`WrittenBy`](crate::WrittenBy)), only a lead past
    /// the spine's start is. Refused, so a cache replays the operation. [`ErrorKind::Refused`].
    FirstLeadOnly,
    /// A support's leads (`Support::leads`) spelled as format versions 21 to 31 wrote them, with
    /// no side of the seam each face lies on (`RolledOff::fin`, row `PF5695`), read alone, with
    /// no blend whose spine tells it (`Blend::with_lead_sides`): the length along a led section
    /// is signed by that side. No body or blend is refused so. [`ErrorKind::Refused`].
    UnsidedLead,
    /// A support is said to stand for an analytic surface it is not proved to be over the scope
    /// recorded, within the accuracy recorded and the one of the model read into (row
    /// `PF6347`): [`StandIn::proved`]'s cause. The blend's exact class would be read from the
    /// claimed surface, so the record is refused, not read without the claim, and a cache
    /// replays the operation.
    ///
    /// [`StandIn::proved`]: scx_surface::StandIn::proved
    StandIn(Box<StandInError>),
    /// A recorded accuracy is negative: no [`Accuracy`] holds it. [`ErrorKind::Refused`].
    ///
    /// [`Accuracy`]: scx_num::units::Accuracy
    BadAccuracy,
    /// A removed feature's area or volume bound is negative ([`Removed`]): it bounds
    /// nothing. [`ErrorKind::Refused`].
    ///
    /// [`Removed`]: scx_brep::op::Removed
    BadRemoved,
    /// The run of a crossing noted at a vertex ([`CrossingRun`]) is of no vertex of the body, of
    /// a wall that is no cylinder, or has a length that is not over 0. [`ErrorKind::Refused`].
    ///
    /// [`CrossingRun`]: scx_brep::CrossingRun
    BadCrossingRun,
    /// A certificate names more inputs than [`MAX_READS`]. [`ErrorKind::Refused`].
    ///
    /// [`MAX_READS`]: scx_num::cert::MAX_READS
    BadReads {
        /// The inputs named.
        count: u32,
    },
    /// The body as read is not a body: [`Draft::finish`] refused it, and this is its cause.
    /// The kind is the cause's: a structure or geometry fault is [`ErrorKind::Refused`].
    /// The offset is the input's end, since the whole record is judged.
    ///
    /// [`Draft::finish`]: scx_brep::Draft::finish
    Invalid(Box<FinishCause>),
    /// A path sweep's path as read does not build: [`Path::with_smooth`]'s cause.
    /// [`ErrorKind::Refused`].
    ///
    /// [`Path::with_smooth`]: scx_surface::frames::Path::with_smooth
    Path(Box<scx_surface::frames::FrameError>),
}

impl ReadCause {
    /// What the caller does next.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Truncated
            | Self::Trailing
            | Self::BadMagic
            | Self::BadTag { .. }
            | Self::BadToken { .. }
            | Self::NonFinite
            | Self::BadRun
            | Self::NonCanonical { .. }
            | Self::BadInterval
            | Self::UnledChords
            | Self::FirstLeadOnly
            | Self::UnsidedLead
            | Self::BadAccuracy
            | Self::BadRemoved
            | Self::BadCrossingRun
            | Self::BadReads { .. }
            | Self::LawMap(_)
            | Self::Path(_) => ErrorKind::Refused,
            Self::Invalid(e) => e.kind(),
            Self::StandIn(e) => e.kind(),
            Self::Frame(e) => e.kind(),
            Self::Curve(e) => e.kind(),
            Self::Surface(e) => e.kind(),
            Self::NotCertified { cause, .. } => cause.kind(),
            Self::Blend(e) => e.kind(),
            Self::Section(e) => e.kind(),
            Self::Law(e) => e.kind(),
            Self::BadVersion { found } => {
                // no writer writes 0; any other is a version this reader does not know
                if *found == 0 {
                    ErrorKind::Refused
                } else {
                    ErrorKind::Unsupported
                }
            }
            Self::TooMany { .. } | Self::TooDeep { .. } => ErrorKind::Exhausted,
        }
    }

    /// The cause's stable name. A frame, curve or surface cause is named for the frame;
    /// its own name is the source's.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Truncated => "truncated",
            Self::Trailing => "trailing",
            Self::BadMagic => "bad_magic",
            Self::BadVersion { .. } => "bad_version",
            Self::BadTag { .. } => "bad_tag",
            Self::BadToken { .. } => "bad_token",
            Self::NonFinite => "non_finite",
            Self::BadRun => "bad_run",
            Self::TooMany { .. } => "too_many",
            Self::TooDeep { .. } => "too_deep",
            Self::Frame(_) => "bad_frame",
            Self::Curve(_) => "bad_curve",
            Self::Surface(_) => "bad_surface",
            Self::NotCertified { .. } => "not_certified",
            Self::Blend(_) => "bad_blend",
            Self::Path(_) => "bad_path",
            Self::Section(_) => "bad_section",
            Self::Law(_) => "bad_law",
            Self::LawMap(_) => "bad_law_map",
            Self::NonCanonical { .. } => "non_canonical",
            Self::BadInterval => "bad_interval",
            Self::UnledChords => "unled_chords",
            Self::FirstLeadOnly => "first_lead_only",
            Self::UnsidedLead => "unsided_lead",
            Self::StandIn(_) => "bad_stand_in",
            Self::BadAccuracy => "bad_accuracy",
            Self::BadRemoved => "bad_removed",
            Self::BadCrossingRun => "bad_crossing_run",
            Self::BadReads { .. } => "bad_reads",
            Self::Invalid(_) => "invalid",
        }
    }
}

impl fmt::Display for ReadCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Truncated => f.write_str("the input ends inside a record"),
            Self::Trailing => f.write_str("the input goes on after the record"),
            Self::BadMagic => f.write_str("the input is not this record (wrong magic)"),
            Self::BadVersion { found } => write!(
                f,
                "format version {found} is not one this reader knows (its newest is {})",
                crate::FORMAT_VERSION
            ),
            Self::BadTag { record, found } => write!(f, "tag {found} is no {record}"),
            Self::BadToken { expected } => write!(f, "expected a canonical {expected}"),
            Self::NonFinite => f.write_str("a number is not finite"),
            Self::BadRun => f.write_str("a run of deleted slots is empty, doubled or too long"),
            Self::TooMany { count, limit } => {
                write!(f, "a table claims {count} slots, over the limit of {limit}")
            }
            Self::TooDeep { limit } => {
                write!(f, "a surface lies inside others over the limit of {limit} deep")
            }
            Self::Frame(_) => f.write_str("a frame record is no frame"),
            Self::Curve(_) => f.write_str("a curve record does not build"),
            Self::Surface(_) => f.write_str("a surface record does not build"),
            Self::NotCertified { .. } => {
                f.write_str("a blend face's stored net is not proved against its definition")
            }
            Self::Blend(_) => f.write_str("a blend record does not build"),
            Self::Path(_) => f.write_str("a sweep's path record does not build"),
            Self::Section(_) => f.write_str("a blend section record does not build"),
            Self::Law(_) => f.write_str("a blend size law record does not build"),
            Self::LawMap(_) => f.write_str("a blend size law's arc-length map is no table"),
            Self::NonCanonical { record } => {
                write!(f, "a {record} record is not in its canonical form")
            }
            Self::BadInterval => f.write_str("an interval's ends are inverted"),
            Self::UnledChords => {
                f.write_str("a held chamfer of format version 20 recorded no support's lead")
            }
            Self::StandIn(_) => f.write_str(
                "a blend's support is not proved to be the analytic surface it stands for",
            ),
            Self::FirstLeadOnly => {
                f.write_str("a led support of format version 23 recorded its first lead alone")
            }
            Self::UnsidedLead => {
                f.write_str("a support read with no spine recorded no side of its lead's seam")
            }
            Self::BadAccuracy => f.write_str("a recorded accuracy is negative"),
            Self::BadRemoved => f.write_str(
                "a removed feature's area or bound is negative, or an edge it names is not the body's",
            ),
            Self::BadCrossingRun => f.write_str(
                "a crossing's run is at no vertex of the body, on a wall that is no cylinder, or not over 0 long",
            ),
            Self::BadReads { count } => write!(
                f,
                "a certificate names {count} inputs, over {}",
                scx_num::cert::MAX_READS
            ),
            Self::Invalid(_) => f.write_str("the body as read does not finish"),
        }
    }
}

impl std::error::Error for ReadCause {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Frame(e) => Some(e),
            Self::Curve(e) => Some(&**e),
            Self::Surface(e) => Some(&**e),
            Self::NotCertified { cause, .. } => Some(&**cause),
            Self::StandIn(e) => Some(&**e),
            Self::Blend(e) => Some(&**e),
            Self::Path(e) => Some(&**e),
            Self::Section(e) => Some(&**e),
            Self::Law(e) => Some(&**e),
            Self::Invalid(e) => Some(&**e),
            _ => None,
        }
    }
}

/// A value that could not be written: where, and why.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WriteError {
    /// The output's length when the value was refused.
    pub at: usize,
    /// Why.
    pub cause: WriteCause,
}

impl WriteError {
    /// The error `cause` at output length `at`.
    #[must_use]
    pub const fn new(at: usize, cause: WriteCause) -> Self {
        Self { at, cause }
    }

    /// What the caller does next: the cause's kind. A writer of a type whose values are
    /// finite and short by construction (a body) re-judges these as `Defect` (01 §5.1).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        self.cause.kind()
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        self.cause.name()
    }
}

impl fmt::Display for WriteError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "record unwritable at byte {}", self.at)
    }
}

impl std::error::Error for WriteError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.cause)
    }
}

/// Why a value could not be written.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum WriteCause {
    /// A number is a NaN or an infinity. [`ErrorKind::Refused`]: no record stores one.
    NonFinite,
    /// A list or table has more than `u32::MAX` entries. [`ErrorKind::Exhausted`]: the
    /// format's fixed cap.
    TooLong {
        /// The entries.
        len: usize,
    },
    /// A rational NURBS value whose homogeneous points are neither each point times its
    /// weight, rounded, nor whose points each homogeneous point over its weight, rounded:
    /// neither record form rebuilds it to the bit.
    /// [`ErrorKind::Defect`]: an edit that maps both as stored can leave one
    /// ([`NurbsCurve::scaled`](scx_nurbs::NurbsCurve::scaled)), but no body should hold it.
    MixedRational {
        /// The record ([`Tag::RECORD`](crate::Tag::RECORD) of its kind).
        record: &'static str,
    },
    /// A variant of a `#[non_exhaustive]` geometry enum this crate has no record for (one
    /// added after it). [`ErrorKind::Unsupported`].
    NoRecord {
        /// The enum ([`Tag::RECORD`](crate::Tag::RECORD) of its kinds).
        record: &'static str,
    },
    /// A list past the format's own cap for it, which a reader refuses
    /// ([`ReadCause::TooMany`]): written, the record could not be read back (row `PF5695`, a
    /// support's chain of leads past `limit`). [`ErrorKind::Exhausted`], as the reader's.
    TooMany {
        /// The entries.
        count: usize,
        /// The cap.
        limit: u32,
    },
    /// A surface inside more others than the format's cap for it, which a reader refuses
    /// ([`ReadCause::TooDeep`]). [`ErrorKind::Exhausted`], as the reader's.
    TooDeep {
        /// The cap.
        limit: u32,
    },
}

impl WriteCause {
    /// What the caller does next.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NonFinite => ErrorKind::Refused,
            Self::TooLong { .. } | Self::TooMany { .. } | Self::TooDeep { .. } => {
                ErrorKind::Exhausted
            }
            Self::MixedRational { .. } => ErrorKind::Defect,
            Self::NoRecord { .. } => ErrorKind::Unsupported,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NonFinite => "non_finite",
            Self::TooLong { .. } => "too_long",
            Self::MixedRational { .. } => "mixed_rational",
            Self::NoRecord { .. } => "no_record",
            Self::TooMany { .. } => "too_many",
            Self::TooDeep { .. } => "too_deep",
        }
    }
}

impl fmt::Display for WriteCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFinite => f.write_str("a number is not finite"),
            Self::TooLong { len } => write!(f, "{len} entries are over the format's u32 count"),
            Self::MixedRational { record } => write!(
                f,
                "a rational {record} keeps neither its points nor its homogeneous points exactly"
            ),
            Self::NoRecord { record } => write!(f, "this {record} kind has no record"),
            Self::TooMany { count, limit } => {
                write!(f, "{count} entries are over the format's cap of {limit}")
            }
            Self::TooDeep { limit } => {
                write!(
                    f,
                    "a surface lies inside others over the format's cap of {limit} deep"
                )
            }
        }
    }
}

impl std::error::Error for WriteCause {}

impl scx_brep::Located for ReadCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotCertified { face, .. } => face.loci(),
            Self::Invalid(c0) => c0.loci(),
            Self::Truncated
            | Self::Trailing
            | Self::BadMagic
            | Self::BadVersion { .. }
            | Self::BadTag { .. }
            | Self::BadToken { .. }
            | Self::NonFinite
            | Self::BadRun
            | Self::TooMany { .. }
            | Self::TooDeep { .. }
            | Self::Frame(..)
            | Self::Curve(..)
            | Self::Surface(..)
            | Self::Blend(..)
            | Self::Section(..)
            | Self::Law(..)
            | Self::LawMap(..)
            | Self::NonCanonical { .. }
            | Self::BadInterval
            | Self::UnledChords
            | Self::FirstLeadOnly
            | Self::UnsidedLead
            | Self::StandIn(..)
            | Self::BadAccuracy
            | Self::BadRemoved
            | Self::BadCrossingRun
            | Self::BadReads { .. }
            | Self::Path(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for ReadError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        self.cause.loci()
    }
}
