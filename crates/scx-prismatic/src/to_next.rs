// Written for solidcorex. Apache-2.0.
//! [`to_next`]: walls, or a surface's extension, cut where they first run into other bodies
//! (research 86 §3.6, task FE2; the pin's `stop_at_bodies` and `stop_extension`).
//!
//! The stop itself is [`scx_boolean::stop`], shared with the law extension up to a body
//! (`scx_surfacing`); this module gives it the feature's name, stages and causes.

use scx_boolean::BooleanError;
use scx_boolean::stop::{self, Phase, StopCause, StopError};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::error::ErrorKind;
use scx_num::vector3d::Vec3;

use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::params::Feature;

pub use scx_boolean::stop::{ON_PAST, Reach, SIDE_SAMPLES, Start, Stop as ToNext};

/// Why [`to_next`] gave no answer.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ToNextCause {
    /// `along` is zero or not finite.
    Direction,
    /// No start edge was given.
    NoStart,
    /// A start edge that is no edge of the walls.
    NotAStartEdge(EdgeId),
    /// A start edge with a face behind it (or one whose side was not proved): the walls do
    /// not run `along` from it.
    StartNotBehind(EdgeId),
    /// The imprint of `bodies[body]` (on the walls, or on the original for an extension).
    Imprint {
        /// Which body.
        body: usize,
        /// The imprint's error.
        cause: BooleanError,
    },
    /// A kept piece lies past this cut edge over part of it: the walls run on beside a body
    /// that stops only part of them. Splitting the walls along the generators there is not
    /// built (research 86, FE2 as built).
    PartialShadow(EdgeId),
    /// The side of a kept piece against this edge was not proved.
    SideUndecided(EdgeId),
    /// `bodies[body]` cuts the original surface of an extension.
    CutsOriginal {
        /// Which body.
        body: usize,
    },
    /// The kept pieces did not finish as a body.
    Build,
    /// [`stop_extension`]: a seed face that is no face of the extension, or a far edge that is
    /// no edge of it.
    NotOfExtension,
    /// [`stop_extension`]: the original surface's nearest point to a sample of this cut edge
    /// was not found (a face the inversion does not take).
    NoFoot(EdgeId),
    /// The budget ran out.
    Exhausted,
    /// The caller's stop flag was set.
    Cancelled,
}

impl Caused for ToNextCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Direction | Self::NoStart | Self::NotAStartEdge(_) | Self::StartNotBehind(_) => {
                ErrorKind::Refused
            }
            Self::Imprint { cause, .. } => cause.kind(),
            Self::PartialShadow(_) | Self::SideUndecided(_) | Self::CutsOriginal { .. } => {
                ErrorKind::Unsupported
            }
            Self::Build => ErrorKind::Defect,
            Self::NotOfExtension => ErrorKind::Refused,
            Self::NoFoot(_) => ErrorKind::Unsupported,
            Self::Exhausted => ErrorKind::Exhausted,
            Self::Cancelled => ErrorKind::Cancelled,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Direction => "direction",
            Self::NoStart => "no_start",
            Self::NotAStartEdge(_) => "not_a_start_edge",
            Self::StartNotBehind(_) => "start_not_behind",
            Self::Imprint { cause, .. } => cause.name(),
            Self::PartialShadow(_) => "partial_shadow",
            Self::SideUndecided(_) => "side_undecided",
            Self::CutsOriginal { .. } => "cuts_original",
            Self::Build => "build",
            Self::NotOfExtension => "not_of_extension",
            Self::NoFoot(_) => "no_foot",
            Self::Exhausted => "exhausted",
            Self::Cancelled => "cancelled",
        }
    }
}

type Error = FeatureError<ToNextCause>;

impl From<StopError> for Error {
    fn from(e: StopError) -> Self {
        let stage = match e.phase {
            Phase::Params => Stage::Params,
            Phase::Imprint => Stage::Imprint,
            Phase::Select => Stage::Select,
        };
        let cause = match e.cause {
            StopCause::Direction => ToNextCause::Direction,
            StopCause::NoStart => ToNextCause::NoStart,
            StopCause::NotAStartEdge(x) => ToNextCause::NotAStartEdge(x),
            StopCause::StartNotBehind(x) => ToNextCause::StartNotBehind(x),
            StopCause::Imprint { body, cause } => ToNextCause::Imprint { body, cause },
            StopCause::PartialShadow(x) => ToNextCause::PartialShadow(x),
            StopCause::SideUndecided(x) => ToNextCause::SideUndecided(x),
            StopCause::CutsOriginal { body } => ToNextCause::CutsOriginal { body },
            StopCause::NotOfExtension => ToNextCause::NotOfExtension,
            StopCause::NoFoot(x) => ToNextCause::NoFoot(x),
            StopCause::Exhausted => ToNextCause::Exhausted,
            StopCause::Cancelled => ToNextCause::Cancelled,
            StopCause::Build => ToNextCause::Build,
        };
        FeatureError::Op {
            step: StepName::new(Feature::ToNext, stage),
            cause,
        }
    }
}

/// Cuts `walls` (a sheet) where its generators, running `start.along` from `start.edges`,
/// first meet one of `bodies`, and keeps what lies before: [`stop::stop_at_bodies`] as the
/// feature [`Feature::ToNext`]. The inputs are unchanged.
///
/// # Errors
///
/// [`FeatureError::Op`] with a [`ToNextCause`]: refusals of the parameters at
/// [`Stage::Params`], the imprints' errors at [`Stage::Imprint`], and the side proof's
/// refusals, the build and the budget at [`Stage::Select`].
pub fn to_next(
    walls: &Brep,
    start: Start<'_>,
    reach: Reach<'_>,
    bodies: &[&Brep],
    cx: &mut Cx<'_>,
) -> Result<ToNext, Error> {
    Ok(stop::stop_at_bodies(walls, start, reach, bodies, cx)?)
}

/// The extension `long` of the sheet `original`, cut where it first runs into `body`:
/// [`stop::stop_extension`] as the feature [`Feature::ToNext`]. The inputs are unchanged.
///
/// # Errors
///
/// [`FeatureError::Op`] with the [`ToNextCause`] of the stop's cause, at its stage.
pub fn stop_extension(
    long: &Brep,
    original: &Brep,
    seeds: &[FaceId],
    far: &[EdgeId],
    along: Option<Vec3<f64>>,
    body: &Brep,
    cx: &mut Cx<'_>,
) -> Result<ToNext, Error> {
    Ok(stop::stop_extension(
        long, original, seeds, far, along, body, cx,
    )?)
}
