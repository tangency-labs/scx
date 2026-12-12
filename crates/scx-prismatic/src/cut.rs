// Written for solidcorex. Apache-2.0.
//! What the three cutting features share (research 86 §3, task `FE6a`): the cause they fail
//! with, the checks on a size, the reach of a tool and the one subtraction.
//!
//! A cut is a tool body (a revolve or an extrusion made by `scx_make`) subtracted from the
//! target in one Boolean, then the contract (R19). Nothing here computes geometry: the tool
//! is placed by a frame and sized by numbers the caller gave, and the target's bounding box
//! only says how far a tool must reach to start outside it and (for "through") to end
//! outside it.

use scx_bodyq::BodyqError;
use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_make::MakeError;
use scx_num::error::ErrorKind;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::exit::{Featured, exit_since};
use crate::params::Feature;

/// A number a cutting feature was given, for the causes that name it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Quantity {
    /// A hole's diameter.
    Diameter,
    /// A counterbore's diameter.
    BoreDiameter,
    /// A counterbore's depth.
    BoreDepth,
    /// A countersink's diameter at the surface.
    SinkDiameter,
    /// A countersink's included angle (radians).
    SinkAngle,
    /// A blind depth.
    Depth,
    /// A length of an extent (forward, backward or total).
    Extent,
}

impl Quantity {
    const fn name(self) -> &'static str {
        match self {
            Self::Diameter => "diameter",
            Self::BoreDiameter => "bore_diameter",
            Self::BoreDepth => "bore_depth",
            Self::SinkDiameter => "sink_diameter",
            Self::SinkAngle => "sink_angle",
            Self::Depth => "depth",
            Self::Extent => "extent",
        }
    }
}

/// Which two sizes of a hole disagree.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Order {
    /// The counterbore or countersink is not wider than the hole.
    NotWider,
    /// The counterbore (or the countersink's cone) is not shallower than the blind depth.
    NotShallower,
}

/// Why a cutting feature ([`hole`](crate::hole), [`pocket`](crate::pocket),
/// [`extrude_cut`](crate::extrude_cut)) gave no body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CutCause {
    /// A size that is not finite and above the document's resolution, or an angle outside
    /// `(0, pi)`. [`ErrorKind::Refused`].
    Size {
        /// Which number.
        what: Quantity,
        /// What was given.
        value: f64,
    },
    /// Two sizes that must be in order are not. [`ErrorKind::Refused`].
    Order(Order),
    /// The frame has no usable axes (its origin is not finite). [`ErrorKind::Refused`].
    Frame,
    /// The body is empty or has no finite bounding box, so no tool can be sized to reach
    /// across it. [`ErrorKind::Refused`].
    Unbounded,
    /// The tool was not made, with the constructor's own cause (a profile the planar layer
    /// or the constructor refuses).
    Make(MakeError),
    /// The Boolean subtraction failed, with its own cause.
    Boolean(BooleanError),
    /// The tool does not meet the body: the cut would remove nothing. [`ErrorKind::Refused`]
    /// (a feature that silently changes nothing hides a misplaced frame).
    Misses,
    /// A hole's run-on: material that is not the hole's (it does not hold the datum's
    /// origin) lies behind the datum plane no higher than the entry material's top, so no
    /// plane across the axis parts them ([`hole`](crate::hole)'s module, PF3220).
    /// [`ErrorKind::Refused`].
    RunOnBlocked,
    /// A query reading a hole's run-on failed, with its own cause.
    Query(BodyqError),
}

impl Caused for CutCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Size { .. }
            | Self::Order(_)
            | Self::Frame
            | Self::Unbounded
            | Self::Misses
            | Self::RunOnBlocked => ErrorKind::Refused,
            Self::Query(e) => e.kind(),
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Size { what, .. } => what.name(),
            Self::Order(Order::NotWider) => "not_wider",
            Self::Order(Order::NotShallower) => "not_shallower",
            Self::Frame => "frame",
            Self::Unbounded => "unbounded",
            Self::Make(e) => e.name(),
            Self::Boolean(e) => e.name(),
            Self::Misses => "misses",
            Self::RunOnBlocked => "run_on_blocked",
            Self::Query(e) => e.name(),
        }
    }
}

pub(crate) type CutError = FeatureError<CutCause>;

pub(crate) fn fail(feature: Feature, stage: Stage, cause: CutCause) -> CutError {
    FeatureError::Op {
        step: StepName::new(feature, stage),
        cause,
    }
}

/// `value` as a length: finite and above `floor`.
pub(crate) fn size(
    feature: Feature,
    what: Quantity,
    value: f64,
    floor: f64,
) -> Result<f64, CutError> {
    if value.is_finite() && value > floor {
        Ok(value)
    } else {
        Err(fail(feature, Stage::Params, CutCause::Size { what, value }))
    }
}

/// How far the body's box reaches behind `origin` and ahead of it along `axis` (each at
/// least 0), with a margin of a thousandth of the span and ten resolution zones added to
/// both: a tool that starts `behind` before `origin` starts outside the body, and one that
/// runs `ahead` beyond it ends outside it.
pub(crate) fn span_along(
    feature: Feature,
    body: &Brep,
    origin: Point3,
    axis: UnitVec3,
    zone: f64,
) -> Result<(f64, f64), CutError> {
    let bx = body
        .bounding_box()
        .ok_or_else(|| fail(feature, Stage::Params, CutCause::Unbounded))?;
    let (lo, hi) = (bx.min(), bx.max());
    let (mut behind, mut ahead) = (0.0_f64, 0.0_f64);
    for corner in 0..8_u8 {
        let pick = |bit: u8, a: f64, b: f64| if corner & bit == 0 { a } else { b };
        let p = Vec3::new(
            pick(1, lo.x, hi.x) - origin.x,
            pick(2, lo.y, hi.y) - origin.y,
            pick(4, lo.z, hi.z) - origin.z,
        );
        let along = p.dot(Vec3::from(axis));
        behind = behind.max(-along);
        ahead = ahead.max(along);
    }
    let margin = 10.0 * zone + 1e-3 * (behind + ahead);
    if (behind + ahead).is_finite() {
        Ok((behind + margin, ahead + margin))
    } else {
        Err(fail(feature, Stage::Params, CutCause::Unbounded))
    }
}

/// `target` less `tool`, then the contract. A tool that changes nothing is
/// [`CutCause::Misses`].
pub(crate) fn subtract(
    feature: Feature,
    target: &Brep,
    tool: &Brep,
    cx: &mut Cx<'_>,
) -> Result<Featured<NoItems>, CutError> {
    let done = boolean(target, tool, BooleanOp::Subtract, cx)
        .map_err(|e| fail(feature, Stage::Boolean, CutCause::Boolean(e)))?;
    if done.changes.is_empty() {
        return Err(fail(feature, Stage::Boolean, CutCause::Misses));
    }
    let contacts = crate::exit::contacts_of(&done.body);
    exit_since(feature, target, done, cx, contacts)
}

/// The prism of `region` in `plane`'s x, y plane from height `from` to height `to` along
/// `plane`'s z axis, as the tool of a cut.
pub(crate) fn prism_tool(
    feature: Feature,
    region: &scx_planar::Region,
    plane: &scx_num::frame::Frame,
    [from, to]: [f64; 2],
    cx: &mut Cx<'_>,
) -> Result<Brep, CutError> {
    scx_make::extrude(
        region,
        plane,
        scx_make::Span::new(
            scx_num::units::Length::from_mm(from),
            scx_num::units::Length::from_mm(to),
        ),
        cx,
    )
    .map(|made| made.body)
    .map_err(|e| fail(feature, Stage::Make, CutCause::Make(e)))
}
