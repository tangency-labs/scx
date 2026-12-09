// Written for solidcorex. Apache-2.0.
//! [`extrude_to_next`]: a profile extruded until it meets the next solid in its way (research
//! 86 §3.1, task `FE6a`; built on FE2's side proof).
//!
//! The extrusion is made to `reach`, far enough to cross every stop, and the stops are
//! subtracted from it in one Boolean. What the Boolean leaves is the extrusion in front of
//! the stops, plus whatever lies behind them. The piece wanted is the one reached from the
//! start cap across the result's edges. It must be stopped in the ray sense (FE2's
//! [`side`](crate::side)): every wall piece of the extrusion that borders a section edge
//! must lie behind it, along the direction, over all of the edge. A wall piece that runs on
//! past a stop's near face beside it is a partial shadow and is refused as
//! [`UpToCause::PartialShadow`], as FE2 refuses it for walls; and a piece that reaches the
//! extrusion's far cap was not stopped within `reach` ([`UpToCause::PartlyClear`], or
//! [`UpToCause::NothingWithin`] when no stop cuts the extrusion at all).
//!
//! Where FE2 cuts a sheet of walls and cannot say what closes the end, this returns the
//! solid: the Boolean makes the end faces from the stops' own surfaces, so a curved stop
//! gives a curved end. The result is the extrusion alone; unite it with the bodies it joins
//! with [`scx_boolean::boolean`].

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::stop::{Side, Work, side, without};
use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean_all};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, FaceId, Origin};
use scx_make::{MakeError, Span, extrude};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_planar::Region;

use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::exit::{Featured, exit};
use crate::params::Feature;

/// An extrusion up to the next solid: the profile, its plane, how far to look.
#[derive(Debug, Clone, Copy)]
pub struct UpTo<'a> {
    /// The profile; its holes stay open through the extrusion.
    pub profile: &'a Region,
    /// Where the profile lies; the extrusion runs along `z`.
    pub plane: Frame,
    /// How far to look for a stop, in mm: the extrusion is made this long before the stops
    /// cut it, so it must be long enough to cross every one.
    pub reach: f64,
}

/// Why [`extrude_to_next`] gave no body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum UpToCause {
    /// `reach` is not finite and above the document's resolution. [`ErrorKind::Refused`].
    Reach(f64),
    /// No stop was given. [`ErrorKind::Refused`].
    NoStops,
    /// The extrusion was not made. The constructor's own cause.
    Make(MakeError),
    /// The Boolean of the extrusion and the stops failed, with its own cause.
    Boolean(BooleanError),
    /// No stop cuts the extrusion within `reach`. [`ErrorKind::Refused`].
    NothingWithin,
    /// A stop covers the start cap, so there is no start to run from. [`ErrorKind::Refused`].
    StartCovered,
    /// Part of the extrusion meets no stop within `reach`: it runs on to its far cap.
    /// [`ErrorKind::Refused`].
    PartlyClear,
    /// A wall piece runs past this section edge beside a stop that stops only part of it:
    /// the extrusion beside the stop would run on to the next one. [`ErrorKind::Unsupported`].
    PartialShadow(EdgeId),
    /// The side of a wall piece against this section edge was not proved.
    /// [`ErrorKind::Unsupported`].
    SideUndecided(EdgeId),
    /// The kept pieces did not finish as a body. [`ErrorKind::Defect`].
    Build,
    /// The budget ran out.
    Exhausted,
}

impl Caused for UpToCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Reach(_)
            | Self::NoStops
            | Self::NothingWithin
            | Self::StartCovered
            | Self::PartlyClear => ErrorKind::Refused,
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::PartialShadow(_) | Self::SideUndecided(_) => ErrorKind::Unsupported,
            Self::Build => ErrorKind::Defect,
            Self::Exhausted => ErrorKind::Exhausted,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Reach(_) => "reach",
            Self::NoStops => "no_stops",
            Self::Make(e) => e.name(),
            Self::Boolean(e) => e.name(),
            Self::NothingWithin => "nothing_within",
            Self::StartCovered => "start_covered",
            Self::PartlyClear => "partly_clear",
            Self::PartialShadow(_) => "partial_shadow",
            Self::SideUndecided(_) => "side_undecided",
            Self::Build => "build",
            Self::Exhausted => "exhausted",
        }
    }
}

type Error = FeatureError<UpToCause>;

fn fail(stage: Stage, cause: UpToCause) -> Error {
    FeatureError::Op {
        step: StepName::new(Feature::ToNext, stage),
        cause,
    }
}

/// The extrusion of `up_to.profile` from its plane to the first of `stops` in its way, as a
/// solid. The inputs are unchanged.
///
/// # Errors
///
/// [`FeatureError::Op`] with an [`UpToCause`]: `reach`, an empty `stops` at
/// [`Stage::Params`]; the extrusion at [`Stage::Make`]; the Boolean at [`Stage::Boolean`],
/// where no stop cutting the extrusion is [`UpToCause::NothingWithin`]; the reached piece's
/// refusals and the build at [`Stage::Select`]. [`FeatureError::Contract`] when the result
/// fails the contract.
pub fn extrude_to_next(
    up_to: &UpTo<'_>,
    stops: &[&Brep],
    cx: &mut Cx<'_>,
) -> Result<Featured<NoItems>, Error> {
    let floor = cx.doc.resolution().zone().mm();
    let reach = up_to.reach;
    if !(reach.is_finite() && reach > floor) {
        return Err(fail(Stage::Params, UpToCause::Reach(reach)));
    }
    if stops.is_empty() {
        return Err(fail(Stage::Params, UpToCause::NoStops));
    }
    let made = extrude(
        up_to.profile,
        &up_to.plane,
        Span::new(Length::ZERO, Length::from_mm(reach)),
        cx,
    )
    .map_err(|e| fail(Stage::Make, UpToCause::Make(e)))?;
    let (start, end) = (made.faces.start, made.faces.end);
    let done = boolean_all(&made.body, stops, BooleanOp::Subtract, cx)
        .map_err(|e| fail(Stage::Boolean, UpToCause::Boolean(e)))?;
    if done.changes.is_empty() {
        return Err(fail(Stage::Boolean, UpToCause::NothingWithin));
    }
    let (result, changes) = (&done.body, &done.changes);

    // A face is the extrusion's when it kept its id or is a piece of one of its faces; an
    // edge is a section edge when it is no piece of an extrusion edge.
    let is_tool_face = |f: FaceId| {
        changes
            .faces
            .origins(f)
            .is_none_or(|o| o.as_slice().iter().any(|x| matches!(x, Origin::Face(_))))
    };
    let from = |f: FaceId, cap: FaceId| {
        f == cap
            || changes
                .faces
                .origins(f)
                .is_some_and(|o| o.contains(Origin::Face(cap)))
    };
    let is_cut = |e: EdgeId| {
        changes
            .edges
            .origins(e)
            .is_some_and(|o| !o.as_slice().iter().any(|x| matches!(x, Origin::Edge(_))))
    };

    let mut joined: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for edge in result.edges() {
        let faces: Vec<FaceId> = edge.uses().map(|u| u.face().id()).collect();
        for &a in &faces {
            for &b in &faces {
                if a != b {
                    joined.entry(a).or_default().push(b);
                }
            }
        }
    }
    let mut seeds: Vec<FaceId> = result
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| from(f, start))
        .collect();
    if seeds.is_empty() {
        return Err(fail(Stage::Select, UpToCause::StartCovered));
    }
    let mut kept: BTreeSet<FaceId> = BTreeSet::new();
    while let Some(f) = seeds.pop() {
        if kept.insert(f) {
            seeds.extend(joined.get(&f).into_iter().flatten().copied());
        }
    }
    if kept.iter().any(|&f| from(f, end)) {
        return Err(fail(Stage::Select, UpToCause::PartlyClear));
    }

    // Every section edge a kept wall piece borders has that piece behind it.
    let along = *up_to.plane.z();
    let mut budget = cx.budget();
    let mut work = Work::default();
    for edge in result.edges() {
        let id = edge.id();
        if !is_cut(id) {
            continue;
        }
        for (i, u) in edge.uses().enumerate() {
            let f = u.face().id();
            if !kept.contains(&f) || !is_tool_face(f) {
                continue;
            }
            let s = side(edge, i, along, &mut budget, &mut work)
                .map_err(|_| fail(Stage::Select, UpToCause::Exhausted))?;
            match s {
                Side::Behind | Side::Along => {}
                Side::Past | Side::Mixed => {
                    return Err(fail(Stage::Select, UpToCause::PartialShadow(id)));
                }
                Side::Undecided => {
                    return Err(fail(Stage::Select, UpToCause::SideUndecided(id)));
                }
            }
        }
    }

    let (body, last) =
        without(result, &kept, *cx.doc).ok_or_else(|| fail(Stage::Select, UpToCause::Build))?;
    let changes = done.changes.clone().then(last, &body, |op| op);
    let report = Report::empty(done.report.work.saturating_add(budget.used()));
    let contacts = crate::exit::contacts_of(&body);
    exit(
        Feature::ToNext,
        Done::new(body, changes, report),
        cx,
        contacts,
    )
}
