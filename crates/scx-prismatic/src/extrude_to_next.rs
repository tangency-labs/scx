// Written for solidcorex. Apache-2.0.
//! [`extrude_to_next`]: a profile extruded until it meets the next solid in its way, and
//! [`prism_to_next`], the same for a prism the caller made (research 86 §3.1, task `FE6a`;
//! the pin's ops `stop::extrude_to_next`, PF2883).
//!
//! The prism, run along `along` from its start cap past every body, is merged with the
//! bodies once ([`scx_boolean::merge`]), and two selections are built from the merge: the
//! prism less the bodies (the profile in air) and the prism within them (the profile
//! inside). Of each, the lumps holding a piece of the start cap are kept; both holding one is
//! [`UpToCause::Mixed`], unless the caller says which of the two to keep ([`MixedStart`]). Every face of a kept lump that is a piece of a body must face away
//! from the start all over: its outward normals proved nowhere past a right angle from `along`
//! ([`scx_bodyq::normals_past`]). Then the only faces facing back
//! are the start cap's, so each line along `along` runs through the lump in one stretch from
//! the start to the first face it meets, which is the To Next answer line by line. A lump
//! that fails it holds material beyond the first face somewhere and is refused
//! ([`UpToCause::RunsOnPast`], [`UpToCause::Unproved`]), never kept; one holding a piece of
//! the far cap met no body there ([`UpToCause::PartlyClear`], or
//! [`UpToCause::NothingWithin`] when it ends on no body at all).
//!
//! Where the prism starts and ends is told by whoever made it ([`PrismEnds`]), never by an
//! angle (row PF11633): a start cap may be oblique to `along`, and a drafted side is a side
//! whichever way it leans. A caller holding only the body of a straight prism, square to its way,
//! asks [`PrismEnds::square`].
//!
//! The pin unites the bodies and runs a subtraction and an intersection; the merge gives
//! both selections from one set of stages, and the lineage of every body's faces
//! ([`carry`]) as the pin's `Origin` provenance does. Where the profile starts inside the
//! bodies, the kept solid runs to where it leaves their material.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, NormalsPast, edge_middle, face_normal_angle, normals_past};
use scx_boolean::{BooleanError, Faces, Membership, NoItems, Rule, merge};
use scx_brep::op::{Cx, Done, Mm, Report, Warning, WarningKind};
use scx_brep::{
    Brep, Carry, Changes, EdgeId, Entity, FaceId, FaceSide, Operand, RegionId, Touch, carry,
};
use scx_make::{MakeError, Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;

use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::exit::{Featured, exit};
use crate::params::Feature;

/// How far a face's outward normal may be off the extrude's direction, or square to it, and
/// still count as along or square (radians): a prism's cap is a plane whose normal the
/// kernel gives to rounding. The pin's `CAP_ANGLE`.
pub const CAP_ANGLE: f64 = 1e-7;

/// The least normal angle a prism face may have and still face back along the extrude (a
/// start cap). The pin's `START_CAP_ANGLE`.
const START_CAP_ANGLE: f64 = core::f64::consts::PI - CAP_ANGLE;

/// The largest normal angle a body's face may have and still turn the extrude back, not let
/// it past. The pin's `BLOCKING_ANGLE`.
const BLOCKING_ANGLE: f64 = core::f64::consts::FRAC_PI_2 + CAP_ANGLE;

/// The most bodies [`prism_to_next`] takes. The pin's `MAX_BODIES`.
pub const MAX_BODIES: usize = 10_000;

/// The most operands one merge takes (a [`Membership`] holds 64): the near bodies beside the
/// prism, or the bodies of one group united when there are more.
const MERGE_MOST: usize = 64;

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
    /// What is kept where the profile starts partly inside a stop and partly in air.
    pub mixed: MixedStart,
}

/// What [`prism_to_next`] keeps of a prism whose start cap lies partly inside the bodies' material
/// and partly in air. A cut to the next face keeps what is inside, a boss what is in air.
///
/// The checks of the end and of running on past a body's side are not made of the part not kept: that
/// it meets no body, or runs on past one, refuses nothing. (Both parts come from one merge, so a
/// Boolean that fails on either still fails the call.) The part kept is held to every rule a whole prism is: one that widens past the start, as
/// a block standing on a wider foot, is refused as [`UpToCause::RunsOnPast`]. Each piece of the start cap left out is named by a
/// [`WarningKind::StartPartLeftOut`] with a point on its boundary.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub enum MixedStart {
    /// Neither: the prism is refused as [`UpToCause::Mixed`]. A prism that starts wholly inside or
    /// wholly in air is kept.
    #[default]
    Refuse,
    /// The part that starts inside, every separate piece of it, each run on to where it leaves the
    /// bodies' material. A prism with no part inside is refused as [`UpToCause::NoneInside`].
    KeepInside,
    /// The part that starts in air, every separate piece of it, each run on to the first face it
    /// meets. A prism with no part in air is refused as [`UpToCause::NoneInAir`].
    KeepInAir,
}

/// What a face of the solid [`prism_to_next`] keeps is a piece of.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum NextFace {
    /// A face of the prism: a wall or the start cap. A face lying on both a prism wall and a
    /// body is the prism's, as in the pin.
    Prism(FaceId),
    /// Face `face` of `bodies[body]`: where the extrude ends.
    Body {
        /// The body's position in the bodies given.
        body: usize,
        /// Its face.
        face: FaceId,
    },
}

/// The solid an extrude To Next keeps.
#[derive(Debug, Clone)]
pub struct Next {
    /// The kept solid, proved; its changes are against the prism (operand 0), body `j` of
    /// the bodies given named as operand `j + 1`, whether or not it is near the prism.
    pub kept: Featured<NoItems>,
    /// For each face of the kept solid, what it is a piece of.
    pub from: BTreeMap<FaceId, NextFace>,
    /// The bodies (positions in the bodies given) the ends lie on, least first; one that the kept
    /// solid runs along the side of, from the start on, is among them.
    pub hit: Vec<usize>,
    /// The profile starts inside the bodies' material and runs on to where it leaves it.
    pub inside: bool,
}

/// Why [`extrude_to_next`] or [`prism_to_next`] gave no body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum UpToCause {
    /// `reach` is not finite and above the document's resolution. [`ErrorKind::Refused`].
    Reach(f64),
    /// `along` is of no length or not finite. [`ErrorKind::Refused`].
    Direction,
    /// No stop was given. [`ErrorKind::Refused`].
    NoStops,
    /// More than [`MAX_BODIES`] bodies were given. [`ErrorKind::Refused`].
    TooManyBodies(usize),
    /// The prism has no start cap: none was named, or, for [`PrismEnds::square`], no face of it
    /// faces straight back along `along`. [`ErrorKind::Refused`].
    NoStartCap,
    /// The prism has no end to miss by: neither a far cap nor a tip was named, or, for
    /// [`PrismEnds::square`], no face of it faces straight along `along`.
    /// [`ErrorKind::Refused`].
    NoFarCap,
    /// The ends name a face or an edge the prism does not have. [`ErrorKind::Refused`].
    NotOfPrism,
    /// The ends name one face as a start and as a far cap. [`ErrorKind::Refused`].
    StartIsFar {
        /// The face.
        face: FaceId,
    },
    /// The extrusion was not made. The constructor's own cause.
    Make(MakeError),
    /// The merge of the prism and the bodies failed, with its own cause.
    Boolean(BooleanError),
    /// No part of the prism ends on a body: it runs on to its far cap or its tip.
    /// [`ErrorKind::Refused`].
    NothingWithin,
    /// No piece of the start cap is left in air or in the bodies' material.
    /// [`ErrorKind::Defect`].
    StartLost,
    /// Part of the profile meets no body: it runs on to the far cap or the tip, `near` a point
    /// there on that part. [`ErrorKind::Refused`].
    PartlyClear {
        /// A point on the far cap, or the tip, of the part that meets nothing.
        near: Point3,
    },
    /// Part of the profile runs on past the side of a body in its way: the kept solid would
    /// hold material beyond face `face` of `bodies[body]`, which faces back toward the start
    /// somewhere. [`ErrorKind::Unsupported`].
    RunsOnPast {
        /// The body's position in the bodies given.
        body: usize,
        /// Its face.
        face: FaceId,
    },
    /// Whether face `face` of `bodies[body]` faces away from the start all over is not
    /// proved. [`ErrorKind::Unsupported`].
    Unproved {
        /// The body's position in the bodies given.
        body: usize,
        /// Its face.
        face: FaceId,
    },
    /// Part of the profile starts inside a body and part outside, and [`MixedStart::Refuse`] was
    /// asked. [`ErrorKind::Unsupported`].
    Mixed,
    /// [`MixedStart::KeepInside`] was asked, and no part of the profile starts inside a body.
    /// [`ErrorKind::Refused`].
    NoneInside,
    /// [`MixedStart::KeepInAir`] was asked, and no part of the profile starts in air.
    /// [`ErrorKind::Refused`].
    NoneInAir,
    /// The kept lumps did not finish as a body, or a face comes from neither the prism nor
    /// a body. [`ErrorKind::Defect`].
    Build,
    /// The budget ran out.
    Exhausted,
    /// The caller's stop flag was set.
    Cancelled,
}

impl Caused for UpToCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Reach(_)
            | Self::Direction
            | Self::NoStops
            | Self::TooManyBodies(_)
            | Self::NoStartCap
            | Self::NoFarCap
            | Self::NotOfPrism
            | Self::StartIsFar { .. }
            | Self::NothingWithin
            | Self::NoneInside
            | Self::NoneInAir
            | Self::PartlyClear { .. } => ErrorKind::Refused,
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::RunsOnPast { .. } | Self::Unproved { .. } | Self::Mixed => ErrorKind::Unsupported,
            Self::StartLost | Self::Build => ErrorKind::Defect,
            Self::Exhausted => ErrorKind::Exhausted,
            Self::Cancelled => ErrorKind::Cancelled,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Reach(_) => "reach",
            Self::Direction => "direction",
            Self::NoStops => "no_stops",
            Self::TooManyBodies(_) => "too_many_bodies",
            Self::NoStartCap => "no_start_cap",
            Self::NoFarCap => "no_far_cap",
            Self::NotOfPrism => "not_of_prism",
            Self::StartIsFar { .. } => "start_is_far",
            Self::Make(e) => e.name(),
            Self::Boolean(e) => e.name(),
            Self::NothingWithin => "nothing_within",
            Self::StartLost => "start_lost",
            Self::PartlyClear { .. } => "partly_clear",
            Self::RunsOnPast { .. } => "runs_on_past",
            Self::Unproved { .. } => "unproved",
            Self::Mixed => "mixed",
            Self::NoneInside => "none_inside",
            Self::NoneInAir => "none_in_air",
            Self::Build => "build",
            Self::Exhausted => "exhausted",
            Self::Cancelled => "cancelled",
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
/// solid: [`prism_to_next`] of the extrusion made to `up_to.reach` along the plane's `z`.
/// The inputs are unchanged.
///
/// # Errors
///
/// [`FeatureError::Op`] with an [`UpToCause`]: `reach` at [`Stage::Params`]; the extrusion
/// at [`Stage::Make`]; otherwise as [`prism_to_next`].
pub fn extrude_to_next(up_to: &UpTo<'_>, stops: &[&Brep], cx: &mut Cx<'_>) -> Result<Next, Error> {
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
    let ends = PrismEnds {
        start: vec![made.faces.start],
        far: vec![made.faces.end],
        tip: Vec::new(),
    };
    prism_to_next(&made.body, &ends, *up_to.plane.z(), stops, up_to.mixed, cx)
}

/// Where a To Next prism starts and ends ([`prism_to_next`]), as its maker knows it: neither a
/// cap oblique to the way run nor a drafted side shows by its angle what it is. The pin's
/// `PrismEnds`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PrismEnds {
    /// The faces it starts from.
    pub start: Vec<FaceId>,
    /// The faces it ends in where no body stops it.
    pub far: Vec<FaceId>,
    /// The edges it ends in instead, where its drafted sides meet before the far cap.
    pub tip: Vec<EdgeId>,
}

impl PrismEnds {
    /// The caps of a straight prism whose caps are square to `along`, for a caller that holds its
    /// body alone: the faces whose proved normal angle with `along` is a half turn (start) or
    /// nothing (far), each to [`CAP_ANGLE`]. A prism that leans, is drafted or narrows to an edge
    /// is not one of these: its maker names its ends.
    ///
    /// # Errors
    ///
    /// [`FeatureError::Op`] at [`Stage::Params`]: [`UpToCause::Direction`],
    /// [`UpToCause::NoStartCap`], [`UpToCause::NoFarCap`], and the budget.
    pub fn square(prism: &Brep, along: Vec3, cx: &Cx<'_>) -> Result<Self, Error> {
        let params = |c| fail(Stage::Params, c);
        if !runs(along) {
            return Err(params(UpToCause::Direction));
        }
        let mut budget = cx.budget();
        let mut ends = Self::default();
        for f in prism.faces() {
            let angle = face_normal_angle(prism, f.id(), along, &mut budget, cx.stop)
                .map_err(|e| params(of_bodyq(e)))?;
            let Some([lo, hi]) = angle else { continue };
            if lo >= START_CAP_ANGLE {
                ends.start.push(f.id());
            }
            if hi <= CAP_ANGLE {
                ends.far.push(f.id());
            }
        }
        if ends.start.is_empty() {
            return Err(params(UpToCause::NoStartCap));
        }
        if ends.far.is_empty() {
            return Err(params(UpToCause::NoFarCap));
        }
        Ok(ends)
    }
}

/// [`PrismEnds`] read: every entry of `prism`'s, each once however often it was named.
struct Ends {
    start: BTreeSet<FaceId>,
    far: BTreeSet<FaceId>,
    tip: BTreeMap<EdgeId, Tag>,
}

/// `ids`, each once, all of them `held`: every entry drawn is paid for, with the stop asked.
fn listed<I: Ord + Copy>(
    ids: impl Iterator<Item = I>,
    held: impl Fn(I) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<I>, UpToCause> {
    let mut out = BTreeSet::new();
    for id in ids {
        pay(1, budget, stop)?;
        if !held(id) {
            return Err(UpToCause::NotOfPrism);
        }
        out.insert(id);
    }
    Ok(out)
}

/// `units` of work charged, and the stop asked.
fn pay(units: usize, budget: &mut Budget, stop: &Stop) -> Result<(), UpToCause> {
    budget
        .charge(units as u64)
        .map_err(|_| UpToCause::Exhausted)?;
    stop.check().map_err(|_| UpToCause::Cancelled)
}

impl Ends {
    fn read(
        ends: &PrismEnds,
        prism: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, UpToCause> {
        if ends.start.is_empty() {
            return Err(UpToCause::NoStartCap);
        }
        if ends.far.is_empty() && ends.tip.is_empty() {
            return Err(UpToCause::NoFarCap);
        }
        let face = |f| prism.face(f).is_some();
        let start = listed(ends.start.iter().copied(), face, budget, stop)?;
        let far = listed(ends.far.iter().copied(), face, budget, stop)?;
        if let Some(&face) = start.intersection(&far).next() {
            return Err(UpToCause::StartIsFar { face });
        }
        let edge = |e| prism.edge(e).is_some();
        let tip = listed(ends.tip.iter().copied(), edge, budget, stop)?
            .into_iter()
            .map(|e| {
                let tag = Tag {
                    far: true,
                    ..Tag::default()
                };
                (e, tag)
            })
            .collect();
        Ok(Self { start, far, tip })
    }
}

/// Whether `along` is a direction to run along.
fn runs(along: Vec3) -> bool {
    along.is_finite() && along.length() != 0.0
}

/// What a face of the prism-and-bodies merge stands for: the prism faces it is a piece of,
/// whether one of them is the start or the far cap, and the faces of the bodies it is a
/// piece of (`(body, face)`). Of the edges only the prism's tip ([`PrismEnds::tip`]) has one,
/// `far` alone. The pin's `Origin`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct Tag {
    prism: BTreeSet<FaceId>,
    start: bool,
    far: bool,
    body: BTreeSet<(usize, FaceId)>,
}

impl Tag {
    fn joined(&self, other: &Self) -> Self {
        Self {
            prism: self.prism.union(&other.prism).copied().collect(),
            start: self.start || other.start,
            far: self.far || other.far,
            body: self.body.union(&other.body).copied().collect(),
        }
    }
}

/// Every piece, merge and coincidence takes the tags of all it came from (the pin's
/// `Provenance for Origin`).
struct Join;

impl Carry<Tag> for Join {
    fn split(&self, from: &Tag) -> Option<Tag> {
        Some(from.clone())
    }

    fn merge(&self, values: &[&Tag]) -> Option<Tag> {
        let mut out = Tag::default();
        for v in values {
            out = out.joined(v);
        }
        Some(out)
    }

    fn coincident(&self, onto: Option<&Tag>, from: &Tag) -> Option<Tag> {
        Some(onto.map_or_else(|| from.clone(), |o| o.joined(from)))
    }

    fn offset(&self, from: &Tag) -> Option<Tag> {
        Some(from.clone())
    }
}

/// The lumps of one selection that hold a piece of the start cap.
struct Kept {
    done: Done<NoItems>,
    tags: BTreeMap<FaceId, Tag>,
    lumps: Vec<RegionId>,
    faces: Vec<FaceId>,
    /// An edge of them that is a piece of the prism's tip.
    tip: Option<EdgeId>,
}

/// The lumps of `done` holding a piece of the start cap, with every face's tag and a piece of
/// the prism's `tip`; `None` when none does.
fn starting(
    done: Done<NoItems>,
    own: &BTreeMap<FaceId, Tag>,
    of: &[&BTreeMap<FaceId, Tag>],
    tip: &BTreeMap<EdgeId, Tag>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Kept>, UpToCause> {
    let tags = carry(&done.changes.faces, own, of, &Join);
    let mut lumps = Vec::new();
    let mut faces = Vec::new();
    for r in done.body.lumps() {
        let mut mine = Vec::new();
        let mut starts = false;
        for f in done.body.faces() {
            let on = [FaceSide::Front, FaceSide::Back]
                .into_iter()
                .any(|s| f.shell(s).region().id() == r);
            if on {
                starts |= tags.get(&f.id()).is_some_and(|t| t.start);
                mine.push(f.id());
            }
        }
        if starts {
            lumps.push(r);
            faces.extend(mine);
        }
    }
    if lumps.is_empty() {
        return Ok(None);
    }
    let tip = if tip.is_empty() {
        None
    } else {
        tip_left(&done, &faces, tip, budget, stop)?
    };
    Ok(Some(Kept {
        done,
        tags,
        lumps,
        faces,
        tip,
    }))
}

/// An edge of `faces` that is a piece of the prism's `tip`: the walk over the edges' changes and
/// over the faces' edges is paid for as it goes.
fn tip_left(
    done: &Done<NoItems>,
    faces: &[FaceId],
    tip: &BTreeMap<EdgeId, Tag>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, UpToCause> {
    // What `carry` reads, paid before it runs.
    let edges = &done.changes.edges;
    let plain = [
        tip.len(),
        edges.removed.len(),
        edges.split.len(),
        edges.coincident.len(),
    ];
    pay(plain.iter().sum(), budget, stop)?;
    for (_, origins) in &edges.created {
        pay(1 + origins.iter().count(), budget, stop)?;
    }
    for m in &edges.merged {
        pay(1 + m.absorbed.len() + m.taken.len(), budget, stop)?;
    }
    let left = carry(edges, tip, &[], &Join);
    let uses = faces
        .iter()
        .filter_map(|&f| done.body.face(f))
        .flat_map(scx_brep::Face::loops)
        .flat_map(scx_brep::Loop::uses);
    for u in uses {
        pay(1, budget, stop)?;
        let e = u.edge().id();
        if left.contains_key(&e) {
            return Ok(Some(e));
        }
    }
    Ok(None)
}

/// The pieces of the start cap in `left`, the part of the prism not kept, `inside` where it is the
/// one that starts inside the bodies: a warning each, on a face of the prism's `starts` it is a piece
/// of, with a point on its boundary.
fn said(
    left: &Kept,
    starts: &BTreeSet<FaceId>,
    inside: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Warning>, UpToCause> {
    let mut out = Vec::new();
    for &f in &left.faces {
        pay(1, budget, stop)?;
        let Some(tag) = left.tags.get(&f).filter(|t| t.start) else {
            continue;
        };
        // A piece may be of a start face and of another face in its plane, merged.
        let mut of = None;
        for &p in &tag.prism {
            pay(1, budget, stop)?;
            if starts.contains(&p) {
                of = Some(p);
                break;
            }
        }
        let of = of.ok_or(UpToCause::Build)?;
        let face = left.done.body.face(f).ok_or(UpToCause::Build)?;
        let edges = face.loops().map(|l| l.uses().map(|u| u.edge().id()));
        let at = boundary_point(edges, |e| edge_middle(&left.done.body, e), budget, stop)?
            .ok_or(UpToCause::Build)?;
        out.push(Warning {
            entity: Entity::Face(of),
            kind: WarningKind::StartPartLeftOut {
                inside,
                at: [at.x, at.y, at.z].map(Mm::new),
            },
        });
    }
    Ok(out)
}

/// The `middle` of the first edge of `loops` that has one: every loop and every edge looked at, one
/// without a middle too, is paid for before it is read, with the stop asked.
fn boundary_point<L: Iterator<Item = EdgeId>>(
    loops: impl Iterator<Item = L>,
    mut middle: impl FnMut(EdgeId) -> Option<Point3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, UpToCause> {
    for edges in loops {
        pay(1, budget, stop)?;
        for e in edges {
            pay(1, budget, stop)?;
            if let Some(p) = middle(e) {
                return Ok(Some(p));
            }
        }
    }
    Ok(None)
}

/// An operand of the To Next merge beside the prism: a near body given, or a group of them
/// united.
struct Member<'a> {
    body: Cow<'a, Brep>,
    /// Its faces' tags, each naming the given bodies' faces it is a piece of.
    tags: BTreeMap<FaceId, Tag>,
    /// How it was made from `start`: empty for a body given.
    history: Changes,
    /// The body its history starts from, as the given body's operand number (`j + 1`).
    start: Operand,
    /// The work its union spent.
    work: u64,
}

impl Member<'_> {
    /// Body `j` of the bodies given, named as operand `j + 1`.
    fn given(j: usize, body: &Brep) -> Member<'_> {
        let tags = body
            .faces()
            .map(|f| {
                let tag = Tag {
                    body: BTreeSet::from([(j, f.id())]),
                    ..Tag::default()
                };
                (f.id(), tag)
            })
            .collect();
        Member {
            body: Cow::Borrowed(body),
            tags,
            history: Changes::default(),
            start: Operand::from_raw(u32::try_from(j + 1).unwrap_or(u32::MAX)),
            work: 0,
        }
    }
}

/// `group` united as one member (the pin's `union_all` of the bodies), its tags carried
/// across the union and its history joined to its members' ([`Changes::join_all`]), so its
/// faces name the bodies given. A group of one is that member.
fn united<'a>(mut group: Vec<Member<'a>>, cx: &mut Cx<'_>) -> Result<Member<'a>, BooleanError> {
    if group.len() < 2 {
        return group.pop().ok_or(BooleanError::Refused(
            scx_boolean::BooleanRefusal::NoOperands,
        ));
    }
    let operands: Vec<&Brep> = group.iter().map(|m| m.body.as_ref()).collect();
    let done = merge(&operands, cx)?.select(
        &Rule {
            solid: &|m: Membership| m != Membership::NONE,
            faces: Faces::Boundary,
        },
        cx,
    )?;
    let (first, rest) = group.split_first().ok_or(BooleanError::Refused(
        scx_boolean::BooleanRefusal::NoOperands,
    ))?;
    // By operand number: the first member is operand 0.
    let of: Vec<&BTreeMap<FaceId, Tag>> = group.iter().map(|m| &m.tags).collect();
    let tags = carry(&done.changes.faces, &first.tags, &of, &Join);
    let tools: Vec<(&Changes, Operand)> = rest.iter().map(|m| (&m.history, m.start)).collect();
    let history = first
        .history
        .clone()
        .join_all(&tools, done.changes, &done.body);
    let work = group
        .iter()
        .fold(done.report.work, |w, m| w.saturating_add(m.work));
    Ok(Member {
        body: Cow::Owned(done.body),
        tags,
        history,
        start: first.start,
        work,
    })
}

fn of_bodyq(e: BodyqError) -> UpToCause {
    match e {
        BodyqError::Exhausted { .. } => UpToCause::Exhausted,
        BodyqError::Cancelled => UpToCause::Cancelled,
        _ => UpToCause::Build,
    }
}

/// A solid extrude To Next: the prism `prism`, run along `along` from its start
/// cap past every body, cut where each part of it first meets the material of `bodies`; where
/// the profile starts inside their material, cut where it leaves it (the pin's ops
/// `stop::prism_to_next`). Each line of the prism along `along` keeps what lies before the
/// first face of a body it crosses.
///
/// The prism is the caller's, and so is the word on its ends (`ends`): no angle is asked, so
/// its caps may be oblique to `along` and its sides drafted either way. A drafted side bounds
/// the prism as a straight one does; a kept part still holds nothing behind a body, whose faces
/// looking back are refused in it. A part that runs on to the far cap or the tip met no body.
/// [`straight_wall`](crate::straight_wall) names the ends of a rib's wall,
/// [`PrismEnds::square`] those of a straight prism square to its way. Bodies
/// whose box is apart from the prism's stop nothing and are left out before the merge.
/// Where more than 63 are near, they are united a group of 64 at a time first (a merge
/// takes 64 operands), as the pin unites them all. The inputs are unchanged.
///
/// A prism that starts partly inside the bodies and partly in air is refused, or one of the two
/// parts is kept, as `mixed` says ([`MixedStart`]); the other is named in the report's warnings.
///
/// # Errors
///
/// [`FeatureError::Op`] with an [`UpToCause`]: `along`, an empty `bodies`, more than
/// [`MAX_BODIES`] bodies and `ends` with no start, no end or an entity the prism does not have
/// at [`Stage::Params`]; the
/// unions and the merge at [`Stage::Boolean`]; the kept lumps' refusals, the build and the budget at
/// [`Stage::Select`]. [`FeatureError::Contract`] when the result fails the contract.
pub fn prism_to_next(
    prism: &Brep,
    ends: &PrismEnds,
    along: Vec3,
    bodies: &[&Brep],
    mixed: MixedStart,
    cx: &mut Cx<'_>,
) -> Result<Next, Error> {
    let params = |c| fail(Stage::Params, c);
    let select = |c| fail(Stage::Select, c);
    if !runs(along) {
        return Err(params(UpToCause::Direction));
    }
    if bodies.is_empty() {
        return Err(params(UpToCause::NoStops));
    }
    if bodies.len() > MAX_BODIES {
        return Err(params(UpToCause::TooManyBodies(bodies.len())));
    }
    let mut budget = cx.budget();
    let ends = Ends::read(ends, prism, &mut budget, cx.stop).map_err(params)?;
    // A body apart from the prism's box changes no cell of the merge.
    let near: Vec<usize> = match prism.bounding_box() {
        Some(pb) => (0..bodies.len())
            .filter(|&j| {
                bodies
                    .get(j)
                    .and_then(|b| b.bounding_box())
                    .is_none_or(|bb| bb.intersect(pb).is_some())
            })
            .collect(),
        None => (0..bodies.len()).collect(),
    };

    // The prism's faces, each its own tag; the ends as the caller names them.
    pay(prism.faces().len(), &mut budget, cx.stop).map_err(params)?;
    let own: BTreeMap<FaceId, Tag> = prism
        .faces()
        .map(|f| {
            let tag = Tag {
                prism: BTreeSet::from([f.id()]),
                start: ends.start.contains(&f.id()),
                far: ends.far.contains(&f.id()),
                body: BTreeSet::new(),
            };
            (f.id(), tag)
        })
        .collect();
    let boolean = |e| fail(Stage::Boolean, UpToCause::Boolean(e));
    let mut members = Vec::with_capacity(near.len());
    for &j in &near {
        let Some(&b) = bodies.get(j) else {
            return Err(select(UpToCause::Build));
        };
        members.push(Member::given(j, b));
    }
    // More near bodies than one merge takes beside the prism: united a group at a time, as
    // the pin unites them all, until they fit.
    while members.len() >= MERGE_MOST {
        let mut groups = Vec::new();
        let mut rest = members.into_iter().peekable();
        while rest.peek().is_some() {
            let group: Vec<Member<'_>> = rest.by_ref().take(MERGE_MOST).collect();
            groups.push(united(group, cx).map_err(boolean)?);
        }
        members = groups;
    }
    // Operand 0 is the prism (its tags are `own`); operand k + 1 is members[k].
    let none = BTreeMap::new();
    let of: Vec<&BTreeMap<FaceId, Tag>> = core::iter::once(&none)
        .chain(members.iter().map(|m| &m.tags))
        .collect();
    let operands: Vec<&Brep> = core::iter::once(prism)
        .chain(members.iter().map(|m| m.body.as_ref()))
        .collect();

    // perf: the merge folds every near body in turn where main's profile form subtracted
    // their union; with two or more bodies it costs more than main (up to +41% op-only on the
    // tests' cases, all still several times under the pin's), the price of each face's lineage.
    let merged = merge(&operands, cx).map_err(boolean)?;
    let air = merged
        .select(
            &Rule {
                solid: &|m: Membership| m == Membership::A,
                faces: Faces::Boundary,
            },
            cx,
        )
        .map_err(boolean)?;
    // A start cap face the air selection keeps as it was (its id, its geometry and the same
    // unchanged edges bounding it: not cut, trimmed, holed, merged or lost) has air over all
    // of it, so no piece of it bounds the profile inside: the inside selection is built only
    // when some start face was changed (it never changes the answer, only skips work). A
    // body over part of a start face changes its edges even when the face keeps its id, so a
    // kept id alone is not enough. A face whose region was renumbered (a `Touch::Boundary`
    // for its sides alone, as when the air falls into several lumps) is still whole.
    let air_faces = &air.changes.faces;
    let air_edges = &air.changes.edges;
    let edges_of = |b: &Brep, f: FaceId| -> Option<BTreeSet<EdgeId>> {
        let face = b.face(f)?;
        Some(
            face.loops()
                .flat_map(scx_brep::Loop::uses)
                .map(|u| u.edge().id())
                .collect(),
        )
    };
    let whole = |f: FaceId| {
        let kept = edges_of(&air.body, f);
        kept.is_some()
            && kept == edges_of(prism, f)
            && air_faces.touch(f) != Some(Touch::Geometry)
            && air_faces.split_of(f).is_none()
            && air_faces.removed.binary_search(&f).is_err()
            && !air_faces.merged.iter().any(|m| m.survivor == f)
            && kept.iter().flatten().all(|&e| {
                air_edges.touch(e).is_none()
                    && air_edges.split_of(e).is_none()
                    && !air_edges.merged.iter().any(|m| m.survivor == e)
            })
    };
    let inside = if own.iter().filter(|(_, t)| t.start).all(|(&f, _)| whole(f)) {
        None
    } else {
        Some(
            merged
                .select(
                    &Rule {
                        solid: &|m: Membership| m.contains(0) && m != Membership::A,
                        faces: Faces::Boundary,
                    },
                    cx,
                )
                .map_err(boolean)?,
        )
    };
    // Each selection's work counts the merge's; the merge ran once.
    let work = members
        .iter()
        .fold(air.report.work, |w, m| w.saturating_add(m.work));
    let work = work.saturating_add(
        inside
            .as_ref()
            .map_or(0, |d| d.report.work.saturating_sub(merged.work())),
    );
    let mut start = |d| starting(d, &own, &of, &ends.tip, &mut budget, cx.stop).map_err(select);
    let inside = match inside {
        Some(d) => start(d)?,
        None => None,
    };
    let (kept, is_inside, left_out) = match (start(air)?, inside, mixed) {
        (Some(_), Some(_), MixedStart::Refuse) => return Err(select(UpToCause::Mixed)),
        (Some(air), Some(inside), MixedStart::KeepInside) => (inside, true, Some(air)),
        (Some(air), Some(inside), MixedStart::KeepInAir) => (air, false, Some(inside)),
        (Some(_), None, MixedStart::KeepInside) => return Err(select(UpToCause::NoneInside)),
        (None, Some(_), MixedStart::KeepInAir) => return Err(select(UpToCause::NoneInAir)),
        (Some(k), None, _) => (k, false, None),
        (None, Some(k), _) => (k, true, None),
        (None, None, _) => return Err(select(UpToCause::StartLost)),
    };
    let left_out = match left_out {
        Some(k) => said(&k, &ends.start, !is_inside, &mut budget, cx.stop).map_err(select)?,
        None => Vec::new(),
    };
    let Kept {
        done,
        tags,
        lumps,
        faces,
        tip,
    } = kept;
    let body_of = |j: usize| near.binary_search(&j).ok().map(|_| j);
    let tag = |f: FaceId| tags.get(&f).ok_or_else(|| select(UpToCause::Build));

    // The face ends: the bodies an end lies on.
    let mut hit = BTreeSet::new();
    for &f in &faces {
        let t = tag(f)?;
        if t.prism.is_empty() {
            hit.extend(t.body.iter().map(|&(b, _)| b));
        }
    }
    // A part that runs on to the far cap or the tip met nothing: told first, as the plainest
    // reason.
    let mut missed = tip;
    for &f in &faces {
        let t = tag(f)?;
        if t.far && !t.start {
            let edge = done
                .body
                .face(f)
                .into_iter()
                .flat_map(scx_brep::Face::loops)
                .flat_map(scx_brep::Loop::uses)
                .map(|u| u.edge().id())
                .find(|&e| edge_middle(&done.body, e).is_some())
                .ok_or_else(|| select(UpToCause::Build))?;
            missed = Some(edge);
            break;
        }
    }
    if let Some(edge) = missed {
        if hit.is_empty() {
            return Err(select(UpToCause::NothingWithin));
        }
        let near = edge_middle(&done.body, edge).ok_or_else(|| select(UpToCause::Build))?;
        return Err(select(UpToCause::PartlyClear { near }));
    }
    // Every face that is a piece of a body faces away from the start all over.
    for &f in &faces {
        let t = tag(f)?;
        if t.start || (!t.prism.is_empty() && t.body.is_empty()) {
            continue;
        }
        let Some(&(b, bf)) = t.body.first() else {
            return Err(select(UpToCause::Build));
        };
        let b = body_of(b).ok_or_else(|| select(UpToCause::Build))?;
        // Asked of the normals themselves, not of cones about them: a net that ends square to
        // the way run, a round's crest, passes no right angle (row PF7480).
        let past = normals_past(
            &done.body,
            &[f],
            along,
            BLOCKING_ANGLE,
            &mut budget,
            cx.stop,
        )
        .map_err(|e| select(of_bodyq(e)))?;
        match past.first() {
            Some(NormalsPast::Nowhere) => {}
            Some(NormalsPast::Somewhere { .. }) => {
                return Err(select(UpToCause::RunsOnPast { body: b, face: bf }));
            }
            Some(NormalsPast::Unknown) | None => {
                return Err(select(UpToCause::Unproved { body: b, face: bf }));
            }
        }
    }

    let (body, part) = done
        .body
        .part(&lumps, cx.doc)
        .map_err(|_| select(UpToCause::Build))?;
    let tags = carry(&part.faces, &tags, &[], &Join);
    let mut from = BTreeMap::new();
    for f in body.faces() {
        let t = tags.get(&f.id()).ok_or_else(|| select(UpToCause::Build))?;
        let n = match (t.prism.first(), t.body.first()) {
            (Some(&p), _) => NextFace::Prism(p),
            (None, Some(&(body, face))) => NextFace::Body { body, face },
            (None, None) => return Err(select(UpToCause::Build)),
        };
        from.insert(f.id(), n);
    }
    // The merge names member k as operand k + 1: renamed to the bodies given, each body `j`
    // operand `j + 1`, a united group's faces through its history.
    let tools: Vec<(&Changes, Operand)> = members.iter().map(|m| (&m.history, m.start)).collect();
    let changes = Changes::default()
        .join_all(&tools, done.changes, &done.body)
        .then(part, &body, |op| op);
    let mut warnings = done.report.warnings;
    warnings.extend(left_out);
    let report = Report::new(
        warnings,
        Vec::new(),
        done.report.raised,
        work.saturating_add(budget.used()),
    );
    let contacts = crate::exit::contacts_of(&body);
    let kept = exit(
        Feature::ToNext,
        Done::new(body, changes, report),
        cx,
        contacts,
    )?;
    Ok(Next {
        kept,
        from,
        hit: hit.into_iter().collect(),
        inside: is_inside,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::vector2d::Point2;
    use scx_planar::Segment;

    /// A column of `n` sides as a part left out, its start face marked; with it the start face and
    /// a wall.
    fn left_out(n: u32) -> (Kept, FaceId, FaceId) {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let corner = |i: u32| {
            let turn = core::f64::consts::TAU * f64::from(i % n) / f64::from(n);
            let (s, c) = scx_num::fmath::sin_cos(turn);
            Point2::new(20.0 * c, 20.0 * s)
        };
        let outline = (0..n)
            .map(|i| Segment::line(corner(i), corner(i + 1)))
            .collect();
        let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let plane = Frame::new(Point3::ORIGIN, z, x).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(5.0));
        let made = extrude(&region, &plane, span, &mut cx).unwrap();
        let start = made.faces.start;
        let faces: Vec<FaceId> = made.body.faces().map(scx_brep::Face::id).collect();
        let tags = faces
            .iter()
            .map(|&f| {
                let tag = Tag {
                    prism: BTreeSet::from([f]),
                    start: f == start,
                    ..Tag::default()
                };
                (f, tag)
            })
            .collect();
        let wall = *faces
            .iter()
            .find(|&&f| f != start && f != made.faces.end)
            .unwrap();
        let report = Report::new(Vec::new(), Vec::new(), Vec::new(), 0);
        let kept = Kept {
            lumps: made.body.lumps().collect(),
            done: Done::new(made.body, Changes::default(), report),
            tags,
            faces,
            tip: None,
        };
        (kept, start, wall)
    }

    /// A start piece left out costs the same whatever the length of its outline: one unit a face of
    /// its lump, and one each for its tag, its loop and the edge read. One unit less, or a stop, ends
    /// it with no warning made.
    #[test]
    fn a_long_start_left_out_is_paid_for() {
        for n in [4_u32, 3000] {
            let (left, start, _) = left_out(n);
            let starts = BTreeSet::from([start]);
            let told = |limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let got = said(&left, &starts, true, &mut budget, stop);
                (got, budget.used())
            };
            let (got, used) = told(u64::MAX, &Stop::new());
            let got = got.unwrap();
            assert_eq!((got.len(), used), (1, u64::from(n) + 2 + 3));
            assert_eq!(got[0].entity, Entity::Face(start));
            assert_eq!(told(used, &Stop::new()).0, Ok(got));
            assert_eq!(told(used - 1, &Stop::new()).0, Err(UpToCause::Exhausted));
            let stop = Stop::new();
            stop.set();
            assert_eq!(told(u64::MAX, &stop).0, Err(UpToCause::Cancelled));
        }
    }

    /// A piece merged of a start face and another face in its plane is named by the start face,
    /// whichever id comes first.
    #[test]
    fn a_merged_start_piece_is_named_by_its_start_face() {
        let (mut left, a, b) = left_out(4);
        let tag = left.tags.get_mut(&a).unwrap();
        tag.prism = BTreeSet::from([a, b]);
        for of in [a, b] {
            let mut budget = Budget::new(u64::MAX);
            let got = said(
                &left,
                &BTreeSet::from([of]),
                true,
                &mut budget,
                &Stop::new(),
            );
            let named: Vec<Entity> = got.unwrap().iter().map(|w| w.entity).collect();
            assert_eq!(named, [Entity::Face(of)]);
        }
    }

    /// Edges with no middle are paid for as they are passed: a grant ends the walk where it runs
    /// out, and a stop set late in it at the next edge.
    #[test]
    fn a_walk_for_a_boundary_point_stops_where_it_is_told() {
        let walk = |stop_at: usize, limit: u64, found: usize| {
            let (left, start, _) = left_out(4);
            let edge = left
                .done
                .body
                .face(start)
                .unwrap()
                .uses()
                .next()
                .unwrap()
                .edge()
                .id();
            let stop = Stop::new();
            let mut seen = 0_usize;
            // Ten loops of 10,000.
            let loops = (0..10).map(|_| core::iter::repeat_n(edge, 10_000));
            let middle = |_| {
                let k = seen;
                seen += 1;
                if k == stop_at {
                    stop.set();
                }
                (k == found).then_some(Point3::ORIGIN)
            };
            let mut budget = Budget::new(limit);
            let got = boundary_point(loops, middle, &mut budget, &stop);
            (got, seen)
        };
        let none = usize::MAX;
        assert_eq!(walk(none, u64::MAX, none), (Ok(None), 100_000));
        let last = Ok(Some(Point3::ORIGIN));
        assert_eq!(walk(none, u64::MAX, 99_999), (last.clone(), 100_000));
        // 100,000 edges and ten loops.
        assert_eq!(walk(none, 100_010, 99_999), (last, 100_000));
        let short = Err(UpToCause::Exhausted);
        assert_eq!(walk(none, 100_009, 99_999), (short, 99_999));
        let stopped = Err(UpToCause::Cancelled);
        assert_eq!(walk(70_000, u64::MAX, none), (stopped, 70_001));
    }

    /// A stop set while a long list is read ends the reading at the next entry, and a grant
    /// ends it where it runs out.
    #[test]
    fn a_long_list_stops_where_it_is_told() {
        let read = |stop_at: u32, limit: u64, bad: u32| {
            let stop = Stop::new();
            let ids = (0..100_000_u32).inspect(|&i| {
                if i == stop_at {
                    stop.set();
                }
            });
            let mut budget = Budget::new(limit);
            let got = listed(ids, |i| i != bad, &mut budget, &stop).map(|s| s.len());
            // One unit an entry: how many were drawn.
            (got, budget.used())
        };
        let none = u32::MAX;
        assert_eq!(read(none, u64::MAX, none), (Ok(100_000), 100_000));
        let stopped = (Err(UpToCause::Cancelled), 70_001);
        assert_eq!(read(70_000, u64::MAX, none), stopped);
        let short = (Err(UpToCause::Exhausted), 50_001);
        assert_eq!(read(none, 50_000, none), short);
        let late = (Err(UpToCause::NotOfPrism), 100_000);
        assert_eq!(read(none, u64::MAX, 99_999), late);
    }
}
