// Written for solidcorex. Apache-2.0.
//! [`extrude_to_next`]: a profile extruded until it meets the next solid in its way, and
//! [`prism_to_next`], the same for a prism the caller made (research 86 §3.1, task `FE6a`;
//! the pin's ops `stop::extrude_to_next`, PF2883).
//!
//! The prism, run along `along` from its start cap past every body, is merged with the
//! bodies once ([`scx_boolean::merge`]), and two selections are built from the merge: the
//! prism less the bodies (the profile in air) and the prism within them (the profile
//! inside). Of each, the lumps holding a piece of the start cap are kept; both holding one is
//! [`UpToCause::Mixed`]. Every face of a kept lump that is a piece of a body must face away
//! from the start all over: its outward normals proved nowhere past a right angle from `along`
//! ([`scx_bodyq::normals_past`]). Then the only faces facing back
//! are the start cap's, so each line along `along` runs through the lump in one stretch from
//! the start to the first face it meets, which is the To Next answer line by line. A lump
//! that fails it holds material beyond the first face somewhere and is refused
//! ([`UpToCause::RunsOnPast`], [`UpToCause::Unproved`]), never kept; one holding a piece of
//! the far cap met no body there ([`UpToCause::PartlyClear`], or
//! [`UpToCause::NothingWithin`] when it ends on no body at all).
//!
//! The pin unites the bodies and runs a subtraction and an intersection; the merge gives
//! both selections from one set of stages, and the lineage of every body's faces
//! ([`carry`]) as the pin's `Origin` provenance does. Where the profile starts inside the
//! bodies, the kept solid runs to where it leaves their material.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, NormalsPast, edge_middle, face_normal_angle, normals_past};
use scx_boolean::{BooleanError, Faces, Membership, NoItems, Rule, merge};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Carry, Changes, EdgeId, FaceId, FaceSide, Operand, RegionId, Touch, carry};
use scx_make::{MakeError, Span, extrude};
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
    /// The bodies (positions in the bodies given) the ends lie on, least first.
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
    /// No face of the prism faces back along `along` (no start cap). [`ErrorKind::Refused`].
    NoStartCap,
    /// The extrusion was not made. The constructor's own cause.
    Make(MakeError),
    /// The merge of the prism and the bodies failed, with its own cause.
    Boolean(BooleanError),
    /// No part of the prism ends on a body: it runs on to its far cap.
    /// [`ErrorKind::Refused`].
    NothingWithin,
    /// No piece of the start cap is left in air or in the bodies' material.
    /// [`ErrorKind::Defect`].
    StartLost,
    /// Part of the profile meets no body: it runs on to the far cap, `near` a point of the
    /// far cap on that part. [`ErrorKind::Refused`].
    PartlyClear {
        /// A point on the far cap of the part that meets nothing.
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
    /// Part of the profile starts inside a body and part outside. [`ErrorKind::Unsupported`].
    Mixed,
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
            | Self::NothingWithin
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
            Self::Make(e) => e.name(),
            Self::Boolean(e) => e.name(),
            Self::NothingWithin => "nothing_within",
            Self::StartLost => "start_lost",
            Self::PartlyClear { .. } => "partly_clear",
            Self::RunsOnPast { .. } => "runs_on_past",
            Self::Unproved { .. } => "unproved",
            Self::Mixed => "mixed",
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
    prism_to_next(&made.body, *up_to.plane.z(), stops, cx)
}

/// What a face of the prism-and-bodies merge stands for: the prism faces it is a piece of,
/// whether one of them is the start or the far cap, and the faces of the bodies it is a
/// piece of (`(body, face)`). The pin's `Origin`.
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
}

/// The lumps of `done` holding a piece of the start cap, with every face's tag; `None` when
/// none does.
fn starting(
    done: Done<NoItems>,
    own: &BTreeMap<FaceId, Tag>,
    of: &[&BTreeMap<FaceId, Tag>],
) -> Option<Kept> {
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
    (!lumps.is_empty()).then_some(Kept {
        done,
        tags,
        lumps,
        faces,
    })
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

/// A solid extrude To Next: the straight prism `prism`, run along `along` from its start
/// cap past every body, cut where each part of it first meets the material of `bodies`; where
/// the profile starts inside their material, cut where it leaves it (the pin's ops
/// `stop::extrude_to_next`). Each line of the prism along `along` keeps what lies before the
/// first face of a body it crosses.
///
/// The prism's caps are told by the proved normal angle of its faces with `along`
/// ([`CAP_ANGLE`]): the start cap faces against it, the far cap with it. The prism is the
/// caller's: its other faces are taken to run along `along`, as the pin takes them. Bodies
/// whose box is apart from the prism's stop nothing and are left out before the merge.
/// Where more than 63 are near, they are united a group of 64 at a time first (a merge
/// takes 64 operands), as the pin unites them all. The inputs are unchanged.
///
/// # Errors
///
/// [`FeatureError::Op`] with an [`UpToCause`]: `along`, an empty `bodies`, more than
/// [`MAX_BODIES`] bodies and a prism with no start cap at [`Stage::Params`]; the
/// unions and the merge at [`Stage::Boolean`]; the kept lumps' refusals, the build and the budget at
/// [`Stage::Select`]. [`FeatureError::Contract`] when the result fails the contract.
pub fn prism_to_next(
    prism: &Brep,
    along: Vec3,
    bodies: &[&Brep],
    cx: &mut Cx<'_>,
) -> Result<Next, Error> {
    let params = |c| fail(Stage::Params, c);
    let select = |c| fail(Stage::Select, c);
    if !(along.x.is_finite() && along.y.is_finite() && along.z.is_finite()) || along.length() == 0.0
    {
        return Err(params(UpToCause::Direction));
    }
    if bodies.is_empty() {
        return Err(params(UpToCause::NoStops));
    }
    if bodies.len() > MAX_BODIES {
        return Err(params(UpToCause::TooManyBodies(bodies.len())));
    }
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

    // The prism's faces, each its own tag; the caps by their proved normal angle.
    let mut budget = cx.budget();
    let mut own = BTreeMap::new();
    for f in prism.faces() {
        let angle = face_normal_angle(prism, f.id(), along, &mut budget, cx.stop)
            .map_err(|e| params(of_bodyq(e)))?;
        own.insert(
            f.id(),
            Tag {
                prism: BTreeSet::from([f.id()]),
                start: angle.is_some_and(|[lo, _]| lo >= START_CAP_ANGLE),
                far: angle.is_some_and(|[_, hi]| hi <= CAP_ANGLE),
                body: BTreeSet::new(),
            },
        );
    }
    if !own.values().any(|t| t.start) {
        return Err(params(UpToCause::NoStartCap));
    }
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
    let inside = inside.and_then(|d| starting(d, &own, &of));
    let (kept, is_inside) = match (starting(air, &own, &of), inside) {
        (Some(_), Some(_)) => return Err(select(UpToCause::Mixed)),
        (Some(k), None) => (k, false),
        (None, Some(k)) => (k, true),
        (None, None) => return Err(select(UpToCause::StartLost)),
    };
    let Kept {
        done,
        tags,
        lumps,
        faces,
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
    // A part that runs on to the far cap met nothing: told first, as the plainest reason.
    for &f in &faces {
        let t = tag(f)?;
        if t.far && !t.start {
            if hit.is_empty() {
                return Err(select(UpToCause::NothingWithin));
            }
            let near = done
                .body
                .face(f)
                .into_iter()
                .flat_map(scx_brep::Face::loops)
                .flat_map(scx_brep::Loop::uses)
                .find_map(|u| edge_middle(&done.body, u.edge().id()))
                .ok_or_else(|| select(UpToCause::Build))?;
            return Err(select(UpToCause::PartlyClear { near }));
        }
    }
    // Every face that is a piece of a body faces away from the start all over.
    let mut budget = cx.budget();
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
    let report = Report::new(
        done.report.warnings,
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
