// Written for solidcorex. Apache-2.0.
//! Fillets found and taken off (research 78 LO6, ruling B): [`identify`] reads the chain of
//! rounds through a face, [`remove`] deletes chains with the gap closed by their supports.
//! One entry: research 80's `BL19` widens it with stored blend definitions and `BL4`'s
//! certificate ([`Identified`] grows a variant), and adds no second API.
//!
//! **What a round is (by predicate, on the body alone).** A face is a *round* when:
//!
//! 1. its surface is a cylinder, a cone or a torus;
//! 2. its *rails* are the edges along the spine: on a cylinder or a cone every line edge (a
//!    line on either is a ruling), on a torus every circle coaxial with it (a parallel), unless
//!    the face across is on the same surface (a split wall, transverse here). Each
//!    rail's other face is a *support*, and the face is proved tangent to it all along the
//!    rail (`scx_bodyq::tangent_all_along` within [`TANGENT_ANGLE`]; refuted is
//!    [`NotAFillet::NotTangent`], undecided [`NotAFillet::TangencyUndecided`]);
//! 3. the rails sit at exactly two places across the section (the angle about the axis on a
//!    cylinder or cone, the tube's angle on a torus): its two sides;
//! 4. the section the face spans from one side to the other, read from the side the face
//!    lies on at a rail (left of the rail's use seen from the surface's front), is less than
//!    half a turn: a round replaces an edge where its supports meet at an angle, and supports
//!    a half turn apart (a slot's end) or a face wrapping further meet nowhere
//!    ([`NotAFillet::FullRound`]). Two flat supports whose angles are that near half a turn apart
//!    still meet where they close up over their own length ([`crate::flats_close_up`], row `PF9592`).
//!
//! Every other edge is *transverse*. A face is a *ball* (a vertex round) when its surface is a
//! sphere and across every one of its edges it is tangent to a round of its own radius.
//!
//! **The chain.** From a round or a ball, the walk crosses each transverse edge whose other
//! face is a round or a ball and *joins* it: a smooth join (tangent across the edge), a turn
//! (two rounds of one radius sharing a support, meeting in a mitre), or a ball of the round's
//! radius. A transverse edge to any other face is an *end*. The chain is every face the walk
//! reaches, in ascending id order, so the same chain comes back from any of its faces; it is
//! *closed* when no round in it has an end (a ring, a loop of turns). A ring needs no class of
//! its own (the pin's `RingFilletRemoval`).
//!
//! **The smooth run** ([`smooth_run`]) is the part of that a caller selects together to change a
//! radius along a rim: rounds of one radius whose rails carry on into one another within the
//! caller's angle. It ends at a mitre and at a ball, and says at each end why. It is only ever
//! asked: no operation here goes past the faces it is given.
//!
//! **Four routes, strongest first (research 80 `BL19`).** A face is read:
//!
//! 1. by its *stored definition* ([`Identified::Stored`]): a procedural face carrying a
//!    [`Definition::Blend`] is a round ([`RoundKind::Blend`]) when its net is certified
//!    (a finite bound) or marked sampled (else [`NotAFillet::Unproven`]) and a face on each support's surface
//!    lies beside it (else [`NotAFillet::SupportsNotBeside`]); the edges to those faces are
//!    its rails, every other edge transverse. The definition is the round: no proof is run;
//! 2. by the predicate above with `BL4`'s *certificate* ([`Identified::Certified`]): for a
//!    cylinder or torus round with one support face on each side, the definition rebuilt
//!    from the supports (module `certify`) is exactly the face's surface by
//!    [`Blend::exact`];
//! 3. by the predicate alone ([`Identified::ByPredicate`]): cones, balls, and rounds whose
//!    supports `BL4` has no exact class for (a NURBS support, a support split along a side);
//! 4. a NURBS face, by the pin's sampled test ([`Identified::Sampled`], module `nurbs`; the
//!    pin's `identify_fillet`, which its offset calls): its boundary iso curves across one
//!    direction carry tangent edges to its supports, and its ribs at the knots are fillet
//!    cross sections of one shape. Read at samples, so not proved:
//!    [`FilletChain::owed`] names the proof.
//!
//! Nothing else is a round.
//!
//! **Removal** is [`delete_faces`](crate::delete_faces) (`LO5`) over every face of the chains:
//! the supports close the gap where they meet. Analytic supports are unbounded closed forms;
//! a NURBS support is continued past its domain by its end pieces, exactly and by a bounded
//! growth (the pin's `grow_face`; `delete` module docs, "Continued neighbours"). A gap it
//! does not close (a procedural support) comes back with its own typed cause
//! ([`DeleteUnsupported`](crate::DeleteUnsupported)). Recertifying a grown procedural
//! support is open (research 80 "BL19 as built").
//!
//! The cost of [`identify`] is the tangency proofs: one per rail of each face reached and of
//! each round met across a transverse edge, and one per transverse edge between two rounds;
//! faces that are not curved analytic kinds cost none, nor does a stored definition. Each
//! cylinder or torus round adds one certificate (a handful of evaluations and `BL4`'s
//! closed-form decision).

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, Tangency, Turn, tangent_all_along, tangent_as_stored};
use scx_brep::op::{Cx, Done, StepBudget};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_curve::{Circle, Curve, Curve2, CurveError, Line};
use scx_num::budget::Budget;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, Section, Side, Size, Support};
use scx_surface::{BlendSurface, Definition, Surface};

use scx_num::cert::Owed;
use scx_nurbs_surface::NurbsSurface;

use crate::delete::Deleted;
use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::motion::TANGENT_ANGLE;
use crate::replace::absent;

mod nurbs;
pub(crate) use nurbs::one_turn;

/// What [`identify`] found: a chain, or why the face is not a fillet. Never `None` (R14).
#[derive(Debug, Clone, PartialEq)]
pub enum Recognised<T> {
    /// The face is a fillet; its chain.
    Found(T),
    /// The face is not a fillet, and why.
    NotRecognised {
        /// The reason.
        why: NotAFillet,
    },
}

/// Why a face is not a fillet (the module docs' predicate).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum NotAFillet {
    /// Its surface is not a cylinder, cone, torus, sphere or NURBS surface, nor a stored
    /// blend definition (planes, other procedural faces), or it is a round held on an edge.
    Kind,
    /// A stored blend definition whose net is neither certified within its aim nor marked
    /// sampled: the face is only near the round, by a bound that may be infinite.
    Unproven {
        /// The net's bound, mm (infinite where a span is undecided).
        bound: f64,
    },
    /// A stored blend definition whose supports are not the faces beside it (one side, or
    /// both, has no edge to a face on its support's surface): not this body's blend.
    SupportsNotBeside,
    /// Its rails do not reach both sides of a section: none, or all at one place.
    NoRails,
    /// Its rails sit at more than two places across the section.
    RailsOffTwoSides,
    /// The face is not tangent to its support across this rail: refuted by proof, or, across
    /// a NURBS face, not proved within the pin's 5 degrees (the pin's test, module `nurbs`).
    NotTangent {
        /// The rail.
        edge: EdgeId,
    },
    /// The tangency proof could not decide this edge within its budget or to rounding. Where
    /// the edge is one a chain might run on across (a round's transverse edge, a ball's
    /// edge), the whole chain is not recognised: where it ends is not known (row `PF1097`).
    TangencyUndecided {
        /// The edge.
        edge: EdgeId,
    },
    /// The section from one side to the other is half a turn or more: the supports do not
    /// meet in an edge the round could have replaced.
    FullRound {
        /// The section's angle, radians.
        span: f64,
    },
    /// A sphere that is not tangent, across this edge, to a round of its radius.
    BallOffRound {
        /// The edge.
        edge: EdgeId,
    },
}

/// A round's kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum RoundKind {
    /// A constant round along a line.
    Cylinder,
    /// A round whose radius runs linearly along a line.
    Cone,
    /// A constant round along a circle.
    Torus,
    /// A vertex round joining chains.
    Sphere,
    /// A face carrying a stored blend definition (any section and size; research 80
    /// `BL19`): [`FilletChain::definitions`] holds it.
    Blend,
    /// A NURBS face read as a round by the pin's sampled test ([`Identified::Sampled`]).
    Nurbs,
}

/// How a face (or, weakest over its faces, a chain) was recognised. Ordered weakest first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Identified {
    /// A NURBS face by the pin's sampled test (the module docs' fourth route): its rails
    /// and supports read exactly, its ribs at the knots and each at samples
    /// ([`Owed::FilletRibs`]). No definition.
    Sampled,
    /// By the module's exact predicates on the body alone: a cone, a ball, or a cylinder or
    /// torus round whose supports `BL4` has no exact class for. No definition.
    ByPredicate,
    /// By the predicates and `BL4`'s certificate: the definition rebuilt from the supports
    /// (spine the ball centre's path, constant radius, circular section) is exactly this
    /// face's surface ([`Blend::exact`]).
    Certified,
    /// By the face's stored blend definition, its net certified within its bound.
    Stored,
}

/// A chain of rounds (and the balls joining them), as [`identify`] reads it.
#[derive(Debug, Clone, PartialEq)]
pub struct FilletChain {
    faces: Vec<FaceId>,
    kinds: Vec<RoundKind>,
    hows: Vec<Identified>,
    definitions: Vec<Option<Blend>>,
    circles: Vec<Option<f64>>,
    supports: Vec<BTreeSet<FaceId>>,
    closed: bool,
    how: Identified,
}

impl FilletChain {
    /// The faces, ascending.
    #[must_use]
    pub fn faces(&self) -> &[FaceId] {
        &self.faces
    }

    /// Each face's kind, in the order of [`FilletChain::faces`].
    #[must_use]
    pub fn kinds(&self) -> &[RoundKind] {
        &self.kinds
    }

    /// Whether no round of the chain ends on another face (a ring, a loop of turns).
    #[must_use]
    pub const fn closed(&self) -> bool {
        self.closed
    }

    /// How each face was recognised, in the order of [`FilletChain::faces`].
    #[must_use]
    pub fn hows(&self) -> &[Identified] {
        &self.hows
    }

    /// Each face's blend definition, in the order of [`FilletChain::faces`]: the stored one
    /// ([`Identified::Stored`], in the net's base frame before its `place`), the certified
    /// rebuild ([`Identified::Certified`]), or none ([`Identified::ByPredicate`]).
    #[must_use]
    pub fn definitions(&self) -> &[Option<Blend>] {
        &self.definitions
    }

    /// Each face's section as a circle of one radius, in the order of [`FilletChain::faces`]:
    /// that radius for a cylinder or torus round, a stored constant circle, and a NURBS round
    /// whose ribs are all rational arcs of one radius within the zone (the pin's
    /// `IdentifyFillet` cross section `0` at a constant radius, read at samples); none for a
    /// cone, a ball, a chord or conic section, or a NURBS round of any other rib shape.
    #[must_use]
    pub fn circles(&self) -> &[Option<f64>] {
        &self.circles
    }

    /// Each face's support faces, the faces across its rails (none for a ball), in the order
    /// of [`FilletChain::faces`].
    #[must_use]
    pub fn supports(&self) -> &[BTreeSet<FaceId>] {
        &self.supports
    }

    /// How it was recognised: the weakest of [`FilletChain::hows`].
    #[must_use]
    pub const fn how(&self) -> Identified {
        self.how
    }

    /// The proof owed where a face was read at samples ([`Identified::Sampled`]); none for a
    /// chain read exactly.
    #[must_use]
    pub const fn owed(&self) -> Option<Owed> {
        owed_by(self.how)
    }
}

const fn owed_by(how: Identified) -> Option<Owed> {
    match how {
        Identified::Sampled => Some(Owed::FilletRibs),
        _ => None,
    }
}

/// A face of a chain as [`identify`] reads it: its kind, how it was read, its definition, its
/// circle's radius and its supports.
type Seen = (
    RoundKind,
    Identified,
    Option<Blend>,
    Option<f64>,
    BTreeSet<FaceId>,
);

/// The chain of rounds through `face` (the module docs), or why `face` is not a fillet.
/// A read: the body is not changed.
///
/// # Errors
///
/// - Refused: [`LocalRefusal::OtherDocument`], [`LocalRefusal::NoFace`].
/// - [`LocalError::Stopped`] when the stop flag is set; a tangency proof between analytic
///   faces that runs out of budget is [`NotAFillet::TangencyUndecided`], not an error.
/// - [`crate::LocalError::RailProjectionExhausted`] if a NURBS scan runs out of work, and
///   [`crate::LocalError::SeamProofExhausted`] if a tangency proof beside a NURBS face does,
///   including at a transverse neighbour. No partial chain is returned.
/// - [`LocalDefect::Tangency`] when a proof refuses an edge of a valid body.
pub fn identify(
    body: &Brep,
    face: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Recognised<FilletChain>, LocalError> {
    with_reader(body, face, cx, read_chain)
}

/// [`identify`], its rails tangent as far as the coordinates they are stored in say
/// (`scx_bodyq::tangent_as_stored`, row PF10281). For a caller that has shown nothing would be
/// left of the rounds it asks about: a caller that may take off a round of which something is left
/// asks [`identify`], or far from the origin it takes one that would have stayed.
///
/// # Errors
///
/// As [`identify`].
pub fn identify_as_stored(
    body: &Brep,
    face: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Recognised<FilletChain>, LocalError> {
    with_reader(body, face, cx, |r, f| {
        r.proves = tangent_as_stored;
        read_chain(r, f)
    })
}

/// The run of rounds a caller selects together, as [`smooth_run`] reads it.
#[derive(Debug, Clone, PartialEq)]
pub struct SmoothRun {
    faces: Vec<FaceId>,
    ends: Vec<RunEnd>,
    how: Identified,
}

impl SmoothRun {
    /// The faces, ascending, the picked one among them.
    #[must_use]
    pub fn faces(&self) -> &[FaceId] {
        &self.faces
    }

    /// Every edge the run was not followed across, in id order, each with the reason.
    #[must_use]
    pub fn ends(&self) -> &[RunEnd] {
        &self.ends
    }

    /// Whether the run has no end (a ring, or a rim smooth all the way round; not a rim with
    /// one corner).
    #[must_use]
    pub const fn closed(&self) -> bool {
        self.ends.is_empty()
    }

    /// How it was recognised: the weakest over its faces ([`FilletChain::how`]).
    #[must_use]
    pub const fn how(&self) -> Identified {
        self.how
    }

    /// The proof owed where a face was read at samples ([`FilletChain::owed`]).
    #[must_use]
    pub const fn owed(&self) -> Option<Owed> {
        owed_by(self.how)
    }
}

/// An edge at which a [`SmoothRun`] ends.
#[derive(Debug, Clone, PartialEq)]
pub struct RunEnd {
    /// The edge.
    pub edge: EdgeId,
    /// The face of the run.
    pub from: FaceId,
    /// The face across. It can be in the run too: a rim that is smooth all the way round but
    /// for one corner is one run, reached from both sides of that corner, and the corner's
    /// edge is then an end twice, once from each side.
    pub to: FaceId,
    /// Why the run does not go on into it.
    pub why: RunEnds,
}

/// Why a [`SmoothRun`] does not go on across an edge.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum RunEnds {
    /// The rails turn by this angle (radians), not less than the one asked for: a mitre.
    Turns {
        /// The larger of the turns read at the edge's two ends.
        angle: f64,
    },
    /// The round across has another radius.
    OtherRadius,
    /// One of the two rounds has no section that is a circle of one radius (a cone, a chord,
    /// conic or curvature-continuous section), so there is no radius to compare.
    NoOneRadius,
    /// The round across rolls on this one: the edge is a rail of it.
    RollsOnIt,
    /// One of the two faces is a ball, where rounds of several edges meet.
    Ball,
    /// The face across is no fillet.
    NotAFillet(NotAFillet),
}

/// The rounds that carry on smoothly from the round `face`: a question for a caller that
/// wants to select them all (to change a radius along the whole of a rim, say). Nothing in
/// the kernel asks it, and no operation goes past the faces it is given because of it.
///
/// The run goes on across a transverse edge between two rounds, each of one constant circular
/// radius and the two equal within the zone (as in [`identify`]; each joint is judged by
/// itself, so the first and last of a long run may differ by more), where their rails continue one another
/// by less than `join` radians at both ends of the edge (at one, where a cut takes a rail away
/// at the other). This is the measure by which
/// [`tangent_edge_chain`](scx_bodyq::tangent_edge_chain) continues an edge
/// ([`ChainAngles::join`](scx_bodyq::ChainAngles)), so with the same angle the run is the
/// rounds of the edges that chain picks. A round stored in pieces is followed through them.
/// [`identify`]'s chain goes further, round mitres and through balls.
///
/// Every edge it was not followed across is one of [`SmoothRun::ends`], with the reason. A
/// ball, or a round without one radius, is a run of its own. A round read at samples (a NURBS
/// face) is followed like any other, and [`SmoothRun::owed`] says so. The same run comes back
/// from each of its faces.
///
/// # Errors
///
/// As [`identify`], and [`LocalRefusal::JoinAngle`] for a `join` not strictly between 0 and
/// a right angle. A join that cannot be told (the tangency of a rail across it is undecided,
/// a rail there has no direction and the other end does not already turn too far,
/// or neither end of the edge has a rail of both rounds, as where cuts take both away) gives
/// [`NotAFillet::TangencyUndecided`] naming the edge, not a shorter run.
pub fn smooth_run(
    body: &Brep,
    face: FaceId,
    join: f64,
    cx: &mut Cx<'_>,
) -> Result<Recognised<SmoothRun>, LocalError> {
    if !(join > 0.0 && join < FRAC_PI_2) {
        return Err(LocalRefusal::JoinAngle.into());
    }
    with_reader(body, face, cx, |r, f| read_run(r, f, join))
}

fn read_run(
    r: &mut Reader<'_, '_, '_>,
    face: FaceId,
    join: f64,
) -> Result<Recognised<SmoothRun>, LocalError> {
    let mut seen = BTreeSet::from([face]);
    let mut todo = vec![face];
    let mut ends = Vec::new();
    let mut how = Identified::Stored;
    while let Some(f) = todo.pop() {
        r.cx.stop.check().map_err(|_| LocalError::Stopped)?;
        let across = match r.local(f)? {
            Local::Not(why) => return Ok(Recognised::NotRecognised { why }),
            Local::Ball { across, .. } => {
                how = how.min(Identified::ByPredicate);
                ends.extend(across.into_iter().map(|(edge, to)| RunEnd {
                    edge,
                    from: f,
                    to,
                    why: RunEnds::Ball,
                }));
                continue;
            }
            Local::Round(round) => {
                how = how.min(round.how);
                round.transverse
            }
        };
        for (edge, g) in across {
            match r.goes_on(f, edge, g, join)? {
                Ok(()) => {
                    if seen.insert(g) {
                        todo.push(g);
                    }
                }
                Err(RunEnds::NotAFillet(why @ NotAFillet::TangencyUndecided { .. })) => {
                    return Ok(Recognised::NotRecognised { why });
                }
                Err(why) => ends.push(RunEnd {
                    edge,
                    from: f,
                    to: g,
                    why,
                }),
            }
        }
    }
    ends.sort_by_key(|e| (e.edge, e.from));
    Ok(Recognised::Found(SmoothRun {
        faces: seen.into_iter().collect(),
        ends,
        how,
    }))
}

fn with_reader<T>(
    body: &Brep,
    face: FaceId,
    cx: &mut Cx<'_>,
    read: impl FnOnce(&mut Reader<'_, '_, '_>, FaceId) -> Result<Recognised<T>, LocalError>,
) -> Result<Recognised<T>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    if body.face(face).is_none() {
        return Err(LocalRefusal::NoFace(face).into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut r = Reader {
        body,
        zone: body.resolution().zone().mm(),
        budget: cx.budget(),
        cx,
        local: BTreeMap::new(),
        tangent: BTreeMap::new(),
        proves: tangent_all_along,
        sides: nurbs::Sides::default(),
    };
    let result = read(&mut r, face);
    // Charge proofs even if the chain is incomplete or a proof stopped.
    r.cx.scratch.note_charged(r.budget.used());
    result
}

fn read_chain(
    r: &mut Reader<'_, '_, '_>,
    face: FaceId,
) -> Result<Recognised<FilletChain>, LocalError> {
    let first = r.local(face)?;
    if let Local::Not(why) = first {
        return Ok(Recognised::NotRecognised { why });
    }
    let mut seen: BTreeMap<FaceId, Seen> = BTreeMap::new();
    let mut todo = vec![face];
    let mut closed = true;
    while let Some(f) = todo.pop() {
        if seen.contains_key(&f) {
            continue;
        }
        match r.local(f)? {
            Local::Round(round) => {
                seen.insert(
                    f,
                    (
                        round.kind,
                        round.how,
                        round.definition.clone(),
                        round.circle,
                        round.supports.clone(),
                    ),
                );
                for &(e, g) in &round.transverse {
                    match r.joins(&round, e, g)? {
                        Join::Joins => todo.push(g),
                        Join::Ends => closed = false,
                        // row PF1097: where the chain runs on is not decided, so neither is
                        // the chain
                        Join::Undecided(edge) => {
                            return Ok(Recognised::NotRecognised {
                                why: NotAFillet::TangencyUndecided { edge },
                            });
                        }
                    }
                }
            }
            Local::Ball { across, .. } => {
                seen.insert(
                    f,
                    (
                        RoundKind::Sphere,
                        Identified::ByPredicate,
                        None,
                        None,
                        BTreeSet::new(),
                    ),
                );
                todo.extend(across.into_iter().map(|(_, g)| g));
            }
            // Never: a face is pushed only once it is known to be a round or a ball.
            Local::Not(_) => {}
        }
    }
    let mut faces = Vec::with_capacity(seen.len());
    let mut kinds = Vec::with_capacity(seen.len());
    let mut hows = Vec::with_capacity(seen.len());
    let mut definitions = Vec::with_capacity(seen.len());
    let mut circles = Vec::with_capacity(seen.len());
    let mut supports = Vec::with_capacity(seen.len());
    for (f, (kind, how, definition, circle, on)) in seen {
        faces.push(f);
        kinds.push(kind);
        hows.push(how);
        definitions.push(definition);
        circles.push(circle);
        supports.push(on);
    }
    let how = hows
        .iter()
        .copied()
        .min()
        .unwrap_or(Identified::ByPredicate);
    Ok(Recognised::Found(FilletChain {
        faces,
        kinds,
        hows,
        definitions,
        circles,
        supports,
        closed,
        how,
    }))
}

/// Whether `a` and `b` share an edge along the whole of which they are proved tangent within
/// the pin's 5 degrees (module `nurbs`), as [`identify`] proves a rail beside a net. Two faces
/// that share no edge are not.
///
/// # Errors
///
/// [`LocalError::Stopped`], and [`crate::LocalError::SeamProofExhausted`] where a proof runs
/// out of work.
pub fn smooth_between(
    body: &Brep,
    a: FaceId,
    b: FaceId,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let face = body.face(a).ok_or(LocalRefusal::NoFace(a))?;
    let mut budget = cx.budget();
    let mut sides = nurbs::Sides::default();
    let mut smooth = Ok(false);
    for e in face.uses().map(scx_brep::Use::edge) {
        // a step for each edge looked at, not for those shared alone
        if cx.stop.check().is_err() {
            smooth = Err(LocalError::Stopped);
            break;
        }
        if budget.charge(1).is_err() {
            smooth = Err(LocalError::SeamProofExhausted(e.id()));
            break;
        }
        if a != b && e.fins().any(|x| x.face == b) {
            smooth = nurbs::tangent(body, e.id(), &mut sides, &mut budget, cx.stop);
            if !matches!(smooth, Ok(false)) {
                break;
            }
        }
    }
    cx.scratch.note_charged(budget.used());
    smooth
}

/// `body` with every face of `chains` deleted and the gap closed by their supports: `LO5`'s
/// [`delete_faces`](crate::delete_faces) over the union of the chains' faces. The chains are
/// [`identify`]'s on this body.
///
/// # Errors
///
/// As [`delete_faces`](crate::delete_faces): no chain or no face is
/// [`LocalRefusal::NoFaces`]; a gap the supports do not close is its typed refusal or cause.
pub fn remove(
    body: &Brep,
    chains: &[FilletChain],
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    let faces: BTreeSet<FaceId> = chains
        .iter()
        .flat_map(|c| c.faces.iter().copied())
        .collect();
    let faces: Vec<FaceId> = faces.into_iter().collect();
    crate::delete::delete_once(body, &faces, cx)
}

/// One face read on its own.
#[derive(Debug, Clone)]
enum Local {
    Round(Box<Round>),
    Ball {
        radius: f64,
        /// Each edge and the round across it.
        across: Vec<(EdgeId, FaceId)>,
    },
    Not(NotAFillet),
}

#[derive(Debug, Clone)]
struct Round {
    kind: RoundKind,
    /// The constant radius (none for a cone).
    radius: Option<f64>,
    /// The radius of its section where that is a circle of one radius ([`FilletChain::circles`]).
    circle: Option<f64>,
    /// The support faces of each side.
    supports: BTreeSet<FaceId>,
    /// Each transverse edge and its other face.
    transverse: Vec<(EdgeId, FaceId)>,
    /// How it was read.
    how: Identified,
    /// Its definition, stored or certified.
    definition: Option<Blend>,
}

/// How the section angle is read on a round's surface.
#[derive(Clone, Copy)]
enum Axial {
    /// The angle about the frame's axis (a cylinder or a cone).
    About(Frame),
    /// The tube's angle on a torus of this major radius.
    Tube(Frame, f64),
}

impl Axial {
    /// The section angle of `p`, in `(-pi, pi]`.
    fn angle(&self, p: Point3) -> f64 {
        match *self {
            Self::About(f) => {
                let d = p - f.origin();
                fmath::atan2(d.dot(f.y().as_vec()), d.dot(f.x().as_vec()))
            }
            Self::Tube(f, big) => {
                let d = p - f.origin();
                let h = d.dot(f.z().as_vec());
                let rho = (d - f.z().as_vec() * h).length();
                fmath::atan2(h, rho - big)
            }
        }
    }

    /// The unit direction in which the section angle grows at `p`.
    fn grows(&self, p: Point3) -> Vec3 {
        match *self {
            Self::About(f) => {
                let d = p - f.origin();
                let z = f.z().as_vec();
                z.cross(d - z * d.dot(z))
            }
            Self::Tube(f, _) => {
                let d = p - f.origin();
                let z = f.z().as_vec();
                let flat = d - z * d.dot(z);
                let out = flat * (1.0 / flat.length());
                let theta = self.angle(p);
                z * fmath::cos(theta) - out * fmath::sin(theta)
            }
        }
    }
}

struct Reader<'b, 'c, 'd> {
    body: &'b Brep,
    zone: f64,
    budget: StepBudget,
    cx: &'c mut Cx<'d>,
    local: BTreeMap<FaceId, Local>,
    tangent: BTreeMap<EdgeId, Result<(), NotAFillet>>,
    /// The proof that a rail between closed forms is tangent.
    proves: Proves,
    /// The faces beside the edges asked, each walked once.
    sides: nurbs::Sides,
}

/// `scx_bodyq::tangent_all_along`, or `tangent_as_stored`.
type Proves =
    fn(&Brep, EdgeId, f64, &mut Budget, &scx_num::budget::Stop) -> Result<Tangency, BodyqError>;

impl Reader<'_, '_, '_> {
    /// Whether the faces across `e` are tangent all along it: `Ok(())`, or the reason not.
    fn tangent(&mut self, e: EdgeId) -> Result<Result<(), NotAFillet>, LocalError> {
        let stop = self.cx.stop;
        let memo = (&mut self.tangent, &mut self.sides);
        let work = (&mut *self.budget, stop);
        tangent_of(self.body, memo, e, self.proves, work)
    }

    /// Whether a cylinder of near half a turn, its middle at the section angle `middle`, rounds the
    /// edge of two flat supports: they close up over their own length ([`crate::flats_close_up`]), on
    /// the round's side. Told by the planes, as the angle between the rails is no better than the
    /// rails' places. A unit for each corner read.
    fn near_half(
        &mut self,
        round: &Surface,
        rails: &[(EdgeId, FaceId, f64, f64)],
        middle: f64,
    ) -> Result<bool, LocalError> {
        let Surface::Cylinder(c) = round else {
            return Ok(false);
        };
        let (x, y) = (c.frame().x().as_vec(), c.frame().y().as_vec());
        let to = |angle: f64| x * fmath::cos(angle) + y * fmath::sin(angle);
        let mut flats: BTreeMap<FaceId, Vec3> = BTreeMap::new();
        for &(_, g, angle, _) in rails {
            let Some(Surface::Plane(p)) = self.body.face(g).map(scx_brep::Face::surface) else {
                return Ok(false);
            };
            let z = p.frame().z().as_vec();
            flats.insert(g, if z.dot(to(angle)) < 0.0 { -z } else { z });
        }
        let mut two = flats.iter();
        let (Some((_, &n1)), Some((_, &n2)), None) = (two.next(), two.next(), two.next()) else {
            return Ok(false);
        };
        if (n1 + n2).dot(to(middle)) <= 0.0 {
            return Ok(false);
        }
        for (&g, &n) in &flats {
            let along = n.cross(c.frame().z().as_vec());
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for u in self.body.face(g).into_iter().flat_map(scx_brep::Face::uses) {
                self.cx.stop.check().map_err(|_| LocalError::Stopped)?;
                self.budget.charge(1).map_err(CurveError::Exhausted)?;
                let h = (u.start().point() - c.frame().origin()).dot(along);
                (lo, hi) = (lo.min(h), hi.max(h));
            }
            if crate::flats_close_up(n1, n2, hi - lo, self.body.resolution()) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// A NURBS face read the pin's way (module `nurbs`): a round of [`RoundKind::Nurbs`],
    /// [`Identified::Sampled`], or [`NotAFillet::NoRails`] where no direction has rails on
    /// both sides.
    fn nurbs(&mut self, f: FaceId, s: &NurbsSurface<3>) -> Result<Local, LocalError> {
        let (body, stop) = (self.body, self.cx.stop);
        let sides = &mut self.sides;
        let mut proves = |e: EdgeId, budget: &mut Budget| -> Result<bool, LocalError> {
            nurbs::tangent(body, e, sides, budget, stop)
        };
        let read = nurbs::read(body, f, s, self.zone, &mut proves, (&mut self.budget, stop))?;
        let Some(round) = read else {
            return Ok(Local::Not(NotAFillet::NoRails));
        };
        let supports = nurbs::supports(body, f, &round.rails);
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        let mut transverse = Vec::new();
        for u in face.uses() {
            let e = u.record().edge;
            if round.rails.iter().any(|r| r.contains(&e)) {
                continue;
            }
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let others: Vec<FaceId> = edge.fins().map(|x| x.face).filter(|&g| g != f).collect();
            if let [g] = others[..] {
                transverse.push((e, g));
            }
        }
        Ok(Local::Round(Box::new(Round {
            kind: RoundKind::Nurbs,
            radius: round.radius,
            // the pin's cross section 0 (`rlFilletCrossSection`): every rib a rational arc
            circle: round
                .radius
                .filter(|_| round.shape == Some(nurbs::Shape::Circular)),
            supports,
            transverse,
            how: Identified::Sampled,
            definition: None,
        })))
    }

    /// The face read on its own, memoised.
    ///
    /// A face's reading asks for another face's only in [`Reader::ball`], and there never for a
    /// sphere's, so no ring of neighbours can make it ask for itself: it is two deep at most.
    fn local(&mut self, f: FaceId) -> Result<Local, LocalError> {
        if let Some(l) = self.local.get(&f) {
            return Ok(l.clone());
        }
        let l = self.read(f)?;
        self.local.insert(f, l.clone());
        Ok(l)
    }

    fn read(&mut self, f: FaceId) -> Result<Local, LocalError> {
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let surface = face.surface().clone();
        let (kind, radius, axial) = match &surface {
            Surface::Cylinder(c) => (
                RoundKind::Cylinder,
                Some(c.radius().mm()),
                Axial::About(*c.frame()),
            ),
            Surface::Cone(c) => (RoundKind::Cone, None, Axial::About(*c.frame())),
            Surface::Torus(t) => (
                RoundKind::Torus,
                Some(t.minor().mm()),
                Axial::Tube(*t.frame(), t.major().mm()),
            ),
            Surface::Sphere(s) => return self.ball(f, s.radius().mm()),
            Surface::Nurbs(n) => return self.nurbs(f, n),
            Surface::Procedural(p) => {
                return Ok(match p.definition() {
                    Definition::Blend(b) => self.stored(f, b),
                    _ => Local::Not(NotAFillet::Kind),
                });
            }
            _ => return Ok(Local::Not(NotAFillet::Kind)),
        };
        let reach = radius.unwrap_or(1.0).max(self.zone);
        let tol = self.zone / reach;
        // (rail, support, angle, inward growth sign) of each rail, and the transverse edges.
        let mut rails: Vec<(EdgeId, FaceId, f64, f64)> = Vec::new();
        let mut supports = BTreeSet::new();
        let mut transverse = Vec::new();
        for u in face.uses() {
            let rec = u.record();
            let e = rec.edge;
            let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
            let others: Vec<FaceId> = edge.fins().map(|x| x.face).filter(|&g| g != f).collect();
            let [g] = others[..] else {
                // A seam (the face on both sides) or an edge of a sheet's boundary.
                continue;
            };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            let across = self.body.face(g).ok_or_else(|| absent(g.into()))?.surface();
            if !is_rail(&surface, curve, self.zone)
                || self.one_surface([(&surface, f), (across, g)])
            {
                transverse.push((e, g));
                continue;
            }
            let t = interval.mid();
            let jet = curve.jet::<1>(t, Approach::Above);
            let p = jet.point;
            let UseGeom::Pcurve { curve: pc, .. } = &rec.geom else {
                continue;
            };
            let uv = pc.point(t);
            let Some(n) = surface.normal(uv, [Approach::Above; 2]) else {
                continue;
            };
            let along = match rec.sense {
                Sense::Forward => jet.d[0],
                Sense::Reversed => -jet.d[0],
            };
            // The face lies on the left of its use seen from the surface's front.
            let inward = n.as_vec().cross(along);
            let sign = inward.dot(axial.grows(p));
            if let Err(why) = self.tangent(e)? {
                return Ok(Local::Not(why));
            }
            rails.push((e, g, axial.angle(p), sign));
            supports.insert(g);
        }
        let Some(&(_, _, a, sign)) = rails.first() else {
            return Ok(Local::Not(NotAFillet::NoRails));
        };
        let near = |x: f64, y: f64| {
            let d = (x - y).rem_euclid(TAU);
            d.min(TAU - d) <= tol
        };
        let mut b = None;
        for &(_, _, x, _) in &rails {
            if near(x, a) {
                continue;
            }
            match b {
                None => b = Some(x),
                Some(y) if near(x, y) => {}
                Some(_) => return Ok(Local::Not(NotAFillet::RailsOffTwoSides)),
            }
        }
        let Some(b) = b else {
            return Ok(Local::Not(NotAFillet::NoRails));
        };
        let span = if sign >= 0.0 {
            (b - a).rem_euclid(TAU)
        } else {
            (a - b).rem_euclid(TAU)
        };
        let way = if sign >= 0.0 { 0.5 } else { -0.5 };
        if span >= PI + tol
            || (span >= PI - tol && !self.near_half(&surface, &rails, a + way * span)?)
        {
            return Ok(Local::Not(NotAFillet::FullRound { span }));
        }
        let side = |near_a: bool| -> Vec<(EdgeId, FaceId)> {
            rails
                .iter()
                .filter(|r| near(r.2, a) == near_a)
                .map(|r| (r.0, r.1))
                .collect()
        };
        let definition = self.certify(f, &surface, [&side(true), &side(false)]);
        let how = if definition.is_some() {
            Identified::Certified
        } else {
            Identified::ByPredicate
        };
        Ok(Local::Round(Box::new(Round {
            kind,
            radius,
            circle: radius,
            supports,
            transverse,
            how,
            definition,
        })))
    }

    /// `BL4`'s certificate for a cylinder or torus round with one support face on each side
    /// (`sides`, each its rails and their support): the definition rebuilt from the
    /// supports, its spine the ball centre's path (the cylinder's axis, the torus's core
    /// circle), its rails the supports' pcurves of the rail edges, the ball on the side of
    /// each support its centre lies, radius constant, section circular. It is the
    /// certificate when [`Blend::exact`] decides it is exactly this face's surface; else
    /// none (a support `BL4` has no class for, a split support), and the round stays
    /// [`Identified::ByPredicate`].
    fn certify(
        &self,
        f: FaceId,
        surface: &Surface,
        sides: [&[(EdgeId, FaceId)]; 2],
    ) -> Option<Blend> {
        let (spine, radius) = match surface {
            Surface::Cylinder(c) => (
                Curve::Line(Line::new(c.frame().origin(), c.frame().z().as_vec()).ok()?),
                c.radius(),
            ),
            Surface::Torus(t) => (
                Curve::Circle(Circle::new(*t.frame(), t.major(), Sense::Forward).ok()?),
                t.minor(),
            ),
            _ => return None,
        };
        // The ball's centre for the foot `p`: on the cylinder's axis, on the torus's core.
        let centre = |p: Point3| -> Point3 {
            match surface {
                Surface::Torus(t) => {
                    let f = t.frame();
                    let z = f.z().as_vec();
                    let d = p - f.origin();
                    let flat = d - z * d.dot(z);
                    f.origin() + flat * (t.major().mm() / flat.length())
                }
                Surface::Cylinder(c) => {
                    let f = c.frame();
                    let z = f.z().as_vec();
                    f.origin() + z * (p - f.origin()).dot(z)
                }
                _ => p,
            }
        };
        let mut supports = Vec::with_capacity(2);
        for side in sides {
            let &(e, g) = side.first()?;
            if side.iter().any(|&(_, h)| h != g) {
                return None;
            }
            let edge = self.body.edge(e)?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return None;
            };
            let face = self.body.face(g)?;
            let rail: Curve2 = face.uses().find_map(|u| {
                let rec = u.record();
                match &rec.geom {
                    UseGeom::Pcurve { curve, .. } if rec.edge == e => Some(curve.clone()),
                    _ => None,
                }
            })?;
            let t = interval.mid();
            let foot = curve.point(t);
            let n = face.surface().normal(rail.point(t), [Approach::Above; 2])?;
            let side = if (centre(foot) - foot).dot(n.as_vec()) > 0.0 {
                Side::Front
            } else {
                Side::Back
            };
            supports.push(Support::new(
                std::sync::Arc::new(face.surface().clone()),
                side,
                rail,
            ));
        }
        let [s0, s1]: [Support; 2] = supports.try_into().ok()?;
        let blend = Blend::new([s0, s1], spine, Size::Constant(radius), Section::Circle).ok()?;
        let exact = blend.exact()?;
        self.one_surface([(&exact.surface(), f), (surface, f)])
            .then_some(blend)
    }

    /// Whether the two surfaces, each read over its face, are one cylinder, torus or sphere
    /// (a surface split into faces, as a round hole's wall is): [`scx_surface::same_surface`]
    /// over the faces' boxes at the body's resolution. Cones are never taken as one here.
    /// Without a box only the same record is the same surface.
    fn one_surface(&self, [(a, f), (b, g)]: [(&Surface, FaceId); 2]) -> bool {
        if !matches!(
            (a, b),
            (Surface::Cylinder(_), Surface::Cylinder(_))
                | (Surface::Torus(_), Surface::Torus(_))
                | (Surface::Sphere(_), Surface::Sphere(_))
        ) {
            return false;
        }
        let bbox = |h: FaceId| self.body.face(h).and_then(scx_brep::Face::bounding_box);
        let over = if f == g {
            bbox(f)
        } else {
            bbox(f).zip(bbox(g)).map(|(x, y)| x.union(y))
        };
        over.map_or_else(
            || a == b,
            |o| scx_surface::same_surface(a, b, &o, self.body.resolution()),
        )
    }

    /// The face read by its stored blend `b` ([`stored`]).
    fn stored(&self, f: FaceId, b: &BlendSurface) -> Local {
        stored(self.body, f, b)
    }

    /// A sphere of `radius` read as a ball: tangent across every edge to a round of its
    /// radius.
    fn ball(&mut self, f: FaceId, radius: f64) -> Result<Local, LocalError> {
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let mut across = Vec::new();
        for u in face.uses() {
            let e = u.record().edge;
            let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
            if matches!(edge.shape(), EdgeShape::Collapsed) {
                continue;
            }
            let others: Vec<FaceId> = edge.fins().map(|x| x.face).filter(|&g| g != f).collect();
            if let [g] = others[..] {
                across.push((e, g));
            }
        }
        if across.is_empty() {
            return Ok(Local::Not(NotAFillet::Kind));
        }
        for &(e, g) in &across {
            // A ball needs a round across every edge. A sphere can
            // only be a ball itself. Reading that ball here would ask
            // for this unfinished face again across the same edge.
            // This is what ends the recursion of `local`.
            if matches!(
                self.body.face(g).map(scx_brep::Face::surface),
                Some(Surface::Sphere(_))
            ) {
                return Ok(Local::Not(NotAFillet::BallOffRound { edge: e }));
            }
            let fits = match self.local(g)? {
                Local::Round(r) => r.radius.is_some_and(|x| (x - radius).abs() <= self.zone),
                // row PF1097: a face across that is a round but for an undecided rail
                Local::Not(why @ NotAFillet::TangencyUndecided { .. }) => {
                    return Ok(Local::Not(why));
                }
                _ => false,
            };
            if !fits {
                return Ok(Local::Not(NotAFillet::BallOffRound { edge: e }));
            }
            match self.tangent(e)? {
                Ok(()) => {}
                // row PF1097: undecided is not "off the round"
                Err(why @ NotAFillet::TangencyUndecided { .. }) => return Ok(Local::Not(why)),
                Err(_) => return Ok(Local::Not(NotAFillet::BallOffRound { edge: e })),
            }
        }
        Ok(Local::Ball { radius, across })
    }

    /// Whether a smooth run goes on from the round `f` across its transverse edge `e` into `g`
    /// ([`smooth_run`]), or why not; [`NotAFillet::TangencyUndecided`] where it can't be told.
    fn goes_on(
        &mut self,
        f: FaceId,
        e: EdgeId,
        g: FaceId,
        join: f64,
    ) -> Result<Result<(), RunEnds>, LocalError> {
        let Local::Round(round) = self.local(f)? else {
            return Ok(Err(RunEnds::Ball));
        };
        let other = match self.local(g)? {
            Local::Not(why) => return Ok(Err(RunEnds::NotAFillet(why))),
            Local::Ball { .. } => return Ok(Err(RunEnds::Ball)),
            Local::Round(other) => other,
        };
        if !other.transverse.contains(&(e, f)) {
            return Ok(Err(RunEnds::RollsOnIt));
        }
        match (round.circle, other.circle) {
            (Some(a), Some(b)) if (a - b).abs() <= self.zone => {}
            (Some(_), Some(_)) => return Ok(Err(RunEnds::OtherRadius)),
            _ => return Ok(Err(RunEnds::NoOneRadius)),
        }
        let ends = self.body.edge(e).ok_or_else(|| absent(e.into()))?.ends();
        let mut most: Option<f64> = None;
        let mut unread = false;
        for v in ends {
            let (Some(a), Some(b)) = (self.rail_at(f, &round, e, v), self.rail_at(g, &other, e, v))
            else {
                continue;
            };
            let turn = scx_bodyq::turn_at(self.body, a, b, v).map_err(LocalDefect::Tangency)?;
            match turn {
                Turn::Angle(t) => most = Some(most.map_or(t, |m| m.max(t))),
                // Both rails are there and one has no direction at the joint.
                _ => unread = true,
            }
        }
        Ok(match most {
            // One turn too large ends the run whatever the other is.
            Some(angle) if angle >= join => Err(RunEnds::Turns { angle }),
            Some(_) if !unread => Ok(()),
            _ => Err(RunEnds::NotAFillet(NotAFillet::TangencyUndecided {
                edge: e,
            })),
        })
    }

    /// The rail of the round `f` that meets its transverse edge `e` at `v`: `e`'s neighbour
    /// there in the face's loop, where that is an edge to a support.
    fn rail_at(&self, f: FaceId, round: &Round, e: EdgeId, v: VertexId) -> Option<EdgeId> {
        self.body
            .face(f)?
            .uses()
            .filter(|u| u.edge().id() == e)
            .flat_map(|u| {
                let before = (u.start().id() == v).then(|| u.prev().edge());
                let after = (u.end().id() == v).then(|| u.next().edge());
                before.into_iter().chain(after)
            })
            .find(|x| {
                x.fins().any(|n| round.supports.contains(&n.face))
                    && round.transverse.iter().all(|&(t, _)| t != x.id())
            })
            .map(scx_brep::Edge::id)
    }

    /// Whether the chain runs on from `round` across its transverse edge `e` into `g`
    /// ([`Join`]). Undecided where `g` is a round but for a rail whose tangency is undecided,
    /// or where the join rests on the tangency of `e` and that is undecided (row `PF1097`).
    fn joins(&mut self, round: &Round, e: EdgeId, g: FaceId) -> Result<Join, LocalError> {
        let ends = |on: bool| if on { Join::Joins } else { Join::Ends };
        match self.local(g)? {
            Local::Not(NotAFillet::TangencyUndecided { edge }) => Ok(Join::Undecided(edge)),
            Local::Not(_) => Ok(Join::Ends),
            Local::Ball { radius, .. } => Ok(ends(
                round
                    .radius
                    .is_some_and(|r| (r - radius).abs() <= self.zone),
            )),
            Local::Round(other) => {
                let same = match (round.radius, other.radius) {
                    (Some(a), Some(b)) => (a - b).abs() <= self.zone,
                    _ => false,
                };
                if same && !round.supports.is_disjoint(&other.supports) {
                    return Ok(Join::Joins);
                }
                Ok(match self.tangent(e)? {
                    Ok(()) => Join::Joins,
                    Err(NotAFillet::TangencyUndecided { edge }) => Join::Undecided(edge),
                    Err(_) => Join::Ends,
                })
            }
        }
    }
}

/// Whether a chain runs on across a transverse edge ([`Reader::joins`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Join {
    /// Into the face across.
    Joins,
    /// Not: the edge is one of the chain's ends.
    Ends,
    /// Not decided: the tangency of this edge is undecided (row `PF1097`).
    Undecided(EdgeId),
}
/// Whether the faces across `e` are tangent all along it (`Ok(())`, or the reason not),
/// memoised in `memo`, `sides` the request's reads of the faces; the proof charges `budget`.
fn tangent_of(
    body: &Brep,
    (memo, sides): (
        &mut BTreeMap<EdgeId, Result<(), NotAFillet>>,
        &mut nurbs::Sides,
    ),
    e: EdgeId,
    proves: Proves,
    (budget, stop): (&mut Budget, &scx_num::budget::Stop),
) -> Result<Result<(), NotAFillet>, LocalError> {
    if let Some(t) = memo.get(&e) {
        return Ok(t.clone());
    }
    // An edge with a NURBS face across it is proved the pin's way, within its 5 degrees
    // (module `nurbs`): the closed-form proof has no NURBS normal field.
    let nurbs_side = body.edge(e).is_some_and(|x| {
        x.fins().any(|f| {
            body.face(f.face)
                .is_some_and(|g| matches!(g.surface(), Surface::Nurbs(_)))
        })
    });
    if nurbs_side {
        // not proved is not tangent: the pin skips an edge its test rejects (row PF1097: so
        // it is never undecided, which would refuse the chain); out of budget is an error
        let t = if nurbs::tangent(body, e, sides, budget, stop)? {
            Ok(())
        } else {
            Err(NotAFillet::NotTangent { edge: e })
        };
        memo.insert(e, t.clone());
        return Ok(t);
    }
    let t = match proves(body, e, TANGENT_ANGLE, budget, stop) {
        Ok(Tangency::Tangent { .. }) => Ok(()),
        Ok(Tangency::NotTangent { .. }) => Err(NotAFillet::NotTangent { edge: e }),
        Ok(_) | Err(BodyqError::Exhausted { .. }) => Err(NotAFillet::TangencyUndecided { edge: e }),
        Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
        Err(other) => return Err(LocalDefect::Tangency(other).into()),
    };
    memo.insert(e, t.clone());
    Ok(t)
}

/// A face carrying the stored blend `b`: a round by its definition, when its net is
/// certified or marked sampled and its supports are the faces beside it. Its rails are the edges to a face
/// on a support's surface (its base's, moved by the net's `place`; [`on_support`]), every
/// other edge is transverse. No tangency proof: the definition is the round.
fn stored(body: &Brep, f: FaceId, b: &BlendSurface) -> Local {
    // one held on an edge is tangent to one of its supports only
    if !b.base().blend().two_sided() {
        return Local::Not(NotAFillet::Kind);
    }
    // a net marked sampled claims no bound (a held chamfer's, row PF1992), but its definition and
    // supports are the blend's all the same; only one with neither a bound nor a mark is no blend
    if !b.bound().is_finite() && b.base().sampled().is_none() {
        return Local::Not(NotAFillet::Unproven { bound: b.bound() });
    }
    let blend = b.base().blend();
    let placed: Vec<Option<Surface>> = blend
        .supports()
        .iter()
        .map(|s| {
            if *b.place() == Affine::IDENTITY {
                Some(s.surface().clone())
            } else {
                s.surface().transformed(b.place()).ok().map(|(m, _)| m)
            }
        })
        .collect();
    let Some(face) = body.face(f) else {
        return Local::Not(NotAFillet::SupportsNotBeside);
    };
    let mut sides = [BTreeSet::new(), BTreeSet::new()];
    let mut transverse = Vec::new();
    for u in face.uses() {
        let e = u.record().edge;
        let Some(edge) = body.edge(e) else {
            continue;
        };
        for g in edge.fins().map(|x| x.face).filter(|&g| g != f) {
            let Some(across) = body.face(g) else {
                continue;
            };
            // Translating a rim along a ruling leaves the wall stationary.
            // The placed support then has a different frame on the same
            // cylinder or plane. Compare over both faces, as for chain joins.
            let k = placed.iter().position(|s| {
                s.as_ref().is_some_and(|s| {
                    let actual = across.surface();
                    on_support(s, actual)
                        || (matches!(
                            (s, actual),
                            (Surface::Cylinder(_), Surface::Cylinder(_))
                                | (Surface::Plane(_), Surface::Plane(_))
                        ) && face.bounding_box().zip(across.bounding_box()).is_some_and(
                            |(x, y)| {
                                scx_surface::same_surface(s, actual, &x.union(y), body.resolution())
                            },
                        ))
                })
            });
            match k.and_then(|k| sides.get_mut(k)) {
                Some(set) => {
                    set.insert(g);
                }
                None => transverse.push((e, g)),
            }
        }
    }
    if sides.iter().any(BTreeSet::is_empty) {
        return Local::Not(NotAFillet::SupportsNotBeside);
    }
    let [a, c] = sides;
    // the definition's radius is in the lengths it was made in (row PF8767); under a map that
    // is no similarity the section is no circle
    let radius = match blend.size() {
        Size::Constant(r) => b.scale().map(|k| k * r.mm()),
        _ => None,
    };
    Local::Round(Box::new(Round {
        kind: RoundKind::Blend,
        radius,
        circle: radius.filter(|_| blend.section() == Section::Circle),
        supports: a.into_iter().chain(c).collect(),
        transverse,
        how: Identified::Stored,
        definition: Some(blend.clone()),
    }))
}

/// Whether a face of `surface` lies on the support surface `support`: the same surface, or
/// a face whose surface is exactly a NURBS net ([`Procedural::exact_net`], a blend's face)
/// where the support is that net (a round rolled on a neighbouring round, which its blend
/// reads as the round's net: the holed block's rim round 27 on the vertical round 11, row
/// `PF3022`). The points are the same in both: a read, no proof.
///
/// [`Procedural::exact_net`]: scx_surface::Procedural::exact_net
fn on_support(support: &Surface, surface: &Surface) -> bool {
    support == surface
        || match (support, surface) {
            (Surface::Nurbs(n), Surface::Procedural(p)) => p.exact_net().is_some_and(|m| m == &**n),
            _ => false,
        }
}

/// The support faces of `f` when it is a round by its stored blend definition (`BL19`'s
/// first route, [`Identified::Stored`]); `None` for every other face. Its rails are its
/// edges to these faces. A read of the definition: no proof runs.
#[must_use]
pub fn stored_supports(body: &Brep, f: FaceId) -> Option<BTreeSet<FaceId>> {
    let Surface::Procedural(p) = body.face(f)?.surface() else {
        return None;
    };
    let Definition::Blend(b) = p.definition() else {
        return None;
    };
    match stored(body, f, b) {
        Local::Round(r) => Some(r.supports),
        _ => None,
    }
}

/// Whether an edge on a face of `surface` runs along its spine: a line on a cylinder or a
/// cone (a ruling), a circle coaxial with a torus (a parallel).
pub(crate) fn is_rail(surface: &Surface, curve: &Curve, zone: f64) -> bool {
    match (surface, curve) {
        (Surface::Cylinder(_) | Surface::Cone(_), Curve::Line(_)) => true,
        (Surface::Torus(t), Curve::Circle(c)) => {
            let (tf, cf) = (t.frame(), c.frame());
            let z = tf.z().as_vec();
            let off = cf.origin() - tf.origin();
            let tilt = cf.z().as_vec().cross(z).length();
            let from_axis = (off - z * off.dot(z)).length();
            tilt * c.radius().mm() <= zone && from_axis <= zone
        }
        _ => false,
    }
}
